/*
  Copyright 2016 SINTEF ICT, Applied Mathematics.
  Copyright 2016 - 2017 Statoil ASA.
  Copyright 2017 Dr. Blatt - HPC-Simulation-Software & Services
  Copyright 2016 - 2018 IRIS AS

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
*/

#include <config.h>
#include <opm/simulators/wells/BlackoilWellModelNetworkGeneric.hpp>

#include <opm/common/ErrorMacros.hpp>
#include <opm/common/Exceptions.hpp>
#include <opm/common/TimingMacros.hpp>

#include <opm/material/fluidsystems/BlackOilDefaultFluidSystemIndices.hpp>

#include <opm/input/eclipse/Schedule/Group/GroupSatelliteInjection.hpp>
#include <opm/input/eclipse/Schedule/Network/Balance.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>

#include <opm/simulators/wells/BlackoilWellModelGeneric.hpp>
#include <opm/simulators/wells/GroupStateHelper.hpp>
#include <opm/simulators/wells/BlackoilWellModelNetworkPressureComputation.hpp>
#include <opm/simulators/wells/NetworkInjectionSystem.hpp>
#include <opm/simulators/wells/VFPProperties.hpp>

#include <opm/input/eclipse/Schedule/VFPInjTable.hpp>

#include <opm/common/OpmLog/OpmLog.hpp>

#include <fmt/format.h>
#include <fmt/ranges.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <functional>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace Opm {

namespace details {
    /// Helper to check if any network (production, gas injection, water injection) is active at a given time step.
    bool anyNetworkActive(const Schedule& schedule, const int timeStepIdx)
    {
        const auto& sstate = schedule[timeStepIdx];
        return sstate.network().active()
            || (sstate.injectionNetwork.get_ptr(Phase::GAS) != nullptr
                && sstate.injectionNetwork.get_ptr(Phase::GAS)->active())
            || (sstate.injectionNetwork.get_ptr(Phase::WATER) != nullptr
                && sstate.injectionNetwork.get_ptr(Phase::WATER)->active());
    }

    /// Helper to get all active networks (production, gas injection, water injection) at a given time step.
    std::vector<NetworkDescriptor>
    activeNetworks(const Schedule& schedule, const int timeStepIdx)
    {
        std::vector<NetworkDescriptor> active_networks;
        const auto& sstate = schedule[timeStepIdx];
        if (sstate.network().active()) {
            active_networks.push_back({NetworkDomain::Production, std::cref(sstate.network())});
        }
        if (sstate.injectionNetwork.get_ptr(Phase::GAS) != nullptr
            && sstate.injectionNetwork.get_ptr(Phase::GAS)->active()) {
            active_networks.push_back({NetworkDomain::InjectionGas, std::cref(*sstate.injectionNetwork.get_ptr(Phase::GAS))});
        }
        if (sstate.injectionNetwork.get_ptr(Phase::WATER) != nullptr
            && sstate.injectionNetwork.get_ptr(Phase::WATER)->active()) {
            active_networks.push_back({NetworkDomain::InjectionWater, std::cref(*sstate.injectionNetwork.get_ptr(Phase::WATER))});
        }
        return active_networks;
    }

    /// Helper to get all networks (production, gas injection, water injection) at a given time step,
    /// whether active or not.
    std::vector<NetworkDescriptor>
    networks(const Schedule& schedule, const int timeStepIdx)
    {
        std::vector<NetworkDescriptor> nw;
        const auto& sstate = schedule[timeStepIdx];
        nw.push_back({NetworkDomain::Production, std::cref(sstate.network())});
        if (sstate.injectionNetwork.get_ptr(Phase::GAS) != nullptr) {
            nw.push_back({NetworkDomain::InjectionGas, std::cref(*sstate.injectionNetwork.get_ptr(Phase::GAS))});
        }
        if (sstate.injectionNetwork.get_ptr(Phase::WATER) != nullptr) {
            nw.push_back({NetworkDomain::InjectionWater, std::cref(*sstate.injectionNetwork.get_ptr(Phase::WATER))});
        }
        return nw;
    }

    /// Helper to check if any injection network is active at a given time step.
    bool anyInjectionNetworkActive(const Schedule& schedule, const int timeStepIdx)
    {
        const auto active = activeNetworks(schedule, timeStepIdx);
        return std::any_of(active.begin(), active.end(), [](const auto& network) {
            return network.domain != NetworkDomain::Production;
        });
    }

} // namespace details


template<typename Scalar, typename IndexTraits>
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
BlackoilWellModelNetworkGeneric(BlackoilWellModelGeneric<Scalar,IndexTraits>& well_model)
    : well_model_(well_model)
{
    this->setFromRestart(well_model_.eclState().getRestartNetworkPressures());
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
setFromRestart(const std::optional<std::map<std::string, double>>& node_pressures)
{
    if (node_pressures.has_value()) {
        if constexpr (std::is_same_v<Scalar,double>) {
            this->node_pressures_ = node_pressures.value();
        } else {
            for (const auto& it : node_pressures.value()) {
                this->node_pressures_[it.first] = it.second;
            }
        }
        this->syncProductionDomainState_();
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
updateActiveState(const int report_step)
{
    this->active_ = false;
    for (const auto& network : details::activeNetworks(well_model_.schedule(), report_step)) {
        updateActiveStateImpl(network.network.get());
    }
    this->active_ = well_model_.comm().max(active_);
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
updateActiveStateImpl(const Network::ExtNetwork& network)
{
    // Accumulates into active_ across the domains; an inactive network must not
    // clear what an earlier domain set.
    if (!network.active()) {
        return;
    }
    bool network_active = false;
    for (const auto& well : well_model_.genericWells()) {
        const bool is_partof_network = network.has_node(well->wellEcl().groupName());
        const bool prediction_mode = well->wellEcl().predictionMode();
        if (is_partof_network && prediction_mode) {
            network_active = true;
            break;
        }
    }
#ifdef RESERVOIR_COUPLING_ENABLED
    // A reservoir coupling master may have no local wells in the network
    // leaf groups, the leaf rates come from slave-reported
    // network_surface_rates instead.  Without this clause the master's
    // network solver short-circuits via active_=false and the leaf
    // pressures are never iterated.
    const auto& rescoup_proxy = well_model_.groupStateHelper().rescoup();
    if (!network_active && rescoup_proxy.isMaster()) {
        const auto& rescoup_master = rescoup_proxy.master();
        const auto num_slaves = rescoup_master.numSlaves();
        for (std::size_t s = 0; s < num_slaves && !network_active; ++s) {
            // Only a coupled slave supplies leaf rates this step; a master
            // group whose slave has not activated yet, or has already ended,
            // must not keep the network active (it would be solved against
            // missing/stale slave rates).
            if (!rescoup_master.slaveIsCoupled(s)) {
                continue;
            }
            for (const auto& master_group : rescoup_master.getMasterGroupNamesForSlave(s)) {
                if (network.has_node(master_group)) {
                    network_active = true;
                    break;
                }
            }
        }
    }
#endif
    this->active_ = this->active_ || network_active;
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
needPreStepRebalance(const int report_step) const
{
    const auto active_networks = details::activeNetworks(well_model_.schedule(), report_step);
    bool network_rebalance_necessary = false;
    for (const auto& well : well_model_.genericWells()) {
        const bool is_partof_network = std::any_of(active_networks.begin(),
                                                   active_networks.end(),
                                                   [&](const auto& network)
                                                   {
                                                       return network.network.get().has_node(well->wellEcl().groupName());
                                                   });
        // TODO: we might find more relevant events to be included here (including network change events?)
        const auto& events = well_model_.wellState().well(well->indexOfWell()).events;
        if (is_partof_network && events.hasEvent(ScheduleEvents::WELL_STATUS_CHANGE)) {
            network_rebalance_necessary = true;
            break;
        }
    }
    network_rebalance_necessary = well_model_.comm().max(network_rebalance_necessary);
    return network_rebalance_necessary;
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
shouldBalance(const int reportStepIdx) const
{
    // if network is not active, we do not need to balance the network
    if (!details::anyNetworkActive(well_model_.schedule(), reportStepIdx)) {
        return false;
    }

    const auto& balance = well_model_.schedule()[reportStepIdx].network_balance();
    const auto& iterCtx = well_model_.iterationContext();
    if (balance.mode() == Network::Balance::CalcMode::TimeStepStart) {
        return iterCtx.isFirstGlobalIteration();
    } else if (balance.mode() == Network::Balance::CalcMode::NUPCOL) {
        const int nupcol = well_model_.schedule()[reportStepIdx].nupcol();
        return iterCtx.withinNupcol(nupcol);
    } else {
        // We do not support any other rebalancing modes,
        // i.e. TimeInterval based rebalancing is not available.
        // This should be warned about elsewhere, so we choose to
        // avoid spamming with a warning here.
        return false;
    }
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
willBalanceOnNextIteration(const int reportStepIdx) const
{
    // if network is not active, we do not need to balance the network
    if (!details::anyNetworkActive(well_model_.schedule(), reportStepIdx)) {
        return false;
    }

    const auto& schedule_state = well_model_.schedule()[reportStepIdx];
    if (schedule_state.network_balance().mode() == Network::Balance::CalcMode::NUPCOL) {
        const int nupcol = schedule_state.nupcol();
        return well_model_.iterationContext().withinNupcol(nupcol - 1); // Note the -1 here!
    } else {
        // Any other rebalancing mode will only rebalance
        // at the start of the timestep.
        return false;
    }
}

template<typename Scalar, typename IndexTraits>
Scalar
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
updatePressures(const int reportStepIdx,
                const Scalar damping_factor,
                const Scalar upper_update_bound,
                const details::DomainScope scope)
{
    OPM_TIMEFUNCTION();
    for (const auto domain : {details::NetworkDomain::Production,
                              details::NetworkDomain::InjectionGas,
                              details::NetworkDomain::InjectionWater}) {
        if (details::inScope(scope, domain)) {
            this->invalidNodes(domain).clear();
        }
    }
    this->invalid_nodes_report_step_ = -1;

    if (!details::anyNetworkActive(well_model_.schedule(), reportStepIdx)) {
        return 0.0;
    }

    this->syncProductionDomainState_();
    const auto previous_node_pressures = this->domain_node_pressures_;

    for (const auto& network : details::activeNetworks(well_model_.schedule(), reportStepIdx)) {
        if (!details::inScope(scope, network.domain)) {
            continue;
        }
        NetworkPressures result;
        if (network.domain == details::NetworkDomain::Production) {
            result = this->computePressures(network.network.get(),
                                            *well_model_.getVFPProperties().getProd(),
                                            well_model_.schedule().getUnits(),
                                            reportStepIdx,
                                            well_model_.comm());
        } else {
            result = this->computePressures(network.network.get(),
                                            *well_model_.getVFPProperties().getInj(),
                                            well_model_.schedule().getUnits(),
                                            reportStepIdx,
                                            well_model_.comm());
        }
        this->nodePressures(network.domain) = std::move(result.node_pressures);
        this->branchData(network.domain) = std::move(result.branch_data);
        this->invalidNodes(network.domain) = std::move(result.invalid_nodes);
    }
    this->syncLegacyProductionState_();

    // here, the network imbalance is the difference between the previous nodal pressure and the new nodal pressure
    Scalar network_imbalance = 0.;
    if (!this->active()) {
        return network_imbalance;
    }

    for (const auto& network : details::activeNetworks(well_model_.schedule(), reportStepIdx)) {
        if (!details::inScope(scope, network.domain)) {
            continue;
        }
        auto& domain_pressures = this->nodePressures(network.domain);
        const auto& invalid = this->invalidNodes(network.domain);
        const auto& previous_domain_pressures = previous_node_pressures[details::domainIndex(network.domain)];

        if (!invalid.empty()) {
            // The VFP tables gave no pressure for these nodes (rate/pressure outside what
            // the tables can deliver). Keep the previous value and report the network as
            // unbalanced so that the wells get another chance to move into range.
            network_imbalance = std::max(network_imbalance, upper_update_bound);
            if (this->invalid_nodes_report_step_ != reportStepIdx) {
                this->invalid_nodes_report_step_ = reportStepIdx;
                OpmLog::warning(fmt::format("Network: no VFP solution for node(s) {} at report step {}; "
                                            "keeping the previous node pressure(s).",
                                            fmt::join(invalid, ", "), reportStepIdx + 1));
            }
        }

        if (!previous_domain_pressures.empty()) {
            for (auto& [name, new_pressure]: domain_pressures) {
                if (network.domain == details::NetworkDomain::Production
                    && this->node_pressure_overrides_.count(name) > 0) {
                    // Imposed by a reservoir coupling master: neither damped nor part of
                    // the imbalance, which only measures this network's own iteration.  It
                    // is already at the imposed value, see setNodePressureOverrides(), so
                    // what is computed from it before this update is not stale.
                    continue;
                }
                if (previous_domain_pressures.count(name) <= 0) {
                    if (std::abs(new_pressure) > network_imbalance) {
                        network_imbalance = std::abs(new_pressure);
                    }
                    continue;
                }

                const auto pressure = previous_domain_pressures.at(name);
                if (invalid.count(name) > 0) {
                    new_pressure = pressure;
                    continue;
                }
                const Scalar change = (new_pressure - pressure);
                if (std::abs(change) > network_imbalance) {
                    network_imbalance = std::abs(change);
                }
                // We dampen the nodal pressure change during one iteration since our nodal pressure calculation
                // is somewhat explicit. There is a relative dampening factor applied to the update value, and also
                // the maximum update is limited (to 5 bar by default, can be changed with --network-max-pressure-update-in-bars).
                const Scalar damped_change = std::min(damping_factor * std::abs(change), upper_update_bound);
                const Scalar sign = change > 0 ? 1. : -1.;
                new_pressure = pressure + sign * damped_change;
            }
            continue;
        }

        for (const auto& [name, pressure]: domain_pressures) {
            if (std::abs(pressure) > network_imbalance) {
                network_imbalance = std::abs(pressure);
            }
        }
    }
    this->syncLegacyProductionState_();

    for (auto& well : well_model_.genericWells()) {
        if (!well->wellEcl().predictionMode()) {
            continue;
        }
        const auto domain = details::domainForWell(*well);
        if (!domain.has_value() || !details::inScope(scope, *domain)) {
            continue;
        }
        // The network cannot put a well without a VFP table under THP
        // control, so no THP limit is imposed on such a well, while its
        // rates still contribute to the network flows.
        if (well->wellEcl().vfp_table_number() > 0) {
            const auto it = this->nodePressures(*domain).find(well->wellEcl().groupName());
            if (it != this->nodePressures(*domain).end()) {
                if (this->invalidNodes(*domain).count(well->wellEcl().groupName()) > 0) {
                    // No valid leaf pressure this iteration; keep the well's current THP limit.
                    continue;
                }
                // The well belongs to a group that has a network pressure constraint;
                // set the dynamic THP constraint of the well accordingly.
                if (well->isProducer()) {
                    // For producers the leaf-node pressure is the group wellhead THP;
                    // apply it directly as a dynamic THP constraint.
                    this->imposeWellThpLimit(*well, it->second);
                    SingleWellState<Scalar, IndexTraits>& ws = well_model_.wellState()[well->indexOfWell()];
                    const bool thp_is_limit = ws.production_cmode == Well::ProducerCMode::THP;
                    // TODO: not sure why the thp is NOT updated properly elsewhere
                    if (thp_is_limit) {
                        ws.thp = well->getTHPConstraint(well_model_.summaryState());
                    }
                } else if (well->isInjector() && well->wellEcl().vfp_table_number() > 0) {
                    // For injectors, apply the network leaf-node pressure as a dynamic THP only
                    // if it falls within the individual well's VFPINJ table THP range.
                    // If P_leaf is outside the range, computeBhpAtThpLimitInj would extrapolate
                    // to invalid values and mark the well inoperable, causing a rate collapse.
                    const auto& inj_vfp = *well_model_.getVFPProperties().getInj();
                    const int table_id = well->wellEcl().injectionControls(
                        well_model_.summaryState()).vfp_table_number;
                    if (inj_vfp.hasTable(table_id)) {
                        const auto& thp_axis = inj_vfp.getTable(table_id).getTHPAxis();
                        const Scalar min_thp = static_cast<Scalar>(thp_axis.front());
                        const Scalar max_thp = static_cast<Scalar>(thp_axis.back());
                        const Scalar new_limit = it->second;
                        if (new_limit >= min_thp && new_limit <= max_thp) {
                            this->imposeWellThpLimit(*well, new_limit);
                            SingleWellState<Scalar, IndexTraits>& ws =
                                well_model_.wellState()[well->indexOfWell()];
                            const bool thp_is_limit =
                                ws.injection_cmode == Well::InjectorCMode::THP;
                            if (thp_is_limit) {
                                ws.thp = well->getTHPConstraint(well_model_.summaryState());
                            }
                        }
                    }
                }
            }
        }
    }
    return network_imbalance;
}

template<typename Scalar, typename IndexTraits>
struct BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::InjectionSolution
{
    using System = NetworkSolve::InjectionSystem<Scalar>;

    struct WellSolution
    {
        std::string name;
        typename System::Control control{System::Control::Fixed};
        Scalar rate{0.0};
        /// What the network allows as thp, for a well on it with a tubing table.
        std::optional<Scalar> thp_limit{};
        /// The target of a well that takes part in the group, and the group.
        std::optional<Scalar> group_target{};
        std::string group{};
        Group::InjectionCMode group_cmode{Group::InjectionCMode::NONE};
    };

    std::map<std::string, Scalar> node_pressures;
    std::map<std::string, data::BranchData> branch_data;
    std::set<std::string> invalid_nodes;
    std::vector<WellSolution> wells;
};

template<typename Scalar, typename IndexTraits>
typename BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::InjectionSolution
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
solveInjectionNetwork(const details::NetworkDescriptor& descriptor,
                      const int reportStepIdx) const
{
    OPM_TIMEFUNCTION();
    using System = NetworkSolve::InjectionSystem<Scalar>;

    const auto& network = descriptor.network.get();
    const bool is_gas = descriptor.domain == details::NetworkDomain::InjectionGas;
    const Phase phase = is_gas ? Phase::GAS : Phase::WATER;
    const InjectorType injector_type = is_gas ? InjectorType::GAS : InjectorType::WATER;
    const auto& pu = well_model_.phaseUsage();
    const int canonical_phase = is_gas ? IndexTraits::gasPhaseIdx : IndexTraits::waterPhaseIdx;
    // What the solve does not handle ends the run: a tester must not get the
    // fixed point without noticing.
    const auto unsupported = [&](const std::string& what) {
        OPM_THROW(std::logic_error,
                  fmt::format("The Newton solve of injection networks does not support {} "
                              "(the {} injection network at report step {}). "
                              "--injection-network-solver=fixedpoint solves it as master does.",
                              what, is_gas ? "gas" : "water", reportStepIdx + 1));
    };
    if (!pu.phaseIsActive(canonical_phase)) {
        unsupported("a network of a phase that is not active");
    }
    const int phase_pos = pu.canonicalToActivePhaseIdx(canonical_phase);

    const auto& schedule = well_model_.schedule();
    const auto& summary_state = well_model_.summaryState();
    const auto& helper = well_model_.groupStateHelper();
    const auto& group_state = well_model_.groupState();
    const auto& guide_rate = well_model_.guideRate();

    for (const auto& name : schedule.groupNames(reportStepIdx)) {
        if (schedule.getGroup(name, reportStepIdx).hasSatelliteInjection()
            && schedule[reportStepIdx].satelliteInjection(name).rateIndex(phase).has_value()) {
            unsupported(fmt::format("satellite injection of the phase (GSATINJE, group {})", name));
        }
    }
#ifdef RESERVOIR_COUPLING_ENABLED
    if (helper.rescoup().isMaster()) {
        unsupported("reservoir coupling");
    }
#endif

    System system(*well_model_.getVFPProperties().getInj(), phase);

    // The nodes, parents before children, from the uppermost fixed pressure of
    // each tree (as in NetworkPressureComputation).
    std::map<std::string, int> node_index;
    std::vector<std::string> order;
    const auto addNode = [&](const std::string& name, const int parent, const int vfp_table) {
        const auto& node = network.node(name);
        typename System::InjectionNode n{name, parent, vfp_table, static_cast<Scalar>(node.efficiency())};
        if (node.terminal_pressure().has_value()) {
            n.fixed_pressure = static_cast<Scalar>(*node.terminal_pressure());
        }
        node_index[name] = system.addNode(std::move(n));
        order.push_back(name);
    };
    for (const auto& root : network.roots()) {
        auto top = root.get().name();
        auto name = top;
        while (const auto upbranch = network.uptree_branch(name)) {
            name = upbranch->uptree_node();
            if (network.node(name).terminal_pressure().has_value()) {
                top = name;
            }
        }
        if (node_index.count(top) > 0) {
            continue;
        }
        if (!network.node(top).terminal_pressure().has_value()) {
            unsupported(fmt::format("a tree without a fixed pressure at its top ({})", top));
        }
        std::size_t next = order.size();
        addNode(top, -1, NetworkSolve::NoTable);
        for (; next < order.size(); ++next) {
            const auto parent = order[next];
            for (const auto& branch : network.downtree_branches(parent)) {
                const auto& child = branch.downtree_node();
                if (node_index.count(child) > 0) {
                    continue;
                }
                if (network.node(child).as_choke()) {
                    unsupported(fmt::format("an automatic choke ({})", child));
                }
                addNode(child, node_index.at(parent), branch.vfp_table().value_or(NetworkSolve::NoTable));
            }
        }
    }

    // The injectors of the phase. The list and everything static about them come
    // from the schedule, which all ranks have; what a well is doing is known to
    // the rank that owns it, and summed. From there on all ranks work with the
    // same numbers.
    struct Candidate
    {
        const Well* well;
        Well::InjectionControls controls;
    };
    std::vector<Candidate> candidates;
    for (const auto& name : schedule.wellNames(reportStepIdx)) {
        const auto& well = schedule.getWell(name, reportStepIdx);
        if (!well.isInjector()) {
            continue;
        }
        auto controls = well.injectionControls(summary_state);
        if (controls.injector_type == injector_type) {
            candidates.push_back({&well, std::move(controls)});
        }
    }
    enum Entry { Present, CanFlow, IprA, IprB, Rate, EfficiencyScaling, VfpDp, PvtRegion, NumEntries };
    std::vector<Scalar> shared(candidates.size() * NumEntries, Scalar{0});
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        for (const auto& well : well_model_.genericWells()) {
            if (well->name() != candidates[i].well->name() || !well->parallelWellInfo().isOwner()) {
                continue;
            }
            const auto& ws = well_model_.wellState()[well->indexOfWell()];
            if (ws.status == WellStatus::SHUT) {
                continue;
            }
            Scalar* entry = &shared[i * NumEntries];
            entry[Present] = 1;
            // A stopped well is still there, at zero rate; one stopped by its own
            // solve only until the network gives it the pressure to flow.
            const auto ipr_a = ws.implicit_ipr_a[phase_pos];
            const auto ipr_b = ws.implicit_ipr_b[phase_pos];
            entry[CanFlow] = ws.status == WellStatus::OPEN && ipr_b > Scalar{0}
                && std::isfinite(ipr_a) && std::isfinite(ipr_b);
            entry[IprA] = entry[CanFlow] > Scalar{0} ? ipr_a : Scalar{0};
            entry[IprB] = entry[CanFlow] > Scalar{0} ? ipr_b : Scalar{0};
            entry[Rate] = std::max(ws.surface_rates[phase_pos], Scalar{0});
            entry[EfficiencyScaling] = ws.efficiency_scaling_factor;
            if (const auto dp = injector_vfp_dp_.find(well->name()); dp != injector_vfp_dp_.end()) {
                entry[VfpDp] = dp->second;
            }
            entry[PvtRegion] = well->pvtRegionIdx();
        }
    }
    well_model_.comm().sum(shared.data(), shared.size());

    // The group whose target the rate of a well or group under \p name counts against.
    struct Controlling
    {
        std::optional<std::string> group{};
        Scalar efficiency{1};    // of the groups up to it
        bool available{true};    // the groups up to it respond to its target
        bool guided{false};      // some group up to it has a guide rate of its own
    };
    const auto controllingGroup = [&](std::string name) {
        Controlling out;
        while (true) {
            const auto& group = schedule.getGroup(name, reportStepIdx);
            if (group_state.has_injection_control(name, phase)) {
                const auto cmode = group_state.injection_control(name, phase);
                if (cmode != Group::InjectionCMode::FLD && cmode != Group::InjectionCMode::NONE) {
                    if (group.isInjectionGroup()) {
                        out.group = name;
                    }
                    return out;
                }
            }
            if (name == "FIELD") {
                return out;
            }
            out.available = out.available && group.injectionGroupControlAvailable(phase);
            out.guided = out.guided || guide_rate.has(name, phase);
            out.efficiency *= group.getGroupEfficiencyFactor();
            name = group.parent();
        }
    };
    const auto resvCoeff = [&](const int pvt_region) {
        std::vector<Scalar> coeff(well_model_.numPhases(), Scalar{0});
        well_model_.calcInjResvCoeff(/*fipnum=*/0, pvt_region, coeff);
        return coeff;
    };
    std::map<std::string, int> group_index;
    const std::function<int(const std::string&, int)> groupIndex =
        [&](const std::string& name, const int pvt_region) {
            if (const auto it = group_index.find(name); it != group_index.end()) {
                return it->second;
            }
            const auto& group = schedule.getGroup(name, reportStepIdx);
            typename System::Group g;
            g.name = name;
            if (name != "FIELD") {
                const auto above = controllingGroup(group.parent());
                if (above.group.has_value()) {
                    g.parent = groupIndex(*above.group, pvt_region);
                    g.efficiency = group.getGroupEfficiencyFactor() * above.efficiency;
                }
            }
            g.target = std::max(helper.getInjectionGroupTarget(group, phase, resvCoeff(pvt_region)), Scalar{0});
            return group_index[name] = system.addGroup(std::move(g));
        };

    for (std::size_t i = 0; i < candidates.size(); ++i) {
        const Scalar* entry = &shared[i * NumEntries];
        if (entry[Present] <= Scalar{0}) {
            continue;       // open on no rank
        }
        const auto& well = *candidates[i].well;
        const auto& controls = candidates[i].controls;
        const int pvt_region = static_cast<int>(entry[PvtRegion]);

        typename System::Well w;
        w.name = well.name();

        // On the network by its own group, or through a group below a node: then
        // its flow goes through the node, but the node's pressure isn't its thp.
        Scalar network_efficiency = well.getEfficiencyFactor(/*network=*/true) * entry[EfficiencyScaling];
        bool network_thp = true;
        for (auto name = well.groupName(); ; ) {
            if (const auto it = node_index.find(name); it != node_index.end()) {
                w.node = it->second;
                break;
            }
            if (name == "FIELD") {
                break;
            }
            const auto& group = schedule.getGroup(name, reportStepIdx);
            network_efficiency *= group.getGroupEfficiencyFactor(/*network=*/true);
            network_thp = false;
            name = group.parent();
        }
        w.network_efficiency = network_efficiency;
        network_thp = network_thp && w.node >= 0;

        const auto controlling = controllingGroup(well.groupName());
        if (w.node < 0 && !controlling.group.has_value()) {
            continue;
        }
        const Scalar well_efficiency = well.getEfficiencyFactor() * entry[EfficiencyScaling];
        if (controlling.group.has_value()) {
            w.group = groupIndex(*controlling.group, pvt_region);
            w.group_efficiency = well_efficiency * controlling.efficiency;
            if (controlling.available && controlling.guided) {
                unsupported(fmt::format("a guide rate of its own (GCONINJE item 9) for a group between "
                                        "well {} and group {}, whose target it shares",
                                        well.name(), *controlling.group));
            }
            w.takes_share = controlling.available && well.predictionMode()
                && well.isAvailableForGroupControl() && entry[CanFlow] > Scalar{0};
            if (guide_rate.has(well.name()) || guide_rate.hasPotentials(well.name())) {
                // The group shares its target in what its wells' rates count for,
                // so a well that counts for less gets a higher rate.
                w.guide_rate = guide_rate.get(well.name(),
                                              helper.getInjectionGuideTargetMode(phase),
                                              helper.getWellRateVector(well.name()))
                    / well_efficiency;
            }
        }

        if (!well.predictionMode() || (w.node < 0 && !w.takes_share)) {
            w.fixed_rate = entry[Rate];
        } else if (entry[CanFlow] <= Scalar{0}) {
            w.fixed_rate = Scalar{0};
        } else {
            w.ipr_a = entry[IprA];
            w.ipr_b = entry[IprB];
            if (controls.hasControl(Well::InjectorCMode::BHP)) {
                w.bhp_limit = static_cast<Scalar>(controls.bhp_limit);
            }
            if (controls.hasControl(Well::InjectorCMode::RATE)) {
                w.rate_limit = static_cast<Scalar>(controls.surface_rate);
            }
            if (controls.hasControl(Well::InjectorCMode::RESV)) {
                const Scalar limit = controls.reservoir_rate / resvCoeff(pvt_region)[phase_pos];
                w.rate_limit = std::min(w.rate_limit.value_or(limit), limit);
            }
            if (controls.vfp_table_number > 0
                && (network_thp || controls.hasControl(Well::InjectorCMode::THP))) {
                w.vfp_table = controls.vfp_table_number;
                w.vfp_dp = entry[VfpDp];
                w.wvfpdp = well.getWVFPDP();
                if (!network_thp) {
                    w.fixed_thp = static_cast<Scalar>(controls.thp_limit);
                }
            }
            if (!w.takes_share && !w.bhp_limit && !w.rate_limit && w.vfp_table == NetworkSolve::NoTable) {
                unsupported(fmt::format("a well without a limit (well {}: no group target, no BHP, "
                                        "RATE or RESV limit, no tubing table)", well.name()));
            }
        }
        system.addWell(std::move(w));
    }
    system.finalize();

    // Start where the network is.
    auto guess = system.staticPressures();
    const auto& previous = this->nodePressures(descriptor.domain);
    for (std::size_t n = 0; n < order.size(); ++n) {
        if (const auto it = previous.find(order[n]); it != previous.end()) {
            guess[n] = it->second;
        }
    }
    constexpr NetworkSolve::Parameters<Scalar> params{static_cast<Scalar>(1e-3), 100};
    const auto result = NetworkSolve::solveInjection(system, guess, params);

    const auto& x = result.node_pressure;
    const auto allocation = system.allocate(x);
    const auto describe = [&]() {
        std::string out;
        for (std::size_t n = 0; n < order.size(); ++n) {
            out += fmt::format(" {} {:.3f}", order[n], x[n] / unit::barsa);
        }
        out += ";";
        for (std::size_t w = 0; w < system.wells().size(); ++w) {
            out += fmt::format(" {} {}{:.5g}", system.wells()[w].name,
                               system.controlLetter(static_cast<int>(w)), allocation.rate[w] * unit::day);
        }
        for (std::size_t g = 0; g < system.groups().size(); ++g) {
            out += fmt::format("; {} {:.5g} of {:.5g}", system.groups()[g].name,
                               allocation.group_rate[g] * unit::day, system.groups()[g].target * unit::day);
        }
        return out;
    };
    if (!result.converged) {
        OPM_THROW(NumericalProblem,
                  fmt::format("The Newton solve of the {} injection network did not converge "
                              "at report step {}: {} iterations, residual {:.3g} bar:{}",
                              is_gas ? "gas" : "water", reportStepIdx + 1,
                              result.iterations, result.residual, describe()));
    }
    OpmLog::debug(fmt::format("Network: {} injection network solved in {} iterations:{}",
                              is_gas ? "gas" : "water", result.iterations, describe()));

    InjectionSolution solution;
    const auto flow = system.nodeFlows(allocation.rate);
    for (std::size_t n = 0; n < order.size(); ++n) {
        const int parent = system.nodes()[n].parent;
        solution.node_pressures[order[n]] = x[n];
        solution.branch_data.try_emplace(order[n],
                                         parent >= 0 ? x[n] - x[parent] : Scalar{0},
                                         Scalar{0},
                                         is_gas ? Scalar{0} : flow[n],
                                         is_gas ? flow[n] : Scalar{0});
        if (!(x[n] > unit::atm)) {
            solution.invalid_nodes.insert(order[n]);
        }
    }
    for (std::size_t i = 0; i < system.wells().size(); ++i) {
        const auto& w = system.wells()[i];
        typename InjectionSolution::WellSolution ws;
        ws.name = w.name;
        ws.control = allocation.control[i];
        ws.rate = allocation.rate[i];
        const auto& well = schedule.getWell(w.name, reportStepIdx);
        const auto node = node_index.find(well.groupName());
        if (node != node_index.end() && well.vfp_table_number() > 0) {
            ws.thp_limit = system.wellThp(well.vfp_table_number(), x[node->second]);
        }
        if (w.takes_share) {
            // For a well on a limit of its own, what the group would give it.
            const auto& group = system.groups()[w.group];
            ws.group_target = allocation.offer[i];
            ws.group = group.name;
            ws.group_cmode = group_state.injection_control(group.name, phase);
        }
        solution.wells.push_back(std::move(ws));
    }
    return solution;
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
commitInjectionSolution(const details::NetworkDescriptor& descriptor,
                        const InjectionSolution& solution,
                        InjectionSolve& outcome)
{
    using Control = typename InjectionSolution::System::Control;
    auto& pressures = this->nodePressures(descriptor.domain);
    for (const auto& [name, pressure] : solution.node_pressures) {
        const auto it = pressures.find(name);
        const Scalar change = (it != pressures.end()) ? std::abs(pressure - it->second) : std::abs(pressure);
        outcome.pressure_change = std::max(outcome.pressure_change, change);
    }
    pressures = solution.node_pressures;
    this->branchData(descriptor.domain) = solution.branch_data;
    this->invalidNodes(descriptor.domain) = solution.invalid_nodes;

    for (auto& well : well_model_.genericWells()) {
        const auto it = std::find_if(solution.wells.begin(), solution.wells.end(),
                                     [&well](const auto& w) { return w.name == well->name(); });
        if (it == solution.wells.end() || !well->wellEcl().predictionMode()) {
            continue;
        }
        auto& ws = well_model_.wellState()[well->indexOfWell()];
        if (it->thp_limit.has_value()) {
            this->imposeWellThpLimit(*well, *it->thp_limit);
        }
        if (it->group_target.has_value()) {
            ws.group_target = typename SingleWellState<Scalar, IndexTraits>::GroupTarget
                {it->group, *it->group_target, Group::ProductionCMode::NONE, it->group_cmode, 0.0};
        }
        auto cmode = ws.injection_cmode;
        switch (it->control) {
        case Control::Thp:
            cmode = Well::InjectorCMode::THP;
            break;
        case Control::Bhp:
            cmode = Well::InjectorCMode::BHP;
            break;
        case Control::Rate:
            // On whichever of its two rate limits the well is.
            if (cmode != Well::InjectorCMode::RESV) {
                const auto controls = well->wellEcl().injectionControls(well_model_.summaryState());
                cmode = controls.hasControl(Well::InjectorCMode::RATE) ? Well::InjectorCMode::RATE
                                                                       : Well::InjectorCMode::RESV;
            }
            break;
        case Control::Grup:
            cmode = Well::InjectorCMode::GRUP;
            break;
        case Control::Fixed:
            break;
        }
        if (cmode != ws.injection_cmode) {
            OpmLog::debug(fmt::format("Network: injector {} from {} to {} by the network solve", well->name(),
                                      WellInjectorCMode2String(ws.injection_cmode),
                                      WellInjectorCMode2String(cmode)));
            ws.injection_cmode = cmode;
            outcome.controls_changed = true;
        }
        if (ws.injection_cmode == Well::InjectorCMode::THP) {
            ws.thp = well->getTHPConstraint(well_model_.summaryState());
        }
    }
}

template<typename Scalar, typename IndexTraits>
typename BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::InjectionSolve
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
solveInjectionNetworks(const int reportStepIdx)
{
    OPM_TIMEFUNCTION();
    InjectionSolve outcome;
    std::vector<std::pair<details::NetworkDescriptor, InjectionSolution>> solutions;
    for (const auto& network : details::activeNetworks(well_model_.schedule(), reportStepIdx)) {
        if (network.domain != details::NetworkDomain::Production) {
            solutions.emplace_back(network, this->solveInjectionNetwork(network, reportStepIdx));
        }
    }
    for (const auto& [network, solution] : solutions) {
        this->commitInjectionSolution(network, solution, outcome);
    }
    outcome.controls_changed = well_model_.comm().max(static_cast<int>(outcome.controls_changed)) > 0;
    return outcome;
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
reportInjectionSolver()
{
    if (this->injection_solver_reported_) {
        return;
    }
    this->injection_solver_reported_ = true;
    if (well_model_.terminalOutput()) {
        OpmLog::info(this->newton_injection_
                     ? "The injection networks are solved by Newton (the default; "
                       "--injection-network-solver=fixedpoint solves them as master does)."
                     : "The injection networks are solved by the fixed point, as in master "
                       "(--injection-network-solver=fixedpoint).");
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
assignNodeAndBranchValues(std::map<std::string, data::NodeData>& nodevalues,
                          std::map<std::string, data::BranchData>& branchvalues,
                          std::map<std::string, data::BranchData>& converged_branchvalues,
                          const int reportStepIdx) const
{
    nodevalues.clear();
    branchvalues.clear();
    converged_branchvalues.clear();
    if (reportStepIdx < 0) return;
    for (const auto& [node, pressure] : node_pressures_) {
        nodevalues.emplace(node, data::NodeData{pressure});
        // Assign node values of well groups to GPR:WELLNAME
        const auto& sched = well_model_.schedule();
        if (!sched.hasGroup(node, reportStepIdx)) {
            continue;
        }
        const auto& group = sched.getGroup(node, reportStepIdx);
        for (const std::string& wellname : group.wells()) {
            nodevalues.emplace(wellname, data::NodeData{pressure});
        }
    }
    for (const auto& [branch, branch_data] : branch_data_) {
        branchvalues.emplace(branch, branch_data);
        // Skip wells (do not consider well->group a branch, at least not for now)
    }

    const auto& network = well_model_.schedule()[reportStepIdx].network();
    if (!network.active()) {
        return;
    }

    auto converged = this->computePressures(network,
                                            *well_model_.getVFPProperties().getProd(),
                                            well_model_.schedule().getUnits(),
                                            reportStepIdx,
                                            well_model_.comm());
    const auto& converged_pressures = converged.node_pressures;
    converged_branchvalues = std::move(converged.branch_data);
    for (const auto& [node, converged_pressure] : converged_pressures) {
        auto it = nodevalues.find(node);
        assert(it != nodevalues.end() );
        it->second.converged_pressure = converged_pressure;
        // Assign node values of group to GPR:WELLNAME
        const auto& sched = well_model_.schedule();
        if (!sched.hasGroup(node, reportStepIdx)) {
            continue;
        }
        const auto& group = sched.getGroup(node, reportStepIdx);
        for (const std::string& wellname : group.wells()) {
            auto it2 = nodevalues.find(wellname);
            assert(it2 != nodevalues.end());
            it2->second.converged_pressure = converged_pressure;
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
initialize(const int report_step)
{
    const auto networks = details::networks(well_model_.schedule(), report_step);
    for (const auto& [domain, network] : networks) {
        // Discard pressures for nodes that are absent from the current network.
        // Retained per-well limits are kept because they can outlive the network.
        auto& node_pressures = this->nodePressures(domain);
        auto& branch_data = this->branchData(domain);
        auto& invalid_nodes = this->invalidNodes(domain);
        auto& last_valid_node_pressures = this->last_valid_domain_node_pressures_[details::domainIndex(domain)];
        auto& last_valid_branch_data = this->last_valid_domain_branch_data_[details::domainIndex(domain)];
        if (!network.get().active()) {
            node_pressures.clear();
            branch_data.clear();
            last_valid_node_pressures.clear();
            last_valid_branch_data.clear();
            invalid_nodes.clear();
        }
        else {
            const auto is_stale = [&network](const auto& node_pressure)
                { return !network.get().has_node(node_pressure.first); };

            std::erase_if(node_pressures, is_stale);
            std::erase_if(branch_data, is_stale);
            std::erase_if(last_valid_node_pressures, is_stale);
            std::erase_if(last_valid_branch_data, is_stale);
            std::erase_if(invalid_nodes, [&network](const auto& node)
                { return !network.get().has_node(node); });
        }
        if (domain == details::NetworkDomain::Production) {
            this->syncLegacyProductionState_();
        }
    }
    this->invalid_nodes_report_step_ = -1;

    // Retained THP limits can outlive network activity, so initialize every well.
    for (auto& well : well_model_.genericWells()) {
        this->initializeWell(*well);
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
initializeWell(WellInterfaceGeneric<Scalar,IndexTraits>& well)
{
    // The network cannot put a well without a VFP table under
    // THP control, so no THP limit is imposed on or retained for such a well,
    // while its rates still contribute to the network flows.
    if (well.wellEcl().vfp_table_number() <= 0) {
        return;
    }

    const auto domain = details::domainForWell(well);
    if (domain.has_value()) {
        const auto it = this->nodePressures(*domain).find(well.wellEcl().groupName());
        if (it != this->nodePressures(*domain).end() && well.isProducer()
            && this->invalidNodes(*domain).count(it->first) == 0) {
            // Carry the converged production-network pressure into the next
            // report step as the producer's starting THP constraint.
            this->imposeWellThpLimit(well, it->second);
        } else if (it != this->nodePressures(*domain).end() && well.isInjector() && this->newton_injection_) {
            // Likewise for an injector, with the limit its network solve gave it.
            const auto& ws = well_model_.wellState().well(well.indexOfWell());
            if (ws.network_thp_limit.has_value()) {
                well.setDynamicThpLimit(*ws.network_thp_limit);
            }
        } else if (it == this->nodePressures(*domain).end()
                   || (well.isProducer() && this->invalidNodes(*domain).count(it->first) > 0)) {
            // Reapply a retained limit after network detachment or well reconstruction,
            // or when the current node pressure is only a no-solution placeholder.
            const auto& ws = well_model_.wellState().well(well.indexOfWell());
            if (ws.network_thp_limit.has_value()) {
                well.setDynamicThpLimit(*ws.network_thp_limit);
            }
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
setNodePressureOverrides(std::map<std::string, Scalar> overrides)
{
    this->node_pressure_overrides_ = std::move(overrides);
    this->applyNodePressureOverrides_();
    this->syncLegacyProductionState_();
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
applyNodePressureOverrides_()
{
    auto& pressures = this->nodePressures(details::NetworkDomain::Production);
    for (const auto& [name, pressure] : this->node_pressure_overrides_) {
        if (const auto it = pressures.find(name); it != pressures.end()) {
            it->second = pressure;
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
resetState()
{
    this->node_pressures_ = this->last_valid_node_pressures_;
    this->branch_data_ = this->last_valid_branch_data_;
    this->domain_node_pressures_ = this->last_valid_domain_node_pressures_;
    this->domain_branch_data_ = this->last_valid_domain_branch_data_;
    // The restored pressures predate the overrides in force now.
    this->applyNodePressureOverrides_();
    this->syncLegacyProductionState_();
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
imposeWellThpLimit(WellInterfaceGeneric<Scalar,IndexTraits>& well, const Scalar limit)
{
    well.setDynamicThpLimit(limit);
    well_model_.wellState().well(well.indexOfWell()).network_thp_limit = limit;
}

template <typename Scalar, typename IndexTraits>
typename BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::NetworkPressures
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
computePressures(const Network::ExtNetwork& network,
                 const VFPProdProperties<Scalar>& vfp_prod_props,
                 const UnitSystem& unit_system,
                 const int reportStepIdx,
                 const Parallel::Communication& comm) const
{
    OPM_TIMEFUNCTION();
    if (!network.active()) {
        return {};
    }

    auto node_gas_consumption = std::map<std::string, Scalar>{};
    if (well_model_.phaseUsage().phaseIsActive(IndexTraits::gasPhaseIdx)) {
        node_gas_consumption = networkGasConsumptionRates<Scalar>(network,
                                                                  well_model_.schedule()[reportStepIdx],
                                                                  well_model_.summaryState());
    }

    NetworkPressureComputation<BlackoilWellModelGeneric<Scalar, IndexTraits>,
                               VFPProdProperties<Scalar>>
        network_pressure_computation(
            well_model_, network, vfp_prod_props, unit_system, reportStepIdx, comm,
            &this->node_pressure_overrides_,
            std::move(node_gas_consumption));

    auto [node_pressures, branch_data] = network_pressure_computation.run();
    return {std::move(node_pressures), std::move(branch_data), network_pressure_computation.invalidNodes()};
}

template <typename Scalar, typename IndexTraits>
typename BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::NetworkPressures
BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
computePressures(const Network::ExtNetwork& network,
                 const VFPInjProperties<Scalar>& vfp_inj_props,
                 const UnitSystem& unit_system,
                 const int reportStepIdx,
                 const Parallel::Communication& comm) const
{
    OPM_TIMEFUNCTION();
    if (!network.active()) {
        return {};
    }

    NetworkPressureComputation<BlackoilWellModelGeneric<Scalar, IndexTraits>,
                               VFPInjProperties<Scalar>>
        network_pressure_computation(
            well_model_, network, vfp_inj_props, unit_system, reportStepIdx, comm);

    auto [node_pressures, branch_data] = network_pressure_computation.run();
    return {std::move(node_pressures), std::move(branch_data), network_pressure_computation.invalidNodes()};
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
operator==(const BlackoilWellModelNetworkGeneric<Scalar,IndexTraits>& rhs) const
{
    return
           this->active_ == rhs.active_
        && this->node_pressures_ == rhs.node_pressures_
        && this->last_valid_node_pressures_ == rhs.last_valid_node_pressures_
        && this->branch_data_ == rhs.branch_data_
        && this->last_valid_branch_data_ == rhs.last_valid_branch_data_
        && this->domain_node_pressures_ == rhs.domain_node_pressures_
        && this->last_valid_domain_node_pressures_ == rhs.last_valid_domain_node_pressures_
        && this->domain_branch_data_ == rhs.domain_branch_data_
        && this->last_valid_domain_branch_data_ == rhs.last_valid_domain_branch_data_;
}

template class BlackoilWellModelNetworkGeneric<double, BlackOilDefaultFluidSystemIndices>;

#if FLOW_INSTANTIATE_FLOAT
template class BlackoilWellModelNetworkGeneric<float, BlackOilDefaultFluidSystemIndices>;
#endif

}
