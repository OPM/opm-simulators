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

#include <opm/common/TimingMacros.hpp>

#include <opm/material/fluidsystems/BlackOilDefaultFluidSystemIndices.hpp>

#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/Network/Balance.hpp>

#include <opm/simulators/wells/BlackoilWellModelGeneric.hpp>
#include <opm/simulators/wells/GroupStateHelper.hpp>
#include <opm/simulators/wells/BlackoilWellModelNetworkPressureComputation.hpp>
#include <opm/simulators/wells/VFPProperties.hpp>

#include <opm/input/eclipse/Schedule/VFPInjTable.hpp>

#include <opm/common/OpmLog/OpmLog.hpp>

#include <fmt/format.h>
#include <fmt/ranges.h>

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <map>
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
                const Scalar upper_update_bound)
{
    OPM_TIMEFUNCTION();
    for (auto& invalid_nodes : this->domain_invalid_nodes_) {
        invalid_nodes.clear();
    }
    this->invalid_nodes_report_step_ = -1;

    if (!details::anyNetworkActive(well_model_.schedule(), reportStepIdx)) {
        return 0.0;
    }

    this->syncProductionDomainState_();
    const auto previous_node_pressures = this->domain_node_pressures_;

    for (const auto& network : details::activeNetworks(well_model_.schedule(), reportStepIdx)) {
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
        if (!domain.has_value()) {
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
bool BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
hasNodeThpLimit(const Well& well, const int report_step) const
{
    const auto& network = well_model_.schedule()[report_step].network();
    return network.active()
        && well.isProducer()
        && well.predictionMode()
        && well.vfp_table_number() > 0
        && detail::isConnectedNetworkNode(network, well.groupName());
}

template<typename Scalar, typename IndexTraits>
std::vector<Scalar> BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
inflowOfWell_(const Well& well,
              const std::vector<Scalar>& surface_rates,
              const Scalar alq,
              const int report_step) const
{
    // As GroupStateHelper::wellRateContributionToGroup() and NetworkPressureComputation::addGasLiftGas().
    const Scalar efficiency = well.getEfficiencyFactor(/*network=*/true)
        * well_model_.wellState().getGlobalEfficiencyScalingFactor(well.name());
    const auto& pu = well_model_.groupStateHelper().phaseUsage();
    std::vector<Scalar> inflow(3, 0.0);
    for (unsigned phase = 0; phase < pu.numActivePhases(); ++phase) {
        inflow[pu.activeToCanonicalPhaseIdx(phase)] = -efficiency * surface_rates[phase];
    }
    if (well_model_.schedule()[report_step].network().node(well.groupName()).add_gas_lift_gas()) {
        inflow[IndexTraits::gasPhaseIdx] += efficiency * alq;
    }
    return inflow;
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
updateLeafInflows(const int report_step)
{
    this->leaf_inflows_.clear();
    this->well_inflows_.clear();
    this->leaf_inflows_report_step_ = report_step;

    const auto& schedule = well_model_.schedule();
    const auto& network = schedule[report_step].network();
    if (!network.active()) {
        return;
    }

    // A well that was closed in the end of a time step, or that the deck shuts now, keeps its rates in the
    // well state until the wells are created for the next time step.
    auto well_state = well_model_.wellState();
    for (const auto& local_well : well_model_.eclWells()) {
        const auto& well = schedule.getWell(local_well.name(), report_step);
        const auto index = well_state.index(well.name());
        if (!index.has_value()) {
            continue;
        }
        if (well.getStatus() == WellStatus::SHUT
            || well_model_.wellTestState().well_is_closed(well.name()))
        {
            well_state.shutWell(*index);
        }
        const auto& ws = well_state.well(*index);
        if (ws.status != WellStatus::SHUT && this->hasNodeThpLimit(well, report_step)) {
            const Scalar alq = ws.status == WellStatus::OPEN ? ws.alq_state.get() : Scalar{0};
            this->well_inflows_[well.name()] = this->inflowOfWell_(well, ws.surface_rates, alq, report_step);
        }
    }

    GroupState<Scalar> group_state(well_model_.numPhases());
    auto& group_state_helper = well_model_.groupStateHelper();
    const auto well_state_guard = group_state_helper.pushWellState(well_state);
    const auto group_state_guard = group_state_helper.pushGroupState(group_state);
    group_state_helper.updateNetworkLeafNodeRates();
    group_state.communicate_rates(well_model_.comm());

    using PressureComputation = NetworkPressureComputation<BlackoilWellModelGeneric<Scalar, IndexTraits>,
                                                           VFPProdProperties<Scalar>>;
    this->leaf_inflows_ = PressureComputation(well_model_, network, *well_model_.getVFPProperties().getProd(),
                                              schedule.getUnits(), report_step, well_model_.comm()).leafInflows();
}

template<typename Scalar, typename IndexTraits>
Scalar BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
thpLimitAtRate(const WellInterfaceGeneric<Scalar,IndexTraits>& well,
               const std::vector<Scalar>& surface_rates,
               const Scalar alq,
               const int report_step) const
{
    const auto& well_ecl = well.wellEcl();
    if (!this->hasNodeThpLimit(well_ecl, report_step)) {
        return well.getTHPConstraint(well_model_.summaryState());
    }
    if (this->leaf_inflows_report_step_ != report_step) {
        throw std::logic_error("The flow into the network nodes is not known for this report step");
    }

    const auto& node = well_ecl.groupName();
    auto leaf_inflows = this->leaf_inflows_;
    // The rates of the wells of a node with branches below it are not part of the flow in the network.
    if (const auto leaf = leaf_inflows.find(node); leaf != leaf_inflows.end()) {
        const auto inflow = this->inflowOfWell_(well_ecl, surface_rates, alq, report_step);
        const auto present = this->well_inflows_.find(well.name());
        for (std::size_t phase = 0; phase < inflow.size(); ++phase) {
            leaf->second[phase] += inflow[phase];
            if (present != this->well_inflows_.end()) {
                leaf->second[phase] -= present->second[phase];
            }
        }
    }

    const auto result = this->computePressures(well_model_.schedule()[report_step].network(),
                                               *well_model_.getVFPProperties().getProd(),
                                               well_model_.schedule().getUnits(),
                                               report_step,
                                               well_model_.comm(),
                                               &leaf_inflows);
    const auto pressure = result.node_pressures.find(node);
    if (pressure != result.node_pressures.end() && result.invalid_nodes.count(node) == 0) {
        return pressure->second;
    }

    // No pressure for these rates, use the last one as updatePressures() does.
    const auto& pressures = this->nodePressures(productionNetworkDomain());
    const auto last_pressure = pressures.find(node);
    return last_pressure != pressures.end() ? last_pressure->second
                                            : well.getTHPConstraint(well_model_.summaryState());
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>::
setPressuresFromLeafInflows(const int report_step)
{
    const auto& network = well_model_.schedule()[report_step].network();
    if (!network.active()) {
        return;
    }
    auto result = this->computePressures(network,
                                         *well_model_.getVFPProperties().getProd(),
                                         well_model_.schedule().getUnits(),
                                         report_step,
                                         well_model_.comm(),
                                         &this->leaf_inflows_);
    for (const auto& [node, pressure] : result.node_pressures) {
        if (result.invalid_nodes.count(node) == 0) {
            this->nodePressures(productionNetworkDomain())[node] = pressure;
        }
    }
    this->invalidNodes(productionNetworkDomain()) = std::move(result.invalid_nodes);
    this->syncLegacyProductionState_();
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
                 const Parallel::Communication& comm,
                 const std::map<std::string, std::vector<Scalar>>* leaf_inflows) const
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
            std::move(node_gas_consumption),
            leaf_inflows);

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
