/*
  Copyright 2016 - 2019 SINTEF Digital, Mathematics & Cybernetics.
  Copyright 2016 - 2018 Equinor ASA.
  Copyright 2017 Dr. Blatt - HPC-Simulation-Software & Services
  Copyright 2016 - 2018 Norce AS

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

#ifndef OPM_BLACKOILWELLMODEL_NETWORK_IMPL_HEADER_INCLUDED
#define OPM_BLACKOILWELLMODEL_NETWORK_IMPL_HEADER_INCLUDED

// Improve IDE experience
#ifndef OPM_BLACKOILWELLMODEL_NETWORK_HEADER_INCLUDED
#include <config.h>
#include <opm/simulators/wells/BlackoilWellModelNetwork.hpp>
#endif

#include <opm/common/TimingMacros.hpp>
#include <opm/common/utility/numeric/RootFinders.hpp>

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/simulators/utils/DeferredLoggingErrorHelpers.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>
#include <opm/simulators/wells/TargetCalculator.hpp>
#include <opm/simulators/wells/WellSolveRecovery.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>

namespace Opm {

template<typename TypeTag>
BlackoilWellModelNetwork<TypeTag>::
BlackoilWellModelNetwork(BlackoilWellModel<TypeTag>& well_model)
    : BaseType(well_model)
    , well_model_(well_model)
{}

template<typename TypeTag>
void
BlackoilWellModelNetwork<TypeTag>::
doPreStepRebalance(DeferredLogger& deferred_logger)
{
    OPM_TIMEFUNCTION();
    const double dt = well_model_.simulator().timeStepSize();
    // TODO: should we also have the group and network backed-up
    //       here in case the solution did not get converged?
    auto& well_state = well_model_.wellState();

    const bool changed_well_group =
        well_model_.updateWellControlsAndNetwork(/*mandatory_network_balance=*/true,
                                                 dt,
                                                 deferred_logger);
    well_model_.assembleWellEqWithoutIteration(dt);
    const bool converged =
        well_model_.getWellConvergence(well_model_.B_avg(), true).converged() &&
        !changed_well_group;

    OPM_BEGIN_PARALLEL_TRY_CATCH();
    // A well that fails numerically should not make the whole time step fail. It is stopped
    // and solved with zero rate, as is done for wells that can not be solved in the inner well
    // iterations. The well is solved again, and can be reopened, in the Newton iterations of the
    // time step. A well can be distributed over several ranks, so if it fails on one of them,
    // all ranks of the well recover, as the recovery contains collective operations. Other failures
    // are thrown after all wells are solved, so that the ranks of a well are not left waiting for
    // a rank that has stopped solving the wells.
    // The state of the well that is solved is kept to be able to restore it if the well fails. The recovery
    // is done before the next well is solved, so only one state is needed.
    std::optional<std::remove_cvref_t<decltype(well_state.well(0))>> state_before_step;
    solveWellsWithSharedRecovery(
        this->well_model_,
        [](const auto& well) -> const auto& { return well->parallelWellInfo().communication(); },
        [&](auto& well) {
            state_before_step = well_state.well(well->indexOfWell());
            well->solveEqAndUpdateWellState(well_model_.simulator(),
                                            well_model_.groupStateHelper(),
                                            well_state);
        },
        [&](auto& well, const bool failed_on_this_rank, const std::string& reason) {
            // log on the ranks where the well failed only, not once more for each other rank of the well
            if (failed_on_this_rank) {
                deferred_logger.warning("PRESTEP_NETWORK_REBALANCE_WELL_FAILED",
                                        fmt::format("Well {} failed during the initial (pre-step) network balance ({}). "
                                                    "The well is stopped and solved with zero rate.",
                                                    well->name(), reason));
            }
            well_state.well(well->indexOfWell()) = state_before_step.value();
            try {
                well->updatePrimaryVariables(well_model_.groupStateHelper());
            } catch (const NumericalProblem&) {
                // The recovery must not fail the time step. The solve with zero rate below
                // handles a state that is not finite.
            }
            well->stopWellAndSolveWithZeroRate(well_model_.simulator(),
                                               dt,
                                               well_model_.groupStateHelper(),
                                               well_state);
        });
    OPM_END_PARALLEL_TRY_CATCH("BlackoilWellModelNetwork::doPreStepRebalance() failed: ",
                                well_model_.simulator().vanguard().grid().comm());

    if (!converged) {
        deferred_logger.warning("Initial (pre-step) network balance did not converge.");
    }
}

template<typename TypeTag>
std::tuple<bool, typename BlackoilWellModelNetwork<TypeTag>::Scalar>
BlackoilWellModelNetwork<TypeTag>::
update(const bool mandatory_network_balance,
       DeferredLogger& deferred_logger,
       const bool relax_network_tolerance)
{
    OPM_TIMEFUNCTION();
    const int episodeIdx = well_model_.simulator().episodeIndex();
    if (!well_model_.wellsActive() && !details::anyNetworkActive(well_model_.schedule(), episodeIdx)) {
        return {/*more_network_update=*/false, /*network_imbalance=*/0.0};
    }

    const auto& comm = well_model_.simulator().vanguard().grid().comm();

    // network related
    Scalar network_imbalance = 0.0;
    bool more_network_update = false;
    if (this->shouldBalance(episodeIdx) || mandatory_network_balance) {
        OPM_TIMEBLOCK(BalanceNetwork);
        const double dt = well_model_.simulator().timeStepSize();
        // Calculate common THP for subsea manifold well group (item 3 of NODEPROP set to YES)
        const bool well_group_thp_updated = computeWellGroupThp(dt, deferred_logger);
        const int max_number_of_sub_iterations =
            well_model_.param().network_max_sub_iterations_;
        const Scalar network_pressure_update_damping_factor =
            well_model_.param().network_pressure_update_damping_factor_;
        const Scalar network_max_pressure_update =
            well_model_.param().network_max_pressure_update_in_bars_ * unit::barsa;
        bool more_network_sub_update = false;
        for (int i = 0; i < max_number_of_sub_iterations; i++) {
            const auto local_network_imbalance =
                this->updatePressures(episodeIdx,
                                      network_pressure_update_damping_factor,
                                      network_max_pressure_update);
            network_imbalance = comm.max(local_network_imbalance);
            const auto& balance = well_model_.schedule()[episodeIdx].network_balance();
            constexpr Scalar relaxation_factor = 10.0;
            const Scalar tolerance =
                relax_network_tolerance ? relaxation_factor * balance.pressure_tolerance()
                                        : balance.pressure_tolerance();
            more_network_sub_update = this->active() && network_imbalance > tolerance;
#ifdef RESERVOIR_COUPLING_ENABLED
            if (well_model_.isReservoirCouplingMaster()) {
                // Tight reservoir-coupling: exchange node pressures and slave rates with the
                // slaves per inner sub-iteration. Must run before the break below so the converged
                // sub-iteration still feeds back the slaves' rates.
                well_model_.rescoupHelper().maybeExchangeNetworkSubIterationWithSlaves();
            }
#endif
            if (!more_network_sub_update) {
                break;
            }

            for (const auto& well : well_model_) {
                if (!well->wellEcl().predictionMode()) {
                     continue;
                }

                const auto domain = details::domainForWell(*well);

                if (!domain.has_value()) {
                    continue;
                }

                const auto it = this->nodePressures(*domain).find(well->wellEcl().groupName());
                if (it != this->nodePressures(*domain).end()) {
                    well->prepareWellBeforeAssembling(well_model_.simulator(),
                                                      dt,
                                                      well_model_.groupStateHelper(),
                                                      well_model_.wellState());
                    // Option B: after re-solving at the current network THP, update
                    // ws.well_potentials for injection wells.  The rate_less_than_potential
                    // check in WellConstraints::activeInjectionConstraint compares current
                    // injection rates against ws.well_potentials to decide whether switching
                    // to THP mode would increase or decrease injection.  The potentials are
                    // normally computed once per timestep at the static WCONINJE THP and are
                    // stale during network iterations.  Refreshing them here (from the rate
                    // the well just solved to under the current network THP) makes the check
                    // accurate for subsequent outer iterations.
                    if (well->isInjector()) {
                        auto& ws = well_model_.wellState().well(well->indexOfWell());
                        if (ws.injection_cmode == Well::InjectorCMode::THP) {
                            const int np = well_model_.numPhases();
                            for (int p = 0; p < np; ++p) {
                                ws.well_potentials[p] =
                                    std::max(Scalar{0.0}, ws.surface_rates[p]);
                            }
                        }
                    }
                }
            }
            well_model_.updateAndCommunicateGroupData(episodeIdx, /*update_wellgrouptarget*/ true);
        }
        more_network_update = more_network_sub_update || well_group_thp_updated;
    }
    return { more_network_update, network_imbalance };
}

template <typename TypeTag>
bool
BlackoilWellModelNetwork<TypeTag>::
computeWellGroupThp(const double dt, DeferredLogger& local_deferredLogger)
{
    OPM_TIMEFUNCTION();
    const int reportStepIdx = well_model_.simulator().episodeIndex();
    // This function is only relevant for auto-choke groups, and
    // therefore as of now only relevant for the production network.
    // \TODO: If we later also want to support auto-choke groups in the
    // injection network, we should change this function also.
    const auto& network = well_model_.schedule()[reportStepIdx].network();
    const auto& balance = well_model_.schedule()[reportStepIdx].network_balance();
    const Scalar thp_tolerance = balance.thp_tolerance();

    if (!network.active()) {
        return false;
    }

    const auto& simulator = well_model_.simulator();
    const auto& comm = simulator.vanguard().grid().comm();
    const auto& group_state_helper = well_model_.groupStateHelper();
    auto& well_state = well_model_.wellState();
    auto& group_state = well_model_.groupState();

    // Only inherited RESV targets need group conversion coefficients for
    // reductions. Select the same PVT region on all ranks, once per balance.
    std::optional<std::pair<int, int>> group_region;
    if (std::ranges::any_of(group_state.get_production_controls(), [](const auto& entry) {
            return entry.second == Group::ProductionCMode::RESV;
        })) {
        group_region = well_model_.getGroupFipnumAndPvtreg();
    }

    bool well_group_thp_updated = false;
    bool has_manifold = false;
    for (const std::string& nodeName : network.node_names()) {
        const bool has_choke = network.node(nodeName).as_choke();
        if (has_choke) {
            has_manifold = true;
            const Group& group = well_model_.schedule().getGroup(nodeName, reportStepIdx);

            std::vector<Scalar> resv_coeff(Indices::numPhases);

            auto cmode = group_state_helper.getManifoldControlMode(group);
            Scalar target{0.0};
            if (cmode == Group::ProductionCMode::FLD || cmode == Group::ProductionCMode::NONE) {
                if (group_region) {
                    const auto [fipnum, pvtreg] = *group_region;
                    BaseType::well_model_.calcResvCoeff(fipnum, pvtreg,
                                                       group_state.production_rates(nodeName),
                                                       resv_coeff);
                }
                // Recursion starts at the parent, so include the manifold's
                // own efficiency when converting the share to a well rate.
                const Scalar efficiencyFactor = group.getGroupEfficiencyFactor();
                const Group& parentGroup = well_model_.schedule().getGroup(group.parent(), reportStepIdx);
                std::tie(target, cmode) = group_state_helper.
                    getAutoChokeGroupProductionTargetRate(group,
                                                          parentGroup,
                                                          resv_coeff,
                                                          efficiencyFactor);
            }
            else {
                // Target is set for the autochoke group itself
                target = group_state_helper.getProductionGroupTargetForMode(group, cmode);
            }
            constexpr auto rate_modes = std::array{Group::ProductionCMode::ORAT,
                                                   Group::ProductionCMode::WRAT,
                                                   Group::ProductionCMode::GRAT,
                                                   Group::ProductionCMode::LRAT,
                                                   Group::ProductionCMode::RESV};
            const bool has_target = target > 0.0
                && std::ranges::find(rate_modes, cmode) != rate_modes.end();

            // The wells cannot produce against less than the node's own network
            // pressure, which does not include the manifold's choke.
            Scalar nodal_pressure{0.0};
            if (const auto it = this->node_pressures_.find(nodeName);
                it != this->node_pressures_.end())
            {
                nodal_pressure = it->second;
            }
            else {
                // No network solution yet; start from the fixed pressure node above.
                std::string node_name = nodeName;
                while (!network.node(node_name).terminal_pressure().has_value()) {
                    node_name = network.uptree_branch(node_name).value().uptree_node();
                }
                nodal_pressure = network.node(node_name).terminal_pressure().value();
            }

            using TargetCalculatorType = GroupStateHelpers::TargetCalculator<Scalar, IndexTraits>;
            // A well without a VFP table cannot be put under THP control, so
            // the common THP is not imposed on it.
            const auto takes_common_thp = [&group](const auto& well) {
                return well->isProducer() && group.hasWell(well->name())
                    && well->wellEcl().vfp_table_number() > 0
                    && well->wellEcl().predictionMode();
            };
            const auto contribution = [&](const auto& well, const auto& ws, const auto& rates) {
                // The phase mix can change with trial THP. Convert each well at
                // its own PVT region using the rates at this pressure.
                if (cmode == Group::ProductionCMode::RESV) {
                    well->rateConverter().calcCoeff(/*fipreg=*/0, well->pvtRegionIdx(),
                                                    rates, resv_coeff);
                }
                const TargetCalculatorType tcalc{group_state_helper, resv_coeff, cmode};
                return -well->wellEcl().getEfficiencyFactor() * ws.efficiency_scaling_factor
                    * tcalc.calcModeRateFromRates(rates);
            };
            using KeptStopped = typename WellInterface<TypeTag>::KeptStopped;
            std::set<std::string> stopped;
            // Count production outside THP control once, on the owning rank.
            // It consumes part of the target regardless of the choke setting.
            Scalar fixed_rate{0.0};
            for (const auto& well : well_model_) {
                if (!well->isProducer() || !group.hasWell(well->name())) {
                    continue;
                }
                if (takes_common_thp(well)) {
                    if (well->keptStopped() == KeptStopped::Finally) {
                        stopped.insert(well->name());
                    }
                    continue;
                }
                const auto& ws = well_state.well(well->indexOfWell());
                if (has_target && ws.status == Well::Status::OPEN
                    && well_state.wellIsOwned(well->indexOfWell(), well->name())) {
                    fixed_rate += contribution(well, ws, ws.surface_rates);
                }
            }
            if (has_target) {
                fixed_rate = comm.sum(fixed_rate);
            }

            // Evaluate only the wells whose rates depend on the common THP.
            using ThpSolution = typename WellInterface<TypeTag>::ThpSolution;
            std::map<std::string, ThpSolution> solutions;
            const auto group_rate = [&](const Scalar thp, const bool save_solution = false) {
                Scalar rate{0.0};
                for (const auto& well : well_model_) {
                    if (!takes_common_thp(well) || stopped.contains(well->name())) {
                        continue;
                    }
                    const auto& ws = well_state.well(well->indexOfWell());
                    if (ws.status != Well::Status::OPEN) {
                        continue;
                    }
                    auto solution = well->computeWellRatesAtThpLimitProd(
                        simulator, group_state_helper, well_state, thp);
                    if (!solution) {
                        if (save_solution) {
                            stopped.insert(well->name());
                        }
                        continue;
                    }
                    if (well_state.wellIsOwned(well->indexOfWell(), well->name())) {
                        rate += contribution(well, ws, solution->rates);
                    }
                    if (save_solution && solution->flowing_bhp) {
                        solutions.emplace(well->name(), std::move(*solution));
                    }
                }
                return fixed_rate + comm.sum(rate);
            };

            // Common THP bringing the group down to its target, if any. The group
            // rate falls as the THP rises, and drops where a well stops flowing; a
            // target within such a drop is not met.
            const auto solve_thp = [&](bool& target_met) -> std::optional<Scalar> {
                // The lowest THP seen to bring the group below its target.
                std::optional<Scalar> thp_below_target;
                const auto mismatch = [&](const Scalar thp) {
                    const Scalar rel_diff = (group_rate(thp) - target) / target;
                    if (rel_diff < -thp_tolerance && !(thp_below_target && *thp_below_target < thp)) {
                        thp_below_target = thp;
                    }
                    return rel_diff;
                };
                // With the choke open the wells produce against the nodal pressure.
                Scalar low = nodal_pressure;
                target_met = true;
                if (mismatch(low) <= thp_tolerance) {
                    return low;
                }
                // Bracket the THP meeting the target, from the last solution if any.
                // Steps doubling from 1 bar reach a thousand bar within ten attempts.
                constexpr Scalar initial_step = 1.0 * unit::barsa;
                constexpr int max_bracket_attempts = 10;
                const auto cached = this->well_group_thp_calc_.find(nodeName);
                Scalar high = (cached != this->well_group_thp_calc_.end() && cached->second > low)
                    ? cached->second
                    : low + initial_step;
                Scalar step = std::max(high - low, initial_step);
                Scalar mismatch_high = mismatch(high);
                for (int attempt = 0; mismatch_high > 0.0 && attempt < max_bracket_attempts; ++attempt) {
                    low = high;
                    step *= 2;
                    high = low + step;
                    mismatch_high = mismatch(high);
                }
                if (mismatch_high > 0.0) {
                    local_deferredLogger.debug(fmt::format("Sub-sea manifold {}: no common THP "
                                                           "brings the group down to its target",
                                                           nodeName));
                    return std::nullopt;
                }
                int iterations = 0;
                const Scalar thp = RegulaFalsiBisection<ContinueOnError>::
                    solve(mismatch, low, high, balance.thp_max_iter(),
                          thp_tolerance, iterations);
                // Within a drop the solver ends next to it, maybe on its
                // high-rate side; then take the THP seen below the target.
                target_met = std::abs(mismatch(thp)) < thp_tolerance;
                return (target_met || !thp_below_target) ? thp : *thp_below_target;
            };

            // A target within a drop cannot be met with the well that stops there
            // flowing, so that well is stopped and the THP solved for the others.
            Scalar well_group_thp = nodal_pressure;
            bool choke_closed = has_target && fixed_rate >= target;
            if (choke_closed) {
                local_deferredLogger.debug(fmt::format("Sub-sea manifold {}: fixed production "
                                                       "meets or exceeds the target, closing the choke",
                                                       nodeName));
            }
            Scalar solved_rate{0.0};
            bool solve = has_target && !choke_closed;
            while (solve) {
                bool target_met = true;
                const auto manifold_thp = solve_thp(target_met);
                if (!manifold_thp.has_value()) {
                    // Even the highest pressure tried gave too much flow.
                    // Opening the choke would increase the excess further.
                    choke_closed = true;
                    break;
                }
                this->well_group_thp_calc_[nodeName] = *manifold_thp;
                well_group_thp = std::max(*manifold_thp, nodal_pressure);

                const auto num_stopped = stopped.size();
                solutions.clear();
                solved_rate = group_rate(well_group_thp, /*save_solution=*/true);
                const bool retry = !target_met && stopped.size() > num_stopped;
                solve = comm.max(static_cast<int>(retry)) > 0;
            }

            // The network pressure tolerance can be too coarse for a steep
            // inflow curve. Do not reimpose a cached THP that misses the rate
            // target even when no further pressure iteration is needed.
            const Scalar previous_thp = group_state.is_autochoke_group(nodeName)
                ? group_state.well_group_thp(nodeName)
                : 1e30;
            const bool pressure_changed =
                std::abs(previous_thp - well_group_thp) > balance.pressure_tolerance();
            well_group_thp_updated |= pressure_changed;
            if (pressure_changed ||
                (has_target && !choke_closed && previous_thp != well_group_thp
                 && well_group_thp > nodal_pressure
                 && std::abs(group_rate(std::max(previous_thp, nodal_pressure)) - target)
                    > thp_tolerance * target)) {
                group_state.update_well_group_thp(nodeName, well_group_thp);
            }

            // Check whether a pressure change allowed by NETBALAN can
            // change the manifold rate by more than its rate tolerance.
            const bool steep = has_target && !choke_closed && well_group_thp > nodal_pressure
                && std::abs(group_rate(well_group_thp + balance.pressure_tolerance()) - solved_rate)
                    > thp_tolerance * target;

            // A well that cannot flow at the common THP is kept stopped: reopened
            // as the pressure around it recovers, it would stop again once that
            // pressure falls. Only a stop decided on a state not yet converged,
            // after the first Newton iteration, may be undone, and only once.
            const bool provisionally = !well_model_.iterationContext().isFirstGlobalIteration();
            for (const auto& well : well_model_) {
                if (!takes_common_thp(well)
                    || well_state.well(well->indexOfWell()).status != Well::Status::OPEN) {
                    continue;
                }
                well->setChokeClosed(choke_closed);
                if (choke_closed) {
                    continue;
                }
                const auto kept = well->keptStopped();
                if (stopped.contains(well->name())) {
                    well->keepStopped(provisionally);
                }
                else if (kept == KeptStopped::Provisionally) {
                    well->reopenKeptStopped();
                }
                if (well->keptStopped() != kept) {
                    const bool reopened = well->keptStopped() == KeptStopped::Reopened;
                    local_deferredLogger.debug(fmt::format("Sub-sea manifold {}: well {} {} at "
                                                           "the common THP {:.3f} bar",
                                                           nodeName, well->name(),
                                                           reopened ? "can flow again"
                                                                    : "cannot flow, kept stopped",
                                                           well_group_thp / unit::barsa));
                }
            }

            local_deferredLogger.debug(fmt::format("Sub-sea manifold {}: common THP {:.3f} bar, "
                                                   "nodal pressure {:.3f} bar, {} target {:.3f} per day",
                                                   nodeName,
                                                   well_group_thp / unit::barsa,
                                                   nodal_pressure / unit::barsa,
                                                   Group::ProductionCMode2String(cmode),
                                                   target * unit::day));

            for (auto& well : well_model_) {
                if (!well->isProducer() || !well->wellEcl().predictionMode()
                    || !group.hasWell(well->name())) {
                    continue;
                }
                // As above: a well without a VFP table cannot be put under THP
                // control, so the auto-choke group THP is not imposed on it.
                if (well->wellEcl().vfp_table_number() > 0) {
                    well->setDynamicThpLimit(well_group_thp);
                    // Starting on the zero-flow branch can strand a producer
                    // there. On a steep curve even a flowing iterate within the
                    // pressure tolerance can miss the group's rate target.
                    auto& ws = well_state.well(well->indexOfWell());
                    const auto it = solutions.find(well->name());
                    if (!choke_closed && it != solutions.end() && !well->wellIsStopped()
                        && ws.production_cmode == Well::ProducerCMode::THP
                        && !well->wellEcl().isMultiSegment()
                        && (steep || std::accumulate(ws.surface_rates.begin(),
                                                     ws.surface_rates.end(), Scalar{0.0}) >= 0.0)) {
                        ws.bhp = *it->second.flowing_bhp;
                        ws.surface_rates = std::move(it->second.rates);
                        ws.thp = well_group_thp;
                        well->updatePrimaryVariables(group_state_helper);
                    }
                }
                // Wells on rate control may have to switch to the new THP limit
                // before the network sees their rates.
                well->prepareWellBeforeAssembling(simulator, dt, group_state_helper, well_state);
            }
        }
    }
    // The wells of the manifold groups were solved again, and may have
    // stopped, reopened or changed rate also where the common THP did not
    // change: the network pressures must follow from their new rates.
    if (has_manifold) {
        well_model_.updateAndCommunicateGroupData(reportStepIdx, /*update_wellgrouptarget*/ true);
    }
    return well_group_thp_updated;
}

} // namespace Opm

#endif // OPM_BLACKOILWELLMODEL_NETWORK_IMPL_HEADER_INCLUDED
