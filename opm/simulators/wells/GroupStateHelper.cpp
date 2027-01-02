/*
  Copyright 2025 Equinor ASA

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
#include <opm/simulators/wells/GroupStateHelper.hpp>
#include <opm/simulators/wells/GroupControlRetention.hpp>
#include <opm/simulators/wells/SlaveInjectionTarget.hpp>

#include <opm/common/TimingMacros.hpp>
#include <opm/input/eclipse/Schedule/GasLiftOpt.hpp>
#include <opm/input/eclipse/Schedule/Group/GConSale.hpp>
#include <opm/input/eclipse/Schedule/Group/GroupSatelliteInjection.hpp>
#include <opm/input/eclipse/Schedule/Network/ExtNetwork.hpp>
#include <opm/input/eclipse/Schedule/ScheduleState.hpp>
#include <opm/input/eclipse/Schedule/VFPProdTable.hpp>
#include <opm/input/eclipse/Units/UnitSystem.hpp>
#include <opm/material/fluidsystems/BlackOilDefaultFluidSystemIndices.hpp>
#include <opm/simulators/utils/DeferredLoggingErrorHelpers.hpp>
#include <opm/input/eclipse/Schedule/ResCoup/ReservoirCouplingInfo.hpp>
#include <opm/simulators/wells/FractionCalculator.hpp>
#include <opm/simulators/wells/TargetCalculator.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <functional>
#include <iterator>
#include <limits>
#include <sstream>
#include <stack>
#include <set>
#include <unordered_set>

namespace Opm
{

namespace {

bool hasInjectionTopupControl(const Group::GroupInjectionProperties& injection)
{
    return (injection.injection_controls & static_cast<int>(Group::InjectionCMode::RESV)) != 0
        || (injection.injection_controls & static_cast<int>(Group::InjectionCMode::VREP)) != 0;
}

bool isRateLimitTarget(const GuideRateModel::Target target)
{
    return target == GuideRateModel::Target::OIL
        || target == GuideRateModel::Target::WAT
        || target == GuideRateModel::Target::GAS
        || target == GuideRateModel::Target::LIQ;
}

Group::ProductionCMode controlModeFromGuideRateTarget(const GuideRateModel::Target target)
{
    switch (target) {
    case GuideRateModel::Target::OIL: return Group::ProductionCMode::ORAT;
    case GuideRateModel::Target::WAT: return Group::ProductionCMode::WRAT;
    case GuideRateModel::Target::GAS: return Group::ProductionCMode::GRAT;
    case GuideRateModel::Target::LIQ: return Group::ProductionCMode::LRAT;
    default:
        throw std::logic_error("Not a rate limit of a production group");
    }
}

bool injectsPhase(const Well& well, const Phase phase)
{
    const auto injector_type = well.injectorType();
    return (phase == Phase::WATER && injector_type == InjectorType::WATER)
        || (phase == Phase::OIL && injector_type == InjectorType::OIL)
        || (phase == Phase::GAS && injector_type == InjectorType::GAS);
}

// True if updateWellRatesFromGroupTargetScale() scales the well's rates.
// sumGrupControlledInjectionRates() uses it too, so the switch factor and the
// scaling select the same wells.
template <typename Scalar, typename IndexTraits>
bool scaledByGroupTarget(const Well& well,
                         const SingleWellState<Scalar, IndexTraits>& ws,
                         const bool is_injector,
                         const std::optional<Phase> injection_phase)
{
    if (well.isInjector() != is_injector || ws.status == Well::Status::SHUT)
        return false;
    if (!is_injector)
        return ws.production_cmode == Well::ProducerCMode::GRUP;
    if (injection_phase.has_value() && !injectsPhase(well, *injection_phase))
        return false;
    return ws.injection_cmode == Well::InjectorCMode::GRUP;
}

std::string phaseName(const Phase phase)
{
    switch (phase) {
    case Phase::WATER:
        return "WATER";
    case Phase::OIL:
        return "OIL";
    case Phase::GAS:
        return "GAS";
    default:
        return fmt::format("UNKNOWN({})", static_cast<int>(phase));
    }
}

// The ALQ of a well in SI units.  Without a VFP table the unit of the ALQ is not known to
// the input, so it is a rate in the input units, as for the summary vector GGLIR.
template <class Scalar, class IndexTraits>
Scalar wellALQInSI(const Schedule& schedule,
                   const ScheduleState& sched_state,
                   const SummaryState& summary_state,
                   const Well& well,
                   const SingleWellState<Scalar, IndexTraits>& ws)
{
    const int vfp_table = well.productionControls(summary_state).vfp_table_number;
    if (!sched_state.vfpprod.has(vfp_table)) {
        return schedule.getUnits().to_si(UnitSystem::measure::gas_surface_rate, ws.alq_state.get());
    }
    return ws.alq_state.get();
}

} // namespace

template <typename Scalar, typename IndexTraits>
GroupStateHelper<Scalar, IndexTraits>::GroupStateHelper(WellState<Scalar, IndexTraits>& well_state,
                                                      GroupState<Scalar>& group_state,
                                                      const Schedule& schedule,
                                                      const SummaryState& summary_state,
                                                      const GuideRate& guide_rate,
                                                      const PhaseUsageInfo<IndexTraits>& phase_usage_info,
                                                      const Parallel::Communication& comm,
                                                      bool terminal_output)
    : well_state_ {&well_state}
    , group_state_ {&group_state}
    , schedule_ {schedule}
    , summary_state_ {summary_state}
    , guide_rate_ {guide_rate}
    , phase_usage_info_ {phase_usage_info}
    , comm_ {comm}
    , terminal_output_ {terminal_output}
{
}


// ---------------------------------------------------------------------
// Public methods
// ---------------------------------------------------------------------

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::accumulateGroupEfficiencyFactor(const Group& group,
                                                                      Scalar& factor) const
{
    factor *= group.getGroupEfficiencyFactor();
    if (group.parent() != "FIELD" && !group.parent().empty())
        this->accumulateGroupEfficiencyFactor(this->schedule_.getGroup(group.parent(), this->report_step_),
                                              factor);
}

template <typename Scalar, typename IndexTraits>
std::pair<bool, Scalar>
GroupStateHelper<Scalar, IndexTraits>::checkGroupConstraintsInj(const std::string& name,
                                                               const std::string& parent,
                                                               const Group& group,
                                                               const Scalar* rates,
                                                               const Phase injection_phase,
                                                               const Scalar efficiency_factor,
                                                               const std::vector<Scalar>& resv_coeff,
                                                               const bool check_guide_rate,
                                                               const bool assume_fld_control) const
{
    // When called for a well ('name' is a well name), 'parent'
    // will be the name of 'group'. But if we recurse, 'name' and
    // 'parent' will stay fixed while 'group' will be higher up
    // in the group tree.
    // efficiencyfactor is the well efficiency factor for the first group the well is
    // part of. Later it is the accumulated factor including the group efficiency factor
    // of the child of group.

    // NOTE: if name is a group, the rates-argument is the portion of the 'full' group rates that
    // is potentially available for control by an ancestor, i.e. full rates minus reduction rates.
    // If assume_fld_control is true, it is the full group rates.

    auto current_group_control = this->groupState().injection_control(group.name(), injection_phase);

    if (current_group_control == Group::InjectionCMode::FLD
        || current_group_control == Group::InjectionCMode::NONE) {
        // Return if we are not available for parent group.
        if (!group.injectionGroupControlAvailable(injection_phase)) {
            return std::make_pair(false, Scalar(1));
        }
        // Otherwise: check production share of parent's control.
        const auto& parent_group = this->schedule_.getGroup(group.parent(), this->report_step_);
        return this->checkGroupConstraintsInj(name,
                                              parent,
                                              parent_group,
                                              rates,
                                              injection_phase,
                                              efficiency_factor * group.getGroupEfficiencyFactor(),
                                              resv_coeff,
                                              check_guide_rate,
                                              assume_fld_control);
    }

    // This can be false for FLD-controlled groups, we must therefore
    // check for FLD first (done above).
    if (!group.isInjectionGroup()) {
        return std::make_pair(false, Scalar(1.0));
    }

    // If we are here, we are at the topmost group to be visited in the recursion.
    // This is the group containing the control we will check against.
    GroupStateHelpers::InjectionTargetCalculator<Scalar, IndexTraits> tcalc {*this,
                                                                             injection_phase};

    GroupStateHelpers::FractionCalculator fcalc {this->schedule_,
                                                 *this,
                                                 this->summary_state_,
                                                 this->report_step_,
                                                 &this->guide_rate_,
                                                 this->getInjectionGuideTargetMode(injection_phase),
                                                 /*is_producer=*/false,
                                                 injection_phase,
                                                 /*assumed_fld_group=*/assume_fld_control ? name : std::string{}};

    auto local_fraction_lambda = [&](const std::string& child) { return fcalc.localFraction(child, name); };

    auto local_reduction_lambda = [&](const std::string& group_name) {
        const std::vector<Scalar>& group_target_reductions
            = this->groupState().injection_reduction_rates(group_name);
        return tcalc.calcModeRateFromRates(group_target_reductions);
    };

    auto local_current_rate_lambda = [&](const std::string& group_name) {
        const std::vector<Scalar>& group_surface_rates
            = this->groupState().injection_surface_rates(group_name);
        return tcalc.calcModeRateFromRates(group_surface_rates);
    };

    const auto chain = this->groupChainTopBot(name, group.name());
    // Because 'name' is the last of the elements, and not an ancestor, we subtract one below.
    const std::size_t num_ancestors = chain.size() - 1;

    // check whether guide rate is violated
    if (check_guide_rate) {
        for (std::size_t ii = 1; ii < num_ancestors; ++ii) {
            if (this->guide_rate_.has(chain[ii], injection_phase)) {
                const auto& guided_group = chain[ii];
                const Scalar grefficiency
                    = this->schedule_.getGroup(guided_group, this->report_step_).getGroupEfficiencyFactor();
                const Scalar current_rate_fraction = grefficiency * local_current_rate_lambda(guided_group)
                    / local_current_rate_lambda(chain[ii - 1]);
                const Scalar guiderate_fraction = local_fraction_lambda(guided_group);
                // we add a factor here to avoid switching due to numerical instability
                const Scalar factor = 1.01;
                if (current_rate_fraction > (guiderate_fraction * factor)) {
                    return std::make_pair(true, guiderate_fraction / current_rate_fraction);
                }
            }
        }
    }

    if (this->schedule_.hasWell(name)
        && this->wellState().well(name).group_target) { // for wells we already have computed the target
        Scalar scale = 1.0;
        const auto& group_target = this->wellState().well(name).group_target;
        const Scalar group_target_rate_available = group_target->target_value;
        const Scalar current_well_rate_available
            = tcalc.calcModeRateFromRates(rates); // Switch sign since 'rates' are negative for producers.
        if (current_well_rate_available > 1e-12) {
            scale = group_target_rate_available / current_well_rate_available;
        }
        return std::make_pair(current_well_rate_available > group_target_rate_available, scale);
    }

    const Scalar orig_target = this->getInjectionGroupTarget(group, injection_phase, resv_coeff);
    const Scalar current_rate_available = tcalc.calcModeRateFromRates(rates);
    const std::size_t local_reduction_level = this->getLocalReductionLevel_(
        chain, /*is_production_group=*/false, injection_phase);

    const Scalar target = this->applyReductionsAndFractions_(chain,
                                                             orig_target,
                                                             current_rate_available,
                                                             local_reduction_level,
                                                             /*is_production_group=*/false,
                                                             injection_phase,
                                                             local_reduction_lambda,
                                                             local_fraction_lambda,
                                                             /*do_addback=*/true);

    // Avoid negative target rates coming from too large local reductions.
    const Scalar target_rate_available = std::max(Scalar(1e-12), target / efficiency_factor);
    Scalar scale = 1.0;
    if (current_rate_available > 1e-12)
        scale = target_rate_available / current_rate_available;

    return std::make_pair(current_rate_available > target_rate_available, scale);
}

template <typename Scalar, typename IndexTraits>
std::pair<bool, Scalar>
GroupStateHelper<Scalar, IndexTraits>::checkGroupConstraintsProd(const std::string& name,
                                                                const std::string& parent,
                                                                const Group& group,
                                                                const Scalar* rates,
                                                                const Scalar efficiency_factor,
                                                                const std::vector<Scalar>& resv_coeff,
                                                                const bool check_guide_rate) const
{
    // When called for a well ('name' is a well name), 'parent'
    // will be the name of 'group'. But if we recurse, 'name' and
    // 'parent' will stay fixed while 'group' will be higher up
    // in the group tree.
    // efficiencyfactor is the well efficiency factor for the first group the well is
    // part of. Later it is the accumulated factor including the group efficiency factor
    // of the child of group.

    // NOTE: if name is a group, the rates-argument is the portion of the 'full' group rates that
    // is potentially available for control by an ancestor, i.e. full rates minus reduction rates
    OPM_TIMEFUNCTION();
    const Group::ProductionCMode& current_group_control = this->groupState().production_control(group.name());

    if (current_group_control == Group::ProductionCMode::FLD
        || current_group_control == Group::ProductionCMode::NONE) {
        // Return if we are not available for parent group.
        if (!group.productionGroupControlAvailable()) {
            return std::make_pair(false, 1);
        }
        // Otherwise: check production share of parent's control.
        const auto& parent_group = this->schedule_.getGroup(group.parent(), this->report_step_);
        return this->checkGroupConstraintsProd(name,
                                               parent,
                                               parent_group,
                                               rates,
                                               efficiency_factor * group.getGroupEfficiencyFactor(),
                                               resv_coeff,
                                               check_guide_rate);
    }

    // This can be false for FLD-controlled groups, we must therefore
    // check for FLD first (done above).
    if (!group.isProductionGroup()) {
        return std::make_pair(false, Scalar(1.0));
    }

    // If we are here, we are at the topmost group to be visited in the recursion.
    // This is the group containing the control we will check against.

    GroupStateHelpers::TargetCalculator<Scalar, IndexTraits> tcalc {*this,
                                                                    resv_coeff,
                                                                    group};

    GroupStateHelpers::FractionCalculator<Scalar, IndexTraits> fcalc {this->schedule_,
                                                                      *this,
                                                                      this->summary_state_,
                                                                      this->report_step_,
                                                                      &this->guide_rate_,
                                                                      this->getProductionGuideTargetMode(group),
                                                                      /*is_producer=*/true,
                                                                      /*injection_phase=*/Phase::OIL,
                                                                      /*assumed_fld_group=*/"",
                                                                      this->shareTarget(group, this->getProductionGuideTargetMode(group))};

    auto local_fraction_lambda = [&](const std::string& child) { return fcalc.localFraction(child, name); };

    auto local_reduction_lambda = [&](const std::string& group_name) {
        const std::vector<Scalar>& group_target_reductions
            = this->groupState().production_reduction_rates(group_name);
        return tcalc.calcModeRateFromRates(group_target_reductions);
    };

    auto local_current_rate_lambda = [&](const std::string& group_name) {
        const std::vector<Scalar>& group_surface_rates = this->groupState().production_rates(group_name);
        return tcalc.calcModeRateFromRates(group_surface_rates);
    };

    const Scalar orig_target = this->getProductionGroupTarget(group);
    // Assume we have a chain of groups as follows: BOTTOM -> MIDDLE -> TOP.
    // Then ...
    // TODO finish explanation.
    const Scalar current_rate_available
        = -tcalc.calcModeRateFromRates(rates); // Switch sign since 'rates' are negative for producers.
    const auto chain = this->groupChainTopBot(name, group.name());
    // Because 'name' is the last of the elements, and not an ancestor, we subtract one below.
    const std::size_t num_ancestors = chain.size() - 1;

    // check whether guide rate is violated
    if (check_guide_rate) {
        for (std::size_t ii = 1; ii < num_ancestors; ++ii) {
            if (this->guide_rate_.has(chain[ii])) {
                const auto& guided_group = chain[ii];
                const Scalar grefficiency
                    = this->schedule_.getGroup(guided_group, this->report_step_).getGroupEfficiencyFactor();
                const Scalar current_rate_fraction = grefficiency * local_current_rate_lambda(guided_group)
                    / (local_current_rate_lambda(chain[ii - 1]));
                const Scalar guiderate_fraction = local_fraction_lambda(guided_group);
                // we add a factor here to avoid switching due to numerical instability
                const Scalar factor = 1.01;
                if (current_rate_fraction > (guiderate_fraction * factor)) {
                    return std::make_pair(true, guiderate_fraction / current_rate_fraction);
                }
            }
        }
    }

    if (this->schedule_.hasWell(name) && this->wellState().well(name).group_target) {
        // for wells we already have computed the target

        const auto& group_target = this->wellState().well(name).group_target;
        Scalar current_well_rate_available = current_rate_available;
        if (this->keptShareControl(group).has_value()) {
            // The target can be in another rate than the one that the group limits.
            const GroupStateHelpers::TargetCalculator<Scalar, IndexTraits> well_tcalc {
                *this, resv_coeff, group_target->production_cmode
            };
            current_well_rate_available = -well_tcalc.calcModeRateFromRates(rates);
        }
        const Scalar group_target_rate_available = group_target->target_value;
        Scalar scale = 1.0;
        if (current_well_rate_available > 1e-12) {
            scale = group_target_rate_available / current_well_rate_available;
        }

        return std::make_pair(current_well_rate_available > group_target_rate_available, scale);
    }

    const std::size_t local_reduction_level = this->getLocalReductionLevel_(
        chain, /*is_production_group=*/true, /*injection_phase=*/Phase::OIL);

    const Scalar target = this->applyReductionsAndFractions_(chain,
                                                             orig_target,
                                                             current_rate_available,
                                                             local_reduction_level,
                                                             /*is_production_group=*/true,
                                                             /*injection_phase=*/Phase::OIL,
                                                             local_reduction_lambda,
                                                             local_fraction_lambda,
                                                             /*do_addback=*/true);

    // Avoid negative target rates coming from too large local reductions.
    const Scalar target_rate_available = std::max(Scalar(1e-12), target / efficiency_factor);

    Scalar scale = 1.0;
    if (current_rate_available > 1e-12)
        scale = target_rate_available / current_rate_available;

    return std::make_pair(current_rate_available > target_rate_available, scale);
}

template<typename Scalar, typename IndexTraits>
std::pair<Group::ProductionCMode, Scalar>
GroupStateHelper<Scalar, IndexTraits>::
checkGroupProductionConstraints(const Group& group) const
{
    const auto controls = group.productionControls(this->summary_state_);
    const auto currentControl = this->groupState().production_control(group.name());

    // NOTE: For reservoir coupling slave groups with no GCONPROD in the slave deck,
    // has_control() returns false for all modes.
    // This means the loop below does nothing for such groups, which is correct:
    // this function checks for control mode switching (e.g. ORAT→WRAT),
    // and such a group has only one mode, the one imposed by the master.
    // A slave group with limits of its own in GCONPROD is checked like any other
    // group, against the limits combined with the master's by the GRUPSLAV flags.
    // The actual target enforcement happens in getProductionGroupTarget()
    // getProductionGroupTarget() via hasMasterProductionTarget().
    for (const auto cmode : {
        Group::ProductionCMode::ORAT,
        Group::ProductionCMode::WRAT,
        Group::ProductionCMode::GRAT,
        Group::ProductionCMode::LRAT,
        Group::ProductionCMode::RESV})
    {
        if (!group.has_control(cmode) || currentControl == cmode) {
            continue;
        }

        Scalar current_rate = this->sumProductionRateForControlMode_(group, cmode);
        Scalar target = this->getProductionConstraintTarget_(group, cmode, controls);

        // LRAT skip heuristic: if liquid and oil targets are equal
        // and water rate is ~0, skip the LRAT check.
        if (cmode == Group::ProductionCMode::LRAT
            && target == controls.oil_target)
        {
            const auto& pu = this->phaseUsage();
            Scalar water_rate = this->sumWellSurfaceRates(group,
                pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx),
                /*injector=*/false);
            water_rate = this->comm().sum(water_rate);
            if (std::abs(water_rate) < 1e-12) {
                this->deferredLogger().debug(
                    "LRAT_ORAT_GROUP",
                    "GROUP " + group.name()
                    + " The LRAT target is equal the ORAT target"
                      " and the water rate is zero, skip checking LRAT");
                continue;
            }
        }

        auto result = this->checkProductionRateConstraint_(
            group, cmode, currentControl, target, current_rate);
        if (result.first != Group::ProductionCMode::NONE) {
            return result;
        }
    }

    if (group.has_control(Group::ProductionCMode::CRAT)) {
        OPM_DEFLOG_THROW(std::runtime_error,
            "Group " + group.name()
            + "CRAT control for production groups not implemented",
            this->deferredLogger());
    }
    if (group.has_control(Group::ProductionCMode::PRBL)) {
        OPM_DEFLOG_THROW(std::runtime_error,
            "Group " + group.name()
            + "PRBL control for production groups not implemented",
            this->deferredLogger());
    }

    return {Group::ProductionCMode::NONE, Scalar(1.0)};
}

template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
getInjectionGroupTarget(
    const Group& group,
    const Phase& injection_phase,
    const std::vector<Scalar>& resv_coeff) const
{
    const auto cmode = this->groupState().injection_control(group.name(), injection_phase);

#ifdef RESERVOIR_COUPLING_ENABLED
    // Check for master group target override
    if (this->isReservoirCouplingSlave()
        && this->reservoirCouplingSlave().hasMasterInjectionTarget(group.name(), injection_phase))
    {
        auto [master_target, master_cmode] =
            this->reservoirCouplingSlave().masterInjectionTarget(group.name(), injection_phase);
        // Under BOTH, a defaulted or missing GCONINJE item must not take part in
        // the minimum; SALE of a GCONSALE group is a limit of its own.
        const bool is_sale_mode = injection_phase == Phase::GAS
            && cmode == Group::InjectionCMode::SALE
            && this->schedule_[this->report_step_].gconsale().has(group.name());
        using GroupStateHelpers::InjectionTargetSource;
        switch (GroupStateHelpers::injectionTargetSource(
                    this->getInjectionFilterFlag_(group.name(), injection_phase),
                    group.has_control(injection_phase, cmode), is_sale_mode))
        {
        case InjectionTargetSource::Master:
            return master_target;
        case InjectionTargetSource::MinOfBoth:
            return std::min(master_target,
                            this->getInjectionGroupTargetForMode_(
                                group, injection_phase, resv_coeff, cmode));
        case InjectionTargetSource::Own:
            break;
        }
    }
#endif

    return this->getInjectionGroupTargetForMode_(group, injection_phase, resv_coeff, cmode);
}

template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
getSalesInjectionTarget(const Group& group) const
{
    const int pos = this->phaseToActivePhaseIdx(Phase::GAS);
    if (pos < 0) {
        return Scalar{0};
    }

    const auto& gconsale = this->schedule_[this->report_step_].gconsale();
    const Scalar sales_target = gconsale.has(group.name())
        ? static_cast<Scalar>(gconsale.get(group.name(), this->summary_state_).sales_target)
        : Scalar{0};

    // Gas import and consumption are already included in the REIN rates.
    const Scalar inj_rate = this->groupState().injection_rein_rates(group.name())[pos]
        - sales_target;
    return std::max(inj_rate, Scalar{0});
}

template <typename Scalar, typename IndexTraits>
bool
GroupStateHelper<Scalar, IndexTraits>::
injectsAtMasterTargetOnly([[maybe_unused]] const Group& group,
                          [[maybe_unused]] const Phase injection_phase) const
{
#ifdef RESERVOIR_COUPLING_ENABLED
    return this->isReservoirCouplingSlave()
        && this->reservoirCouplingSlave().hasMasterInjectionTarget(group.name(), injection_phase)
        // The group's own limit here is its sales target, in SALE.
        && GroupStateHelpers::injectionTargetSource(
               this->getInjectionFilterFlag_(group.name(), injection_phase),
               /*has_inje_control=*/false, /*sale_mode=*/true)
               == GroupStateHelpers::InjectionTargetSource::Master;
#else
    return false;
#endif
}

template <typename Scalar, typename IndexTraits>
GuideRate::RateVector
GroupStateHelper<Scalar, IndexTraits>::getProductionGroupRateVector(const std::string& group_name) const
{
    return this->getGuideRateVector_(this->groupState().production_rates(group_name));
}

template<typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
getProductionGroupTarget(const Group& group) const
{
    const auto cmode = this->groupState().production_control(group.name());

#ifdef RESERVOIR_COUPLING_ENABLED
    // Check for master group target override
    if (this->isReservoirCouplingSlave()
        && this->reservoirCouplingSlave().hasMasterProductionTarget(group.name()))
    {
        auto [master_target, master_cmode] =
            this->reservoirCouplingSlave().masterProductionTarget(group.name());
        if (cmode != master_cmode) {
            // The group is controlled on another rate type than the master's target.
            // This happens when the group has broken one of its rate limits and
            // has switched to that rate type, see checkGroupProductionConstraints().
            // That limit is then the target: the limit from the master, the one from
            // the slave's own GCONPROD, or the smaller of the two, as the GRUPSLAV
            // flag of that rate type says.
            if (this->hasOwnProductionTarget_(group, cmode)) {
                // The slave's own value is the target an uncoupled group would get,
                // which includes a gas target set by GCONSALE.
                return this->getEffectiveProductionLimit_(
                    group.name(), cmode, this->getProductionGroupTargetForMode_(group, cmode));
            }
            const auto limit = this->getProductionGroupRateLimit(group, cmode);
            if (!limit.has_value()) {
                OPM_DEFLOG_THROW(std::logic_error,
                    fmt::format("Slave group {} is controlled on {}, but has no limit "
                                "for that rate type, neither from the master nor from "
                                "its own GCONPROD. The target from the master is on {}.",
                                group.name(),
                                Group::ProductionCMode2String(cmode),
                                Group::ProductionCMode2String(master_cmode)),
                    this->deferredLogger());
            }
            return *limit;
        }
        // The group is controlled on the rate type of the master's target, see
        // updateSlaveGroupCmodesFromMaster()
        auto filter = this->getProductionFilterFlag_(group.name(), master_cmode);
        using FilterFlag = ReservoirCoupling::GrupSlav::FilterFlag;
        if (filter == FilterFlag::MAST) {
            return master_target;
        }
        if (filter == FilterFlag::BOTH) {
            // Without an active limit of its own for this rate type, nor a gas
            // target set by GCONSALE, the slave's GCONPROD item must not take part
            // in the minimum: it is zero when defaulted.
            if (!this->hasOwnProductionTarget_(group, cmode)) {
                return master_target;
            }
            Scalar slave_target = this->getProductionGroupTargetForMode_(group, cmode);
            return std::min(master_target, slave_target);
        }
        // FilterFlag::SLAV: fall through to non-reservoir coupling logic below
    }
#endif

    return this->getProductionGroupTargetForMode_(group, cmode);
}

template<typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
getProductionGroupTargetForMode(const Group& group,
                                const Group::ProductionCMode cmode) const
{
    return this->getProductionGroupTargetForMode_(group, cmode);
}

template<typename Scalar, typename IndexTraits>
std::optional<Scalar>
GroupStateHelper<Scalar, IndexTraits>::
getProductionGroupRateLimit(const Group& group,
                            const Group::ProductionCMode rate_type) const
{
    std::optional<Scalar> limit;
    if (group.has_control(rate_type)) {
        const auto controls = group.productionControls(this->summaryState());
        switch (rate_type) {
        case Group::ProductionCMode::ORAT: limit = controls.oil_target; break;
        case Group::ProductionCMode::WRAT: limit = controls.water_target; break;
        case Group::ProductionCMode::GRAT: limit = controls.gas_target; break;
        case Group::ProductionCMode::LRAT: limit = controls.liquid_target; break;
        case Group::ProductionCMode::RESV: limit = controls.resv_target; break;
        default: break;
        }
    }
#ifdef RESERVOIR_COUPLING_ENABLED
    if (this->isReservoirCouplingSlave()
        && this->isReservoirCouplingSlaveGroup(group))
    {
        // Use "no limit" as the slave-local target when the slave deck has none, so
        // that the master limit is taken as is for both MAST and BOTH.
        constexpr Scalar no_limit = std::numeric_limits<Scalar>::max();
        const Scalar effective = this->getEffectiveProductionLimit_(
            group.name(), rate_type, limit.value_or(no_limit));
        limit = (effective < no_limit) ? std::optional<Scalar>{effective} : std::nullopt;
    }
#endif
    return limit;
}

template<typename Scalar, typename IndexTraits>
GuideRateModel::Target
GroupStateHelper<Scalar, IndexTraits>::
getProductionGuideTargetMode(const Group& group) const
{
    const auto cmode = this->groupState().production_control(group.name());
    return this->getProductionGuideTargetModeFromControlMode(cmode);
}

template<typename Scalar, typename IndexTraits>
GuideRateModel::Target
GroupStateHelper<Scalar, IndexTraits>::
getProductionGuideTargetModeFromControlMode(const Group::ProductionCMode cmode) const
{
    switch (cmode) {
    case Group::ProductionCMode::ORAT:
        return GuideRateModel::Target::OIL;
    case Group::ProductionCMode::WRAT:
        return GuideRateModel::Target::WAT;
    case Group::ProductionCMode::GRAT:
        return GuideRateModel::Target::GAS;
    case Group::ProductionCMode::LRAT:
        return GuideRateModel::Target::LIQ;
    case Group::ProductionCMode::RESV:
        return GuideRateModel::Target::RES;
    default:
        return GuideRateModel::Target::NONE;
    }
}

template<typename Scalar, typename IndexTraits>
GuideRateModel::Target
GroupStateHelper<Scalar, IndexTraits>::
getInjectionGuideTargetMode(Phase injection_phase) const
{
    switch (injection_phase) {
    case Phase::WATER:
        return GuideRateModel::Target::WAT;
    case Phase::OIL:
        return GuideRateModel::Target::OIL;
    case Phase::GAS:
        return GuideRateModel::Target::GAS;
    default:
        OPM_DEFLOG_THROW(std::logic_error,
                         "Invalid injection phase in getInjectionGuideTargetMode",
                         this->deferredLogger());
        return GuideRateModel::Target::NONE;
    }
}

template<typename Scalar, typename IndexTraits>
std::pair<Scalar, Group::ProductionCMode>
GroupStateHelper<Scalar, IndexTraits>::
getAutoChokeGroupProductionTargetRate(const Group& bottom_group,
                                      const Group& group,
                                      const std::vector<Scalar>& resv_coeff,
                                      Scalar efficiencyFactor) const
{
    const Group::ProductionCMode& currentGroupControl
        = this->groupState().production_control(group.name());
    if (currentGroupControl == Group::ProductionCMode::FLD ||
        currentGroupControl == Group::ProductionCMode::NONE) {
        if (!group.productionGroupControlAvailable()) {
            return std::make_pair(1.0, currentGroupControl);
        } else {
            // Produce share of parents control
            const auto& parent = this->schedule_.getGroup(group.parent(), this->report_step_);
            efficiencyFactor *= group.getGroupEfficiencyFactor();
            return this->getAutoChokeGroupProductionTargetRate(bottom_group, parent,
                                                               resv_coeff, efficiencyFactor);
        }
    }

    if (!group.isProductionGroup()) {
        return std::make_pair(1.0, currentGroupControl);
    }

    // If we are here, we are at the topmost group to be visited in the recursion.
    // This is the group containing the control we will check against.

    GroupStateHelpers::TargetCalculator<Scalar, IndexTraits> tcalc{*this,
                                                                    resv_coeff,
                                                                    group};

    GroupStateHelpers::FractionCalculator<Scalar, IndexTraits> fcalc(this->schedule_,
                                                                      *this,
                                                                      this->summary_state_,
                                                                      this->report_step_,
                                                                      &this->guide_rate_,
                                                                      this->getProductionGuideTargetMode(group),
                                                                      true,
                                                                      Phase::OIL,
                                                                      /*assumed_fld_group=*/"",
                                                                      this->shareTarget(group, this->getProductionGuideTargetMode(group)));

    auto localFraction = [&](const std::string& child) {
        return fcalc.localFraction(child, child); //Note child needs to be passed to always include since the global isGrup map is not updated yet.
    };

    auto localReduction = [&](const std::string& group_name) {
        const std::vector<Scalar>& groupTargetReductions
            = this->groupState().production_reduction_rates(group_name);
        return tcalc.calcModeRateFromRates(groupTargetReductions);
    };

    const Scalar orig_target = this->getProductionGroupTarget(group);
    const auto chain = this->groupChainTopBot(bottom_group.name(), group.name());
    const std::size_t local_reduction_level = this->getLocalReductionLevel_(
        chain, /*is_production_group=*/true, Phase::OIL);

    // Delegate to applyReductionsAndFractions_ with no addback.  Addback is not
    // needed because autochoke wells are excluded from reductions via the
    // !group.as_choke() check in updateGroupTargetReductionRecursive_().
    const Scalar target = this->applyReductionsAndFractions_(chain,
                                                              orig_target,
                                                              /*current_rate_available=*/Scalar(0.0),
                                                              local_reduction_level,
                                                              /*is_production_group=*/true,
                                                              /*injection_phase=*/Phase::OIL,
                                                              localReduction,
                                                              localFraction,
                                                              /*do_addback=*/false);
    // Avoid negative target rates coming from too large local reductions.
    const Scalar target_rate = std::max(Scalar(0.0), target / efficiencyFactor);

    return std::make_pair(target_rate, currentGroupControl);
}

template <typename Scalar, typename IndexTraits>
std::pair<std::optional<Scalar>, std::optional<Scalar>>
GroupStateHelper<Scalar, IndexTraits>::
getGasLiftGroupLimits(const Group& group) const
{
    std::optional<Scalar> max_lift_gas, max_total_gas;
    const auto& glo = this->schedule_.glo(this->report_step_);
    if (glo.has_group(group.name())) {
        const auto& gl_group = glo.group(group.name());
        // The smaller of the GLIFTOPT and GLIFTLIM limits
        if (const auto limit = gl_group.lift_gas_limit(); limit.has_value()) {
            max_lift_gas = static_cast<Scalar>(*limit);
        }
        if (gl_group.max_total_gas().has_value()) {
            max_total_gas = static_cast<Scalar>(*gl_group.max_total_gas());
        }
    }
#ifdef RESERVOIR_COUPLING_ENABLED
    if (this->isReservoirCouplingSlave() && this->isReservoirCouplingSlaveGroup(group)) {
        // GLIFTOPT has no GRUPSLAV filter flag, so both the slave's own limit and the
        // master's apply.
        if (const auto* limits = this->reservoirCouplingSlave().masterGasLiftLimits(group.name())) {
            const auto combine = [](std::optional<Scalar>& local, const Scalar master) {
                if (master >= 0) {
                    local = local.has_value() ? std::min(*local, master) : master;
                }
            };
            combine(max_lift_gas, limits->max_lift_gas);
            combine(max_total_gas, limits->max_total_gas);
        }
    }
#endif
    return {max_lift_gas, max_total_gas};
}

template <typename Scalar, typename IndexTraits>
std::vector<Scalar>
GroupStateHelper<Scalar, IndexTraits>::
getGroupRatesAvailableForHigherLevelControl(const Group& group, const bool is_injector) const
{
    std::vector<Scalar> rates(this->numPhases(), 0.0);
    if (is_injector) {
        const std::vector<Scalar> reduction_rates = this->groupState().injection_reduction_rates(group.name());
        for (int phasePos = 0; phasePos < this->numPhases(); ++phasePos) {
            const Scalar local_current_rate = this->sumWellPhaseRates(
                /*res_rates=*/false, group, phasePos, /*is_injector=*/true);
            rates[phasePos] = this->comm_.sum(local_current_rate) - reduction_rates[phasePos];
        }
    }
    else {
        const std::vector<Scalar> reduction_rates = this->groupState().production_reduction_rates(group.name());
        for (int phasePos = 0; phasePos < this->numPhases(); ++phasePos) {
            const Scalar local_current_rate = this->sumWellPhaseRates(
                /*res_rates=*/false, group, phasePos, /*is_injector=*/false);
            rates[phasePos] = -this->comm_.sum(local_current_rate) - reduction_rates[phasePos];
        }
    }
    return rates;
}

template <typename Scalar, typename IndexTraits>
std::optional<typename SingleWellState<Scalar, IndexTraits>::GroupTarget>
GroupStateHelper<Scalar, IndexTraits>::getWellGroupTargetInjector(const std::string& name,
                                                                 const std::string& parent,
                                                                 const Group& group,
                                                                 const Scalar* rates,
                                                                 Phase injection_phase,
                                                                 const Scalar efficiency_factor,
                                                                 const std::vector<Scalar>& resv_coeff) const
{
    // This function computes a wells group target.
    // 'parent' will be the name of 'group'. But if we recurse, 'name' and
    // 'parent' will stay fixed while 'group' will be higher up
    // in the group tree.
    // Efficiency factor is the well efficiency factor for the first group the well is
    // part of. Later it is the accumulated factor including the group efficiency factor
    // of the child of group.
    auto current_group_control = this->groupState().injection_control(group.name(), injection_phase);
    if (current_group_control == Group::InjectionCMode::FLD
        || current_group_control == Group::InjectionCMode::NONE) {
        // Return if we are not available for parent group.
        if (!group.injectionGroupControlAvailable(injection_phase)) {
            return std::nullopt;
        }
        // Otherwise: check production share of parent's control.
        const auto& parent_group = this->schedule_.getGroup(group.parent(), this->report_step_);
        return this->getWellGroupTargetInjector(name,
                                                parent,
                                                parent_group,
                                                rates,
                                                injection_phase,
                                                efficiency_factor * group.getGroupEfficiencyFactor(),
                                                resv_coeff);
    }

    // This can be false for FLD-controlled groups, we must therefore
    // check for FLD first (done above).
    if (!group.isInjectionGroup()) {
        return std::nullopt;
    }

    // If we are here, we are at the topmost group to be visited in the recursion.
    // This is the group containing the control we will check against.
    GroupStateHelpers::InjectionTargetCalculator<Scalar, IndexTraits> tcalc{*this,
                                                                             injection_phase};

    GroupStateHelpers::FractionCalculator<Scalar, IndexTraits> fcalc {this->schedule_,
                                                                      *this,
                                                                      this->summary_state_,
                                                                      this->report_step_,
                                                                      &this->guide_rate_,
                                                                      this->getInjectionGuideTargetMode(injection_phase),
                                                                      /*is_producer=*/false,
                                                                      injection_phase};

    auto local_reduction_lambda = [&](const std::string& group_name) {
        const std::vector<Scalar>& group_target_reductions
            = this->groupState().injection_reduction_rates(group_name);
        return tcalc.calcModeRateFromRates(group_target_reductions);
    };

    // For wells under individual control (not GRUP), include the well name as always_included_child.
    // For wells under GRUP control, use the child group itself as always_included_child.
    const bool is_grup_control = this->wellState().isInjectionGrup(name);
    auto local_fraction_lambda = [&](const std::string& child) {
        const std::string& always_included = is_grup_control ? child : name;
        return fcalc.localFraction(child, always_included);
    };

    const Scalar orig_target = this->getInjectionGroupTarget(group, injection_phase, resv_coeff);
    const Scalar current_rate_available = tcalc.calcModeRateFromRates(rates);
    const auto chain = this->groupChainTopBot(name, group.name());

    const std::size_t local_reduction_level = this->getLocalReductionLevel_(
        chain, /*is_production_group=*/false, injection_phase);

    // Add-back is only performed when the well is under individual control (not GRUP)
    const bool do_addback = !is_grup_control;

    const Scalar target = this->applyReductionsAndFractions_(chain,
                                                             orig_target,
                                                             current_rate_available,
                                                             local_reduction_level,
                                                             /*is_production_group=*/false,
                                                             injection_phase,
                                                             local_reduction_lambda,
                                                             local_fraction_lambda,
                                                             do_addback);

    // Avoid negative target rates coming from too large local reductions.
    // guiderate_fraction is not used for injectors, so set to 0.0
    return GroupTarget{group.name(), std::max(Scalar(0.0), target / efficiency_factor),
                       Group::ProductionCMode::NONE, current_group_control, 0.0};
}

template <typename Scalar, typename IndexTraits>
std::optional<typename SingleWellState<Scalar, IndexTraits>::GroupTarget>
GroupStateHelper<Scalar, IndexTraits>::getWellGroupTargetProducer(const std::string& name,
                                                                     const std::string& parent,
                                                                     const Group& group,
                                                                     const Scalar* rates,
                                                                     const Scalar efficiency_factor,
                                                                     const std::vector<Scalar>& resv_coeff,
                                                                     std::optional<Group::ProductionCMode> fallback_cmode) const
{
    // This function computes a wells group target.
    // 'parent' will be the name of 'group'. But if we recurse, 'name' and
    // 'parent' will stay fixed while 'group' will be higher up
    // in the group tree.
    // Efficiency factor is the well efficiency factor for the first group the well is
    // part of. Later it is the accumulated factor including the group efficiency factor
    // of the child of group.
    OPM_TIMEFUNCTION();
    const Group::ProductionCMode& current_group_cmode = this->groupState().production_control(group.name());
    // If fallback_cmode is provided and different from current_group_cmode, we will translate the target from
    // original mode to fallback mode using group fractions at previous step. Otherwise, fallback_cmode is
    // the same as current_group_cmode and no translation will be done.
    const Group::ProductionCMode target_group_cmode = fallback_cmode.has_value() ? fallback_cmode.value() : current_group_cmode;

    if (current_group_cmode == Group::ProductionCMode::FLD
        || current_group_cmode  == Group::ProductionCMode::NONE) {
        // Return if we are not available for parent group.
        if (!group.productionGroupControlAvailable()) {
            return std::nullopt;
        }
        // Otherwise: check production share of parent's control.
        const auto& parent_group = this->schedule_.getGroup(group.parent(), this->report_step_);
        return this->getWellGroupTargetProducer(name,
                                                parent,
                                                parent_group,
                                                rates,
                                                efficiency_factor * group.getGroupEfficiencyFactor(),
                                                resv_coeff,
                                                fallback_cmode);
    }

    // This can be false for FLD-controlled groups, we must therefore
    // check for FLD first (done above).
    if (!group.isProductionGroup()) {
        return std::nullopt;
    }

    // If we are here, we are at the topmost group to be visited in the recursion.
    // This is the group containing the control we will check against.
    // Calculators for target mode
    GroupStateHelpers::TargetCalculator<Scalar, IndexTraits> tcalc{*this,
                                                                    resv_coeff,
                                                                    target_group_cmode};

    const auto group_rate = this->getProductionGuideTargetModeFromControlMode(target_group_cmode);
    // A fallback target is for a well that cannot follow the limit of the group, for instance
    // because it does not produce the limited phase. Its share is then not converted.
    const auto share_rate = fallback_cmode.has_value()
        ? group_rate
        : this->shareTarget(group, group_rate);
    GroupStateHelpers::FractionCalculator<Scalar, IndexTraits> fcalc {this->schedule_,
                                                                      *this,
                                                                      this->summary_state_,
                                                                      this->report_step_,
                                                                      &this->guide_rate_,
                                                                      group_rate,
                                                                      /*is_producer=*/true,
                                                                      /*injection_phase=*/Phase::OIL,
                                                                      /*assumed_fld_group=*/"",
                                                                      share_rate};

    auto local_reduction_lambda = [&](const std::string& group_name) {
        const std::vector<Scalar>& group_target_reductions
            = this->groupState().production_reduction_rates(group_name);
        return tcalc.calcModeRateFromRates(group_target_reductions);
    };

    // For wells under individual control (not GRUP), include the well name as always_included_child.
    // For wells under GRUP control, use the child group itself as always_included_child.
    const bool is_grup_control = this->wellState().isProductionGrup(name);
    auto local_fraction_lambda = [&](const std::string& child) {
        const std::string& always_included = is_grup_control ? child : name;
        return fcalc.localFraction(child, always_included);
    };

    // NOTE: For reservoir coupling slave groups which does not have GCONPROD in the slave deck,
    // getProductionGroupTarget() returns the master-imposed target directly from
    // hasMasterProductionTarget() (received via MPI), not from
    // group.productionControls() which reads GCONPROD properties (which will be empty
    // for such groups). This is correct since such a group only has one mode, imposed by the
    // master. A slave group that has switched to a limit of its own gets that limit.
    Scalar orig_target = this->getProductionGroupTarget(group); // current cmode target
    if (target_group_cmode != current_group_cmode) {
        // translate orig_target to target_cmode using "previous" group rate fractions
        const auto& prev_rates = this->groupState().prev_production_rates(group.name());
        // Calculator for current cmode:
        GroupStateHelpers::TargetCalculator<Scalar, IndexTraits> tcalc_current{*this,
                                                                               resv_coeff,
                                                                               current_group_cmode};
        const Scalar prev_rate_current_cmode = tcalc_current.calcModeRateFromRates(prev_rates);
        const Scalar prev_rate_target_cmode = tcalc.calcModeRateFromRates(prev_rates);
        // shouldn't happen that prev_rate_current is zero since that is the controlled rate, but ...
        const Scalar ratio = (prev_rate_current_cmode != 0.0) ? prev_rate_target_cmode / prev_rate_current_cmode : 1.0;
        orig_target *= ratio; // now in target cmode
    }
    // Switch sign since 'rates' are negative for producers.
    const Scalar current_rate_available = -tcalc.calcModeRateFromRates(rates);
    const auto chain = this->groupChainTopBot(name, group.name());

    const std::size_t local_reduction_level = this->getLocalReductionLevel_(
        chain, /*is_production_group=*/true, /*injection_phase=*/Phase::OIL);

    // Add-back is only performed when the well is under individual control (not GRUP)
    const bool do_addback = !is_grup_control;

    const Scalar target = this->applyReductionsAndFractions_(chain,
                                                             orig_target,
                                                             current_rate_available,
                                                             local_reduction_level,
                                                             /*is_production_group=*/true,
                                                             /*injection_phase=*/Phase::OIL,
                                                             local_reduction_lambda,
                                                             local_fraction_lambda,
                                                             do_addback);
    // Finally, we provide the well-to-group guide-rate ratio for subsequent diagnostics of
    // target feasibility. Note that we cannot use the target directly for this, since a ~zero
    // target may very well just be the result of non-converged group tree.
    Scalar guide_rate_fraction = 1.0;
    const Scalar well_guide_rate = fcalc.guideRate(name, name, /*always_use_potentials=*/false);
    const Scalar group_guide_rate = fcalc.guideRate(group.name(), name, /*always_use_potentials=*/false);
    if (group_guide_rate > 0.0) {
        guide_rate_fraction = (well_guide_rate / group_guide_rate);
    }
    // Avoid negative target rates coming from too large local reductions.
    GroupTarget result {group.name(), std::max(Scalar(0.0), target / efficiency_factor),
                        target_group_cmode, Group::InjectionCMode::NONE, guide_rate_fraction};
    if (fallback_cmode.has_value()) {
        return result;
    }

    // A well that follows the group alone gets the target in the rate that the group limits.
    // There is nothing to divide, and its ratio can change faster than its rate. Wells that
    // do not produce the limited phase do not count, see wellRateRatio().
    const auto has_all = [&local_fraction_lambda](const std::string& child) {
        return local_fraction_lambda(child) >= Scalar(1.0 - 1.0e-6);
    };
    if (std::all_of(std::next(chain.begin()), chain.end(), has_all)) {
        return result;
    }

    // Give the well its target in the rate of its share. The ratio is the one that the
    // share was converted with, so it cancels in the target of the well.
    if (share_rate != group_rate && result.target_value > 0.0 && this->guide_rate_.hasPotentials(name)) {
        const Scalar ratio = this->wellRateRatio(name, group_rate, share_rate);
        if (ratio > 0.0) {
            result.target_value /= ratio;
            result.production_cmode = controlModeFromGuideRateTarget(share_rate);

            // The well is now controlled by the rate of its share, so whether it can follow
            // the target does not depend on how much it produces of the limited phase.
            GroupStateHelpers::FractionCalculator<Scalar, IndexTraits> share_calc {
                this->schedule_, *this, this->summary_state_, this->report_step_, &this->guide_rate_,
                share_rate, /*is_producer=*/true, /*injection_phase=*/Phase::OIL};
            const Scalar well_share = share_calc.guideRate(name, name, /*always_use_potentials=*/false);
            const Scalar group_share = share_calc.guideRate(group.name(), name, /*always_use_potentials=*/false);
            result.guiderate_ratio = group_share > 0.0 ? well_share / group_share : Scalar(1.0);
        }
    }
    return result;
}

template <typename Scalar, typename IndexTraits>
GuideRate::RateVector
GroupStateHelper<Scalar, IndexTraits>::getWellRateVector(const std::string& name) const
{
    return this->getGuideRateVector_(this->wellState().currentWellRates(name));
}

template <typename Scalar, typename IndexTraits>
std::optional<Group::ProductionCMode>
GroupStateHelper<Scalar, IndexTraits>::
keptShareControl(const Group& group) const
{
    const auto control = this->groupState().kept_rate_control(group.name());
    return control.has_value() && !this->hasProductionGuideRateBelow_(group) ? control : std::nullopt;
}

template <typename Scalar, typename IndexTraits>
GuideRateModel::Target
GroupStateHelper<Scalar, IndexTraits>::
shareTarget(const Group& group, const GuideRateModel::Target group_target) const
{
    if (!isRateLimitTarget(group_target)) {
        return group_target;
    }
    const auto control = this->keptShareControl(group);
    return control.has_value()
        ? this->getProductionGuideTargetModeFromControlMode(*control)
        : group_target;
}

template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
wellRateRatio(const std::string& name,
              const GuideRateModel::Target numerator,
              const GuideRateModel::Target denominator) const
{
    constexpr double small_rate = 1.0e-13; // m3/s
    constexpr double min_ratio = 1.0e-10;
    const auto rates = this->getWellRateVector(name);
    if (rates.eval(numerator) > small_rate && rates.eval(denominator) > small_rate) {
        return std::max<double>(rates.eval(numerator) / rates.eval(denominator), min_ratio);
    }
    if (!this->guide_rate_.hasPotentials(name)) {
        return 0.0;
    }

    // The potentials are in display units.
    const auto potential = [this, &name, &rates](const GuideRateModel::Target target) {
        const auto measure = target == GuideRateModel::Target::GAS
            ? UnitSystem::measure::gas_surface_rate
            : UnitSystem::measure::liquid_surface_rate;
        return this->schedule_.getUnits().to_si(
            measure, this->guide_rate_.get(name, target, rates, /*always_use_potentials=*/true));
    };
    const double divisor = potential(denominator);
    return divisor > small_rate ? std::max(potential(numerator) / divisor, min_ratio) : 0.0;
}

template <typename Scalar, typename IndexTraits>
std::vector<std::string>
GroupStateHelper<Scalar, IndexTraits>::groupChainTopBot(const std::string& bottom,
                                                       const std::string& top) const
{
    // Get initial parent, 'bottom' can be a well or a group.
    std::string parent;
    if (this->schedule_.hasWell(bottom, this->report_step_)) {
        parent = this->schedule_.getWell(bottom, this->report_step_).groupName();
    } else {
        parent = this->schedule_.getGroup(bottom, this->report_step_).parent();
    }

    // Build the chain from bottom to top.
    std::vector<std::string> chain;
    chain.push_back(bottom);
    chain.push_back(parent);
    while (parent != top) {
        parent = this->schedule_.getGroup(parent, this->report_step_).parent();
        chain.push_back(parent);
    }
    assert(chain.back() == top);

    // Reverse order and return.
    std::ranges::reverse(chain);
    return chain;
}

template <typename Scalar, typename IndexTraits>
int
GroupStateHelper<Scalar, IndexTraits>::groupControlledWells(const std::string& group_name,
                                                           const std::string& always_included_child,
                                                           const bool is_production_group,
                                                           const Phase injection_phase) const
{
    auto num_wells = is_production_group
        ? this->groupState().number_of_wells_under_group_control(group_name)
        : this->groupState().number_of_wells_under_inj_group_control(group_name, injection_phase);
    if (this->schedule_.hasWell(always_included_child, this->report_step_)) {
        const bool isInGroup = this->isInGroupChainTopBot_(always_included_child, group_name);
        const bool already_included = is_production_group
            ? this->wellState().isProductionGrup(always_included_child)
            : this->wellState().isInjectionGrup(always_included_child);
        if (!already_included && isInGroup) {
            num_wells++;
        }
    }
    return num_wells;
}

template <typename Scalar, typename IndexTraits>
bool GroupStateHelper<Scalar, IndexTraits>::isMasterGroupEligibleForGuideRate(
                                                                const std::string& group_name) const
{
    if (!this->rescoup_.isMasterGroup(group_name)) {
        return false;
    }
    const auto& group = this->schedule_.getGroup(group_name, this->report_step_);
    return group.productionGroupControlAvailable();
}

template <typename Scalar, typename IndexTraits>
bool GroupStateHelper<Scalar, IndexTraits>::isMasterGroupEligibleForInjectionGuideRate(
                                                                const std::string& group_name,
                                                                const Phase injection_phase) const
{
    if (!this->rescoup_.isMasterGroup(group_name)) {
        return false;
    }
    const auto& group = this->schedule_.getGroup(group_name, this->report_step_);
    return group.hasInjectionControl(injection_phase)
        && group.injectionGroupControlAvailable(injection_phase);
}

template <typename Scalar, typename IndexTraits>
int
GroupStateHelper<Scalar, IndexTraits>::phaseToActivePhaseIdx(const Phase phase) const
{
    const auto& pu = this->phase_usage_info_;
    int phase_pos = -1;
    switch (phase) {
    case Phase::GAS:
        if (pu.phaseIsActive(IndexTraits::gasPhaseIdx)) {
            phase_pos = pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx);
        }
        break;
    case Phase::OIL:
        if (pu.phaseIsActive(IndexTraits::oilPhaseIdx)) {
            phase_pos = pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx);
        }
        break;
    case Phase::WATER:
        if (pu.phaseIsActive(IndexTraits::waterPhaseIdx)) {
            phase_pos = pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx);
        }
        break;
    default:
        // just to avoid warning
        throw std::invalid_argument("unhandled phase enum");
    }
    return phase_pos;
}

template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
reservoirCouplingMasterGroupGasLiftRate([[maybe_unused]] const Group& group,
                                        [[maybe_unused]] const bool network) const
{
#ifdef RESERVOIR_COUPLING_ENABLED
    if (this->isReservoirCouplingMaster() && this->isReservoirCouplingMasterGroup(group)) {
        return this->reservoirCouplingMaster().getMasterGroupGasLiftRate(group.name(), network);
    }
#endif
    return 0.0;
}

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::setCmodeGroup(const Group& group)
{
    if (group.name() == "FIELD") {
        this->validateInjectionTopupPhases_(group);
    }

    for (const std::string& group_name : group.groups()) {
        this->setCmodeGroup(this->schedule_.getGroup(group_name, this->report_step_));
    }

    // use NONE as default control
    for (const Phase phase : {Phase::WATER, Phase::OIL, Phase::GAS}) {
        if (!this->groupState().has_injection_control(group.name(), phase)) {
            this->groupState().injection_control(group.name(), phase, Group::InjectionCMode::NONE);
        }
    }
    if (!this->groupState().has_production_control(group.name())) {
        this->groupState().production_control(group.name(), Group::ProductionCMode::NONE);
    }

    const auto& events = this->schedule_[this->report_step_].wellgroup_events();
    if (group.isInjectionGroup() && events.hasEvent(group.name(), ScheduleEvents::GROUP_INJECTION_UPDATE)) {

        for (const Phase phase : {Phase::WATER, Phase::OIL, Phase::GAS}) {
            if (!group.hasInjectionControl(phase))
                continue;

            const auto& controls = group.injectionControls(phase, this->summary_state_);
            this->groupState().injection_control(group.name(), phase, controls.cmode);
        }
    }

    if (group.isProductionGroup() && events.hasEvent(group.name(), ScheduleEvents::GROUP_PRODUCTION_UPDATE)) {
        const auto controls = group.productionControls(this->summary_state_);
        this->groupState().production_control(group.name(), controls.cmode);
    }

    if (group.has_gpmaint_control(Group::ProductionCMode::RESV)) {
        this->groupState().production_control(group.name(), Group::ProductionCMode::RESV);
    }
    for (const Phase phase : {Phase::WATER, Phase::OIL, Phase::GAS}) {
        if (group.has_gpmaint_control(phase, Group::InjectionCMode::RATE)) {
            this->groupState().injection_control(group.name(), phase, Group::InjectionCMode::RATE);
        } else if (group.has_gpmaint_control(phase, Group::InjectionCMode::RESV)) {
            this->groupState().injection_control(group.name(), phase, Group::InjectionCMode::RESV);
        }
    }

    if (this->schedule_[this->report_step_].gconsale().has(group.name())) {
        this->groupState().injection_control(group.name(), Phase::GAS, Group::InjectionCMode::SALE);
    }
}

// NOTE: setRegionAveragePressureCalculator() is a template member function and must be
//       defined in the header file (see GroupStateHelper.hpp).
//
// See: updateGpMaintTargetForGroups() for detailed rationale.

template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::sumSolventRates(const Group& group, const bool is_injector) const
{
    Scalar rate = 0.0;
    for (const std::string& group_name : group.groups()) {
        const Group& group_tmp = this->schedule_.getGroup(group_name, this->report_step_);
        const auto& gefac = group_tmp.getGroupEfficiencyFactor();
        rate += gefac * this->sumSolventRates(group_tmp, is_injector);
    }

    for (const std::string& well_name : group.wells()) {
        const auto well_index = this->wellState().index(well_name);
        if (!well_index.has_value())
            continue;

        if (!this->wellState().wellIsOwned(well_index.value(), well_name)) // Only sum once
        {
            continue;
        }

        const auto& well_ecl = this->schedule_.getWell(well_name, this->report_step_);
        // only count producers or injectors
        if ((well_ecl.isProducer() && is_injector) || (well_ecl.isInjector() && !is_injector))
            continue;

        const auto& ws = this->wellState().well(well_index.value());

        if (ws.status == Well::Status::SHUT)
            continue;

        const Scalar factor
            = well_ecl.getEfficiencyFactor() * this->wellState()[well_ecl.name()].efficiency_scaling_factor;
        if (is_injector)
            rate += factor * ws.sum_solvent_rates();
        else
            rate -= factor * ws.sum_solvent_rates();
    }
    return rate;
}

template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::sumWellGasLiftHeadroom(const Group& group) const
{
    const auto& sched_state = this->schedule_[this->report_step_];
    const auto& glo = this->schedule_.glo(this->report_step_);
    return this->sumOverGasLiftWells_(
        group, /*network=*/false,
        // value: how much more lift gas a well can take
        /*value=*/[this, &sched_state, &glo](const Well& well_ecl,
                                             const SingleWellState<Scalar, IndexTraits>& ws) -> Scalar {
            // A stopped well cannot take more lift gas, and should not attract any share of
            // the slack of a group limit.
            if (ws.status != Well::Status::OPEN
                || !glo.has_well(well_ecl.name()) || !glo.well(well_ecl.name()).use_glo())
            {
                return 0.0;
            }
            Scalar max_rate = 0.0;
            if (const auto& rate = glo.well(well_ecl.name()).max_rate(); rate.has_value()) {
                max_rate = *rate;
            }
            else {
                const int vfp_table = well_ecl.productionControls(this->summary_state_).vfp_table_number;
                if (sched_state.vfpprod.has(vfp_table)) {
                    max_rate = sched_state.vfpprod(vfp_table).getALQAxis().back();
                }
            }
            return std::max(max_rate - wellALQInSI(this->schedule_, sched_state, this->summary_state_, well_ecl, ws),
                            Scalar{0});
        },
        // master_value: the headroom the slave reported for a master group
        /*master_value=*/[this]([[maybe_unused]] const Group& master_group) -> Scalar {
#ifdef RESERVOIR_COUPLING_ENABLED
            if (this->isReservoirCouplingMaster()) {
                return this->reservoirCouplingMaster().getMasterGroupGasLiftHeadroom(master_group.name());
            }
#endif
            return 0.0;
        });
}

template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::sumWellGasLiftRates(const Group& group,
                                                          const bool network) const
{
    const auto& sched_state = this->schedule_[this->report_step_];
    Scalar rate = this->sumOverGasLiftWells_(
        group, network,
        // value: the lift gas rate of a well
        /*value=*/[this, &sched_state](const Well& well_ecl,
                                       const SingleWellState<Scalar, IndexTraits>& ws) {
            return wellALQInSI(this->schedule_, sched_state, this->summary_state_, well_ecl, ws);
        },
        // master_value: the lift gas rate the slave reported for a master group
        /*master_value=*/[this, network](const Group& master_group) {
            return this->reservoirCouplingMasterGroupGasLiftRate(master_group, network);
        });
    // The lift gas supply of satellite groups (GSATPROD), as in the group ALQ of the gas lift
    // optimization and in GGLIR.  The network (NODEPROP item 4) counts it too, see
    // NetworkPressureComputation::addGasLiftGas().  Only obtained once (on rank 0), see
    // sumOverGasLiftWells_().
    if (this->isRank0()) {
        std::function<Scalar(const Group&)> satellite_lift_gas = [&](const Group& g) -> Scalar {
            if (this->isReservoirCouplingMasterGroup(g)) {
                return Scalar{0};
            }
            Scalar sum = this->satelliteProductionRate_(sched_state, g, GSatProd::Rate::GLift,
                                                        /*res_rates=*/false);
            for (const std::string& group_name : g.groups()) {
                const auto& child = this->schedule_.getGroup(group_name, this->report_step_);
                sum += child.getGroupEfficiencyFactor(network) * satellite_lift_gas(child);
            }
            return sum;
        };
        rate += satellite_lift_gas(group);
    }
    return rate;
}

template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::sumWellPhaseRates(bool res_rates,
                                                        const Opm::Group& group,
                                                        const int phase_pos,
                                                        const bool is_injector,
                                                        const bool network) const
{
    if (this->isRank0()) {
        // Only obtain satellite rates once (on rank 0)
        if (this->isSatelliteGroup_(group)) {
            return this->getSatelliteRate_(group, phase_pos, res_rates, is_injector);
        }
#ifdef RESERVOIR_COUPLING_ENABLED
        if (this->isReservoirCouplingMasterGroup(group)) {
            using RateKind = ReservoirCoupling::RateKind;
            RateKind kind;
            if (is_injector) {
                kind = res_rates ? RateKind::InjectionReservoir : RateKind::InjectionSurface;
            } else {
                if (res_rates)
                    kind = RateKind::ProductionReservoir;
                else if (network)
                    kind = RateKind::ProductionNetworkSurface;
                else
                    kind = RateKind::ProductionSurface;
            }
            return this->getReservoirCouplingMasterGroupRate_(group, phase_pos, kind);
        }
#endif
    }
    Scalar rate = 0.0;
    for (const std::string& group_name : group.groups()) {
        const auto& group_tmp = this->schedule_.getGroup(group_name, this->report_step_);
        const auto& gefac = group_tmp.getGroupEfficiencyFactor(network);
        rate += gefac * this->sumWellPhaseRates(res_rates, group_tmp, phase_pos, is_injector, network);
    }

    for (const std::string& well_name : group.wells()) {
        rate += this->wellRateContributionToGroup(
            well_name, phase_pos, res_rates, is_injector, network);
    }
    return rate;
}

template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::sumWellResRates(const Group& group,
                                                      const int phasePos,
                                                      const bool injector) const
{
    return this->sumWellPhaseRates(/*res_rates=*/true, group, phasePos, injector);
}

template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::sumWellSurfaceRates(const Group& group,
                                                          const int phase_pos,
                                                          const bool injector) const
{
    return this->sumWellPhaseRates(/*res_rates=*/false, group, phase_pos, injector);
}

// NOTE: updateGpMaintTargetForGroups() is a template member function and must be
//       defined in the header file (see GroupStateHelper.hpp).
//
// Rationale:
//   - The RegionalValues template parameter depends on BlackoilWellModel's FluidSystem,
//     which varies by derived class and is not available in this compilation unit.
//   - Template functions must be visible at their point of instantiation, so the
//     implementation cannot be in this .cpp file.
//   - We cannot use explicit template instantiation because the specific RegionalValues
//     type depends on types from derived classes (e.g., AverageRegionalPressure<FluidSystem>).
//
// Historical Note:
//   - The original implementation in GroupStateHelpers.cpp (static utility class) could keep
//     the implementation in the .cpp file because it hard-coded BlackOilFluidSystem<Scalar>
//     and used explicit template instantiation for that specific type.
//   - As a member-based class, GroupStateHelper must support whatever FluidSystem the TypeTag
//     provides, so we cannot hard-code the type and must use header-based implementation.
//
// If moved here, the linker will report:
//   undefined reference to
//   `GroupStateHelper<...>::updateGpMaintTargetForGroups<std::map<...>>(const Group&, ...)`

template <typename Scalar, typename IndexTraits>
int
GroupStateHelper<Scalar, IndexTraits>::updateGroupControlledWells(const bool is_production_group,
                                                                  const Phase injection_phase)
{
    OPM_TIMEFUNCTION();
    const auto& group_name = "FIELD";
    return this->updateGroupControlledWellsRecursive_(group_name, is_production_group, injection_phase);
}

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::updateGroupProductionRates(const Group& group)
{
    OPM_TIMEFUNCTION();
    for (const std::string& group_name : group.groups()) {
        const Group& group_tmp = this->schedule_.getGroup(group_name, this->report_step_);
        this->updateGroupProductionRates(group_tmp);
    }
    const int np = this->numPhases();
    std::vector<Scalar> rates(np, 0.0);
    for (int phase = 0; phase < np; ++phase) {
        rates[phase] = this->sumWellPhaseRates(
            /*res_rates=*/false, group, phase, /*injector=*/false, /*network=*/false);
    }
    this->groupState().update_production_rates(group.name(), rates);
}

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::updatePreviousGroupProductionRates(const Group& group)
{
    OPM_TIMEFUNCTION();
    for (const std::string& group_name : group.groups()) {
        const Group& group_tmp = this->schedule_.getGroup(group_name, this->report_step_);
        this->updatePreviousGroupProductionRates(group_tmp);
    }
    const std::vector<Scalar>& prev_rates = this->groupState().production_rates(group.name());
    this->groupState().update_prev_production_rates(group.name(), prev_rates);
}

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::updateGroupTargetReduction(const Group& group,
                                                                 const bool is_injector)
{
    OPM_TIMEFUNCTION();
    std::vector<Scalar> group_target_reduction(this->numPhases(), 0.0);
    this->updateGroupTargetReductionRecursive_(group, is_injector, group_target_reduction);
}

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::updateNetworkLeafNodeRates()
{
    auto do_update = [&](const Network::ExtNetwork& network,
                         const bool is_injector) -> void
    {
        if (network.active()) {
            const int np = this->numPhases();
            for (const auto& group_name : network.leaf_nodes()) {
                std::vector<Scalar> network_rates(np, 0.0);
                if (this->schedule_[this->report_step_].groups.has(
                        group_name)) { // Allow empty leaf nodes that are not groups
                    const auto& group = this->schedule_[this->report_step_].groups.get(group_name);
                    for (int phase = 0; phase < np; ++phase) {
                        network_rates[phase] = this->sumWellPhaseRates(
                            /*res_rates=*/false, group, phase, is_injector, /*network=*/true);
                    }
                }
                if (is_injector) {
                    this->groupState().update_network_leaf_node_injection_rates(group_name, network_rates);
                } else {
                    this->groupState().update_network_leaf_node_production_rates(group_name, network_rates);
                }
            }
        }
    };
    do_update(this->schedule_[this->report_step_].network(), /*is_injector=*/false);
    for (const Phase phase : {Phase::GAS, Phase::WATER}) {
        if (const auto injNetwork = this->schedule_[this->report_step_].injectionNetwork.get_ptr(phase);
            injNetwork != nullptr)
        {
            do_update(*injNetwork, /* is_injector = */ true);
        }
    }
}

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::
updateNONEProductionGroups()
{
    auto& group_state = this->groupState();
    const auto& prod_group_controls = group_state.get_production_controls();
    if (prod_group_controls.empty()) {
        return;
    }

    const auto targeted = this->collectTargetedProductionGroups_();

    const std::size_t num_gpc = prod_group_controls.size();
    std::vector<std::string> gnames;
    gnames.reserve(num_gpc);
    std::vector<int> production_control_used;
    production_control_used.reserve(num_gpc);

    for (const auto& [name, _] : prod_group_controls) {
        gnames.emplace_back(name);
        const bool is_used = targeted.count(name) > 0;
        production_control_used.emplace_back(is_used ? 1 : 0);
    }

    // Synchronize across all MPI ranks
    if (this->comm_.size() > 1) {
        this->comm_.sum(production_control_used.data(),
                        static_cast<int>(num_gpc));
    }

    const auto& glo = this->schedule_.glo(this->report_step_);

#ifdef RESERVOIR_COUPLING_ENABLED
    // Collect RC master hierarchy groups (master groups + ancestors up to FIELD).
    // These groups actively distribute targets to slave groups and must retain
    // their scheduled production control.
    const auto rc_hierarchy = this->isReservoirCouplingMaster()
        ? this->collectMasterGroupHierarchy_()
        : std::unordered_set<std::string>{};
#endif

    for (std::size_t i = 0; i < num_gpc; ++i) {
        const auto& gname = gnames[i];
        std::optional<ReservoirCoupling::GrupSlav::FilterFlag> master_target_filter;
#ifdef RESERVOIR_COUPLING_ENABLED
        // A slave group with a target from the master has the master's control mode, set in
        // the first time step of the sync step, and the later time steps need it.
        if (this->isReservoirCouplingSlave()
            && this->reservoirCouplingSlave().hasMasterProductionTarget(gname))
        {
            const auto master_cmode = this->reservoirCouplingSlave().masterProductionTarget(gname).second;
            master_target_filter = this->getProductionFilterFlag_(gname, master_cmode);
        }
        // RC master hierarchy groups distribute targets to slaves —
        // do not reset their production control to NONE
        const bool rc_master_hierarchy = rc_hierarchy.count(gname) > 0;
#else
        const bool rc_master_hierarchy = false;
#endif
        // Gas lift optimization requires non-NONE/FLD control mode
        const bool gas_lift_group = glo.active() && glo.has_group(gname);
        if (GroupStateHelpers::keepsProductionControl(/*field_or_none=*/group_state.has_field_or_none_control(gname),
                                                      /*targeted=*/production_control_used[i] > 0,
                                                      /*gas_lift_group=*/gas_lift_group,
                                                      /*rc_master_hierarchy=*/rc_master_hierarchy,
                                                      /*master_target_filter=*/master_target_filter)) {
            continue;
        }
        if (this->comm_.rank() == 0) {
            this->deferredLogger().info(
                "Production group " + gname
                + " has no constraints active, setting control mode to NONE");
        }
        group_state.production_control(gname, Group::ProductionCMode::NONE);
    }
}

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::updateREINForGroups(const Group& group,
                                                          bool sum_rank)
{
    OPM_TIMEFUNCTION();
    const int np = this->numPhases();
    for (const std::string& groupName : group.groups()) {
        const Group& group_tmp = this->schedule_.getGroup(groupName, this->report_step_);
        this->updateREINForGroups(group_tmp, sum_rank);
    }

    std::vector<Scalar> rein(np, 0.0);
    for (int phase = 0; phase < np; ++phase) {
        rein[phase] = this->sumWellPhaseRates(
            /*res_rates=*/false, group, phase, /*injector=*/false, /*network=*/false);
    }

    // Add the gas import rate.  The consumption rate is taken out later, by
    // GroupState::take_gconsump_out_of_rein_rates(), once the rates have been
    // summed over the ranks: it is limited to the production plus import of the
    // group, which only then is known.
    if (sum_rank) {
        const auto& pu = this->phaseUsage();
        if (pu.phaseIsActive(IndexTraits::gasPhaseIdx)) {
            const auto import_rate = this->groupState().gconsump_rates(group.name()).second;
            const auto ig = pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx);
            rein[ig] += import_rate;
        }
    }

    this->groupState().update_injection_rein_rates(group.name(), rein);
}

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::updateReservoirRatesInjectionGroups(const Group& group)
{
    OPM_TIMEFUNCTION();
    for (const std::string& group_name : group.groups()) {
        const Group& group_tmp = this->schedule_.getGroup(group_name, this->report_step_);
        this->updateReservoirRatesInjectionGroups(group_tmp);
    }
    const int np = this->numPhases();
    std::vector<Scalar> resv(np, 0.0);
    for (int phase = 0; phase < np; ++phase) {
        resv[phase] = this->sumWellPhaseRates(
            /*res_rates=*/true, group, phase, /*injector=*/true, /*network=*/false);
    }
    this->groupState().update_injection_reservoir_rates(group.name(), resv);
}

#ifdef RESERVOIR_COUPLING_ENABLED
template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::
updateSlaveGroupCmodesFromMaster()
{
    using FilterFlag = ReservoirCoupling::GrupSlav::FilterFlag;
    auto& slave = this->reservoirCouplingSlave();
    for (std::size_t i = 0; i < slave.numSlaveGroups(); ++i) {
        const auto& gname = slave.slaveGroupIdxToGroupName(i);
        const auto& group = this->schedule_.getGroup(gname, this->report_step_);
        // Production cmode
        bool use_master_cmode = false;
        if (slave.hasMasterProductionTarget(gname)) {
            auto [master_target, master_cmode] = slave.masterProductionTarget(gname);
            auto filter = this->getProductionFilterFlag_(gname, master_cmode);
            if (filter != FilterFlag::SLAV) {
                this->groupState().set_master_production_control(gname, master_cmode);
                use_master_cmode = true;
            }
        }
        if (!use_master_cmode) {
            // The master has no target for the group, or its target is not used,
            // so the group is controlled by its own GCONPROD. A rate type that
            // the group has no target of its own for is then left over from an
            // earlier target from the master: one the master has withdrawn, or one
            // on a rate type with another flag. Give the group back its own control
            // mode.
            const auto cmode = this->groupState().production_control(gname);
            const bool is_rate_mode = cmode != Group::ProductionCMode::NONE
                && cmode != Group::ProductionCMode::FLD;
            if (is_rate_mode && !this->hasOwnProductionTarget_(group, cmode)) {
                this->groupState().production_control(gname, group.prod_cmode());
            }
        }
        // Injection cmode — check each phase
        for (const auto phase : {Phase::WATER, Phase::OIL, Phase::GAS}) {
            if (slave.hasMasterInjectionTarget(gname, phase)
                && this->getInjectionFilterFlag_(gname, phase) != FilterFlag::SLAV)
            {
                auto [master_target, master_cmode] = slave.masterInjectionTarget(gname, phase);
                this->groupState().injection_control(gname, phase, master_cmode);
            }
            else if (this->groupState().has_injection_control(gname, phase)) {
                // As for production: a control mode that the group's own GCONINJE
                // has no control for, and that is not the gas injection mode SALE
                // set for a group with GCONSALE, is left over from an earlier target
                // from the master. Give the group back the control mode of its own
                // GCONINJE.
                const auto cmode = this->groupState().injection_control(gname, phase);
                const bool is_sale_mode = phase == Phase::GAS
                    && cmode == Group::InjectionCMode::SALE
                    && this->schedule_[this->report_step_].gconsale().has(gname);
                const bool is_own_mode = cmode == Group::InjectionCMode::NONE
                    || cmode == Group::InjectionCMode::FLD
                    || is_sale_mode
                    || group.has_control(phase, cmode);
                if (!is_own_mode) {
                    // A group with GCONSALE gets the gas injection mode SALE, as in
                    // setCmodeGroup().
                    const bool has_gconsale = phase == Phase::GAS
                        && this->schedule_[this->report_step_].gconsale().has(gname);
                    const auto own_cmode = has_gconsale ? Group::InjectionCMode::SALE
                        : group.hasInjectionControl(phase)
                            ? group.injectionControls(phase, this->summary_state_).cmode
                            : Group::InjectionCMode::NONE;
                    this->groupState().injection_control(gname, phase, own_cmode);
                }
            }
        }
    }
}
#endif

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::updateState(WellState<Scalar, IndexTraits>& well_state,
                                                  GroupState<Scalar>& group_state)
{
    this->well_state_ = &well_state;
    this->group_state_ = &group_state;
}

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::updateSurfaceRatesInjectionGroups(const Group& group)
{
    OPM_TIMEFUNCTION();
    for (const std::string& group_name : group.groups()) {
        const Group& group_tmp = this->schedule_.getGroup(group_name, this->report_step_);
        this->updateSurfaceRatesInjectionGroups(group_tmp);
    }
    const int np = this->numPhases();
    std::vector<Scalar> rates(np, 0.0);
    for (int phase = 0; phase < np; ++phase) {
        rates[phase] = this->sumWellPhaseRates(
            /*res_rates=*/false,
            group,
            phase,
            /*injector=*/true,
            /*network=*/false);
    }
    this->groupState().update_injection_surface_rates(group.name(), rates);
}

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::updateVREPForGroups(const Group& group)
{
    OPM_TIMEFUNCTION();
    for (const std::string& group_name : group.groups()) {
        const Group& group_tmp = this->schedule_.getGroup(group_name, this->report_step_);
        this->updateVREPForGroups(group_tmp);
    }
    const int np = this->numPhases();
    Scalar resv = 0.0;
    for (int phase = 0; phase < np; ++phase) {
        resv += this->sumWellPhaseRates(
            /*res_rates=*/true, group, phase, /*injector=*/false, /*network=*/false);
    }
    this->groupState().update_injection_vrep_rate(group.name(), resv);
}

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::updateWellRates(const Group& group,
                                                      const WellState<Scalar, IndexTraits>& well_state_nupcol,
                                                      WellState<Scalar, IndexTraits>& well_state) const
{
    OPM_TIMEFUNCTION();
    for (const std::string& group_name : group.groups()) {
        const Group& group_tmp = this->schedule_.getGroup(group_name, this->report_step_);
        this->updateWellRates(group_tmp, well_state_nupcol, well_state);
    }
    const int np = this->numPhases();
    for (const std::string& well_name : group.wells()) {
        std::vector<Scalar> rates(np, 0.0);
        const auto well_index = well_state.index(well_name);
        if (well_index.has_value()) { // the well is found on this node
            const auto& well_tmp = this->schedule_.getWell(well_name, this->report_step_);
            int sign = 1;
            // production wellRates are negative. The users of currentWellRates uses the convention in
            // opm-common that production and injection rates are positive.
            if (!well_tmp.isInjector())
                sign = -1;
            const auto& ws = well_state_nupcol.well(well_index.value());
            for (int phase = 0; phase < np; ++phase) {
                rates[phase] = sign * ws.surface_rates[phase];
            }
        }
        well_state.setCurrentWellRates(well_name, rates);
    }
}

template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::updateWellRatesFromGroupTargetScale(
    const Scalar scale,
    const Group& group,
    bool is_injector,
    WellState<Scalar, IndexTraits>& well_state,
    std::optional<Phase> injection_phase) const
{
    OPM_TIMEFUNCTION();
    for (const std::string& group_name : group.groups()) {
        bool individual_control = false;
        if (is_injector) {
            individual_control = this->hasIndividualInjectionControl_(group_name, injection_phase);
        } else {
            const Group::ProductionCMode& current_group_control
                = this->groupState().production_control(group_name);
            individual_control = (current_group_control != Group::ProductionCMode::FLD
                                  && current_group_control != Group::ProductionCMode::NONE);
        }
        if (!individual_control) {
            const Group& group_tmp = this->schedule_.getGroup(group_name, this->report_step_);
            this->updateWellRatesFromGroupTargetScale(scale, group_tmp, is_injector,
                                                      well_state, injection_phase);
        }
    }

    const int np = this->numPhases();
    for (const std::string& well_name : group.wells()) {
        const auto well_index = well_state.index(well_name);
        if (!well_index.has_value())
            continue;

        auto& ws = well_state.well(well_index.value());
        const auto& well_tmp = this->schedule_.getWell(well_name, this->report_step_);
        if (!scaledByGroupTarget(well_tmp, ws, is_injector, injection_phase))
            continue;

        // For injectors, scale the reservoir rates too: the RESV and VREP
        // injection checks read them.
        for (int phase = 0; phase < np; phase++) {
            ws.surface_rates[phase] *= scale;
            if (is_injector)
                ws.reservoir_rates[phase] *= scale;
        }
    }
}

template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::sumGrupControlledInjectionRates(const Group& group,
                                                                       const Phase injection_phase,
                                                                       const bool res_rates) const
{
    const int phase_pos = this->phaseToActivePhaseIdx(injection_phase);
    if (phase_pos < 0)
        return 0.0;

    // The same subgroups and wells as updateWellRatesFromGroupTargetScale()
    // scales for this phase, weighted as in sumWellPhaseRates().
    Scalar rate = 0.0;
    for (const std::string& group_name : group.groups()) {
        if (this->hasIndividualInjectionControl_(group_name, injection_phase))
            continue;
        const Group& sub_group = this->schedule_.getGroup(group_name, this->report_step_);
        rate += sub_group.getGroupEfficiencyFactor()
            * this->sumGrupControlledInjectionRates(sub_group, injection_phase, res_rates);
    }

    for (const std::string& well_name : group.wells()) {
        const auto well_index = this->wellState().index(well_name);
        if (!well_index.has_value())
            continue;

        const auto& well_ecl = this->schedule_.getWell(well_name, this->report_step_);
        if (!scaledByGroupTarget(well_ecl, this->wellState().well(well_index.value()),
                                 /*is_injector=*/true, std::optional<Phase>(injection_phase)))
            continue;

        rate += this->wellRateContributionToGroup(
            well_name, phase_pos, res_rates, /*is_injector=*/true, /*network=*/false);
    }
    return rate;
}

template <typename Scalar, typename IndexTraits>
bool
GroupStateHelper<Scalar, IndexTraits>::hasIndividualInjectionControl_(
    const std::string& group_name,
    std::optional<Phase> injection_phase) const
{
    for (const Phase phase : {Phase::WATER, Phase::OIL, Phase::GAS}) {
        if (injection_phase.has_value() && phase != *injection_phase) {
            continue;
        }
        const Group::InjectionCMode current_group_control
            = this->groupState().injection_control(group_name, phase);
        if (current_group_control != Group::InjectionCMode::FLD
            && current_group_control != Group::InjectionCMode::NONE) {
            return true;
        }
    }
    return false;
}

template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::wellRateContributionToGroup(const std::string& well_name,
                                                                  const int phase_pos,
                                                                  const bool res_rates,
                                                                  const bool is_injector,
                                                                  const bool network,
                                                                  const WellState<Scalar, IndexTraits>* well_state) const
{
    const auto& wstate = well_state ? *well_state : this->wellState();
    const auto well_index = wstate.index(well_name);
    if (!well_index.has_value())
        return 0.0;

    if (!wstate.wellIsOwned(well_index.value(), well_name)) // Only sum once
    {
        return 0.0;
    }

    const auto& well_ecl = this->schedule_.getWell(well_name, this->report_step_);
    // only count producers or injectors
    if ((well_ecl.isProducer() && is_injector) || (well_ecl.isInjector() && !is_injector))
        return 0.0;

    const auto& ws = wstate.well(well_index.value());
    if (ws.status == Opm::Well::Status::SHUT)
        return 0.0;

    const Scalar factor = well_ecl.getEfficiencyFactor(network)
        * ws.efficiency_scaling_factor;
    const auto& well_rates = res_rates ? ws.reservoir_rates : ws.surface_rates;
    // Production rates are negative in the well state; a group rate sum is a positive
    // magnitude for both directions.
    return is_injector ? factor * well_rates[phase_pos]
                       : -factor * well_rates[phase_pos];
}

template <typename Scalar, typename IndexTraits>
std::pair<std::optional<std::string>, Scalar>
GroupStateHelper<Scalar, IndexTraits>::worstOffendingWell(const Group& group,
                                                          const Group::ProductionCMode& offended_control) const
{
    std::pair<std::optional<std::string>, Scalar> offending_well {std::nullopt, 0.0};
    for (const std::string& child_group : group.groups()) {
        const auto& this_group = this->schedule_.getGroup(child_group, this->report_step_);
        const auto& offending_well_this = this->worstOffendingWell(this_group, offended_control);
        if (offending_well_this.second > offending_well.second) {
            offending_well = offending_well_this;
        }
    }

    for (const std::string& child_well : group.wells()) {

        const auto& well_index = this->wellState().index(child_well);
        Scalar violating_rate = 0.0;
        Scalar prefered_rate = 0.0;
        const auto& pu = this->phase_usage_info_;
        if (well_index.has_value() && this->wellState().wellIsOwned(well_index.value(), child_well)) {
            const auto& ws = this->wellState().well(child_well);
            switch (offended_control) {
            case Group::ProductionCMode::ORAT: {
                const int oil_pos = pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx);
                violating_rate = ws.surface_rates[oil_pos];
                break;
            }
            case Group::ProductionCMode::GRAT: {
                const int gas_pos = pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx);
                violating_rate = ws.surface_rates[gas_pos];
                break;
            }
            case Group::ProductionCMode::WRAT: {
                const int water_pos = pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx);
                violating_rate = ws.surface_rates[water_pos];
                break;
            }
            case Group::ProductionCMode::LRAT: {
                assert(pu.phaseIsActive(IndexTraits::oilPhaseIdx));
                assert(pu.phaseIsActive(IndexTraits::waterPhaseIdx));
                const int oil_pos = pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx);
                const int water_pos = pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx);
                violating_rate = ws.surface_rates[oil_pos] + ws.surface_rates[water_pos];
                break;
            }
            case Group::ProductionCMode::RESV:
                for (int p = 0; p < this->numPhases(); ++p) {
                    violating_rate += ws.reservoir_rates[p];
                }
                break;
            case Group::ProductionCMode::NONE:
                break;
            case Group::ProductionCMode::FLD:
                break;
            case Group::ProductionCMode::PRBL:
                OPM_DEFLOG_THROW(std::runtime_error,
                                 "Group " + group.name() + " GroupProductionCMode PRBL not implemented",
                                 this->deferredLogger());
                break;
            case Group::ProductionCMode::CRAT:
                OPM_DEFLOG_THROW(std::runtime_error,
                                 "Group " + group.name() + " GroupProductionCMode CRAT not implemented",
                                 this->deferredLogger());
                break;
            }
            const auto preferred_phase
                = this->schedule_.getWell(child_well, this->report_step_).getPreferredPhase();
            switch (preferred_phase) {
            case Phase::OIL: {
                const int oil_pos
                    = this->phase_usage_info_.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx);
                prefered_rate = ws.surface_rates[oil_pos];
                break;
            }
            case Phase::GAS: {
                const int gas_pos
                    = this->phase_usage_info_.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx);
                prefered_rate = ws.surface_rates[gas_pos];
                break;
            }
            case Phase::WATER: {
                const int water_pos
                    = this->phase_usage_info_.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx);
                prefered_rate = ws.surface_rates[water_pos];
                break;
            }
            default:
                // No others supported.
                break;
            }
        }
        violating_rate = this->comm_.sum(violating_rate);
        if (violating_rate < 0) { // only check producing wells
            prefered_rate = this->comm_.sum(prefered_rate);
            Scalar fraction = prefered_rate < -1e-16 ? violating_rate / prefered_rate : 1.0;
            if (fraction > offending_well.second) {
                offending_well = {child_well, fraction};
            }
        }
    }
    return offending_well;
}

// ============================================================================
// Private: Input validation helpers
//   Called from: setCmodeGroup()
// ============================================================================

// Called from setCmodeGroup() for the FIELD group.
// - Entry point for top-up phase validation across the group hierarchy.
template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::validateInjectionTopupPhases_(const Group& group) const
{
    this->validateInjectionTopupPhasesRecursive_(group, std::nullopt, "");
}

// Called from validateInjectionTopupPhases_().
// - Walks the group tree and throws if a group has multiple RESV/VREP phases
//   or conflicts with an ancestor's top-up phase on the same path.
template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::validateInjectionTopupPhasesRecursive_(
    const Group& group,
    std::optional<Phase> inherited_topup_phase,
    const std::string& inherited_topup_group) const
{
    std::vector<Phase> group_topup_phases;
    for (const auto& [phase, injection] : group.injectionProperties()) {
        if (hasInjectionTopupControl(injection)) {
            group_topup_phases.push_back(phase);
        }
    }

    if (group_topup_phases.size() > 1) {
        throw std::runtime_error(fmt::format(
            "Invalid GCONINJE top-up phase configuration: group {} defines more than one "
            "top-up phase ({} and {})",
            group.name(),
            phaseName(group_topup_phases[0]),
            phaseName(group_topup_phases[1])));
    }

    const auto group_topup_phase = group.topup_phase();

    auto current_topup_phase = inherited_topup_phase;
    auto current_topup_group = inherited_topup_group;
    if (group_topup_phase.has_value()) {
        const auto phase = group_topup_phase.value();
        if (inherited_topup_phase.has_value() && phase != inherited_topup_phase.value()) {
            throw std::runtime_error(fmt::format(
                "Invalid GCONINJE top-up phase configuration: group {} uses {} top-up, "
                "but ancestor group {} uses {} top-up on the same group path",
                group.name(),
                phaseName(phase),
                inherited_topup_group,
                phaseName(inherited_topup_phase.value())));
        }

        current_topup_phase = phase;
        current_topup_group = group.name();
    }

    for (const auto& child_group_name : group.groups()) {
        this->validateInjectionTopupPhasesRecursive_(
            this->schedule_.getGroup(child_group_name, this->report_step_),
            current_topup_phase,
            current_topup_group);
    }
}

// ============================================================================
// Private: Constraint checking helpers
//   Called from: checkGroupConstraintsInj(), checkGroupConstraintsProd(),
//               checkGroupProductionConstraints()
//   Also from:  getAutoChokeGroupProductionTargetRate(),
//               getWellGroupTargetInjector(), getWellGroupTargetProducer(),
//               updateNONEProductionGroups()
// ============================================================================

// Called from checkGroupConstraintsInj(), checkGroupConstraintsProd(), checkGroupProductionConstraints(),
//     getAutoChokeGroupProductionTargetRate(), getWellGroupTargetInjector(), getWellGroupTargetProducer().
// - Computes the guide rate distributed fraction of a higher level group target.
template <typename Scalar, typename IndexTraits>
template <typename ReductionLambda, typename FractionLambda>
Scalar
GroupStateHelper<Scalar, IndexTraits>::applyReductionsAndFractions_(const std::vector<std::string>& chain,
                                                                    const Scalar orig_target,
                                                                    const Scalar current_rate_available,
                                                                    const std::size_t local_reduction_level,
                                                                    const bool is_production_group,
                                                                    const Phase injection_phase,
                                                                    ReductionLambda&& local_reduction_lambda,
                                                                    FractionLambda&& local_fraction_lambda,
                                                                    const bool do_addback) const
{
    // Compute portion of target corresponding to current_rate_available.
    // The chain is ordered [control_group (top), ..., bottom_group].
    // num_ancestors excludes the bottom group itself. For the bottom group, the always_included_child argument
    //   (encapsulated into the local_fraction_lambda) to FractionCalculator::localFraction() is used to calculate
    // the correct guide rate sum for a group under individual control.
    const std::size_t num_ancestors = chain.size() - 1;
    Scalar target = orig_target;
    for (std::size_t ii = 0; ii < num_ancestors; ++ii) {
        // Check if this level has a guide rate (or is the top level)
        const bool has_guide_rate = is_production_group
            ? this->guide_rate_.has(chain[ii])
            : this->guide_rate_.has(chain[ii], injection_phase);
        if ((ii == 0) || has_guide_rate) {
            // Apply local reductions only at the control level (top)
            // and for levels where we have a specified group guide rate.
            if (local_reduction_level >= ii) {
                target -= local_reduction_lambda(chain[ii]);
            }
            // Add the bottom group's rate back at the level where it is included
            // in the local reduction (if add-back is requested).
            if (do_addback && local_reduction_level == ii) {
                const Scalar addback_efficiency
                    = this->computeAddbackEfficiency_(chain, local_reduction_level);
                target += current_rate_available * addback_efficiency;
            }
        }
        // Apply guide rate fraction to get portion for next level
        target *= local_fraction_lambda(chain[ii + 1]);
    }
    return target;
}

// Called from updateNONEProductionGroups().
// - Scans all wells on this rank and collects the names of groups that are
//   actively targeted by at least one open producer with GRUP control.
template <typename Scalar, typename IndexTraits>
std::unordered_set<std::string>
GroupStateHelper<Scalar, IndexTraits>::
collectTargetedProductionGroups_() const
{
    std::unordered_set<std::string> targeted;
    const auto& well_state = this->wellState();
    targeted.reserve(well_state.size());
    for (std::size_t w = 0; w < well_state.size(); ++w) {
        const auto& ws = well_state.well(w);
        if (ws.producer
            && ws.production_cmode == WellProducerCMode::GRUP
            && ws.status == Well::Status::OPEN)
        {
            if (ws.group_target.has_value()) {
                targeted.insert(ws.group_target->group_name);
            } else {
                OPM_DEFLOG_THROW(std::runtime_error,
                    fmt::format("Well {} is on GRUP control but has no "
                                "group target assigned.", ws.name),
                    this->deferredLogger());
            }
        }
    }
    return targeted;
}

// Called from checkGroupProductionConstraints() which is called during well model assemble to check
// if the group's individual control should be updated.
template<typename Scalar, typename IndexTraits>
std::pair<Group::ProductionCMode, Scalar>
GroupStateHelper<Scalar, IndexTraits>::
checkProductionRateConstraint_(const Group& group,
                                Group::ProductionCMode cmode,
                                Group::ProductionCMode currentControl,
                                Scalar target,
                                Scalar current_rate) const
{
    if (!group.has_control(cmode)) {
        return {Group::ProductionCMode::NONE, Scalar(1.0)};
    }
    if (currentControl == cmode) {
        return {Group::ProductionCMode::NONE, Scalar(1.0)};
    }
    if (target < current_rate) {
        Scalar scale = 1.0;
        if (current_rate > 1e-12)
            scale = target / current_rate;
        return {cmode, scale};
    }
    return {Group::ProductionCMode::NONE, Scalar(1.0)};
}

// Called from applyReductionsAndFractions_() to compute the addback efficiency factor.
template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::computeAddbackEfficiency_(const std::vector<std::string>& chain,
                                                                 const std::size_t local_reduction_level) const
{
    // Compute partial efficiency factor from local_reduction_level down to the entity.
    // Chain is ordered [control_group, ..., local_reduction_level, ..., entity].
    // We multiply efficiency factors from index (local_reduction_level + 1) to the entity.
    // Note: The entity at chain[num_ancestors] may be a well or a group.
    // Both wells (WEFAC) and groups (GEFAC) have efficiency factors that must be included,
    // since the local_reduction rates include these efficiency factors.
    const std::size_t num_ancestors = chain.size() - 1;
    Scalar efficiency = 1.0;
    for (std::size_t jj = local_reduction_level + 1; jj <= num_ancestors; ++jj) {
        const std::string& name = chain[jj];
        if (this->schedule_.hasGroup(name, this->report_step_)) {
            const auto& grp = this->schedule_.getGroup(name, this->report_step_);
            efficiency *= grp.getGroupEfficiencyFactor();
        } else if (this->schedule_.hasWell(name, this->report_step_)) {
            const auto& well = this->schedule_.getWell(name, this->report_step_);
            efficiency *= well.getEfficiencyFactor()
                * this->wellState()[name].efficiency_scaling_factor;
        }
    }
    return efficiency;
}

// Called from the same public methods as applyReductionsAndFractions_().
// - Finds the deepest group level with both a guide rate and group-controlled wells.
// - This is the level where the bottom group's reduction rate must be added back to the target
//   when it is about to switch from individual control to higher level group control.
template <typename Scalar, typename IndexTraits>
std::size_t
GroupStateHelper<Scalar, IndexTraits>::getLocalReductionLevel_(const std::vector<std::string>& chain,
                                                               const bool is_production_group,
                                                               const Phase injection_phase) const
{
    // The local reduction level is the deepest level in the chain (starting from level 1)
    // where a group has both a guide rate and group-controlled wells (GCW > 0).
    // Level 0 is the top controlling group, so we start from level 1.
    const std::size_t num_ancestors = chain.size() - 1;
    std::size_t local_reduction_level = 0;
    for (std::size_t ii = 1; ii < num_ancestors; ++ii) {
        const int num_gr_ctrl = this->groupControlledWells(chain[ii],
                                                           /*always_included_child=*/"",
                                                           is_production_group,
                                                           injection_phase);
        const bool has_guide_rate = is_production_group
            ? this->guide_rate_.has(chain[ii])
            : this->guide_rate_.has(chain[ii], injection_phase);
        if (has_guide_rate && num_gr_ctrl > 0) {
            local_reduction_level = ii;
        }
    }
    return local_reduction_level;
}

// ============================================================================
// Private: Injection & production target helpers
//   Called from: getInjectionGroupTarget(), getProductionGroupTarget(),
//               getProductionGroupTargetForMode(),
//               checkGroupProductionConstraints()
// ============================================================================

// Called from getInjectionGroupTarget().
// - Returns the injection target rate for a given injection control mode (RATE, RESV, REIN, VREP, SALE).
// - This is needed when distributing a higher level group's target to a subordinate group/well, or
//   when sending a master group's target to a slave group.
template<typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
getInjectionGroupTargetForMode_(
    const Group& group,
    const Phase& injection_phase,
    const std::vector<Scalar>& resv_coeff,
    const Group::InjectionCMode cmode) const
{
    const int pos = this->phaseToActivePhaseIdx(injection_phase);
    bool use_gpmaint = group.has_gpmaint_control(injection_phase, cmode)
                                && this->groupState().has_gpmaint_target(group.name());

    // A group whose injection is controlled by GPMAINT alone has no GCONINJE
    // record for the phase, and hence no injection controls to read.  Fetch
    // them only in the branches that actually use them.
    auto injectionControls = [this, &group, &injection_phase]()
    {
        if (! group.hasInjectionControl(injection_phase)) {
            auto phase = std::ostringstream{};
            phase << injection_phase;

            OPM_DEFLOG_THROW(std::runtime_error,
                             fmt::format("Group {} has no injection control "
                                         "for phase {}", group.name(),
                                         phase.str()),
                             this->deferredLogger());
        }

        return group.injectionControls(injection_phase, this->summary_state_);
    };

    switch (cmode) {
    case Group::InjectionCMode::RATE:
        if (use_gpmaint) {
            return this->groupState().gpmaint_target(group.name());
        }
        return injectionControls().surface_max_rate;
    case Group::InjectionCMode::RESV: {
        // GPMAINT targets (WINJ/GINJ/OINJ) are already per-phase RESV rates,
        // so no other-phase subtraction is needed.
        if (use_gpmaint)
            return this->groupState().gpmaint_target(group.name()) / resv_coeff[pos];

        // GCONINJE RESV (Item 5) is a total group reservoir volume target;
        // subtract other phases' reservoir injection to get this phase's share.
        const std::vector<Scalar>& group_injection_reservoir_rates =
            this->groupState().injection_reservoir_rates(group.name());
        return this->subtractOtherPhaseResvInjection_(
            injection_phase, injectionControls().resv_max_rate,
            group_injection_reservoir_rates) / resv_coeff[pos];
    }
    case Group::InjectionCMode::REIN: {
        const auto ctrl = injectionControls();
        Scalar production_rate = this->groupState().injection_rein_rates(ctrl.reinj_group)[pos];
        return ctrl.target_reinj_fraction * production_rate;
    }
    case Group::InjectionCMode::VREP: {
        const auto ctrl = injectionControls();
        const std::vector<Scalar>& group_injection_reservoir_rates =
            this->groupState().injection_reservoir_rates(group.name());
        Scalar voidage_rate = this->groupState().injection_vrep_rate(ctrl.voidage_group)
            * ctrl.target_void_fraction;
        return this->subtractOtherPhaseResvInjection_(
            injection_phase, voidage_rate, group_injection_reservoir_rates) / resv_coeff[pos];
    }
    case Group::InjectionCMode::SALE: {
        assert(pos == this->phaseUsage().canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx) );
        return this->getSalesInjectionTarget(group);
    }
    default:
        OPM_DEFLOG_THROW(std::logic_error,
                         fmt::format("Invalid Group::InjectionCMode in getInjectionGroupTargetForMode_ for {} cmode: {}",
                                     group.name(),
                                     Group::InjectionCMode2String(cmode)),
                         this->deferredLogger());
        return 0.0;
    }
}

// Called from checkGroupProductionConstraints().
// - Returns the production constraint target for a given control mode, applying master limits
//   for reservoir coupling slave groups if applicable.
// - This is used to check if a group's constraint is broken by the current group's production rates.
template<typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
getProductionConstraintTarget_(const Group& group,
                                Group::ProductionCMode cmode,
                                const Group::ProductionControls& controls) const
{
    Scalar target = 0.0;
    switch (cmode) {
    case Group::ProductionCMode::ORAT: target = controls.oil_target; break;
    case Group::ProductionCMode::WRAT: target = controls.water_target; break;
    case Group::ProductionCMode::GRAT: target = controls.gas_target; break;
    case Group::ProductionCMode::LRAT: target = controls.liquid_target; break;
    case Group::ProductionCMode::RESV: {
        if (group.has_gpmaint_control(Group::ProductionCMode::RESV))
            target = this->groupState().gpmaint_target(group.name());
        else
            target = controls.resv_target;
        break;
    }
    default: return 0.0;
    }
#ifdef RESERVOIR_COUPLING_ENABLED
    if (this->isReservoirCouplingSlave()
        && this->isReservoirCouplingSlaveGroup(group))
    {
        target = this->getEffectiveProductionLimit_(group.name(), cmode, target);
    }
#endif
    return target;
}

// Called from getProductionGroupTarget() and getProductionGroupTargetForMode() (public overload).
// - Returns the production target for a given control mode (ORAT, WRAT, GRAT, LRAT, RESV).
// - This is needed when distributing a higher level group's target to a subordinate group/well, or
//   when sending a master group's target to a slave group.
template<typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
getProductionGroupTargetForMode_(const Group& group,
                                 const Group::ProductionCMode cmode) const
{
    Group::ProductionControls ctrl = group.productionControls(this->summary_state_);
    switch (cmode) {
    case Group::ProductionCMode::ORAT:
        return ctrl.oil_target;
    case Group::ProductionCMode::WRAT:
        return ctrl.water_target;
    case Group::ProductionCMode::GRAT:
    {
        Scalar grat_target_from_sales = 0.0;
        if (this->groupState().has_grat_sales_target(group.name())) {
            grat_target_from_sales = this->groupState().grat_sales_target(group.name());
        }
        // gas target may have been adjusted by GCONSALE
        if (grat_target_from_sales > 0)
            return grat_target_from_sales;

        return ctrl.gas_target;
    }
    case Group::ProductionCMode::LRAT:
        return ctrl.liquid_target;
    case Group::ProductionCMode::RESV:
    {
        bool use_gpmaint = group.has_gpmaint_control(cmode);
        if (use_gpmaint && this->groupState().has_gpmaint_target(group.name()))
            return this->groupState().gpmaint_target(group.name());

        return ctrl.resv_target;
    }
    default:
        OPM_DEFLOG_THROW(std::logic_error,
                         fmt::format("Invalid Group::ProductionCMode in "
                                     "getProductionGroupTargetForMode_ for {} cmode: {}",
                                     group.name(),
                                     Group::ProductionCMode2String(cmode)),
                         this->deferredLogger());
        return 0.0;
    }
}

// Called from getInjectionGroupTargetForMode_() for RESV and VREP control modes.
// - Subtracts other-phase reservoir injection rates from the base reservoir rate target,
//   so that only the injection phase's share of the total reservoir volume remains.
template<typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
subtractOtherPhaseResvInjection_(
    const Phase injection_phase,
    Scalar base_reservoir_rate,
    const std::vector<Scalar>& group_injection_reservoir_rates) const
{
    const auto& pu = this->phaseUsage();
    if (injection_phase != Phase::WATER && pu.phaseIsActive(IndexTraits::waterPhaseIdx)) {
        base_reservoir_rate -= group_injection_reservoir_rates[
            pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx)];
    }
    if (injection_phase != Phase::OIL && pu.phaseIsActive(IndexTraits::oilPhaseIdx)) {
        base_reservoir_rate -= group_injection_reservoir_rates[
            pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx)];
    }
    if (injection_phase != Phase::GAS && pu.phaseIsActive(IndexTraits::gasPhaseIdx)) {
        base_reservoir_rate -= group_injection_reservoir_rates[
            pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx)];
    }
    return base_reservoir_rate;
}

template <typename Scalar, typename IndexTraits>
template <class WellValue, class MasterValue>
Scalar
GroupStateHelper<Scalar, IndexTraits>::sumOverGasLiftWells_(const Group& group,
                                                           const bool network,
                                                           const WellValue& value,
                                                           const MasterValue& master_value) const
{
    if (this->isReservoirCouplingMasterGroup(group)) {
        // Only obtain the slave's value once (on rank 0); see sumWellPhaseRates()
        return this->isRank0() ? master_value(group) : Scalar{0};
    }
    Scalar rate = 0.0;
    for (const std::string& group_name : group.groups()) {
        const auto& group_tmp = this->schedule_.getGroup(group_name, this->report_step_);
        rate += group_tmp.getGroupEfficiencyFactor(network)
            * this->sumOverGasLiftWells_(group_tmp, network, value, master_value);
    }

    const auto& sched_state = this->schedule_[this->report_step_];
    for (const std::string& well_name : group.wells()) {
        const auto well_index = this->wellState().index(well_name);
        if (!well_index.has_value()
            || !this->wellState().wellIsOwned(well_index.value(), well_name))
        {
            continue;
        }
        const auto& well_ecl = this->schedule_.getWell(well_name, this->report_step_);
        const auto& ws = this->wellState().well(well_index.value());
        // A stopped well keeps its ALQ.  The lift gas of the network is that of the open wells,
        // as in NetworkPressureComputation; GGLIR counts all wells that are not shut.
        if (!well_ecl.isProducer()
            || (network ? ws.status != Well::Status::OPEN : ws.status == Well::Status::SHUT))
        {
            continue;
        }
        const int vfp_table = well_ecl.productionControls(this->summary_state_).vfp_table_number;
        if (sched_state.vfpprod.has(vfp_table)
            && sched_state.vfpprod(vfp_table).getALQType() != VFPProdTable::ALQ_TYPE::ALQ_GRAT)
        {
            continue;
        }
        rate += well_ecl.getEfficiencyFactor(network) * ws.efficiency_scaling_factor
            * value(well_ecl, ws);
    }
    return rate;
}

// Called from checkGroupProductionConstraints().
// - Sums the well surface or reservoir rates for the group for the given production control mode.
// - This is used to check if a group's constraint is broken by the current group's production rates.
template<typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
sumProductionRateForControlMode_(const Group& group,
                    Group::ProductionCMode cmode) const
{
    const auto& pu = this->phaseUsage();
    Scalar rate = 0.0;
    switch (cmode) {
    case Group::ProductionCMode::ORAT:
        rate = this->sumWellSurfaceRates(group,
            pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx), /*injector=*/false);
        break;
    case Group::ProductionCMode::WRAT:
        rate = this->sumWellSurfaceRates(group,
            pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx), /*injector=*/false);
        break;
    case Group::ProductionCMode::GRAT:
        rate = this->sumWellSurfaceRates(group,
            pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx), /*injector=*/false);
        break;
    case Group::ProductionCMode::LRAT:
        rate = this->sumWellSurfaceRates(group,
            pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx), /*injector=*/false);
        rate += this->sumWellSurfaceRates(group,
            pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx), /*injector=*/false);
        break;
    case Group::ProductionCMode::RESV:
        rate = this->sumWellResRates(group,
            pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx), /*injector=*/false);
        rate += this->sumWellResRates(group,
            pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx), /*injector=*/false);
        rate += this->sumWellResRates(group,
            pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx), /*injector=*/false);
        break;
    default:
        break;
    }
    return this->comm().sum(rate);
}

// ============================================================================
// Private: Guide rate & hierarchy navigation helpers
//   Called from: getProductionGroupRateVector(), getWellRateVector(),
//               isAutoChokeGroupUnderperforming_()
// ============================================================================

// Called from isAutoChokeGroupUnderperforming_().
// - Walks up the group hierarchy to find the nearest ancestor with individual control.
template <typename Scalar, typename IndexTraits>
std::string
GroupStateHelper<Scalar, IndexTraits>::controlGroup_(const Group& group) const
{
    const Group::ProductionCMode& currentGroupControl = this->groupState().production_control(group.name());

    if (currentGroupControl == Group::ProductionCMode::FLD
        || currentGroupControl == Group::ProductionCMode::NONE) {
        const auto& parent_name = group.control_group();
        if (parent_name) {
            const auto& parent = this->schedule_.getGroup(parent_name.value(), this->report_step_);
            return this->controlGroup_(parent);
        }
    }

    return group.name();
}

// Called from getProductionGroupRateVector() and getWellRateVector().
// - Converts a phase-indexed rate vector into a GuideRate::RateVector (oil, gas, water).
template <class Scalar, typename IndexTraits>
Opm::GuideRate::RateVector
GroupStateHelper<Scalar, IndexTraits>::getGuideRateVector_(const std::vector<Scalar>& rates) const
{
    const auto& pu = this->phase_usage_info_;
    Scalar oilRate = 0.0;
    if (pu.phaseIsActive(IndexTraits::oilPhaseIdx)) {
        oilRate = rates[pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx)];
    }

    Scalar gasRate = 0.0;
    if (pu.phaseIsActive(IndexTraits::gasPhaseIdx)) {
        gasRate = rates[pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx)];
    }

    Scalar waterRate = 0.0;
    if (pu.phaseIsActive(IndexTraits::waterPhaseIdx)) {
        waterRate = rates[pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx)];
    }

    return {oilRate, gasRate, waterRate};
}

// Called from checkGroupConstraintsInj() and checkGroupConstraintsProd().
// - Checks whether 'bottom' (well or group) is a descendant of 'top' in the group hierarchy.
template <typename Scalar, typename IndexTraits>
bool
GroupStateHelper<Scalar, IndexTraits>::isInGroupChainTopBot_(const std::string& bottom,
                                                            const std::string& top) const
{
    // Get initial parent, 'bottom' can be a well or a group.
    std::string parent;
    if (this->schedule_.hasWell(bottom, this->report_step_)) {
        parent = this->schedule_.getWell(bottom, this->report_step_).groupName();
    } else {
        parent = this->schedule_.getGroup(bottom, this->report_step_).parent();
    }

    while (parent != top) {
        parent = this->schedule_.getGroup(parent, this->report_step_).parent();
        if (parent == top) {
            return true;
        } else if (parent == "FIELD") {
            return false;
        }
    }
    return true;
}

// ============================================================================
// Private: Reservoir coupling helpers
//   Called from: getInjectionGroupTarget(), getProductionConstraintTarget_(),
//               sumWellPhaseRates(), updateNONEProductionGroups(),
//               updateGroupControlledWellsRecursive_()
// ============================================================================

#ifdef RESERVOIR_COUPLING_ENABLED

// Called from getReservoirCouplingMasterGroupRate_().
// - Maps an active phase index to the corresponding ReservoirCoupling::Phase enum.
template <typename Scalar, typename IndexTraits>
ReservoirCoupling::Phase
GroupStateHelper<Scalar, IndexTraits>::
activePhaseIdxToRescoupPhase_(int phase_pos) const
{
    const auto& pu = this->phase_usage_info_;
    // Map active phase index back to canonical phase, then to ReservoirCoupling::Phase
    if (pu.phaseIsActive(IndexTraits::oilPhaseIdx) &&
        phase_pos == pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx)) {
        return ReservoirCoupling::Phase::Oil;
    }
    if (pu.phaseIsActive(IndexTraits::gasPhaseIdx) &&
        phase_pos == pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx)) {
        return ReservoirCoupling::Phase::Gas;
    }
    if (pu.phaseIsActive(IndexTraits::waterPhaseIdx) &&
        phase_pos == pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx)) {
        return ReservoirCoupling::Phase::Water;
    }
    OPM_DEFLOG_THROW(std::logic_error,
                     "Invalid phase_pos in activePhaseIdxToRescoupPhase",
                     this->deferredLogger());
    return ReservoirCoupling::Phase::Oil; // just to avoid warning
}

// Called from updateNONEProductionGroups().
// - Collects master groups (from GRUPMAST) and all their ancestors up to FIELD.
// - These groups participate in the guide-rate distribution hierarchy and must
//   retain their scheduled production control.
// TODO: To determine if a master group's constraint is truly active would require the slave
//    to communicate back its well activity status to the master, this would require additional
//    MPI communication.
template <typename Scalar, typename IndexTraits>
std::unordered_set<std::string>
GroupStateHelper<Scalar, IndexTraits>::
collectMasterGroupHierarchy_() const
{
    std::unordered_set<std::string> hierarchy_groups;
    const auto& rescoup_master = this->reservoirCouplingMaster();
    const auto num_slaves = rescoup_master.numSlaves();
    for (std::size_t slave_idx = 0; slave_idx < num_slaves; ++slave_idx) {
        const auto& master_groups =
            rescoup_master.getMasterGroupNamesForSlave(slave_idx);
        for (const auto& mgname : master_groups) {
            // Walk from master group up to FIELD
            auto gname = mgname;
            while (true) {
                hierarchy_groups.insert(gname);
                const auto& group = this->schedule_.getGroup(
                    gname, this->report_step_);
                if (group.is_field()) {
                    break;
                }
                gname = group.parent();
            }
        }
    }
    return hierarchy_groups;
}

// Called from getProductionConstraintTarget_().
// - Returns the effective production limit for a slave group, considering master-imposed limits
//   and the GRUPSLAV filter flag (MAST, BOTH, or SLAV).
template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
getEffectiveProductionLimit_(
    const std::string& gname,
    Group::ProductionCMode rate_type,
    Scalar slave_local_target) const
{
    auto& slave = this->reservoirCouplingSlave();
    if (!slave.hasMasterProductionLimits(gname)) {
        return slave_local_target;
    }
    const auto& limits = slave.masterProductionLimits(gname);
    Scalar master_limit = -1;
    switch (rate_type) {
    case Group::ProductionCMode::ORAT: master_limit = limits.oil_limit; break;
    case Group::ProductionCMode::WRAT: master_limit = limits.water_limit; break;
    case Group::ProductionCMode::GRAT: master_limit = limits.gas_limit; break;
    case Group::ProductionCMode::LRAT: master_limit = limits.liquid_limit; break;
    case Group::ProductionCMode::RESV: master_limit = limits.resv_limit; break;
    default: return slave_local_target;
    }
    if (master_limit < 0) {
        return slave_local_target;  // no master limit for this rate type
    }
    auto filter = this->getProductionFilterFlag_(gname, rate_type);
    using FilterFlag = ReservoirCoupling::GrupSlav::FilterFlag;
    if (filter == FilterFlag::MAST) {
        return master_limit;
    }
    if (filter == FilterFlag::BOTH) {
        return std::min(master_limit, slave_local_target);
    }
    // FilterFlag::SLAV
    return slave_local_target;
}

// Called from getInjectionGroupTarget().
// - Returns the GRUPSLAV injection filter flag for a slave group and phase.
template <typename Scalar, typename IndexTraits>
ReservoirCoupling::GrupSlav::FilterFlag
GroupStateHelper<Scalar, IndexTraits>::
getInjectionFilterFlag_(const std::string& group_name,
                        const Phase injection_phase) const
{
    const auto& rescoup_info = this->schedule_[this->report_step_].rescoup();
    if (!rescoup_info.hasGrupSlav(group_name)) {
        return ReservoirCoupling::GrupSlav::FilterFlag::MAST;
    }
    const auto& grup_slav = rescoup_info.grupSlav(group_name);
    switch (injection_phase) {
    case Phase::OIL:
        return grup_slav.oilInjFlag();
    case Phase::WATER:
        return grup_slav.waterInjFlag();
    case Phase::GAS:
        return grup_slav.gasInjFlag();
    default:
        return ReservoirCoupling::GrupSlav::FilterFlag::MAST;
    }
}

// Called from updateGroupControlledWellsRecursive_().
// - Returns the effective GCW (group controlled wells) for a master group.
template <typename Scalar, typename IndexTraits>
int
GroupStateHelper<Scalar, IndexTraits>::getMasterGroupEffectiveGCW_(const std::string& group_name,
                                                                   bool is_production_group,
                                                                   const Phase injection_phase) const
{
    const auto& group = this->schedule_.getGroup(group_name, this->report_step_);
    int num_wells = 0;
    // NOTE: If "group" is a reservoir coupling master group, it should have no child groups or wells.
    //   During master group constraint calculation, a master group that is available for
    //   higher-level control is excluded from guide rate distribution through its effective GCW,
    //   and one that is not is put on individual control, see
    //   RescoupConstraintsCalculator::calculateMasterGroupConstraintsAndSendToSlaves().
    if (is_production_group) {
        if (group.productionGroupControlAvailable()) {
            // Either [individual control AND GCONPROD item 8 RESPOND_TO_PARENT
            // = YES], OR a plain FLD/NONE group: the group participates in the
            // parent's guide-rate distribution.  Its GCW is decoupled from the
            // production control mode and read from the rescoup master, which
            // sets it to 1 when participating and 0 when none of its slave
            // producers are under group control or it belongs to an inactive
            // slave.  See
            // RescoupConstraintsCalculator::calculateMasterGroupConstraintsAndSendToSlaves().
            num_wells = this->reservoirCouplingMaster().effectiveGCW(group_name);
        } else {
            if (groupState().has_field_or_none_control(group_name)) {
                // A group with GCONPROD item 8 RESPOND_TO_PARENT = NO but still on FLD/NONE control
                // is an error, throw an exception.
                OPM_DEFLOG_THROW(std::logic_error,
                                 "Group with GCONPROD item 8 RESPOND_TO_PARENT = NO but still on FLD/NONE control",
                                 this->deferredLogger());
            }
            // Individual control with RESPOND_TO_PARENT = NO: not available
            // for higher-level control, so it is excluded from guide-rate distribution (GCW=0).
            num_wells = 0;
        }
    } else {
        if (this->isMasterGroupEligibleForInjectionGuideRate(group_name, injection_phase)) {
            // As for production: the group participates in the parent's injection
            // guide-rate distribution for this phase whatever its injection control
            // mode, and its weight is read from the rescoup master -- 1 when
            // participating, 0 when none of its slave injectors are under group
            // control for the phase or it belongs to an inactive slave.  See
            // RescoupConstraintsCalculator::excludeAndRedistributeInjectionTargets_().
            num_wells = this->reservoirCouplingMaster().effectiveInjectionGCW(
                group_name, injection_phase);
        } else {
            num_wells = 1;
        }
    }
    return num_wells;
}

// Called from getEffectiveProductionLimit_().
// - Returns the GRUPSLAV production filter flag for a slave group and control mode.
template <typename Scalar, typename IndexTraits>
ReservoirCoupling::GrupSlav::FilterFlag
GroupStateHelper<Scalar, IndexTraits>::
getProductionFilterFlag_(const std::string& group_name,
                         const Group::ProductionCMode cmode) const
{
    const auto& rescoup_info = this->schedule_[this->report_step_].rescoup();
    if (!rescoup_info.hasGrupSlav(group_name)) {
        return ReservoirCoupling::GrupSlav::FilterFlag::MAST;
    }
    const auto& grup_slav = rescoup_info.grupSlav(group_name);
    switch (cmode) {
    case Group::ProductionCMode::ORAT:
        return grup_slav.oilProdFlag();
    case Group::ProductionCMode::WRAT:
    case Group::ProductionCMode::LRAT:
        return grup_slav.liquidProdFlag();
    case Group::ProductionCMode::GRAT:
        return grup_slav.gasProdFlag();
    case Group::ProductionCMode::RESV:
        return grup_slav.fluidVolumeProdFlag();
    default:
        return ReservoirCoupling::GrupSlav::FilterFlag::MAST;
    }
}

// Called from sumWellPhaseRates().
// - Returns the rate of a reservoir coupling master group as communicated from the corresponding slave group.
template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
getReservoirCouplingMasterGroupRate_(const Group& group,
                                     const int phase_pos,
                                     const ReservoirCoupling::RateKind kind) const
{
    if (this->isReservoirCouplingMaster()) {
        ReservoirCoupling::Phase rescoup_phase = this->activePhaseIdxToRescoupPhase_(phase_pos);
        return this->reservoirCouplingMaster().getMasterGroupRate(group.name(), rescoup_phase, kind);
    }
    else {
        return 0.0;
    }
}

// Called from getProductionGroupTarget() and updateSlaveGroupCmodesFromMaster(), for a
// reservoir coupling slave only.
// - Returns whether a slave group has a production target of its own for the rate type.
template <typename Scalar, typename IndexTraits>
bool
GroupStateHelper<Scalar, IndexTraits>::
hasOwnProductionTarget_(const Group& group, const Group::ProductionCMode cmode) const
{
    if (group.has_control(cmode)) {
        return true;
    }
    // GCONSALE can put a group on GRAT with a sales target, without a gas limit
    // in GCONPROD, see BlackoilWellModelGeneric::checkGconsaleLimits().
    return cmode == Group::ProductionCMode::GRAT
        && this->groupState().has_grat_sales_target(group.name())
        && this->groupState().grat_sales_target(group.name()) > 0;
}
#endif // RESERVOIR_COUPLING_ENABLED

// ============================================================================
// Private: Satellite group rate helpers
//   Called from: sumWellPhaseRates() (via getSatelliteRate_)
// ============================================================================

// Called from sumWellPhaseRates().
// - Returns the satellite-reported rate for a satellite group (GSATPROD/GSATINJE).
template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::getSatelliteRate_(const Group& group,
                                                               const int phase_pos,
                                                               const bool res_rates,
                                                               const bool is_injector) const
{
    // Only obtain satellite rates once (on rank 0)
    assert(this->isRank0() && this->isSatelliteGroup_(group));
    Scalar rate = 0.0;
    if (is_injector) {
        return this->satelliteInjectionRate_(this->schedule_[this->report_step_], group, phase_pos, res_rates);
    } else {
        const auto rate_comp = this->selectRateComponent_(phase_pos);
        if (rate_comp.has_value()) {
            return this->satelliteProductionRate_(this->schedule_[this->report_step_], group, *rate_comp, res_rates);
        }
    }
    return rate;
}

// Called from getSatelliteRate_().
// - Returns true if the group has satellite production or injection data (GSATPROD/GSATINJE).
template <typename Scalar, typename IndexTraits>
bool
GroupStateHelper<Scalar, IndexTraits>::isSatelliteGroup_(const Group& group) const
{
    return group.hasSatelliteProduction() || group.hasSatelliteInjection();
}

template <typename Scalar, typename IndexTraits>
bool
GroupStateHelper<Scalar, IndexTraits>::hasProductionGuideRateBelow_(const Group& group) const
{
    const auto has_guide_rate = [this](const std::string& name) { return this->guide_rate_.has(name); };
    return std::ranges::any_of(group.wells(), has_guide_rate)
        || std::ranges::any_of(group.groups(), [this, &has_guide_rate](const std::string& name) {
               return has_guide_rate(name)
                   || this->hasProductionGuideRateBelow_(this->schedule_.getGroup(name, this->report_step_));
           });
}

// Called from getSatelliteRate_().
// - Returns the satellite injection rate for the given phase from GSATINJE data.
template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::satelliteInjectionRate_(const ScheduleState& sched,
                                                              const Group& group,
                                                              const int phase_pos,
                                                              bool res_rates) const
{
    Scalar rate = 0.0;
    const auto& pu = this->phase_usage_info_;
    if (group.hasSatelliteInjection()) {
        std::optional<Phase> ph;
        for (const auto& [bo_phase, phase] : std::array {std::pair(IndexTraits::waterPhaseIdx, Phase::WATER),
                                                         std::pair(IndexTraits::oilPhaseIdx, Phase::OIL),
                                                         std::pair(IndexTraits::gasPhaseIdx, Phase::GAS)}) {
            if (pu.phaseIsActive(bo_phase) && (pu.canonicalToActivePhaseIdx(bo_phase) == phase_pos)) {
                ph = phase;
            }
        }
        if (ph.has_value()) {
            const auto& satellite_inj = sched.satelliteInjection(group.name());
            const auto& rate_ix = satellite_inj.rateIndex(ph.value());
            if (rate_ix.has_value()) {
                const auto& satrates = satellite_inj[*rate_ix];
                if (!res_rates) { // surface rates
                    if (const auto& qs = satrates.surface(); qs.has_value()) {
                        rate = *qs;
                    }
                    // We don't support reservoir rates for satellite injection groups
                }
            }
        }
    }
    return rate;
}

// Called from getSatelliteRate_().
// - Returns the satellite production rate for the given rate component from GSATPROD data.
template <typename Scalar, typename IndexTraits>
Scalar
GroupStateHelper<Scalar, IndexTraits>::
satelliteProductionRate_(const ScheduleState& sched,
                         const Group&         group,
                         const GSatProd::Rate rate_comp,
                         const bool           res_rates) const
{
    if (res_rates || !group.hasSatelliteProduction()) {
        // Note: We explicitly exclude reservoir condition production rates
        // ("res_rates") since we don't support those for satellite groups.
        return Scalar{};
    }

    const auto gsrate = sched.satelliteProduction(group.name())
        .getRate(rate_comp, this->summary_state_);

    return static_cast<Scalar>(gsrate);
}

// Called from getSatelliteRate_().
// - Maps an active phase index to the corresponding GSatProd rate component enum.
template <typename Scalar, typename IndexTraits>
std::optional<GSatProd::Rate>
GroupStateHelper<Scalar, IndexTraits>::selectRateComponent_(const int phase_pos) const
{
    // TODO: this function can be wrong, phase_pos is not used anymore, this function requries checking and
    // refactoring.
    const auto& pu = this->phase_usage_info_;
    using Rate = GSatProd::Rate;

    for (const auto& [phase, rate_comp] : std::array {std::pair {IndexTraits::waterPhaseIdx, Rate::Water},
                                                      std::pair {IndexTraits::oilPhaseIdx, Rate::Oil},
                                                      std::pair {IndexTraits::gasPhaseIdx, Rate::Gas}}) {
        if (pu.phaseIsActive(phase)) {
            const auto active_phase_pos = pu.canonicalToActivePhaseIdx(phase);
            if (active_phase_pos == phase_pos) {
                return rate_comp;
            }
        }
    }

    return std::nullopt;
}

// ============================================================================
// Private: Recursive update helpers
//   Called from: updateGroupControlledWells(), updateGroupTargetReduction()
// ============================================================================

// Called from updateGroupControlledWellsRecursive_().
// - Checks if a production auto choke group is producing below its guide-rate-derived target,
//   which determines whether its wells should be excluded from the group controlled well count.
template <typename Scalar, typename IndexTraits>
bool
GroupStateHelper<Scalar, IndexTraits>::isAutoChokeGroupUnderperforming_(const Group& group) const
{
    // Only applies to production auto choke groups
    if (!group.as_choke()) {
        return false;
    }

    // Auto choke groups inherit control from an ancestor (cmode == FLD or NONE)
    const auto ctrl = this->groupState().production_control(group.name());
    if (ctrl != Group::ProductionCMode::FLD && ctrl != Group::ProductionCMode::NONE) {
        return false;
    }

    // Check if guide rate is set for this group
    const auto& group_guide_rate = group.productionControls(this->summary_state_).guide_rate;
    if (group_guide_rate <= 0) {
        return false;
    }

    // Find the ancestor group that has actual control
    const auto& control_group_name = this->controlGroup_(group);
    const auto& control_group = this->schedule_.getGroup(control_group_name, this->report_step_);

    // Calculate target rate for this auto choke group using a guide rate ratio
    // formula. This is an approximation that ignores intermediate reductions.
    // A more accurate calculation would use getAutoChokeGroupProductionTargetRate(),
    // but that requires reduction rates not yet available during
    // updateGroupControlledWells() (circular dependency). The efficiency factor is however accounted for
    // below meaning that the current target rate will be correct for the special case where the control
    // group has no reductions and the auto choke group is a direct child of the control group.
    // TODO: The issue with missing handling of reductions should be fixed by refactoring the auto choke
    // target calculation below to use the more accurate
    // getAutoChokeGroupProductionTargetRate() function.
    const auto num_phases = this->numPhases();
    std::vector<Scalar> resv_coeff(num_phases, 1.0);
    GroupStateHelpers::TargetCalculator<Scalar, IndexTraits> tcalc{*this,
                                                                   resv_coeff,
                                                                   control_group};
    const Scalar control_group_target = this->getProductionGroupTarget(control_group);

    // Sum guide rates of the control group's FLD children. The control group's
    // own guide rate (from GCONPROD) is NOT used here — it governs the control
    // group's share of its parent's target, not how its own target is distributed.
    Scalar control_group_guide_rate = 0.0;
    for (const std::string& child : control_group.groups()) {
        const auto child_ctrl = this->groupState().production_control(child);
        if (child_ctrl == Group::ProductionCMode::FLD
            || child_ctrl == Group::ProductionCMode::NONE) {
            if (this->guide_rate_.has(child)) {
                control_group_guide_rate += this->guide_rate_.get(
                    child, this->getProductionGuideTargetMode(control_group),
                    this->getProductionGroupRateVector(child));
            }
        }
    }

    if (control_group_guide_rate <= 0) {
        return false;
    }

    // Accumulate group efficiency factors from the autochoke group up to (but not
    // including) the control group. This matches what
    // getAutoChokeGroupProductionTargetRate() does during its recursion.
    Scalar accumulated_efficiency = 1.0;
    {
        std::string current = group.name();
        while (current != control_group_name) {
            const auto& g = this->schedule_.getGroup(current, this->report_step_);
            accumulated_efficiency *= g.getGroupEfficiencyFactor();
            current = g.parent();
        }
    }

    const Scalar target_rate = control_group_target * group_guide_rate
                             / control_group_guide_rate / accumulated_efficiency;

    // Calculate current rate for this group
    std::vector<Scalar> rates(num_phases, 0.0);
    for (int phase_pos = 0; phase_pos < num_phases; ++phase_pos) {
        rates[phase_pos] = this->sumWellSurfaceRates(group, phase_pos, /*injector=*/false);
    }
    this->comm_.sum(rates.data(), rates.size());
    const Scalar current_rate = tcalc.calcModeRateFromRates(rates);

    // If underperforming, wells should be excluded from GCW count
    return current_rate < target_rate;
}

// Called from updateGroupControlledWells().
// - Recursively counts wells under group control (GCW) for guide rate distribution
//   and target reduction. Wells under individual control are excluded from the count.
template <typename Scalar, typename IndexTraits>
int
GroupStateHelper<Scalar, IndexTraits>::updateGroupControlledWellsRecursive_(
    const std::string& group_name,
    const bool is_production_group,
    const Phase injection_phase)
{
    // NOTE: The number of group controlled wells (GCW) is only relevant for groups that are NOT under
    //   individual control. However, it is collected for all groups here.
    //   For a group not under individual control, GCW is used to check if it should participate in
    //   target reduction and guide rate control.
    const Group& group = this->schedule_.getGroup(group_name, this->report_step_);
    int num_wells = 0;
    if (this->isReservoirCouplingMasterGroup(group)) {
#ifdef RESERVOIR_COUPLING_ENABLED
        num_wells = this->getMasterGroupEffectiveGCW_(group_name, is_production_group, injection_phase);
#endif
    }
    else {
        // NOTE: A group with sub groups cannot also have direct wells (one level below) under its control.
        // So a group (either under individual control or not) having all its direct child groups (one level below)
        // under individual control will have GCW = 0 (GCW=Group Controlled Wells).
        // I.e. sub groups that are under individual control do not contribute to the group's GCW. (Another way
        // to phrase it: It will only have GCW=0 if all child groups not under individual control have GCW=0.)
        for (const std::string& child_group : group.groups()) {
            bool included = false;
            if (is_production_group) {
                included = this->groupState().has_field_or_none_control(child_group);
                // A participating reservoir-coupling master group (GCONPROD item 8
                // = YES) counts toward its parent's GCW even on individual control,
                // so the parent is itself treated as group-controlled rather than individual.
                // Without this the parent gets GCW=0 and its aggregate slave rate is added to the field
                // reduction.  Its effective GCW (1 included, 0 excluded) is added by the recursive call below.
                included |= this->isMasterGroupEligibleForGuideRate(child_group);
            } else {
                const auto ctrl = this->groupState().injection_control(child_group, injection_phase);
                included = (ctrl == Group::InjectionCMode::FLD || ctrl == Group::InjectionCMode::NONE);
                // The injection counterpart of the production rule above: a participating
                // master group (GCONINJE item 8 = YES) counts toward its parent's GCW for
                // this phase even on individual control.
                included |= this->isMasterGroupEligibleForInjectionGuideRate(child_group, injection_phase);
            }

            if (included) {
                num_wells += this->updateGroupControlledWellsRecursive_(
                    child_group, is_production_group, injection_phase);
            } else {
                this->updateGroupControlledWellsRecursive_(
                    child_group, is_production_group, injection_phase);
            }
        }
        // For production auto choke groups: check if we should exclude all wells from GCW count.
        // If the group is underperforming its target, wells are not counted as group-controlled,
        // effectively excluding this group from guide rate distribution at the parent level.
        const bool exclude_for_auto_choke = is_production_group
            && this->isAutoChokeGroupUnderperforming_(group);

        // Below loop is only entered for well groups (i.e. groups with only wells as direct children).
        // For such a group (assuming it is not an auto choke group), if all its wells are under individual control,
        //   then the group will have GCW = 0 (GCW=Group Controlled Wells). This is true whether the group itself is
        //   under individual control or not.
        for (const std::string& child_well : group.wells()) {
            bool included = false;
            const Well& well = this->schedule_.getWell(child_well, this->report_step_);
            if (is_production_group && well.isProducer()) {
                included = (this->wellState().isProductionGrup(child_well) || group.as_choke());
                // Auto choke groups: exclude all wells if group is underperforming its target
                if (exclude_for_auto_choke) {
                    included = false;
                }
            } else if (!is_production_group && !well.isProducer()) {
                const auto& well_controls = well.injectionControls(this->summary_state_);
                auto injectorType = well_controls.injector_type;
                if ((injection_phase == Phase::WATER && injectorType == InjectorType::WATER)
                    || (injection_phase == Phase::OIL && injectorType == InjectorType::OIL)
                    || (injection_phase == Phase::GAS && injectorType == InjectorType::GAS)) {
                    included = this->wellState().isInjectionGrup(child_well);
                }
            }
            if (included) {
                ++num_wells;
            }
        }
    }
    if (is_production_group) {
        this->groupState().update_number_of_wells_under_group_control(group_name, num_wells);
    } else {
        this->groupState().update_number_of_wells_under_inj_group_control(group_name, injection_phase, num_wells);
    }

    return num_wells;
}

// Called from updateGroupTargetReduction().
// - Recursively accumulates target reduction rates from sub-groups and wells not under group control.
template <typename Scalar, typename IndexTraits>
void
GroupStateHelper<Scalar, IndexTraits>::updateGroupTargetReductionRecursive_(
    const Group& group,
    const bool is_injector,
    std::vector<Scalar>& group_target_reduction)
{
    const int np = this->numPhases();
    for (const std::string& sub_group_name : group.groups()) {
        std::vector<Scalar> sub_group_target_reduction(np, 0.0);
        const Group& sub_group = this->schedule_.getGroup(sub_group_name, this->report_step_);
        this->updateGroupTargetReductionRecursive_(
            sub_group, is_injector, sub_group_target_reduction);

        const Scalar sub_group_efficiency = sub_group.getGroupEfficiencyFactor();

        // accumulate group contribution from sub group
        if (is_injector) {
            for (const Phase phase : {Phase::WATER, Phase::OIL, Phase::GAS}) {
                const auto phase_pos = this->phaseToActivePhaseIdx(phase);
                // the phase is not present
                if (phase_pos == -1)
                    continue;
                const Group::InjectionCMode& current_group_control
                    = this->groupState().injection_control(sub_group.name(), phase);
                // A participating master group (GCONINJE item 8 = YES) has its target
                // guide-rate distributed by the parent even while on individual control,
                // so it is not individual here; an excluded or inactive-slave group still
                // has its rate reduced through the num_group_controlled_wells == 0 branch.
                const bool individual_control =
                    (current_group_control != Group::InjectionCMode::FLD
                     && current_group_control != Group::InjectionCMode::NONE)
                    && !this->isMasterGroupEligibleForInjectionGuideRate(sub_group.name(), phase);
            // NOTE: A reservoir coupling master group eligible for injection guide-rate distribution
            //   in this phase reports its effective injection GCW here, any other one reports 1,
            //   see getMasterGroupEffectiveGCW_().
            const int num_group_controlled_wells
                    = this->groupControlledWells(sub_group.name(),
                                                 /*always_included_child=*/"",
                                                 !is_injector,
                                                 phase);
                if (individual_control || num_group_controlled_wells == 0) {
                    group_target_reduction[phase_pos] += sub_group_efficiency
                        * this->sumWellSurfaceRates(sub_group, phase_pos, is_injector);
                } else {
                    // Accumulate from this subgroup only if no group guide rate is set for it.
                    // NOTE: For reservoir coupling master groups that are not under individual control
                    //   it is required that they have a guide rate set, see GroupConstraintCalculator.cpp.
                    if (!this->guide_rate_.has(sub_group.name(), phase)) {
                        group_target_reduction[phase_pos]
                            += sub_group_efficiency * sub_group_target_reduction[phase_pos];
                    }
                    // else: if [(NOT indivdual control) AND (guide rate is set) AND (GCW > 0)]
                    //   it means that the current target will be distributed according to guide rate fraction,
                    //   and then the current (higher level) group target should not be reduced at this level.
                }
            }
        } else {
            bool individual_control = !this->groupState().has_field_or_none_control(sub_group.name());
            // A participating reservoir-coupling master group (GCONPROD item 8
            // RESPOND_TO_PARENT = YES) has its target guide-rate distributed by the
            // parent, so its rate must NOT also be subtracted from the parent's
            // available target.  Its control mode can be an individual one, from the deck
            // or switched to by group control for a limit of its own, which would otherwise
            // flag it as individual and double-count it here.  Treat it as group-controlled;
            // an excluded or inactive-slave group keeps effective GCW = 0 and is still
            // reduced via the num==0 branch below.
            if (this->isMasterGroupEligibleForGuideRate(sub_group.name())) {
                individual_control = false;
            }
            const int num_group_controlled_wells
                = this->groupControlledWells(sub_group.name(),
                                             /*always_included_child=*/"",
                                             !is_injector,
                                             /*injection_phase=*/Phase::OIL);
            if (individual_control || num_group_controlled_wells == 0) {
                for (int phase = 0; phase < np; phase++) {
                    group_target_reduction[phase]
                        += sub_group_efficiency * this->sumWellSurfaceRates(sub_group, phase, is_injector);
                }
            } else {
                // The subgroup may participate in group control.
                // NOTE: Reservoir coupling master groups that are not under individual control
                //   must have a guide rate set, see GroupConstraintCalculator.cpp.
                if (!this->guide_rate_.has(sub_group.name())) {
                    // Accumulate from this subgroup only if no group guide rate is set for it.
                    for (int phase = 0; phase < np; phase++) {
                        group_target_reduction[phase]
                            += sub_group_efficiency * sub_group_target_reduction[phase];
                    }
                }
                // else: if [(NOT indivdual control) AND (guide rate is set) AND (GCW > 0)]
                //   it means that the current target will be distributed according to guide rate fraction,
                //   and then the current (higher level) group target should not be reduced at this level.
            }
        }
    }

    for (const std::string& well_name : group.wells()) {
        const auto& well_tmp = this->schedule_.getWell(well_name, this->report_step_);

        if (well_tmp.isProducer() && is_injector)
            continue;

        if (well_tmp.isInjector() && !is_injector)
            continue;

        const auto well_index = this->wellState().index(well_name);
        if (!well_index.has_value())
            continue;

        if (!this->wellState().wellIsOwned(well_index.value(), well_name)) // Only sum once
        {
            continue;
        }

        const auto& ws = this->wellState().well(well_index.value());
        if (ws.status == Well::Status::SHUT)
            continue;

        const Scalar efficiency = well_tmp.getEfficiencyFactor()
            * this->wellState().well(well_index.value()).efficiency_scaling_factor;

        // add contribution from wells not under group control
        if (is_injector) {
            if (ws.injection_cmode != Well::InjectorCMode::GRUP)
                for (int phase = 0; phase < np; phase++) {
                    group_target_reduction[phase] += ws.surface_rates[phase] * efficiency;
                }
        } else {
            if ((ws.production_cmode != Well::ProducerCMode::GRUP)) {
                if (!group.as_choke()) {
                    for (int phase = 0; phase < np; phase++) {
                        group_target_reduction[phase] -= ws.surface_rates[phase] * efficiency;
                    }
                }
            }
        }
    }
    if (is_injector) {
        this->groupState().update_injection_reduction_rates(group.name(), group_target_reduction);
    } else {
        this->groupState().update_production_reduction_rates(group.name(), group_target_reduction);
    }
}

template class GroupStateHelper<double, BlackOilDefaultFluidSystemIndices>;
#ifdef FLOW_INSTANTIATE_FLOAT
template class GroupStateHelper<float, BlackOilDefaultFluidSystemIndices>;
#endif
} // namespace Opm
