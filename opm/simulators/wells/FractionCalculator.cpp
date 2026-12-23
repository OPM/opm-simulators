/*
  Copyright 2019 Norce.
  Copyright 2020 Equinor ASA.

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
#include <opm/simulators/wells/FractionCalculator.hpp>

#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>

#include <opm/material/fluidsystems/BlackOilDefaultFluidSystemIndices.hpp>

#include <opm/simulators/wells/GroupState.hpp>
#include <opm/simulators/wells/GroupStateHelper.hpp>
#include <opm/simulators/wells/WellState.hpp>

#include <cassert>

namespace Opm::GroupStateHelpers
 {

template<typename Scalar, typename IndexTraits>
FractionCalculator<Scalar, IndexTraits>::
FractionCalculator(const Schedule& schedule,
                   const GroupStateHelperType& groupStateHelper,
                   const SummaryState& summary_state,
                   const int report_step,
                   const GuideRate* guide_rate,
                   const GuideRateModel::Target target,
                   const bool is_producer,
                   const Phase injection_phase,
                   const std::string& assumed_fld_group,
                   const std::optional<GuideRateModel::Target> share_target)
    : schedule_(schedule)
    , groupStateHelper_(groupStateHelper)
    , summary_state_(summary_state)
    , report_step_(report_step)
    , guide_rate_(guide_rate)
    , target_(target)
    , is_producer_(is_producer)
    , injection_phase_(injection_phase)
    , assumed_fld_group_(assumed_fld_group)
    , share_target_(share_target.value_or(target))
{
}

template<typename Scalar, typename IndexTraits>
Scalar
FractionCalculator<Scalar, IndexTraits>::
fraction(const std::string& name,
         const std::string& control_group_name,
         const bool always_include_this)
{
    Scalar fraction = 1.0;
    std::string current = name;
    while (current != control_group_name) {
        fraction *= localFraction(current, always_include_this ? name : "");
        current = parent(current);
    }
    return fraction;
}

template<typename Scalar, typename IndexTraits>
Scalar
FractionCalculator<Scalar, IndexTraits>::
localFraction(const std::string& name,
              const std::string& always_included_child)
{
    bool always_use_potentials = false;
    const Scalar my_guide_rate = guideRate(name, always_included_child, always_use_potentials);

    const Group& parent_group = schedule_.getGroup(parent(name), report_step_);
    const auto [total_guide_rate, num_active_groups] = guideRateSum(parent_group, always_included_child, always_use_potentials);

    // the group/well "name" is the only active group/well we therefore return 1 as the fraction
    // even though my_guide_rate may be zero
    if (num_active_groups == 1)
        return 1.0;

    if (total_guide_rate == 0 ) {
        // if the total guide rate is zero (for instance due to netv = 0) we use the potentials
        // to distribute the group rate
        always_use_potentials = true;
        const Scalar my_pot = guideRate(name, always_included_child, always_use_potentials);
        const Scalar my_total_pot = guideRateSum(parent_group, always_included_child, always_use_potentials).first;
        // if there are no wells on group-control, potential will still be zero
        if (my_total_pot == 0) {
            // No information at all to distribute the parent's target.  Share it
            // equally between the active members: returning 1.0 here would hand
            // the full group target to every single member and thus violate the
            // group (GCONPROD) target by a factor equal to the number of members.
            return Scalar(1.0) / std::max(Scalar(1.0), Scalar(num_active_groups));
        }

        return my_pot / my_total_pot;
    }
    return my_guide_rate / total_guide_rate;
}

template<typename Scalar, typename IndexTraits>
std::string FractionCalculator<Scalar, IndexTraits>::
parent(const std::string& name)
{
    if (schedule_.hasWell(name)) {
        return schedule_.getWell(name, report_step_).groupName();
    } else {
        return schedule_.getGroup(name, report_step_).parent();
    }
}

template<typename Scalar, typename IndexTraits>
std::pair<Scalar, int>
FractionCalculator<Scalar, IndexTraits>::
guideRateSum(const Group& group,
             const std::string& always_included_child,
             const bool always_use_potentials)
{
    Scalar total_guide_rate = 0.0;
    int number_of_included_well_or_groups = 0;
    for (const std::string& child_group : group.groups()) {
        bool included = (child_group == always_included_child);
        if (is_producer_) {
            included |= this->groupStateHelper().groupState().has_field_or_none_control(child_group);
            // A reservoir-coupling master group with GCONPROD item 8 = YES is eligible
            // to participate in its parent's guide-rate sum even while on individual
            // control.  Without this, multi-sibling groups on individual control are
            // dropped from each other's denominator, giving each ~the full parent
            // share.  Eligibility is necessary but not sufficient: the excluded state is
            // still enforced by the GCW gate below (effective GCW = 0 -> excluded).
            included |= this->groupStateHelper().isMasterGroupEligibleForGuideRate(child_group);
        } else {
            const auto ctrl = this->groupStateHelper().groupState().injection_control(child_group,
                                                                   this->injection_phase_);
            included |= (ctrl == Group::InjectionCMode::FLD) ||
                        (ctrl == Group::InjectionCMode::NONE);
            // The injection counterpart of the master-group rule for producers above: a
            // reservoir-coupling master group available for higher-level injection control
            // (GCONINJE item 8 = YES) stays in its siblings' denominator while on individual
            // control.  An excluded or inactive-slave group is still dropped by the GCW gate below.
            included |= this->groupStateHelper().isMasterGroupEligibleForInjectionGuideRate(
                child_group, this->injection_phase_);
        }
        if (included) {
            if (groupControlledWells(child_group, always_included_child) > 0) {
                number_of_included_well_or_groups++;
                total_guide_rate += guideRate(child_group, always_included_child, always_use_potentials);
            }
        }
    }

    for (const std::string& child_well : group.wells()) {
        bool included = (child_well == always_included_child);
        if (is_producer_) {
            included |= this->groupStateHelper().wellState().isProductionGrup(child_well);
        } else {
            included |= this->groupStateHelper().wellState().isInjectionGrup(child_well);
        }
        included |= this->isAssumedFldGroupMember(child_well);
        if (included) {
            number_of_included_well_or_groups++;
            total_guide_rate += guideRate(child_well, always_included_child, always_use_potentials);
        }
    }
    return {total_guide_rate, number_of_included_well_or_groups};
}

template<typename Scalar, typename IndexTraits>
Scalar
FractionCalculator<Scalar, IndexTraits>::
guideRate(const std::string& name,
          const std::string& always_included_child,
          const bool always_use_potentials)
{
    if (schedule_.hasWell(name, report_step_)) {
        if (share_target_ != target_ && !always_use_potentials && guide_rate_->hasPotentials(name)) {
            // Convert the share of the well to the target of the group.
            const Scalar ratio = this->groupStateHelper().wellRateRatio(name, target_, share_target_);
            if (ratio > 0.0) {
                return ratio * guide_rate_->get(name, share_target_, this->groupStateHelper().getWellRateVector(name));
            }
        }
        // always_use_potentials:
        // Fall back to the well potentials. Without this, a well that has a
        // GUIDERAT/WGRUPCON guide rate would keep returning that (zero)
        // guide rate here, so the potential based fallback in
        // localFraction() would be a no-op and every well would end up with
        // a fraction of 1.0.
        if (always_use_potentials || guide_rate_->has(name) || guide_rate_->hasPotentials(name)) {
            return guide_rate_->get(name, target_, this->groupStateHelper().getWellRateVector(name), always_use_potentials);
        }
        return 0.0;
    } else {
        if (groupControlledWells(name, always_included_child) > 0) {
            if (is_producer_ && guide_rate_->has(name) && !always_use_potentials) {
                return guide_rate_->get(name, target_, getGroupRateVector(name));
            } else if (!is_producer_ && guide_rate_->has(name, injection_phase_) && !always_use_potentials) {
                return guide_rate_->get(name, injection_phase_);
            } else {
                // We are a group, with default guide rate.
                // Compute guide rate by accumulating our children's guide rates.
                const Group& group = schedule_.getGroup(name, report_step_);
                const double eff = group.getGroupEfficiencyFactor();
                return eff * guideRateSum(group, always_included_child, always_use_potentials).first;
            }
        } else {
            // No group-controlled subordinate wells.
            return 0.0;
        }
    }
}

template<typename Scalar, typename IndexTraits>
int FractionCalculator<Scalar, IndexTraits>::
groupControlledWells(const std::string& group_name,
                     const std::string& always_included_child)
{
    const int num_wells = this->groupStateHelper().groupControlledWells(
        group_name, always_included_child, is_producer_, injection_phase_
    );
    // GroupStateHelper::groupControlledWells() honours always_included_child
    // only for wells, where it counts the well for every group above it.  A
    // reservoir-coupling master group excluded from its parent's guide-rate
    // distribution (effective GCW = 0) must likewise still count when its own
    // target is computed, i.e. when it is the always-included child: for itself,
    // so that its own guide rate enters its fraction, and for its ancestors, which
    // may have no other group-controlled wells and would otherwise drop out of
    // their own parents' distribution, giving it a zero fraction there.
    if (num_wells == 0 && !always_included_child.empty()) {
        const auto& helper = this->groupStateHelper();
        const bool eligible = is_producer_
            ? helper.isMasterGroupEligibleForGuideRate(always_included_child)
            : helper.isMasterGroupEligibleForInjectionGuideRate(always_included_child,
                                                                injection_phase_);
        if (eligible) {
            auto ancestor = always_included_child;
            while (ancestor != group_name && ancestor != "FIELD") {
                ancestor = parent(ancestor);
            }
            if (ancestor == group_name) {
                return 1;
            }
        }
    }
    if (num_wells == 0 && !assumed_fld_group_.empty()) {
        if (this->isAssumedFldGroupMember(group_name)) {
            return this->assumedFldGroupControlledWells(group_name);
        }
        if (this->isAssumedFldGroupOrAncestor(group_name)) {
            return this->assumedFldGroupControlledWells(assumed_fld_group_);
        }
    }
    return num_wells;
}

template<typename Scalar, typename IndexTraits>
bool FractionCalculator<Scalar, IndexTraits>::
hasFieldOrNoneControl(const std::string& group_name) const
{
    const auto& group_state = this->groupStateHelper().groupState();
    if (is_producer_) {
        return group_state.has_field_or_none_control(group_name);
    }
    const auto ctrl = group_state.injection_control(group_name, injection_phase_);
    return (ctrl == Group::InjectionCMode::FLD) || (ctrl == Group::InjectionCMode::NONE);
}

// Returns true if 'name' (a well or group) is below the assumed FLD group and would be under
// group control if that group was switched to FLD and its wells to GRUP, i.e. an open well of
// the relevant type or a group under FLD/NONE control, with only FLD/NONE groups between it
// and the assumed FLD group.
template<typename Scalar, typename IndexTraits>
bool FractionCalculator<Scalar, IndexTraits>::
isAssumedFldGroupMember(const std::string& name)
{
    if (assumed_fld_group_.empty() || name == assumed_fld_group_) {
        return false;
    }
    if (schedule_.hasWell(name, report_step_)) {
        const auto& well = schedule_.getWell(name, report_step_);
        if (!this->groupStateHelper().wellState().isOpen(name)) {
            return false;
        }
        if (is_producer_) {
            if (!well.isProducer()) {
                return false;
            }
        } else {
            if (!well.isInjector()) {
                return false;
            }
            const auto injector_type = well.injectionControls(summary_state_).injector_type;
            const bool phase_match = (injection_phase_ == Phase::WATER && injector_type == InjectorType::WATER)
                || (injection_phase_ == Phase::OIL && injector_type == InjectorType::OIL)
                || (injection_phase_ == Phase::GAS && injector_type == InjectorType::GAS);
            if (!phase_match) {
                return false;
            }
        }
    } else if (!this->hasFieldOrNoneControl(name)) {
        return false;
    }
    std::string current = parent(name);
    while (current != assumed_fld_group_) {
        if (current == "FIELD" || current.empty() || !this->hasFieldOrNoneControl(current)) {
            return false;
        }
        current = parent(current);
    }
    return true;
}

template<typename Scalar, typename IndexTraits>
bool FractionCalculator<Scalar, IndexTraits>::
isAssumedFldGroupOrAncestor(const std::string& group_name)
{
    if (assumed_fld_group_.empty()) {
        return false;
    }
    std::string current = assumed_fld_group_;
    while (current != group_name && current != "FIELD" && !current.empty()) {
        current = parent(current);
    }
    return current == group_name;
}

// Number of wells below the given group (the assumed FLD group or one of its members) that
// would be under group control if the assumed FLD group was switched to FLD.
template<typename Scalar, typename IndexTraits>
int FractionCalculator<Scalar, IndexTraits>::
assumedFldGroupControlledWells(const std::string& group_name)
{
    const Group& group = schedule_.getGroup(group_name, report_step_);
    int num_wells = 0;
    for (const std::string& child_group : group.groups()) {
        if (this->isAssumedFldGroupMember(child_group)) {
            num_wells += this->assumedFldGroupControlledWells(child_group);
        }
    }
    for (const std::string& child_well : group.wells()) {
        if (this->isAssumedFldGroupMember(child_well)) {
            ++num_wells;
        }
    }
    return num_wells;
}

template<typename Scalar, typename IndexTraits>
GuideRate::RateVector FractionCalculator<Scalar, IndexTraits>::
getGroupRateVector(const std::string& group_name)
{
    assert(is_producer_);
    return this->groupStateHelper().getProductionGroupRateVector(group_name);
}

template class FractionCalculator<double, BlackOilDefaultFluidSystemIndices>;

#if FLOW_INSTANTIATE_FLOAT
template class FractionCalculator<float, BlackOilDefaultFluidSystemIndices>;
#endif
} // namespace Opm::GroupStateHelpers
