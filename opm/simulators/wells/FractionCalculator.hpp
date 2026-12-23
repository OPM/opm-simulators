/*
  Copyright 2019 Norce.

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


#ifndef OPM_FRACTION_CALCULATOR_HEADER_INCLUDED
#define OPM_FRACTION_CALCULATOR_HEADER_INCLUDED

#include <opm/input/eclipse/Schedule/Group/GuideRate.hpp>

#include <optional>
#include <string>

namespace Opm {
template<class Scalar> class GroupState;
class Schedule;
template<typename Scalar, typename IndexTraits> class GroupStateHelper;
template<typename Scalar, typename IndexTraits> class WellState;
}

namespace Opm::GroupStateHelpers
 {

template<typename Scalar, typename IndexTraits>
class FractionCalculator
{
public:
    using GroupStateHelperType = GroupStateHelper<Scalar, IndexTraits>;

    /// @brief Construct a calculator of guide rate fractions of group targets.
    /// @param schedule The schedule.
    /// @param groupStateHelper Helper giving access to the group and well states.
    /// @param summary_state Summary state, used when evaluating well controls.
    /// @param report_step Index of the current report step.
    /// @param guide_rate Guide rates of the wells and groups.
    /// @param target Guide rate target used when evaluating guide rates.
    /// @param is_producer Whether fractions of production (true) or injection (false)
    ///        targets are computed.
    /// @param injection_phase Injection phase, only used if @p is_producer is false.
    /// @param assumed_fld_group Optional name of a group on individual control without group
    ///        controlled wells. The group is treated as if it was under FLD control with all its
    ///        open wells under group control, i.e. it participates in the guide rate distribution
    ///        of its ancestors. Empty if no group should be treated this way.
    /// @param share_target Optional rate by whose potentials the producers get their shares,
    ///        see GroupStateHelper::shareTarget(). The shares are converted to @p target. The
    ///        same rate as @p target if it is not given.
    FractionCalculator(const Schedule& schedule,
                       const GroupStateHelperType& groupStateHelper,
                       const SummaryState& summary_state,
                       const int report_step,
                       const GuideRate* guide_rate,
                       const GuideRateModel::Target target,
                       const bool is_producer,
                       const Phase injection_phase,
                       const std::string& assumed_fld_group = "",
                       const std::optional<GuideRateModel::Target> share_target = std::nullopt);
    Scalar fraction(const std::string& name,
                    const std::string& control_group_name,
                    const bool always_include_this);
    Scalar localFraction(const std::string& name,
                         const std::string& always_included_child);
    Scalar guideRate(const std::string& name,
                     const std::string& always_included_child,
                     const bool always_use_potentials);

private:
    std::string parent(const std::string& name);

    // returns the sum of the guiderates of the given group
    // and the number of sub-groups/wells that contributed to the sum
    std::pair<Scalar,int> guideRateSum(const Group& group,
                        const std::string& always_included_child,
                        const bool always_use_potentials);
    int groupControlledWells(const std::string& group_name,
                             const std::string& always_included_child);
    bool hasFieldOrNoneControl(const std::string& group_name) const;
    bool isAssumedFldGroupMember(const std::string& name);
    bool isAssumedFldGroupOrAncestor(const std::string& group_name);
    int assumedFldGroupControlledWells(const std::string& group_name);
    GuideRate::RateVector getGroupRateVector(const std::string& group_name);
    const GroupStateHelperType& groupStateHelper() const { return groupStateHelper_; }

    const Schedule& schedule_;
    const GroupStateHelperType& groupStateHelper_;
    const SummaryState& summary_state_;
    int report_step_;
    const GuideRate* guide_rate_;
    GuideRateModel::Target target_;
    bool is_producer_;
    Phase injection_phase_;
    std::string assumed_fld_group_;
    GuideRateModel::Target share_target_;
};

} // namespace Opm::GroupStateHelpers


#endif // OPM_FRACTION_CALCULATOR_HEADER_INCLUDED
