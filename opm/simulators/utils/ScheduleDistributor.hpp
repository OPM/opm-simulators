/*
  Copyright 2026 Equinor ASA.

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
#ifndef OPM_SCHEDULE_DISTRIBUTOR_HPP
#define OPM_SCHEDULE_DISTRIBUTOR_HPP

#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <cstddef>
#include <memory>
#include <vector>

namespace Opm {

class Schedule;

/// Keeps the schedule in full on rank 0 only.
///
/// The other ranks get a partial schedule (Schedule::isPartial()), and then
/// the report steps they need as the run goes: the current and the next
/// report step, besides the first and the last, which they keep.  Rank 0
/// alone applies actions; the report steps they change are sent again.
/// Objects that did not change since they were last sent are only referred
/// to, so a report step usually costs little more than its time line data.
///
/// Every function is collective, and does nothing unless distribute() made
/// the schedule partial.  With the environment variable
/// OPM_CHECK_SCHEDULE_DISTRIBUTION set, each report step sent is also sent
/// in full and compared, which throws if they differ.
class ScheduleDistributor
{
public:
    /// The distributor of the run in this process.
    static ScheduleDistributor& instance();

    ScheduleDistributor();
    ~ScheduleDistributor();

    /// Whether rank 0 alone holds the full schedule.
    bool active() const;

    /// Makes the schedule on the ranks other than 0 a partial copy of the
    /// one on rank 0, holding the report steps \p steps (given on rank 0)
    /// in full.  Does nothing with only one rank.
    void distribute(Parallel::Communication comm,
                    Schedule& schedule,
                    const std::vector<std::size_t>& steps);

    /// Every rank holds the full schedule, sent elsewhere.
    void deactivate();

    /// Report step \p step begins: sends it and the next one, and drops the
    /// report steps before the previous one except the first.  Done once
    /// per report step.
    void beginReportStep(Schedule& schedule, std::size_t step);

    /// Sends report steps \p steps, which rank 0 changed.
    void sendReportSteps(Schedule& schedule, const std::vector<std::size_t>& steps);

    /// Rank 0 changed the report steps from \p step on, e.g. by an action:
    /// sends the ones the other ranks hold, i.e. \p step, the next one and
    /// the last one.
    void sendChangesFrom(Schedule& schedule, std::size_t step);

private:
    class Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace Opm

#endif // OPM_SCHEDULE_DISTRIBUTOR_HPP
