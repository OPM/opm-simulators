/*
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
#ifndef OPM_PARALLEL_EXCEPTION_SYNC_HPP
#define OPM_PARALLEL_EXCEPTION_SYNC_HPP

// A safety net for exceptions that only some MPI ranks throw: a rank that
// holds an exception waits for the other ranks for a bounded time only, and
// aborts the run if they do not arrive, since they are then stuck in another
// collective call.
//
// The waits are nonblocking calls on duplicates of the communicator, as the
// other ranks may be in blocking calls on it. The barrier of a failed time
// step, the barrier at the end of the run and the maximum at the end of a
// parallel try-catch region must not match each other, so each has its own.

#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <string>

namespace Opm::detail {

/// Turn the safety net on for \c comm; it can be on for several communicators.
/// Collective: call it where all ranks are in step. Until then, the functions
/// below are plain blocking calls. A time limit <= 0 leaves it off.
void enableParallelExceptionSync(const Parallel::Communication& comm,
                                 double timeout_seconds);

/// Turn the safety net off for \c comm and free its communicators.
void disableParallelExceptionSync(const Parallel::Communication& comm);

bool parallelExceptionSyncEnabled(const Parallel::Communication& comm);

/// Barrier for a rank that failed a time step, before it retries the step.
/// Aborts the run with \c message if the other ranks do not arrive in time.
void abortIfNotAllRanksFailed(const Parallel::Communication& comm,
                              const std::string& message,
                              const std::string& where);

/// The same, for a rank that ends the run with an exception.
void abortIfNotAllRanksEndedRun(const Parallel::Communication& comm,
                                const std::string& message);

/// The maximum of \c value over the ranks. Only a rank with \c has_exception
/// waits with a time limit.
int maxOverRanksOrAbort(const Parallel::Communication& comm,
                        int value,
                        bool has_exception,
                        const std::string& message,
                        const std::string& where);

} // namespace Opm::detail

#endif // OPM_PARALLEL_EXCEPTION_SYNC_HPP
