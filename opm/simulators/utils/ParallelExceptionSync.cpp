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
#include <config.h>

#include <opm/simulators/utils/ParallelExceptionSync.hpp>

#if HAVE_MPI
#include <mpi.h>

#include <dune/common/binaryfunctions.hh>

#include <chrono>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <thread>
#endif

namespace {

#if HAVE_MPI
// Cached as an attribute of the communicator the safety net is enabled for.
// The duplicates are made once, where all ranks are in step (MPI_Comm_dup is
// collective); see the header for why three are needed.
struct SyncState
{
    MPI_Comm barrier_comm = MPI_COMM_NULL;
    MPI_Comm run_end_comm = MPI_COMM_NULL;
    MPI_Comm max_comm = MPI_COMM_NULL;
    double timeout_seconds = 0.0;
};

int deleteSyncState(MPI_Comm, int, void* attribute, void*)
{
    auto* s = static_cast<SyncState*>(attribute);
    MPI_Comm_free(&s->barrier_comm);
    MPI_Comm_free(&s->run_end_comm);
    MPI_Comm_free(&s->max_comm);
    delete s;
    return MPI_SUCCESS;
}

int syncStateKey()
{
    static const int key = [] {
        int k = MPI_KEYVAL_INVALID;
        MPI_Comm_create_keyval(MPI_COMM_NULL_COPY_FN, &deleteSyncState, &k, nullptr);
        return k;
    }();
    return key;
}

// Null if the safety net is not enabled for \c comm.
const SyncState* syncState(const Opm::Parallel::Communication& comm)
{
    if (comm.size() < 2) {
        return nullptr;
    }
    void* attribute = nullptr;
    int found = 0;
    MPI_Comm_get_attr(comm, syncStateKey(), &attribute, &found);
    return found ? static_cast<const SyncState*>(attribute) : nullptr;
}

[[noreturn]] void abortOnDivergentException(const int rank,
                                            const double timeout_seconds,
                                            const std::string& message,
                                            const std::string& where)
{
    // Written to std::cerr, not to OpmLog. This rank may be any rank, and on
    // ranks other than 0 OpmLog has no output by default. And MPI_Abort()
    // ends the process without flushing the log files.
    //
    // The message is built first and written in one piece: std::cerr writes
    // each << on its own, and when several ranks abort at the same time, the
    // pieces of different ranks could otherwise be mixed in the output.
    std::ostringstream text;
    text << "\nError: rank " << rank << " failed, and the other ranks of this "
         << "process group did not report a failure within "
         << timeout_seconds << " s (" << where << "). The run is aborted.\n"
         << "The failure on rank " << rank << " was: " << message << '\n'
         << "The other ranks are either stuck in another collective call, or "
         << "slower than the time limit. If they are only slower, raise "
         << "--parallel-failure-timeout (0 turns the limit off).\n";
    std::cerr << text.str() << std::flush;
    MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
    std::abort(); // not reached
}

// Wait for a nonblocking collective call. With \c bounded set, give up after
// the time limit and abort the run.
template <class Future>
void waitOrAbort(Future& future,
                 const bool bounded,
                 const SyncState& s,
                 const int rank,
                 const std::string& message,
                 const std::string& where)
{
    if (!bounded) {
        future.wait();
        return;
    }
    const auto start = std::chrono::steady_clock::now();
    const std::chrono::duration<double> limit{s.timeout_seconds};
    while (!future.ready()) {
        if (std::chrono::steady_clock::now() - start > limit) {
            abortOnDivergentException(rank, s.timeout_seconds, message, where);
        }
        std::this_thread::sleep_for(std::chrono::milliseconds{1});
    }
}
#endif // HAVE_MPI

} // anonymous namespace

namespace Opm::detail {

void enableParallelExceptionSync([[maybe_unused]] const Parallel::Communication& comm,
                                 [[maybe_unused]] const double timeout_seconds)
{
#if HAVE_MPI
    disableParallelExceptionSync(comm);
    if (comm.size() > 1 && timeout_seconds > 0.0) {
        auto* s = new SyncState{};
        s->timeout_seconds = timeout_seconds;
        MPI_Comm_dup(comm, &s->barrier_comm);
        MPI_Comm_dup(comm, &s->run_end_comm);
        MPI_Comm_dup(comm, &s->max_comm);
        MPI_Comm_set_attr(comm, syncStateKey(), s);
    }
#endif
}

void disableParallelExceptionSync([[maybe_unused]] const Parallel::Communication& comm)
{
#if HAVE_MPI
    if (syncState(comm) != nullptr) {
        MPI_Comm_delete_attr(comm, syncStateKey());
    }
#endif
}

bool parallelExceptionSyncEnabled([[maybe_unused]] const Parallel::Communication& comm)
{
#if HAVE_MPI
    return syncState(comm) != nullptr;
#else
    return false;
#endif
}

void abortIfNotAllRanksFailed([[maybe_unused]] const Parallel::Communication& comm,
                              [[maybe_unused]] const std::string& message,
                              [[maybe_unused]] const std::string& where)
{
#if HAVE_MPI
    if (const auto* s = syncState(comm)) {
        auto future = Parallel::Communication{s->barrier_comm}.ibarrier();
        waitOrAbort(future, /*bounded=*/true, *s, comm.rank(), message, where);
    }
#endif
}

void abortIfNotAllRanksEndedRun([[maybe_unused]] const Parallel::Communication& comm,
                                [[maybe_unused]] const std::string& message)
{
#if HAVE_MPI
    if (const auto* s = syncState(comm)) {
        auto future = Parallel::Communication{s->run_end_comm}.ibarrier();
        waitOrAbort(future, /*bounded=*/true, *s, comm.rank(), message,
                    "when the run ended with an exception");
    }
#endif
}

int maxOverRanksOrAbort(const Parallel::Communication& comm,
                        const int value,
                        [[maybe_unused]] const bool has_exception,
                        [[maybe_unused]] const std::string& message,
                        [[maybe_unused]] const std::string& where)
{
#if HAVE_MPI
    if (const auto* s = syncState(comm)) {
        auto future = Parallel::Communication{s->max_comm}
                          .iallreduce<Dune::Max<int>>(int{value});
        waitOrAbort(future, has_exception, *s, comm.rank(), message, where);
        return future.get();
    }
#endif
    return comm.max(value);
}

} // namespace Opm::detail
