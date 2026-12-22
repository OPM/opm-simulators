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
#include "config.h"

#define BOOST_TEST_MODULE ResCoup_WaitTimer

#include <opm/models/utils/timer.hpp>
#include <opm/simulators/flow/rescoup/ReservoirCoupling.hpp>

#include <boost/test/unit_test.hpp>

#include <chrono>
#include <ctime>
#include <thread>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;

double processCpuTime()
{
    return static_cast<double>(std::clock()) / CLOCKS_PER_SEC;
}

// Burn CPU for the given wall-clock time, like an MPI library busy polling
// for a message or a solver thread doing work.
void spin(const double seconds)
{
    const auto end = Clock::now() + std::chrono::duration<double>(seconds);
    volatile double x = 0.0;
    while (Clock::now() < end) {
        x = x + 1.0;
    }
}

// Spin on numThreads threads at once, as an OpenMP parallel region does.
void spinParallel(const int numThreads, const double seconds)
{
    std::vector<std::thread> threads;
    for (int i = 0; i < numThreads; ++i) {
        threads.emplace_back(spin, seconds);
    }
    for (auto& t : threads) {
        t.join();
    }
}

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(OnlyTimeInsideScopeIsCounted)
{
    Opm::ReservoirCoupling::WaitTimer timer;
    BOOST_CHECK_EQUAL(timer.realTimeElapsed(), 0.0);

    spin(0.05); // simulation work, not waiting
    BOOST_CHECK_EQUAL(timer.realTimeElapsed(), 0.0);

    {
        // Both a busy-polling and an idle wait are excluded in full.
        Opm::ReservoirCoupling::ScopedWaitTimer guard{timer};
        spin(0.1);
        std::this_thread::sleep_for(std::chrono::milliseconds(100));
    }

    const double waited = timer.realTimeElapsed();
    BOOST_CHECK_GE(waited, 0.19);
    BOOST_CHECK_LT(waited, 0.5);

    spin(0.05);
    BOOST_CHECK_EQUAL(timer.realTimeElapsed(), waited);
}

BOOST_AUTO_TEST_CASE(NestedScopesAreCountedOnce)
{
    Opm::ReservoirCoupling::WaitTimer timer;
    {
        Opm::ReservoirCoupling::ScopedWaitTimer outer{timer};
        spin(0.1);
        {
            Opm::ReservoirCoupling::ScopedWaitTimer inner{timer};
            spin(0.1);
        }
        // Leaving the inner scope must neither stop nor restart the timer.
        spin(0.1);
    }

    BOOST_CHECK_GE(timer.realTimeElapsed(), 0.29);
    BOOST_CHECK_LT(timer.realTimeElapsed(), 0.6);
}

BOOST_AUTO_TEST_CASE(WithoutWaitsEffectiveTimeEqualsElapsed)
{
    // A standalone run never waits: EFF_TCPU must equal TCPU exactly.
    const Opm::ReservoirCoupling::WaitTimer timer;
    for (const double elapsed : {0.0, 1.0e-3, 2.5, 12345.678}) {
        BOOST_CHECK_EQUAL(timer.excludeFrom(elapsed), elapsed);
    }
}

// Regression: EFF_TCPU used to be the process CPU time (all threads) less the
// CPU time spent waiting, which exceeds TCPU (wall-clock time) as soon as more
// than one thread works. It must never exceed TCPU.
BOOST_AUTO_TEST_CASE(MultithreadedWorkDoesNotExceedElapsed)
{
    constexpr int numThreads = 2;

    Opm::Timer elapsed; // stands in for TCPU's execution timer
    Opm::ReservoirCoupling::WaitTimer wait;

    elapsed.start();
    const double cpuStart = processCpuTime();

    double previous = wait.excludeFrom(elapsed.realTimeElapsed());
    for (int step = 0; step < 4; ++step) {
        spinParallel(numThreads, 0.1); // simulation work
        {
            Opm::ReservoirCoupling::ScopedWaitTimer guard{wait};
            spin(0.05); // waiting for another model
        }

        const double tcpu = elapsed.realTimeElapsed();
        const double eff = wait.excludeFrom(tcpu);

        BOOST_CHECK_GE(eff, 0.0);
        BOOST_CHECK_LE(eff, tcpu);
        BOOST_CHECK_GE(eff, previous);
        BOOST_CHECK_CLOSE(eff, tcpu - wait.realTimeElapsed(), 1.0e-6);
        previous = eff;
    }

    const double tcpu = elapsed.realTimeElapsed();
    const double cpuUsed = processCpuTime() - cpuStart;
    const double eff = wait.excludeFrom(tcpu);

    // The work took about 0.4 s of 0.6 s.
    BOOST_CHECK_GT(eff, 0.35);
    BOOST_CHECK_LT(eff, tcpu - 0.19);

    // Sanity check that the scenario is the one that broke the old definition:
    // with spare cores, the process used more CPU than wall-clock time.
    if (std::thread::hardware_concurrency() >= numThreads) {
        BOOST_TEST_MESSAGE("process CPU " << cpuUsed << " s, elapsed " << tcpu
                           << " s, EFF_TCPU " << eff << " s");
        BOOST_WARN_GT(cpuUsed - wait.realTimeElapsed(), tcpu);
    }
}
