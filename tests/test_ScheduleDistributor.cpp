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

#include <config.h>

#define BOOST_TEST_MODULE TestScheduleDistributor
#define BOOST_TEST_NO_MAIN

#include <boost/test/unit_test.hpp>

#include <opm/simulators/utils/ParallelCommunication.hpp>
#include <opm/simulators/utils/ScheduleDistributor.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/ScheduleState.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>

#include <dune/common/parallel/mpihelper.hh>

#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

const std::string deck_string = R"(
RUNSPEC
DIMENS
 5 5 2 /
OIL
WATER
METRIC
START
 1 JAN 2020 /
WELLDIMS
 3 2 1 3 /
GRID
DX
 50*100 /
DY
 50*100 /
DZ
 50*10 /
BOX
 1 5 1 5 1 1 /
TOPS
 25*2000 /
ENDBOX
PORO
 50*0.2 /
PERMX
 50*100 /
PERMY
 50*100 /
PERMZ
 50*10 /
SCHEDULE
WELSPECS
 'P1' 'G1' 1 1 1* 'OIL' /
 'I1' 'G1' 5 5 1* 'WATER' /
/
COMPDAT
 'P1' 1 1 1 2 'OPEN' /
 'I1' 5 5 1 2 'OPEN' /
/
WCONPROD
 'P1' 'OPEN' 'ORAT' 1000 4* 100 /
/
WCONINJE
 'I1' 'WATER' 'OPEN' 'RATE' 1000 1* 400 /
/
DATES
 1 FEB 2020 /
/
WCONPROD
 'P1' 'OPEN' 'ORAT' 800 4* 100 /
/
DATES
 1 MAR 2020 /
/
WELSPECS
 'P2' 'G1' 3 3 1* 'OIL' /
/
COMPDAT
 'P2' 3 3 1 2 'OPEN' /
/
WCONPROD
 'P2' 'OPEN' 'ORAT' 500 4* 100 /
/
DATES
 1 APR 2020 /
/
DATES
 1 MAY 2020 /
/
WCONINJE
 'I1' 'WATER' 'OPEN' 'RATE' 1200 1* 400 /
/
DATES
 1 JUN 2020 /
/
DATES
 1 JUL 2020 /
/
)";

Opm::Schedule makeSchedule()
{
    const auto deck = Opm::Parser{}.parseString(deck_string);
    const auto es = Opm::EclipseState{deck};
    return Opm::Schedule{deck, es};
}

Opm::Parallel::Communication comm()
{
    return Dune::MPIHelper::getCommunication();
}

/// Checks that \p sched holds report step \p step as in \p reference.
void checkHeld(const Opm::Schedule& sched,
               const Opm::Schedule& reference,
               const std::size_t step)
{
    BOOST_TEST_INFO("Report step " << step);
    BOOST_CHECK(sched.hasReportStep(step));
    BOOST_CHECK(sched[step] == reference[step]);
    BOOST_CHECK_EQUAL(sched[step].wells.size(), reference[step].wells.size());
    BOOST_CHECK(sched.getWell("P1", step) == reference.getWell("P1", step));
}

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(DistributeAndBeginReportSteps)
{
    BOOST_REQUIRE_EQUAL(comm().size(), 2);

    auto sched = makeSchedule();
    const auto reference = sched;
    const auto last = sched.size() - 1;
    BOOST_REQUIRE(last > 4);

    Opm::ScheduleDistributor distributor;
    BOOST_CHECK(! distributor.active());
    distributor.distribute(comm(), sched, {0});
    BOOST_CHECK(distributor.active());

    if (comm().rank() == 0) {
        BOOST_CHECK(! sched.isPartial());
        BOOST_CHECK(sched == reference);
    }
    else {
        BOOST_CHECK(sched.isPartial());
        BOOST_CHECK_EQUAL(sched.size(), reference.size());
        checkHeld(sched, reference, 0);
        checkHeld(sched, reference, last);
        for (std::size_t step = 1; step < last; ++step) {
            BOOST_TEST_INFO("Report step " << step);
            BOOST_CHECK(! sched.hasReportStep(step));
            BOOST_CHECK(sched[step].start_time() == reference[step].start_time());
            BOOST_CHECK(sched[step].events() == reference[step].events());
            BOOST_CHECK_THROW(sched[step].wells.size(), std::logic_error);
            BOOST_CHECK_THROW(sched[step].wellgroup_events(), std::logic_error);
            BOOST_CHECK_THROW(sched.getWell("P1", step), std::logic_error);
        }
    }

    for (std::size_t step = 0; step <= last; ++step) {
        distributor.beginReportStep(sched, step);
        if (comm().rank() == 0) {
            BOOST_CHECK(! sched.isPartial());
            continue;
        }

        checkHeld(sched, reference, step);
        if (step < last) {
            checkHeld(sched, reference, step + 1);
        }
        if (step >= 3) {
            // Report steps before the previous one are dropped, except the
            // first one.
            BOOST_CHECK(! sched.hasReportStep(step - 2));
            BOOST_CHECK_THROW(sched[step - 2].wells.size(), std::logic_error);
        }
        checkHeld(sched, reference, 0);
        checkHeld(sched, reference, last);
    }

    // The new well of report step 2 is known in the last report step.
    if (comm().rank() != 0) {
        BOOST_CHECK(sched.back().wells.has("P2"));
    }
}

BOOST_AUTO_TEST_CASE(ChangesFromRankZero)
{
    BOOST_REQUIRE_EQUAL(comm().size(), 2);

    auto sched = makeSchedule();
    auto reference = sched;
    const auto last = sched.size() - 1;
    const std::size_t step = 2;

    Opm::ScheduleDistributor distributor;
    distributor.distribute(comm(), sched, {0});
    distributor.beginReportStep(sched, step);

    // Rank 0 alone changes the schedule, as with an action.
    if (comm().rank() == 0) {
        sched.shut_well("P1", step);
    }
    reference.shut_well("P1", step);
    BOOST_REQUIRE(reference.getWell("P1", step).getStatus() == Opm::Well::Status::SHUT);
    BOOST_REQUIRE(reference.getWell("P1", last).getStatus() == Opm::Well::Status::SHUT);

    distributor.sendChangesFrom(sched, step);

    if (comm().rank() == 0) {
        BOOST_CHECK(sched == reference);
    }
    else {
        for (const auto s : {step, step + 1, last}) {
            checkHeld(sched, reference, s);
            BOOST_CHECK(sched.getWell("P1", s).getStatus() == Opm::Well::Status::SHUT);
        }
    }

    // The next report step is then sent with the change.
    distributor.beginReportStep(sched, step + 1);
    distributor.beginReportStep(sched, step + 2);
    if (comm().rank() != 0) {
        checkHeld(sched, reference, step + 3);
        BOOST_CHECK(sched.getWell("P1", step + 3).getStatus() == Opm::Well::Status::SHUT);
    }
}

bool init_unit_test_func()
{
    return true;
}

int main(int argc, char** argv)
{
    Dune::MPIHelper::instance(argc, argv);
    return boost::unit_test::unit_test_main(&init_unit_test_func, argc, argv);
}
