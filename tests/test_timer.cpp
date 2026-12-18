/*
  Copyright 2012 SINTEF ICT, Applied Mathematics.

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

#define NVERBOSE  // Suppress own messages when throw()ing

#define BOOST_TEST_MODULE OPM-TimerTest

#include <boost/test/unit_test.hpp>
#include <boost/date_time/posix_time/posix_time.hpp>

#include <opm/simulators/timestepping/AdaptiveTimeStepping.hpp>
#include <opm/simulators/timestepping/SimulatorTimer.hpp>

#include <opm/common/Exceptions.hpp>

#include <opm/input/eclipse/EclipseState/Aquifer/NumericalAquifer/NumericalAquifers.hpp>
#include <opm/input/eclipse/EclipseState/Grid/EclipseGrid.hpp>
#include <opm/input/eclipse/EclipseState/Grid/FieldPropsManager.hpp>
#include <opm/input/eclipse/EclipseState/Tables/TableManager.hpp>

#include <opm/input/eclipse/Python/Python.hpp>

#include <opm/input/eclipse/Schedule/Schedule.hpp>

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>

#include <opm/input/eclipse/Parser/Parser.hpp>

#include <memory>
#include <string>

BOOST_AUTO_TEST_CASE(CreateTimer)
{
    const std::string filename1 = "TESTTIMER.DATA";
    const auto parserDeck = Opm::Parser{}.parseFile( filename1);

    // Must be mutable.
    Opm::EclipseGrid grid(10,10,10);

    const Opm::FieldPropsManager fp {
        parserDeck,
        Opm::Phases{true, true, true},
        grid,
        Opm::TableManager{}
    };

    const Opm::Runspec runspec { parserDeck };
    const Opm::Schedule schedule {
        parserDeck, grid, fp,
        Opm::NumericalAquifers{},
        runspec, std::make_shared<Opm::Python>()
    };

    Opm::SimulatorTimer simtimer;

    boost::gregorian::date defaultStartDate( 2012, 1, 1);
    BOOST_CHECK_EQUAL(  boost::posix_time::ptime(defaultStartDate), simtimer.currentDateTime() );

    simtimer.init(schedule);
    boost::gregorian::date startDate( 2014, 3, 26);
    BOOST_CHECK_EQUAL(  boost::posix_time::ptime(startDate), simtimer.currentDateTime() );

    BOOST_CHECK_EQUAL( 0, simtimer.currentStepNum() );
    BOOST_CHECK_EQUAL( 0., simtimer.simulationTimeElapsed() );
    BOOST_CHECK_EQUAL( 125, simtimer.numSteps() );
    // 1200 + 1000 * 365 * 5
    BOOST_CHECK_EQUAL( 1826200, Opm::unit::convert::to(simtimer.totalTime(), Opm::unit::day) );
    BOOST_CHECK_EQUAL( 0., Opm::unit::convert::to(simtimer.simulationTimeElapsed(), Opm::unit::day) );

    double testCurrentTime = 0.;
    BOOST_CHECK_EQUAL( Opm::unit::convert::to(testCurrentTime, Opm::unit::day),
                       Opm::unit::convert::to(simtimer.simulationTimeElapsed(), Opm::unit::day) );

    for ( int i = 0; i < simtimer.numSteps(); ++i ) {
        BOOST_CHECK_EQUAL( i, simtimer.currentStepNum() );
        BOOST_CHECK_EQUAL( Opm::unit::convert::to(testCurrentTime, Opm::unit::minute),
                           Opm::unit::convert::to(simtimer.simulationTimeElapsed(), Opm::unit::minute) );
        testCurrentTime += simtimer.currentStepLength();
        ++simtimer;
    }

    for ( int i = 0; i <= simtimer.numSteps(); ++i ) {
        simtimer.setCurrentStepNum(i);
        BOOST_CHECK_EQUAL( i, simtimer.currentStepNum() );
    }

    BOOST_CHECK_EQUAL( true, simtimer.done() );
    simtimer.setCurrentStepNum(0);
    BOOST_CHECK_EQUAL( false, simtimer.done() );
    BOOST_CHECK_EQUAL( 0., Opm::unit::convert::to(simtimer.simulationTimeElapsed(), Opm::unit::day) );

    simtimer.setCurrentStepNum(125);
    BOOST_CHECK_EQUAL( Opm::unit::convert::to(simtimer.simulationTimeElapsed(), Opm::unit::day),
                       Opm::unit::convert::to(simtimer.totalTime(), Opm::unit::day) );

    boost::gregorian::date endDate( 7014, 3, 14);
    BOOST_CHECK_EQUAL ( simtimer.currentDateTime(), boost::posix_time::ptime(endDate));

    int i = 0;
    double testCurrentTime1 = 0.;
    double testCurrentTime2 = 0.;
    simtimer.setCurrentStepNum(0);

    while (!simtimer.done()) {
        testCurrentTime1 += simtimer.currentStepLength();
        BOOST_CHECK_EQUAL( i, simtimer.currentStepNum() );
        ++i;
        ++simtimer;
        testCurrentTime2 += simtimer.stepLengthTaken();
        BOOST_CHECK_EQUAL( Opm::unit::convert::to(testCurrentTime1, Opm::unit::minute),
                           Opm::unit::convert::to(simtimer.simulationTimeElapsed(), Opm::unit::minute) );
        BOOST_CHECK_EQUAL( Opm::unit::convert::to(testCurrentTime2, Opm::unit::minute),
                           Opm::unit::convert::to(simtimer.simulationTimeElapsed(), Opm::unit::minute) );
    }

    BOOST_CHECK_EQUAL( true, simtimer.done() );
    BOOST_CHECK_EQUAL( Opm::unit::convert::to(testCurrentTime1, Opm::unit::minute),
                       Opm::unit::convert::to(simtimer.totalTime(), Opm::unit::minute) );
    BOOST_CHECK_EQUAL( Opm::unit::convert::to(testCurrentTime2, Opm::unit::minute),
                       Opm::unit::convert::to(simtimer.totalTime(), Opm::unit::minute) );
}

BOOST_AUTO_TEST_CASE(EndStepStopsEarly)
{
    const std::string filename1 = "TESTTIMER.DATA";
    const auto parserDeck = Opm::Parser{}.parseFile( filename1);

    Opm::EclipseGrid grid(10,10,10);

    const Opm::FieldPropsManager fp {
        parserDeck,
        Opm::Phases{true, true, true},
        grid,
        Opm::TableManager{}
    };

    const Opm::Runspec runspec { parserDeck };
    const Opm::Schedule schedule {
        parserDeck, grid, fp,
        Opm::NumericalAquifers{},
        runspec, std::make_shared<Opm::Python>()
    };

    // Negative end step: run the whole schedule, as before.
    Opm::SimulatorTimer full;
    full.init(schedule, 0, -1);
    BOOST_CHECK_EQUAL( 125, full.numSteps() );
    int nfull = 0;
    while (!full.done()) { ++full; ++nfull; }
    BOOST_CHECK_EQUAL( 125, nfull );

    // Stop after report step 10.  numSteps() still describes the schedule.
    Opm::SimulatorTimer capped;
    capped.init(schedule, 0, 10);
    BOOST_CHECK_EQUAL( 125, capped.numSteps() );
    int ncapped = 0;
    while (!capped.done()) { ++capped; ++ncapped; }
    BOOST_CHECK_EQUAL( 10, ncapped );
    BOOST_CHECK_EQUAL( 10, capped.currentStepNum() );

    // An end step at or before the restart step stops immediately.
    Opm::SimulatorTimer none;
    none.init(schedule, 0, 0);
    BOOST_CHECK_EQUAL( true, none.done() );
}

BOOST_AUTO_TEST_CASE(TuningMinimumAfterConvergedStep)
{
    using Opm::detail::applyTuningMinimum;
    using Opm::unit::day;
    const auto start = boost::posix_time::ptime(boost::gregorian::date(2003, 10, 1));
    Opm::AdaptiveSimulatorTimer timer(start, 13 * day, day, 0.18 * day, 1);
    ++timer;

    const auto proposed = 0.06825 * day;
    const auto minimum = 0.1 * day;
    const auto next = applyTuningMinimum(timer, proposed, minimum);
    BOOST_CHECK_EQUAL(next, minimum);
    timer.provideTimeStepEstimate(next);
    ++timer;
    BOOST_CHECK_CLOSE(timer.simulationTimeElapsed() / day, 1.28, 1e-10);
    BOOST_CHECK_EQUAL(applyTuningMinimum(timer, day, minimum), day);
}

BOOST_AUTO_TEST_CASE(TuningMinimumOnRetry)
{
    using Opm::detail::tuningRetryStep;
    using Opm::unit::day;
    const auto start = boost::posix_time::ptime(boost::gregorian::date(2003, 10, 1));
    const double minimum = 0.1 * day;
    const double choppable = 0.15 * day;
    Opm::AdaptiveSimulatorTimer timer(start, day, day, 0.3 * day, 1, day, minimum);
    timer.setLastStepFailed(true);
    const auto retry = [&](double dt) {
        return tuningRetryStep(timer, dt, minimum, choppable, "Newton failure");
    };

    BOOST_CHECK_EQUAL(retry(0.18 * day), 0.18 * day);
    BOOST_CHECK_THROW(retry(timer.currentStepLength()), Opm::TimeSteppingBreakdown);
    timer.provideTimeStepEstimate(retry(0.03 * day));
    BOOST_CHECK_EQUAL(timer.currentStepLength(), minimum);
    // The retry failed at TSMINZ. Even a smaller TSMCHP cannot allow another cut.
    BOOST_CHECK_THROW(tuningRetryStep(timer, 0.01 * day, minimum, 0.05 * day, "failure"),
                      Opm::TimeSteppingBreakdown);

    // TSMCHP applies to the step before the cut.
    timer.setCurrentStepLength(0.12 * day);
    BOOST_CHECK_THROW(retry(0.012 * day), Opm::TimeSteppingBreakdown);
    timer.setCurrentStepLength(choppable);
    BOOST_CHECK_EQUAL(retry(0.015 * day), minimum);
}

BOOST_AUTO_TEST_CASE(TuningRetryMustAdvanceTime)
{
    const auto start = boost::posix_time::ptime(boost::gregorian::date(2003, 10, 1));
    Opm::AdaptiveSimulatorTimer timer(start, 100.0, 1.0e16, 10.0, 1);
    BOOST_CHECK_THROW(Opm::detail::tuningRetryStep(timer, 0.01, 0.1, 0.15, "failure"),
                      Opm::TimeSteppingBreakdown);
}

BOOST_AUTO_TEST_CASE(TuningRetryNearReportBoundary)
{
    using Opm::unit::day;
    const auto start = boost::posix_time::ptime(boost::gregorian::date(2003, 10, 1));
    const double minimum = 0.1 * day;
    for (const double remaining : {0.104 * day, 0.14 * day}) {
        Opm::AdaptiveSimulatorTimer timer(start, remaining, day, remaining, 1, day, minimum);
        timer.setLastStepFailed(true);
        const double retry = Opm::detail::tuningRetryStep(timer, remaining * 0.1,
                                                          minimum, minimum, "failure");
        timer.provideTimeStepEstimate(retry);
        BOOST_CHECK_EQUAL(timer.currentStepLength(), minimum);
        ++timer;
        timer.setLastStepFailed(false);
        timer.provideTimeStepEstimate(minimum);
        BOOST_CHECK_CLOSE(timer.currentStepLength(), remaining - minimum, 1e-9);
        ++timer;
        BOOST_CHECK(timer.done());
    }
}

BOOST_AUTO_TEST_CASE(TuningMinimumAvoidsTwoShortSteps)
{
    using Opm::unit::day;
    const auto start = boost::posix_time::ptime(boost::gregorian::date(2003, 10, 1));
    const double minimum = 0.1 * day;
    Opm::AdaptiveSimulatorTimer timer(start, 0.32 * day, day, 0.18 * day, 1, day, minimum);
    ++timer;
    timer.provideTimeStepEstimate(Opm::detail::applyTuningMinimum(timer, 0.06825 * day, minimum));
    BOOST_CHECK_EQUAL(timer.currentStepLength(), minimum);

    // Keep the existing balanced split when TUNING is disabled.
    Opm::AdaptiveSimulatorTimer untuned(start, 0.14 * day, day, minimum, 1);
    BOOST_CHECK_CLOSE(untuned.currentStepLength(), 0.07 * day, 1e-10);
}

BOOST_AUTO_TEST_CASE(TuningMinimumAtReportBoundary)
{
    using Opm::detail::applyTuningMinimum;
    using Opm::unit::day;
    const auto start = boost::posix_time::ptime(boost::gregorian::date(2003, 10, 1));
    Opm::AdaptiveSimulatorTimer timer(start, 0.15 * day, day, 0.1 * day, 1);
    ++timer;
    timer.provideTimeStepEstimate(applyTuningMinimum(timer, 0.02 * day, 0.1 * day));
    BOOST_CHECK_CLOSE(timer.currentStepLength() / day, 0.05, 1e-10);
    ++timer;
    BOOST_CHECK(timer.done());
    BOOST_CHECK_EQUAL(applyTuningMinimum(timer, 0.02 * day, 0.1 * day),
                      0.02 * day);
}
