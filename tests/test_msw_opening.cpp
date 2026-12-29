// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 Equinor ASA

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

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/
/*!
 * \file
 * \brief A closed multisegment well has to start at a real pressure when it is
 *        opened again, by a well test (WTEST) or by its cycle (WCYCLE).
 *
 * Closing a well sets its bottom hole pressure to zero. The initial content of
 * the segments is computed from their pressures and then kept. At zero pressure
 * the volume of the gas is not finite in this deck, and no solve can succeed.
 */

#define BOOST_TEST_MODULE MswOpening
#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Schedule/Events.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Schedule/Well/WellTestConfig.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>

#include <boost/test/unit_test.hpp>

#include <memory>
#include <string>
#include <vector>

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

using TypeTag = Opm::Properties::TTag::TestTypeTag;
using WellModel = Opm::BlackoilWellModel<TypeTag>;
using Opm::unit::day;

struct Model
{
    explicit Model(const std::vector<std::string>& options = {})
        : simulator(Opm::initSimulator<TypeTag>("MSW_OPENING.DATA", "test_msw_opening",
                                                /*threads_per_process=*/1, "normal", options))
    {
        simulator->model().applyInitialSolution();
        simulator->setEpisodeIndex(-1);
        simulator->setEpisodeLength(0.0);
        simulator->setTimeStepSize(day);
        simulator->model().invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);
        // In the first report step the schedule opens the wells, no test is needed for that.
        for (const int report_step : {0, 1}) {
            simulator->startNextEpisode(/*episodeStartTime=*/report_step * 10 * day, /*episodeLength=*/10 * day);
            wells().beginReportStep(report_step);
            beginTimeStep(report_step * 10);
        }
    }

    WellModel& wells()
    { return simulator->problem().wellModel(); }

    const auto& state(const std::string& name)
    { return wells().wellState().well(name); }

    //! \brief Tests closed wells, opens and closes wells by their cycle, and solves the opened wells
    void beginTimeStep(const double days)
    {
        simulator->setTime(days * day);
        simulator->problem().resetIterationForNewTimestep();
        wells().beginTimeStep();
        wells().commitWGState();
    }

    void close(const std::string& name)
    {
        wells().wellTestState().close_well(name, Opm::WellTestConfig::Reason::PHYSICAL, simulator->time());
        wells().wellState().shutWell(wells().wellState().index(name).value());
        wells().commitWGState();
        BOOST_REQUIRE_EQUAL(state(name).bhp, 0.0);
        BOOST_REQUIRE(!state(name).events.hasEvent(Opm::ScheduleEvents::REQUEST_OPEN_WELL));
    }

    std::unique_ptr<Opm::Simulator<TypeTag>> simulator;
};

//! \brief Closes the well and tells whether the well test of the next day opens it
bool isOpenedByTest(const std::string& name, const std::vector<std::string>& options = {})
{
    Model model(options);
    model.close(name);
    model.beginTimeStep(11);
    return !model.wells().wellTestState().well_is_closed(name);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(StandardWellIsOpenedByTest)
{
    BOOST_CHECK(isOpenedByTest("STANDARD"));
}

BOOST_AUTO_TEST_CASE(WellWithSegmentsIsOpenedByTest)
{
    BOOST_CHECK(isOpenedByTest("SEGMENTS"));
}

// The same without a change of the control inside the local solve, which is another function.
BOOST_AUTO_TEST_CASE(WellWithSegmentsIsOpenedByTestWithoutSwitching)
{
    BOOST_CHECK(isOpenedByTest("SEGMENTS", {"--local-well-solve-control-switching=false"}));
}

// The well rests on day 10 and flows again on day 11. At 20 sm3/day its bottom hole pressure is 176.6 bar: 200 bar in
// the cell, 22.3 bar less at the connection and 1.1 bar for the column of oil. It starts at 200 bar, and a solve that
// fails leaves the start. The default tolerance of the solve is 8.6 m3/day, too much for this comparison.
BOOST_AUTO_TEST_CASE(WellWithSegmentsIsSolvedWhenOpenedByCycle)
{
    Model model({"--tolerance-wells=1e-7"});
    BOOST_REQUIRE(model.state("CYCLED").status == Opm::Well::Status::SHUT);
    BOOST_REQUIRE_EQUAL(model.state("CYCLED").bhp, 0.0);

    model.beginTimeStep(11);
    BOOST_REQUIRE(model.state("CYCLED").status == Opm::Well::Status::OPEN);
    BOOST_CHECK_CLOSE(model.state("CYCLED").bhp / Opm::unit::barsa, 176.6, 1.0);
}
