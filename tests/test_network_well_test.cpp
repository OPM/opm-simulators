/*
  Copyright 2026 Equinor ASA

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 2 of the License, or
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
 * \brief Test of closed producers whose THP limit is the pressure of a network node (WTEST).
 *
 * In NETWORK_WELL_TEST.DATA the pressure of the reservoir is 250 bar and the wells lose 200 bar in the
 * tubing. So a well can flow if the pressure of its node is below 50 bar. The pressure of a node is
 * 65 bar without flow, 30 bar at 400 sm3/day, 25 bar at 800 sm3/day and 30 bar at 1200 sm3/day.
 */

#define BOOST_TEST_MODULE NetworkWellTest

#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Schedule/Well/WellTestConfig.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

namespace Opm::Properties::TTag {
    struct TestNetworkWellTestTypeTag {
        using InheritsFrom = std::tuple<TestTypeTag>;
    };
}

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

using TypeTag = Opm::Properties::TTag::TestNetworkWellTestTypeTag;
using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
using WellModel = Opm::BlackoilWellModel<TypeTag>;
using Opm::unit::barsa;
using Opm::unit::day;

struct NetworkWellTestFixture
{
    NetworkWellTestFixture()
        : simulator(Opm::initSimulator<TypeTag>("NETWORK_WELL_TEST.DATA", "test_network_well_test"))
    {
        simulator->model().applyInitialSolution();
        simulator->setEpisodeIndex(-1);
        simulator->setEpisodeLength(0.0);
        simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/10 * day);
        simulator->setTimeStepSize(day);
        wellModel().beginReportStep(/*timeStepIdx=*/0);
        beginTimeStep();

        // In the first report step the schedule opens the wells, no test is needed for that.
        simulator->setTime(10 * day);
        simulator->startNextEpisode(/*episodeStartTime=*/10 * day, /*episodeLength=*/10 * day);
        wellModel().beginReportStep(/*timeStepIdx=*/1);
        beginTimeStep();
    }

    WellModel& wellModel()
    { return simulator->problem().wellModel(); }

    void beginTimeStep()
    {
        simulator->problem().resetIterationForNewTimestep();
        wellModel().beginTimeStep();
    }

    //! \brief Close all wells for a physical reason, and begin a time step in which only these wells are tested.
    void testWells(const std::vector<std::string>& names)
    {
        for (const auto* name : {"WEAK", "STRONG", "ALONE", "LIMITED"}) {
            wellModel().wellTestState().close_well(name, Opm::WellTestConfig::Reason::PHYSICAL, simulator->time());
        }
        simulator->setTime(simulator->time() + day);
        for (const auto* name : {"WEAK", "STRONG", "ALONE", "LIMITED"}) {
            if (std::ranges::find(names, name) == names.end()) {
                // The next test of a well comes a day after it was closed.
                wellModel().wellTestState().open_well(name);
                wellModel().wellTestState().close_well(name, Opm::WellTestConfig::Reason::PHYSICAL, simulator->time());
            }
        }
        wellModel().commitWGState();
        beginTimeStep();
    }

    bool isOpen(const std::string& name)
    { return wellModel().wellState().isOpen(name) && !wellModel().wellTestState().well_is_closed(name); }

    //! \brief Oil production in sm3/day
    double oilRate(const std::string& name)
    {
        const auto oil_pos = FluidSystem::canonicalToActivePhaseIdx(FluidSystem::oilPhaseIdx);
        return -wellModel().wellState().well(name).surface_rates[oil_pos] * day;
    }

    //! \brief Pressure of a node in bar
    double nodePressure(const std::string& name)
    { return wellModel().network().nodePressures().at(name) / barsa; }

    //! \brief THP limit in bar of an open well if it produces the given oil rate, in sm3/day
    double limitAtRate(const std::string& name, const double oil_rate, const double lift_gas_rate = 0.0)
    {
        std::vector<double> rates(FluidSystem::numActivePhases(), 0.0);
        rates[FluidSystem::canonicalToActivePhaseIdx(FluidSystem::oilPhaseIdx)] = -oil_rate / day;
        return wellModel().network().thpLimitAtRate(wellModel().getWell(name), rates, lift_gas_rate / day,
                                                    /*report_step=*/1) / barsa;
    }

    std::unique_ptr<Opm::Simulator<TypeTag>> simulator;
};

} // anonymous namespace

BOOST_FIXTURE_TEST_SUITE(NetworkWellTest, NetworkWellTestFixture)

BOOST_AUTO_TEST_CASE(LimitIsTheNodePressureAtTheRateOfTheWell)
{
    for (const auto* name : {"WEAK", "STRONG", "ALONE", "LIMITED"}) {
        std::ranges::fill(wellModel().wellState().well(name).surface_rates, 0.0);
    }
    wellModel().network().updateLeafInflows(/*report_step=*/1);
    BOOST_CHECK_CLOSE(limitAtRate("STRONG", 0.0), 65.0, 1e-6);
    BOOST_CHECK_CLOSE(limitAtRate("STRONG", 400.0), 30.0, 1e-6);
    BOOST_CHECK_CLOSE(limitAtRate("STRONG", 1200.0), 30.0, 1e-6);

    // The rate of the other well of the node is added, the present rate of the well itself is replaced.
    const auto oil_pos = FluidSystem::canonicalToActivePhaseIdx(FluidSystem::oilPhaseIdx);
    wellModel().wellState().well("WEAK").surface_rates[oil_pos] = -400.0 / day;
    wellModel().wellState().well("STRONG").surface_rates[oil_pos] = -200.0 / day;
    wellModel().network().updateLeafInflows(/*report_step=*/1);
    BOOST_CHECK_CLOSE(limitAtRate("STRONG", 0.0), 30.0, 1e-6);
    BOOST_CHECK_CLOSE(limitAtRate("STRONG", 400.0), 25.0, 1e-6);
    BOOST_CHECK_CLOSE(limitAtRate("WEAK", 0.0), 45.0, 1e-6);
    BOOST_CHECK_CLOSE(limitAtRate("ALONE", 400.0), 30.0, 1e-6);

    // The rate of a well that is closed does not count.
    wellModel().wellTestState().close_well("WEAK", Opm::WellTestConfig::Reason::PHYSICAL, simulator->time());
    wellModel().network().updateLeafInflows(/*report_step=*/1);
    BOOST_CHECK_CLOSE(limitAtRate("STRONG", 0.0), 65.0, 1e-6);
}

// G2 adds the lift gas of its wells to the flow in the pipe, G1 does not.
BOOST_AUTO_TEST_CASE(LiftGasChangesTheLimit)
{
    for (const auto* name : {"WEAK", "STRONG", "ALONE", "LIMITED"}) {
        std::ranges::fill(wellModel().wellState().well(name).surface_rates, 0.0);
    }
    wellModel().network().updateLeafInflows(/*report_step=*/1);
    BOOST_CHECK_CLOSE(limitAtRate("STRONG", 400.0, 20000.0), 30.0, 1e-6);
    BOOST_CHECK_CLOSE(limitAtRate("ALONE", 400.0, 20000.0), 25.0, 1e-6);
}

// 39.2 * (50 - pressure) = rate and pressure = 25 + (rate - 800) / 80 give 921 sm3/day at 26.5 bar.
BOOST_AUTO_TEST_CASE(WellIsOpenedAtThePressureOfItsRate)
{
    testWells({"STRONG"});
    BOOST_CHECK(isOpen("STRONG"));
    BOOST_CHECK_CLOSE(oilRate("STRONG"), 921.0, 0.5);
    BOOST_CHECK_CLOSE(nodePressure("G1"), 26.5, 0.5);
    BOOST_CHECK_CLOSE(nodePressure("G2"), 65.0, 1e-6);
}

// At 3.92 * (50 - pressure) sm3/day the pressure of the node is always above 50 bar.
BOOST_AUTO_TEST_CASE(WellWithoutARateIsRefused)
{
    testWells({"WEAK", "ALONE"});
    BOOST_CHECK(!isOpen("WEAK"));
    BOOST_CHECK(!isOpen("ALONE"));
}

// Without its limit of 400 sm3/day the well would flow about 4300 sm3/day. The node pressure is 69 bar at that
// rate, at 400 sm3/day it is 30 bar and the well has 34 bar.
BOOST_AUTO_TEST_CASE(PressureIsThatOfTheRateWithAllLimitsOfTheWell)
{
    testWells({"LIMITED"});
    BOOST_CHECK(isOpen("LIMITED"));
    BOOST_CHECK_CLOSE(oilRate("LIMITED"), 400.0, 0.1);
    BOOST_CHECK_CLOSE(nodePressure("G3"), 30.0, 0.1);
}

// WEAK comes first and is refused. It can flow after STRONG has been opened, ALONE has another pipe.
BOOST_AUTO_TEST_CASE(RefusedWellIsTestedAgainAfterAnotherIsOpened)
{
    testWells({"WEAK", "STRONG", "ALONE"});
    BOOST_CHECK(isOpen("STRONG"));
    BOOST_CHECK(isOpen("WEAK"));
    BOOST_CHECK(!isOpen("ALONE"));
    BOOST_CHECK_GT(oilRate("WEAK"), 80.0);
    BOOST_CHECK_CLOSE(nodePressure("G1"), 27.6, 0.5);
}

BOOST_AUTO_TEST_SUITE_END()
