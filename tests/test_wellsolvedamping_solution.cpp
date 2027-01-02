/*
  Copyright 2026 Equinor ASA.
  Created by Artur Castiel.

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
/*!
 * \file
 * \brief The damping of the inner solve changes the iterations, not the solution.
 *
 * A well under THP control is solved twice from the same start, with and without
 * damping. At the start the well is stable, but not yet at half its rates, so the
 * damping is used. Newton's method finds the stable solution from there as well.
 */

#define BOOST_TEST_MODULE WellSolveDampingSolution
#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <string>

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

using TypeTag = Opm::Properties::TTag::TestTypeTag;
using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
using WellInterface = Opm::WellInterface<TypeTag>;

//! Gives the test access to the damping of a well.
struct DampingAccess : public WellInterface
{
    static Opm::WellSolveDamping<Scalar>& damping(WellInterface& well)
    { return well.*(&DampingAccess::solve_damping_); }
};

struct Solution
{
    bool converged;  //!< Whether the well was solved
    bool damped;     //!< Whether an iteration was damped
    double bhp;      //!< Bottom hole pressure in bar
    double oil_rate; //!< Oil production rate in m3/d
};

//! Solves one well under THP control from 120 m3/d and the pressure of the lift curve at that rate.
Solution solveWell(const std::string& name, const bool damping)
{
    const std::string use_damping = damping ? "true" : "false";
    auto simulator = Opm::initSimulator<TypeTag>("WELL_SOLVE_DAMPING.DATA",
                                                 "test_wellsolvedamping_solution",
                                                 /*threads_per_process=*/1,
                                                 /*parsing_strictness=*/"normal",
                                                 {"--damp-inner-well-iterations-under-thp=" + use_damping,
                                                  "--tolerance-wells=1e-9"});
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(Opm::unit::day);
    simulator->problem().resetIterationForNewTimestep();
    simulator->model().invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);

    auto& wellModel = simulator->problem().wellModel();
    wellModel.beginReportStep(/*reportStepIdx=*/0);
    wellModel.beginTimeStep();

    const auto& wells = wellModel.wellContainer();
    const auto pos = std::find_if(wells.begin(), wells.end(),
                                  [&name](const auto& candidate) { return candidate->name() == name; });
    BOOST_REQUIRE(pos != wells.end());
    auto& well = **pos;

    auto& wellState = wellModel.wellState();
    auto& ws = wellState.well(name);
    BOOST_REQUIRE(ws.production_cmode == Opm::Well::ProducerCMode::THP);
    BOOST_REQUIRE(!well.wellIsStopped());

    const auto oil = FluidSystem::canonicalToActivePhaseIdx(FluidSystem::oilPhaseIdx);
    const auto& groupStateHelper = wellModel.groupStateHelper();
    const auto logger_guard = groupStateHelper.pushLogger();

    // The stability test needs the inflow of the solved well.
    well.updateIPRImplicit(*simulator, groupStateHelper, wellState);

    const double scale = -120.0 * Opm::unit::cubic(Opm::unit::meter) / Opm::unit::day / ws.surface_rates[oil];
    for (auto* rates : {&ws.surface_rates, &ws.segments.rates}) {
        for (auto& rate : *rates) {
            rate *= scale;
        }
    }
    const double pressure_change = 156.0 * Opm::unit::barsa - ws.bhp;
    ws.bhp += pressure_change;
    for (auto& pressure : ws.segments.pressure) {
        pressure += pressure_change;
    }

    // Count only this solve, not those of beginTimeStep().
    DampingAccess::damping(well).resetUsed();
    const auto damping_allowed = DampingAccess::damping(well).allow();
    const auto controls = well.wellEcl().productionControls(simulator->vanguard().summaryState());
    const bool converged = well.iterateWellEqWithSwitching(*simulator, simulator->timeStepSize(),
                                                           Opm::Well::InjectionControls(0), controls,
                                                           groupStateHelper, wellState,
                                                           /*fixed_control=*/true,
                                                           /*fixed_status=*/true,
                                                           /*solving_with_zero_rate=*/false);

    return { converged, DampingAccess::damping(well).used(),
             ws.bhp / Opm::unit::barsa, -ws.surface_rates[oil] * Opm::unit::day };
}

void checkSameSolution(const std::string& name)
{
    const auto newton = solveWell(name, /*damping=*/false);
    BOOST_CHECK(newton.converged);
    BOOST_CHECK(!newton.damped);
    // The stable solution: 1.995 * (250 - p) = q and p = 140 + 0.15 * (q - 200)
    BOOST_CHECK_CLOSE(newton.oil_rate, 215.0, 1.0);
    BOOST_CHECK_CLOSE(newton.bhp, 142.2, 1.0);

    const auto damped = solveWell(name, /*damping=*/true);
    BOOST_CHECK(damped.converged);
    BOOST_CHECK(damped.damped);
    // The pressure equations of a multisegment well are solved to 0.01 bar.
    BOOST_CHECK_CLOSE(damped.oil_rate, newton.oil_rate, 0.05);
    BOOST_CHECK_CLOSE(damped.bhp, newton.bhp, 0.05);
}

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(StandardWell)
{
    checkSameSolution("STD");
}

BOOST_AUTO_TEST_CASE(MultisegmentWell)
{
    checkSameSolution("MSW");
}
