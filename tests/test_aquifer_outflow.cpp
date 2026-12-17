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

/*!
 * \file
 * \brief Test of the flow from a cell into an analytic aquifer.
 *
 * In aquifer_outflow.DATA, cell (3,1,1) is connected to a Fetkovich aquifer
 * and cell (3,2,1) to a Carter-Tracy aquifer, both at 100 bar.
 */

#define BOOST_TEST_MODULE AquiferOutflow
#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Units/Units.hpp>
#include <opm/models/parallel/threadmanager.hpp>
#include <opm/simulators/flow/FlowProblemBlackoil.hpp>

#include <boost/test/data/test_case.hpp>
#include <boost/test/unit_test.hpp>

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

using TypeTag = Opm::Properties::TTag::TestTypeTag;
using Evaluation = Opm::GetPropType<TypeTag, Opm::Properties::Evaluation>;
using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
using Indices = Opm::GetPropType<TypeTag, Opm::Properties::Indices>;
using RateVector = Opm::GetPropType<TypeTag, Opm::Properties::RateVector>;

// Cells (3,1,1) and (3,2,1). All cells of the deck are active.
constexpr int aquiferCells[] = {2, 5};

auto initSimulator()
{
    auto simulator = Opm::initSimulator<TypeTag>("aquifer_outflow.DATA",
                                                 "test_aquifer_outflow",
                                                 /*threads_per_process=*/1,
                                                 /*parsing_strictness=*/"normal",
                                                 {"--enable-ecl-output=false"});
    // Apply the number of threads, also if the environment sets another one.
    Opm::ThreadManager::init();
    return simulator;
}

} // Anonymous namespace

BOOST_DATA_TEST_CASE(OutflowFollowsRelativePermeability, aquiferCells, cell)
{
    const auto simulator = initSimulator();
    auto& model = simulator->model();
    auto& aquiferModel = simulator->problem().mutableAquiferModel();

    const auto setCell = [&](const double pressure, const double sw)
    {
        auto& priVars = model.solution(/*timeIdx=*/0)[cell];
        priVars[Indices::pressureSwitchIdx] = pressure * Opm::unit::barsa;
        priVars[Indices::waterSwitchIdx] = sw;
        model.invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);
    };

    const auto influx = [&](const double pressure, const double sw) -> Evaluation
    {
        setCell(pressure, sw);
        RateVector rates(0.0);
        aquiferModel.addToSource(rates, cell, /*timeIdx=*/0);
        return rates[Indices::conti0EqIdx
                     + FluidSystem::canonicalToActiveCompIdx(FluidSystem::waterCompIdx)];
    };

    // Start the time step in equilibrium with the aquifer.
    model.applyInitialSolution();
    simulator->setTimeStepSize(Opm::unit::day);
    setCell(100.0, 1.0);
    aquiferModel.beginTimeStep();

    // Flow from the aquifer does not depend on the saturation in the cell.
    const double inflow = influx(90.0, 1.0).value();
    BOOST_CHECK_GT(inflow, 0.0);
    BOOST_CHECK_CLOSE(influx(90.0, 0.2).value(), inflow, 1e-8);

    // The same pressure difference the other way. The rate follows the relative
    // permeability: linear, from zero at a saturation of 0.2 to 0.8 at 1. The
    // latter gives the same rate as the flow from the aquifer.
    for (const double sw : {1.0, 0.6, 0.2}) {
        const auto outflow = influx(110.0, sw);
        BOOST_CHECK_SMALL(outflow.value() + (sw - 0.2) / 0.8 * inflow, 1e-8 * inflow);
    }

    // The Jacobian needs the derivative with respect to the saturation.
    BOOST_CHECK_CLOSE(influx(110.0, 0.6).derivative(Indices::waterSwitchIdx), -inflow / 0.8, 1e-8);
}

BOOST_AUTO_TEST_CASE(CellKeepsItsImmobileWater)
{
    const auto simulator = initSimulator();
    simulator->run();

    for (const int cell : aquiferCells) {
        const auto& fs = simulator->model().intensiveQuantities(cell, /*timeIdx=*/0).fluidState();
        const double sw = fs.saturation(FluidSystem::waterPhaseIdx).value();
        // The gas has pushed out the mobile water, and nothing more.
        BOOST_CHECK_CLOSE(sw, 0.2, 1.0);
    }
}
