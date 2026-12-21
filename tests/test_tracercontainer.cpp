// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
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

#include <config.h>

#define BOOST_TEST_MODULE Test_TracerContainer
#include <boost/test/unit_test.hpp>

#include <opm/simulators/flow/TracerContainer.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/EclipseState/TracerConfig.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>

#include <opm/material/fluidsystems/BlackOilDefaultFluidSystemIndices.hpp>
#include <opm/material/fluidsystems/BlackOilFluidSystem.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/output/data/Solution.hpp>

#include <string>
#include <vector>

namespace {

Opm::Deck tracerDeck(const std::string& runspec, const std::string& props)
{
    return Opm::Parser{}.parseString(R"(RUNSPEC
OIL
GAS
WATER
DIMENS
  1 1 2 /
EQLDIMS
  1 /
)" + runspec + R"(
GRID
DXV
  100 /
DYV
  100 /
DZV
  2*10 /
DEPTHZ
  4*1000 /
PORO
  2*0.2 /
PROPS
)" + props);
}

} // namespace

BOOST_AUTO_TEST_CASE(component_tracers_do_not_create_restart_fields)
{
    const auto deck = tracerDeck("COMPS\n  2 /", R"(
CNAMES
  C1 CO2 /
TRACER
  CT1 CO2 KG /
  WT WATER /
/
SOLUTION
TBLKCT1
  0.3 0.6 /
TBLKWT
  0.4 0.7 /
)");
    const auto state = Opm::EclipseState{deck};
    BOOST_REQUIRE_EQUAL(state.tracer().size(), 2U);
    Opm::TracerContainer<Opm::GenericOilGasWaterFluidSystem<double, 2, true>> container;
    container.allocate(2, state.tracer());
    Opm::data::Solution solution;
    container.outputRestart(solution, state.tracer());
    BOOST_CHECK(solution.empty());
}

BOOST_AUTO_TEST_CASE(black_oil_tracers_keep_free_and_solution_restart_fields)
{
    const auto deck = tracerDeck("DISGAS", R"(
TRACER
  OT GAS /
/
SOLUTION
TVDPSOT
  1000 0.3 /
)");
    const auto state = Opm::EclipseState{deck};
    using FluidSystem = Opm::BlackOilFluidSystem<double, Opm::BlackOilDefaultFluidSystemIndices>;
    FluidSystem::setEnableDissolvedGas(true);
    Opm::TracerContainer<FluidSystem> container;
    container.allocate(2, state.tracer());
    container.assignFreeConcentrations(0, [](unsigned) { return 0.2; });
    container.assignSolConcentrations(1, [](unsigned) { return 0.3; });
    Opm::data::Solution solution;
    container.outputRestart(solution, state.tracer());
    BOOST_CHECK(solution.data<double>("OTF") == (std::vector<double>{0.2, 0.0}));
    BOOST_CHECK(solution.data<double>("OTS") == (std::vector<double>{0.0, 0.3}));
}
