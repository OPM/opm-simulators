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
 * \brief A multisegment well whose pressure is far from the solution has to be
 *        solved, although the pressure change per iteration is limited.
 *
 * The segment pressures change by at most 10 bar per iteration. If the rate target is
 * out of reach, each of these steps removes only a small part of the missing rate, so
 * the residual changes by less than one percent. That must not be taken for stagnation:
 * the iterations have to go on until the well meets its bottom hole pressure limit.
 */

#define BOOST_TEST_MODULE MswFarPressure
#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>

#include <boost/test/unit_test.hpp>

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

BOOST_AUTO_TEST_CASE(InjectorReachesItsPressureLimit)
{
    using TypeTag = Opm::Properties::TTag::TestTypeTag;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;

    auto simulator = Opm::initSimulator<TypeTag>("MSW_FAR_PRESSURE.DATA");
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(Opm::unit::day);
    simulator->problem().resetIterationForNewTimestep();
    simulator->model().invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);

    auto& wellModel = simulator->problem().wellModel();
    wellModel.beginReportStep(/*reportStepIdx=*/0);
    // Solves the equations of the new well. It starts under rate control, at the pressure
    // of the cell (200 bar), and needs more than 20 iterations to get to its limit of 420 bar.
    wellModel.beginTimeStep();

    const auto& well = *wellModel.wellContainer().front();
    BOOST_REQUIRE(well.wellEcl().isMultiSegment());

    const auto& ws = wellModel.wellState().well(well.name());
    BOOST_CHECK(ws.injection_cmode == Opm::Well::InjectorCMode::BHP);
    BOOST_CHECK_CLOSE(ws.bhp / Opm::unit::barsa, 420.0, 1e-6);
    // 2 m3/d per bar times 221.5 bar, of which 1.5 bar come from the column in the well.
    const auto water = FluidSystem::canonicalToActivePhaseIdx(FluidSystem::waterPhaseIdx);
    BOOST_CHECK_CLOSE(ws.surface_rates[water] * Opm::unit::day, 443.0, 0.1);
}
