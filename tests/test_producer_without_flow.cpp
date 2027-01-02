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
 * \brief A producer that had no flow has to be solved with its present group
 *        target before its own limits are checked.
 *
 * If the group target of a producer was zero, the well has no flow, and its THP is
 * that of a well without flow, here below the THP limit. That says nothing about the
 * present target. The well must not change to THP control, where it would produce
 * much more than its group asks for. The expected rate is the target of the group
 * in PRODUCER_WITHOUT_FLOW.DATA, 100 m3/day.
 */

#define BOOST_TEST_MODULE ProducerWithoutFlow

#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <tuple>

namespace Opm::Properties::TTag {
    struct TestProducerWithoutFlowTypeTag {
        using InheritsFrom = std::tuple<TestTypeTag>;
    };
}

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

BOOST_AUTO_TEST_CASE(StaysUnderGroupControl)
{
    using TypeTag = Opm::Properties::TTag::TestProducerWithoutFlowTypeTag;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using WellInterface = Opm::WellInterface<TypeTag>;

    auto simulator = Opm::initSimulator<TypeTag>("PRODUCER_WITHOUT_FLOW.DATA", "test_producer_without_flow");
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

    BOOST_REQUIRE_EQUAL(wellModel.wellContainer().size(), 1U);
    auto& well = *wellModel.wellContainer().front();
    auto& wellState = wellModel.wellState();
    auto& ws = wellState.well("PROD");

    const auto& groupStateHelper = wellModel.groupStateHelper();
    const auto logger_guard = groupStateHelper.pushLogger();

    // As after a group target of zero: no flow, and a THP below the limit.
    ws.production_cmode = Opm::Well::ProducerCMode::GRUP;
    std::ranges::fill(ws.surface_rates, 0.0);
    std::ranges::fill(ws.reservoir_rates, 0.0);
    ws.bhp = 250.0 * Opm::unit::barsa;
    ws.thp = 2.0 * Opm::unit::barsa;

    // The present target of the group.
    wellModel.updateAndCommunicateGroupData(/*reportStepIdx=*/0, /*update_wellgrouptarget=*/true);
    BOOST_REQUIRE(ws.group_target.has_value());
    well.updatePrimaryVariables(groupStateHelper);

    const bool changed = well.updateWellControl(*simulator, WellInterface::IndividualOrGroup::Individual,
                                                groupStateHelper, wellState);
    BOOST_CHECK(!changed);
    BOOST_CHECK(ws.production_cmode == Opm::Well::ProducerCMode::GRUP);

    const auto oil = FluidSystem::canonicalToActivePhaseIdx(FluidSystem::oilPhaseIdx);
    BOOST_CHECK_CLOSE(-ws.surface_rates[oil] * Opm::unit::day, 100.0, 1e-3);
    BOOST_CHECK_GT(ws.thp, 10.0 * Opm::unit::barsa);
}
