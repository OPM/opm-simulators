// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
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

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/
/*!
 * \file
 * \brief The inflow relation of a multisegment well must not depend on how its
 *        connections are distributed over the processes.
 *
 * On one process the well has all four connections. On two processes the first
 * connection is on one of them, and the other three are on the other one.
 */

#define BOOST_TEST_MODULE MswDistributedIpr
#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/simulators/flow/FlowGenericVanguard.hpp>
#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/utils/DeferredLogger.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>
#include <opm/simulators/wells/MultisegmentWell.hpp>

#include <boost/test/unit_test.hpp>

#include <string>
#include <vector>

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

using TypeTag = Opm::Properties::TTag::TestTypeTag;

// Gives access to protected members of the well.
struct WellAccess : public Opm::MultisegmentWell<TypeTag>
{
    static constexpr auto update = &WellAccess::updateIPR;
    static constexpr auto slope = &WellAccess::ipr_b_;
};

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(SlopeIsSumOverAllConnections)
{
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;

    const auto& comm = Opm::FlowGenericVanguard::comm();
    BOOST_REQUIRE_LE(comm.size(), 2);

    std::vector<std::string> options{};
    if (comm.size() == 2) {
        options = {
            "--allow-distributed-wells=true",
            "--external-partition=MSW_DISTRIBUTED_IPR.partition",
        };
    }

    auto simulator = Opm::initSimulator<TypeTag>("MSW_DISTRIBUTED_IPR.DATA",
                                                 "test_msw_distributed_ipr",
                                                 /*threads_per_process=*/1,
                                                 /*parsing_strictness=*/"normal",
                                                 options);
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(Opm::unit::day);
    simulator->problem().resetIterationForNewTimestep();
    simulator->model().invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);

    auto& well_model = simulator->problem().wellModel();
    well_model.beginReportStep(/*reportStepIdx=*/0);
    well_model.beginTimeStep();

    BOOST_REQUIRE_EQUAL(well_model.wellContainer().size(), 1);
    const auto& well = *well_model.wellContainer().front();
    BOOST_REQUIRE(well.wellEcl().isMultiSegment());

    // All four connections on one process, one and three on two processes.
    const int num_local = well.wellIndex().size();
    BOOST_REQUIRE_EQUAL(comm.sum(num_local), 4);
    BOOST_REQUIRE_EQUAL(comm.max(num_local), comm.size() == 1 ? 4 : 3);

    const auto& msw = dynamic_cast<const Opm::MultisegmentWell<TypeTag>&>(well);
    Opm::DeferredLogger logger{};
    (msw.*WellAccess::update)(*simulator, logger);

    // Connection factors 1 + 2 + 4 + 8 = 15, water viscosity 0.5 and formation volume
    // factor 1: 30 m3/d per bar.
    const auto water = FluidSystem::canonicalToActiveCompIdx
        (FluidSystem::solventComponentIndex(FluidSystem::waterPhaseIdx));
    BOOST_CHECK_CLOSE((msw.*WellAccess::slope)[water] * Opm::unit::day * Opm::unit::barsa,
                      30.0, 1e-6);
}
