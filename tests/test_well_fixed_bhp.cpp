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
*/
/*!
 * \file
 * \brief The well head pressure that is stored after a well was solved at a
 *        fixed bottom hole pressure.
 */
#define BOOST_TEST_MODULE WellFixedBhp
#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>
#include <opm/simulators/wells/StandardWell.hpp>

#include <boost/test/unit_test.hpp>

#include <algorithm>

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

using TypeTag = Opm::Properties::TTag::TestTypeTag;

// Gives access to a protected function of the well.
struct WellAccess : public Opm::StandardWell<TypeTag>
{
    static constexpr auto solve = &WellAccess::solveWellWithBhp;
};

constexpr double thp_limit = 30.0 * Opm::unit::barsa;

} // Anonymous namespace

// A well that returns to THP control has its THP limit as THP. On rate control it keeps the THP that
// belongs to the given BHP. GLIFT1.DATA, report step 5: B-1H has a VFP table and a THP limit of 30 bar.
BOOST_AUTO_TEST_CASE(ThpLimitRestoredWithThpControl)
{
    using PMode = Opm::Well::ProducerCMode;

    const int report_step = 5;
    auto simulator = Opm::initSimulator<TypeTag>("GLIFT1.DATA", "test_well_fixed_bhp");
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(43200);
    simulator->problem().resetIterationForNewTimestep();
    simulator->setEpisodeIndex(report_step);
    auto& well_model = simulator->problem().wellModel();
    well_model.beginReportStep(report_step);
    well_model.beginTimeStep();
    auto logger_guard = well_model.groupStateHelper().pushLogger();
    well_model.calculateExplicitQuantities();

    const auto& wells = well_model.localNonshutWells();
    const auto well = std::ranges::find_if(wells, [](const auto& w) { return w->name() == "B-1H"; });
    BOOST_REQUIRE(well != wells.end());
    auto& ws = well_model.wellState().well("B-1H");

    const auto thp_after_solve = [&](const PMode control, const double bhp)
    {
        ws.production_cmode = control;
        ws.thp = thp_limit;
        const bool converged = ((**well).*WellAccess::solve)
            (*simulator, simulator->timeStepSize(), bhp,
             well_model.groupStateHelper(), well_model.wellState());
        BOOST_REQUIRE(converged);
        BOOST_REQUIRE(ws.production_cmode == control);
        BOOST_REQUIRE_CLOSE(ws.bhp, bhp, 1e-8);
        return ws.thp;
    };

    // Two pressures, so that each solve changes the state of the well.
    const double bhp1 = 100.0 * Opm::unit::barsa;
    const double bhp2 = 110.0 * Opm::unit::barsa;

    // The well head pressures that belong to them are far above the limit.
    BOOST_CHECK_GT(thp_after_solve(PMode::ORAT, bhp1), 2.0 * thp_limit);
    BOOST_CHECK_GT(thp_after_solve(PMode::ORAT, bhp2), 2.0 * thp_limit);

    // A well on THP control has the limit as its well head pressure.
    BOOST_CHECK_CLOSE(thp_after_solve(PMode::THP, bhp1), thp_limit, 1e-8);
    BOOST_CHECK_CLOSE(thp_after_solve(PMode::THP, bhp2), thp_limit, 1e-8);
}
