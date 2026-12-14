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
 * \brief Test where the block summary vectors of a run with an LGR are kept.
 *
 * A B* vector names a cell of the global grid and an LB* vector a cell of an
 * LGR: the B* vector goes to the block data, the LB* vector to the LGR block
 * data only.
 */

#define BOOST_TEST_MODULE LgrBlockData

#include "SimulatorFixture.hpp"

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <string>

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

// A 5x5x1 grid with one inactive cell, (2,2,1).  LGR1 refines cells (2,2,1) and
// (3,2,1) into 6x3x1 cells: its first three columns lie in the inactive cell.
// LGR2 refines cells (4,4,1) and (5,4,1), both active, into 4x2x1 cells.
//
// The summary asks for the pressure of cell (1,1,1) of the global grid, and for
//   LGR1: the pressure of cell (3,1,1), in the inactive parent cell (2,2,1), and
//         of cell (6,1,1), in the active parent cell (3,2,1);
//   LGR2: the oil saturation of cell (2,2,1), in the parent cell (4,4,1), and of
//         cell (4,2,1), in the parent cell (5,4,1).
// The I, J, K of an LB* vector count in the LGR's own grid, not in the global
// grid, and they count the cells of inactive parent cells too.
const char* deck = R"(RUNSPEC
DIMENS
 5 5 1 /
OIL
WATER
METRIC
START
 1 'JAN' 2020 /
EQLDIMS
/
TABDIMS
/
GRID
CARFIN
'LGR1' 2 3 2 2 1 1 6 3 1 /
ENDFIN
CARFIN
'LGR2' 4 5 4 4 1 1 4 2 1 /
ENDFIN
DX
 25*100 /
DY
 25*100 /
DZ
 25*10 /
TOPS
 25*2000 /
ACTNUM
 6*1 0 18*1 /
PORO
 25*0.25 /
PERMX
 25*100 /
PERMY
 25*100 /
PERMZ
 25*10 /
PROPS
SWOF
 0.2 0.0 1.0 0
 1.0 1.0 0.0 0 /
PVTW
 200 1.0 4e-5 0.5 0 /
PVDO
 100 1.05 1.0
 300 1.03 1.0 /
DENSITY
 800 1000 1 /
ROCK
 200 1e-5 /
SOLUTION
EQUIL
 2000 200 2100 0 1000 0 /
SUMMARY
BPR
 1 1 1 /
/
LBPR
 'LGR1' 3 1 1 /
 'LGR1' 6 1 1 /
/
LBOSAT
 'LGR2' 2 2 1 /
 'LGR2' 4 2 1 /
/
SCHEDULE
TSTEP
 1 /
END
)";

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(LgrBlockVectorsAreKeptAsLgrBlockData)
{
    using TypeTag = Opm::Properties::TTag::TestTypeTag;

    const auto dir = std::filesystem::temp_directory_path() / "test_lgr_block_data";
    std::filesystem::create_directories(dir);
    const auto deck_file = (dir / "LGR_BLOCK_DATA.DATA").string();
    {
        std::ofstream os(deck_file);
        os << deck;
    }

    auto simulator = Opm::initSimulator<TypeTag>(deck_file.c_str(), "test_lgr_block_data",
                                                 /*threads_per_process=*/1, "low",
                                                 { "--output-dir=" + dir.string() });
    auto& outputModule = simulator->problem().eclWriter().mutableOutputModule();

    // The block data hold the B* vector of the global grid, and no LB* vector.
    const auto& blockData = outputModule.getBlockData();
    BOOST_CHECK_EQUAL(blockData.count({ "BPR", 1 }), 1U);
    BOOST_CHECK(std::none_of(blockData.begin(), blockData.end(),
                             [](const auto& entry) { return entry.first.first.rfind("LB", 0) == 0; }));

    // The LGR block data are keyed by the vector, the LGR's level (LGR1 is 1,
    // LGR2 is 2) and the cell's Cartesian index in the LGR's own grid, from 0.
    const auto& lgrBlockData = outputModule.getLgrBlockData();
    BOOST_CHECK_EQUAL(lgrBlockData.size(), 3U);

    // LGR1 has 6x3x1 cells: (6,1,1) is 5.  Cell (3,1,1), index 2, lies in an
    // inactive parent cell: it is not in the grid and has no block data.
    BOOST_CHECK_EQUAL(lgrBlockData.count({ "LBPR", 1, 5 }), 1U);
    BOOST_CHECK_EQUAL(lgrBlockData.count({ "LBPR", 1, 2 }), 0U);

    // LGR2 has 4x2x1 cells: (2,2,1) is 5 and (4,2,1) is 7, one in each parent cell.
    BOOST_CHECK_EQUAL(lgrBlockData.count({ "LBOSAT", 2, 5 }), 1U);
    BOOST_CHECK_EQUAL(lgrBlockData.count({ "LBOSAT", 2, 7 }), 1U);

    std::filesystem::remove_all(dir);
}
