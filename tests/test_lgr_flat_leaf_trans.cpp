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
 * \brief Test that the transmissibilities of a grid refined before it is
 *        distributed are those of the refined grid of a serial run.
 *
 * Refined before load balancing, the grid is distributed as one level, on
 * which every cell is on level 0. A face on the boundary of an LGR must still
 * be measured as on the refined grid: from a coarse cell to the centre of its
 * whole face, and the transmissibility edits of the EDIT section must reach the
 * faces they reach there. Every process runs the deck alone first, then all of
 * them run it together, and each compares the transmissibilities of the faces
 * of its interior cells with those of its own serial run.
 */

#define BOOST_TEST_MODULE LgrFlatLeafTrans

#include "SimulatorFixture.hpp"

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>

#include <dune/grid/common/mcmgmapper.hh>

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

// A 4x4x2 grid.  LGR1 refines its middle 2x2x2 cells into 4x4x4 cells, so a
// coarse cell next to the box faces two refined cells on each of its faces
// there.  The tops of the first layer and an EDIT section are given.
std::string deck(const std::string& tops = "16*2000", const std::string& edit = "")
{
    return R"(RUNSPEC
DIMENS
 4 4 2 /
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
'LGR1' 2 3 2 3 1 2 4 4 4 /
ENDFIN
DX
 32*100 /
DY
 32*50 /
DZ
 16*10 16*20 /
TOPS
 )" + tops + R"( /
PORO
 32*0.25 /
PERMX
 32*100 /
PERMY
 32*200 /
PERMZ
 32*10 /
)" + edit + R"(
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
SCHEDULE
TSTEP
 1 /
END
)";
}

using TypeTag = Opm::Properties::TTag::TestTypeTag;
using Simulator = Opm::GetPropType<TypeTag, Opm::Properties::Simulator>;
using GridView = Opm::GetPropType<TypeTag, Opm::Properties::GridView>;

// A face by the centres of its two cells, in micrometres, the smaller first.
using FaceKey = std::array<long long, 6>;

template <class Element>
FaceKey faceKey(const Element& inside, const Element& outside)
{
    auto centre = [](const Element& elem) {
        const auto c = elem.geometry().center();
        return std::array<long long, 3> { std::llround(c[0] * 1.0e6),
                                          std::llround(c[1] * 1.0e6),
                                          std::llround(c[2] * 1.0e6) };
    };
    const auto ci = centre(inside);
    const auto co = centre(outside);
    const auto& [a, b] = std::minmax(ci, co);
    return { a[0], a[1], a[2], b[0], b[1], b[2] };
}

// The transmissibility of every face the given cells have, seen from them.
std::map<FaceKey, double> faceTransmissibilities(const Simulator& simulator, const bool interiorOnly)
{
    const auto& gridView = simulator.vanguard().gridView();
    const auto& trans = simulator.problem().eclTransmissibilities();
    const Dune::MultipleCodimMultipleGeomTypeMapper<GridView> mapper(gridView, Dune::mcmgElementLayout());

    std::map<FaceKey, double> faces;
    for (const auto& elem : elements(gridView)) {
        if (interiorOnly && elem.partitionType() != Dune::InteriorEntity) {
            continue;
        }
        for (const auto& intersection : intersections(gridView, elem)) {
            if (!intersection.neighbor()) {
                continue;
            }
            faces[faceKey(elem, intersection.outside())] =
                trans.transmissibility(mapper.index(elem), mapper.index(intersection.outside()));
        }
    }
    return faces;
}

// The faces between a cell of the box and a cell outside it, by the centres of
// the cells: on the refined grid of the serial run, the faces between levels.
std::size_t countLgrBoundaryFaces(const Simulator& simulator)
{
    const auto& gridView = simulator.vanguard().gridView();
    std::size_t count = 0;
    for (const auto& elem : elements(gridView)) {
        for (const auto& intersection : intersections(gridView, elem)) {
            if (intersection.neighbor() && (elem.level() != intersection.outside().level())) {
                ++count;
            }
        }
    }
    return count;
}

std::unique_ptr<Simulator> runDeck(const std::string& deck_file)
{
    return Opm::initSimulator<TypeTag>(deck_file.c_str(), "test_lgr_flat_leaf_trans",
                                       /*threads_per_process=*/1, "normal",
                                       { "--lgr-backend=conforming",
                                         "--refine-before-redistribute=true",
                                         "--enable-ecl-output=false" });
}

// Writes the deck on rank 0; every rank gets its file name.
std::string writeDeck(const Opm::Parallel::Communication& comm, const std::string& text)
{
    const auto dir = std::filesystem::temp_directory_path()
        / ("test_lgr_flat_leaf_trans_np" + std::to_string(comm.size()));
    const auto deck_file = (dir / "LGR_FLAT_LEAF_TRANS.DATA").string();
    if (comm.rank() == 0) {
        std::filesystem::create_directories(dir);
        std::ofstream os(deck_file);
        os << text;
    }
    comm.barrier();
    return deck_file;
}

void removeDeck(const Opm::Parallel::Communication& comm, const std::string& deck_file)
{
    comm.barrier();
    if (comm.rank() == 0) {
        std::filesystem::remove_all(std::filesystem::path(deck_file).parent_path());
    }
}

// Runs the deck on every process alone, then on all together, and compares
// the transmissibilities face by face.
void checkTheDistributedLeafAgainstSerial(const std::string& text)
{
    // A copy: the communication object of the vanguard is replaced below.
    const auto comm = Opm::FlowGenericVanguard::comm();
    const auto deck_file = writeDeck(comm, text);

    // The serial run, by every process alone: the grid is refined, with levels.
#if HAVE_MPI
    Opm::FlowGenericVanguard::setCommunication(std::make_unique<Opm::Parallel::Communication>(MPI_COMM_SELF));
#endif
    std::map<FaceKey, double> serial;
    std::size_t serialLgrBoundaryFaces = 0;
    {
        const auto simulator = runDeck(deck_file);
        BOOST_REQUIRE_EQUAL(simulator->vanguard().grid().maxLevel(), 1);
        serial = faceTransmissibilities(*simulator, /*interiorOnly=*/false);
        serialLgrBoundaryFaces = countLgrBoundaryFaces(*simulator);
    }
#if HAVE_MPI
    Opm::FlowGenericVanguard::setCommunication(std::make_unique<Opm::Parallel::Communication>());
#endif
    BOOST_REQUIRE_GT(serialLgrBoundaryFaces, 0U);

    // All processes together: refined before load balancing, the distributed
    // grid is one level.
    const auto simulator = runDeck(deck_file);
    const auto& grid = simulator->vanguard().grid();
    if (comm.size() > 1) {
        BOOST_REQUIRE_EQUAL(grid.maxLevel(), 0);
        BOOST_REQUIRE(grid.leafHasParentCellIndices());
    }

    const auto parallel = faceTransmissibilities(*simulator, /*interiorOnly=*/true);
    std::size_t missing = 0;
    std::size_t differing = 0;
    double maxRelDiff = 0.0;
    for (const auto& [key, value] : parallel) {
        const auto it = serial.find(key);
        if (it == serial.end()) {
            ++missing;
            continue;
        }
        const double relDiff = std::abs(value - it->second) / std::abs(it->second);
        maxRelDiff = std::max(maxRelDiff, relDiff);
        if (relDiff > 1.0e-10) {
            ++differing;
        }
    }

    // Each face of the serial grid has a cell that is interior on a process;
    // a face between two processes is seen by both.
    std::size_t lgrBoundaryFaces = 0;
    const auto& gridView = simulator->vanguard().gridView();
    for (const auto& elem : elements(gridView, Dune::Partitions::interior)) {
        for (const auto& intersection : intersections(gridView, elem)) {
            if (intersection.neighbor() &&
                ((elem.getIdxInParentCell() < 0) != (intersection.outside().getIdxInParentCell() < 0)))
            {
                ++lgrBoundaryFaces;
            }
        }
    }

    BOOST_TEST_MESSAGE("rank " << comm.rank() << ": " << parallel.size() << " faces, "
                       << differing << " differ from the serial run (largest relative difference "
                       << maxRelDiff << "), " << missing << " not in it");
    BOOST_CHECK_EQUAL(comm.sum(missing), 0U);
    BOOST_CHECK_EQUAL(comm.sum(differing), 0U);
    BOOST_CHECK_EQUAL(comm.sum(lgrBoundaryFaces), serialLgrBoundaryFaces);

    removeDeck(comm, deck_file);
}

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(DistributedLeafHasTheTransmissibilitiesOfTheRefinedGrid)
{
    checkTheDistributedLeafAgainstSerial(deck());
}

// MULTIPLY and MAXVALUE reach the faces of a coarse face, as on the refined
// grid, and not the faces between children of one cell.
BOOST_AUTO_TEST_CASE(EditedTransmissibilitiesOfTheDistributedLeafAreThoseOfTheRefinedGrid)
{
    checkTheDistributedLeafAgainstSerial(deck("16*2000", R"(EDIT
MULTIPLY
 TRANX 0.5 1 4 1 4 1 2 /
 TRANY 0.25 1 4 1 4 1 2 /
/
MAXVALUE
 TRANZ 1.0 1 4 1 4 1 2 /
/)"));
}

// The first column is 5 m deeper, so a fault with non-neighbour connections
// runs along the box.  An EDITNNC or EDITNNCR record that names a cell the box
// refines does not reach the connections of its children; the others do.
BOOST_AUTO_TEST_CASE(NncEditsOfTheDistributedLeafAreThoseOfTheRefinedGrid)
{
    checkTheDistributedLeafAgainstSerial(deck("2005 3*2000 2005 3*2000 2005 3*2000 2005 3*2000", R"(EDIT
EDITNNC
 1 1 1  2 1 2  0.25 /
 1 2 1  2 2 2  0.5 /
/
EDITNNCR
 1 3 1  2 3 2  0.01 /
/)"));
}

// EQUALS and ADD state a coarse face's transmissibility, which the grid of a
// process has not got when the grid is refined before load balancing: every
// process stops.  On one process the grid is refined and the run goes on.
BOOST_AUTO_TEST_CASE(AbsoluteTransmissibilityEditsStopEveryProcessOfTheDistributedLeaf)
{
    const auto& comm = Opm::FlowGenericVanguard::comm();
    const auto deck_file = writeDeck(comm, deck("16*2000", R"(EDIT
EQUALS
 TRANX 1.0 1 4 1 4 1 2 /
/)"));
    if (comm.size() > 1) {
        BOOST_CHECK_EXCEPTION(runDeck(deck_file), std::invalid_argument,
                              [](const std::invalid_argument& error) {
                                  return std::string(error.what()).find("TRANX set with EQUALS or ADD")
                                      != std::string::npos;
                              });
    }
    else {
        BOOST_CHECK_NO_THROW(runDeck(deck_file));
    }
    removeDeck(comm, deck_file);
}
