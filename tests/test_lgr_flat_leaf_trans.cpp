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
#include <tuple>
#include <utility>
#include <vector>

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

// A 4x4x2 grid.  LGR1 refines its middle 2x2x2 cells into 4x4x4 cells, so a
// coarse cell next to the box faces two refined cells on each of its faces
// there.  The tops of the first layer, an EDIT section and a SUMMARY section are given.
std::string deck(const std::string& tops = "16*2000", const std::string& edit = "",
                 const std::string& summary = "")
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
)" + summary + R"(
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

namespace {

// A 5x5x2 grid with a graded box: its three host columns hold 2, 3 and 4 refined
// columns in I (NXFIN) and 4, 3 and 2 in J (NYFIN).  Three wells perforate one
// refined cell each: in a corner host, in the opposite corner host and in the
// middle host.
std::string gradedDeck()
{
    return R"(RUNSPEC
DIMENS
 5 5 2 /
OIL
WATER
METRIC
START
 1 'JAN' 2020 /
EQLDIMS
/
TABDIMS
/
WELLDIMS
 3 1 1 3 /
GRID
CARFIN
'LGR1' 2 4 2 4 1 2 9 9 2 /
NXFIN
 2 3 4 /
NYFIN
 4 3 2 /
ENDFIN
DX
 50*100 /
DY
 50*50 /
DZ
 25*10 25*20 /
TOPS
 25*2000 /
PORO
 50*0.25 /
PERMX
 50*100 /
PERMY
 50*200 /
PERMZ
 50*10 /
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
WELSPECL
 'LP1' 'G1' 'LGR1' 1 1 1* 'OIL' /
 'LP2' 'G1' 'LGR1' 9 9 1* 'OIL' /
 'LP3' 'G1' 'LGR1' 4 6 1* 'OIL' /
/
COMPDATL
 'LP1' 'LGR1' 1 1 1 1 'OPEN' 2* 0.2 /
 'LP2' 'LGR1' 9 9 2 2 'OPEN' 2* 0.2 /
 'LP3' 'LGR1' 4 6 1 1 'OPEN' 2* 0.2 /
/
WCONPROD
 'LP*' 'OPEN' 'BHP' 5* 100 /
/
TSTEP
 1 /
END
)";
}

// The parent Cartesian index and the index in the parent of the cell of each
// well connection; -1 where this process does not hold the cell.
std::vector<int> connectionCells(const Simulator& simulator)
{
    const auto& vanguard = simulator.vanguard();
    const auto& gridView = vanguard.gridView();
    std::vector<int> idxInParent(gridView.size(0), -1);
    for (const auto& elem : elements(gridView)) {
        idxInParent[gridView.indexSet().index(elem)] = elem.getIdxInParentCell();
    }
    std::vector<int> cells;
    for (const auto& name : { "LP1", "LP2", "LP3" }) {
        for (const auto& conn : vanguard.schedule().getWell(name, 0).getConnections()) {
            const int idx = vanguard.compressedIndexForConnection(conn);
            cells.push_back(idx < 0 ? -1 : static_cast<int>(vanguard.cartesianIndex(idx)));
            cells.push_back(idx < 0 ? -1 : idxInParent[idx]);
        }
    }
    return cells;
}

} // Anonymous namespace

// Refined before load balancing, each well connection of a graded box reaches
// the cell it reaches on the refined grid of a serial run: the same parent cell
// and the same place in it, counted with that host's own numbers of children.
BOOST_AUTO_TEST_CASE(ConnectionsOfAGradedBoxReachTheirCellsOnTheDistributedLeaf)
{
    const auto comm = Opm::FlowGenericVanguard::comm();
    const auto deck_file = writeDeck(comm, gradedDeck());

#if HAVE_MPI
    Opm::FlowGenericVanguard::setCommunication(std::make_unique<Opm::Parallel::Communication>(MPI_COMM_SELF));
#endif
    std::vector<int> serial;
    {
        const auto simulator = runDeck(deck_file);
        BOOST_REQUIRE_EQUAL(simulator->vanguard().grid().maxLevel(), 1);
        serial = connectionCells(*simulator);
    }
#if HAVE_MPI
    Opm::FlowGenericVanguard::setCommunication(std::make_unique<Opm::Parallel::Communication>());
#endif
    // Three connections, each a refined cell of a host of the box.
    BOOST_REQUIRE_EQUAL(serial.size(), 6U);
    BOOST_REQUIRE(std::ranges::none_of(serial, [](const int v) { return v < 0; }));

    std::unique_ptr<Simulator> simulator;
    BOOST_REQUIRE_NO_THROW(simulator = runDeck(deck_file));
    const auto local = connectionCells(*simulator);
    BOOST_REQUIRE_EQUAL(local.size(), serial.size());
    for (std::size_t c = 0; c < serial.size(); c += 2) {
        BOOST_TEST_CONTEXT("connection " << c / 2) {
            BOOST_CHECK_EQUAL(comm.sum(local[c] >= 0 ? 1 : 0), 1);
            BOOST_CHECK_EQUAL(comm.max(local[c]), serial[c]);
            BOOST_CHECK_EQUAL(comm.max(local[c + 1]), serial[c + 1]);
        }
    }
    removeDeck(comm, deck_file);
}

namespace {

using ElementContext = Opm::GetPropType<TypeTag, Opm::Properties::ElementContext>;
using BlockValues = std::map<std::pair<std::string, int>, double>;
using LgrBlockValues = std::map<std::tuple<std::string, int, int>, double>;

std::unique_ptr<Simulator> runDeckWithOutput(const std::string& deck_file, const std::string& output_dir)
{
    return Opm::initSimulator<TypeTag>(deck_file.c_str(), "test_lgr_flat_leaf_trans",
                                       /*threads_per_process=*/1, "normal",
                                       { "--lgr-backend=conforming",
                                         "--refine-before-redistribute=true",
                                         "--output-dir=" + output_dir });
}

// The B* and LB* values of the cells this process owns, evaluated as the writer
// evaluates them.
std::pair<BlockValues, LgrBlockValues> blockValues(Simulator& simulator)
{
    auto& outputModule = simulator.problem().eclWriter().mutableOutputModule();
    ElementContext elemCtx(simulator);
    outputModule.setupExtractors(/*isSubStep=*/false, /*reportStepNum=*/0);
    for (const auto& elem : elements(simulator.gridView(), Dune::Partitions::interior)) {
        elemCtx.updatePrimaryStencil(elem);
        elemCtx.updatePrimaryIntensiveQuantities(/*timeIdx=*/0);
        outputModule.processElementBlockData(elemCtx);
    }
    outputModule.clearExtractors();
    return { outputModule.getBlockData(), outputModule.getLgrBlockData() };
}

// Each value is held by one process alone, and is the serial one.
template <class Key>
void checkAgainstSerial(const Opm::Parallel::Communication& comm,
                        const std::map<Key, double>& serial,
                        const std::map<Key, double>& local)
{
    BOOST_CHECK_EQUAL(comm.sum(static_cast<int>(local.size())), static_cast<int>(serial.size()));
    for (const auto& [key, value] : serial) {
        const auto it = local.find(key);
        BOOST_CHECK_EQUAL(comm.sum(it != local.end() ? 1 : 0), 1);
        const double parallel = comm.sum(it != local.end() ? it->second : 0.0);
        BOOST_CHECK_CLOSE(parallel, value, 1.0e-8);
    }
}

} // Anonymous namespace

// Refined before load balancing, the LB* vectors of refined cells take the
// values of the refined grid of a serial run, on the process that owns each
// cell; a B* vector of a coarse cell keeps its value; a B* vector of a cell
// that the box refines away is dropped, as in the serial run.
BOOST_AUTO_TEST_CASE(BlockVectorsOfTheDistributedLeafAreThoseOfTheRefinedGrid)
{
    const auto comm = Opm::FlowGenericVanguard::comm();
    const auto deck_file = writeDeck(comm, deck("16*2000", "", R"(SUMMARY
BPR
 1 1 1 /
 2 2 1 /
/
LBPR
 'LGR1' 1 1 1 /
 'LGR1' 4 4 4 /
 'LGR1' 2 3 2 /
/
)"));
    const auto dir = std::filesystem::path(deck_file).parent_path();

#if HAVE_MPI
    Opm::FlowGenericVanguard::setCommunication(std::make_unique<Opm::Parallel::Communication>(MPI_COMM_SELF));
#endif
    BlockValues serialB;
    LgrBlockValues serialLB;
    {
        const auto simulator = runDeckWithOutput(deck_file, (dir / ("serial" + std::to_string(comm.rank()))).string());
        BOOST_REQUIRE_EQUAL(simulator->vanguard().grid().maxLevel(), 1);
        std::tie(serialB, serialLB) = blockValues(*simulator);
    }
#if HAVE_MPI
    Opm::FlowGenericVanguard::setCommunication(std::make_unique<Opm::Parallel::Communication>());
#endif
    // Cell (2,2,1) is refined away; three refined cells are addressed.
    BOOST_REQUIRE_EQUAL(serialB.size(), 1U);
    BOOST_REQUIRE_EQUAL(serialB.count({ "BPR", 1 }), 1U);
    BOOST_REQUIRE_EQUAL(serialLB.size(), 3U);

    const auto simulator = runDeckWithOutput(deck_file, (dir / "parallel").string());
    const auto [localB, localLB] = blockValues(*simulator);
    checkAgainstSerial(comm, serialB, localB);
    checkAgainstSerial(comm, serialLB, localLB);

    removeDeck(comm, deck_file);
}
