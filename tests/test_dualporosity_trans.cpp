/*
  Copyright 2026 TNO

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
#include <config.h>

#define BOOST_TEST_MODULE DualPorosityTransmissibility
#define BOOST_TEST_NO_MAIN

#include <boost/test/unit_test.hpp>

#include <opm/common/OpmLog/LogUtil.hpp>
#include <opm/common/OpmLog/OpmLog.hpp>
#include <opm/common/OpmLog/StreamLog.hpp>
#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/Grid/EclipseGrid.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Units/UnitSystem.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>

#include <opm/material/densead/Evaluation.hpp>

#include <dune/grid/common/mcmgmapper.hh>

#include <opm/grid/CpGrid.hpp>

#include <opm/simulators/flow/Transmissibility.hpp>

#include "TestTransmissibility.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <sstream>
#include <string>

using namespace Opm;

bool
init_unit_test_func()
{
    return true;
}

namespace {

Deck dualContinuumDeck(bool nodppm, bool dualperm, const std::string& editKeywords = "",
                       const std::string& gridKeywords = "")
{
    // 2x1x4: matrix cells cart 0-3 (k=0,1), fracture cells cart 4-7 (k=2,3),
    // co-located twins, sigma one field value.
    const std::string deckData = std::string(R"(RUNSPEC
OIL
WATER
DIMENS
 2 1 4 /
)") + (dualperm ? "DUALPERM\n" : "DUALPORO\n")
    + (nodppm ? "NODPPM\n" : "") + R"(GRID
DX
 8*100. /
DY
 8*100. /
DZ
 8*10. /
TOPS
 2*2000. 2*2010. 2*2000. 2*2010. /
PORO
 4*0.20 4*0.01 /
PERMX
 4*1.0 4*1000.0 /
PERMY
 4*1.0 4*1000.0 /
PERMZ
 4*0.5 4*500.0 /
SIGMA
 0.12 /
)" + gridKeywords + (editKeywords.empty() ? "" : "EDIT\n" + editKeywords) + "END";
    return Parser{}.parseString(deckData);
}

// 2x1x4 as dualContinuumDeck(), with one fracture porosity per cell. When the fracture permeability
// is prescaled, each fracture cell has its permeability times its porosity, to be run with NODPPM.
Deck variablePoroDeck(bool dualperm, bool nodppm, const std::array<double,4>& fracPoro, bool prescale)
{
    std::ostringstream poro, permx, permz;
    poro << "4*0.20";
    permx << "4*1.0";
    permz << "4*0.5";
    for (const auto p : fracPoro) {
        const double scale = prescale ? p : 1.0;
        poro << " " << p;
        permx << " " << 1000.0 * scale;
        permz << " " << 500.0 * scale;
    }
    const std::string deckData = std::string(R"(RUNSPEC
OIL
WATER
DIMENS
 2 1 4 /
)") + (dualperm ? "DUALPERM\n" : "DUALPORO\n") + (nodppm ? "NODPPM\n" : "") + R"(GRID
DX
 8*100. /
DY
 8*100. /
DZ
 8*10. /
TOPS
 2*2000. 2*2010. 2*2000. 2*2010. /
PORO
 )" + poro.str() + R"( /
PERMX
 )" + permx.str() + R"( /
PERMY
 )" + permx.str() + R"( /
PERMZ
 )" + permz.str() + R"( /
SIGMA
 0.12 /
END)";
    return Parser{}.parseString(deckData);
}

Deck singleLayerDeck(bool dualperm, const std::string& editKeywords)
{
    // 2x1x2: one matrix layer (cart 0-1) and one fracture layer (cart 2-3), so that the twins
    // differ in Cartesian index like Z neighbours.
    const std::string deckData = std::string(R"(RUNSPEC
OIL
WATER
DIMENS
 2 1 2 /
)") + (dualperm ? "DUALPERM\n" : "DUALPORO\n") + R"(NODPPM
GRID
DX
 4*100. /
DY
 4*100. /
DZ
 4*10. /
BOX
 1 2 1 1 1 1 /
TOPS
 2*2000. /
ENDBOX
PORO
 2*0.20 2*0.01 /
PERMX
 2*1.0 2*1000.0 /
PERMY
 2*1.0 2*1000.0 /
PERMZ
 2*0.5 2*500.0 /
SIGMA
 0.12 /
EDIT
)" + editKeywords + "END";
    return Parser{}.parseString(deckData);
}

Deck singlePorosityDeck(double permMd, double permzMd, double poro, double topDepth)
{
    // The 2x1x2 single-porosity analogue of one half of the dual-continuum
    // grid: identical cell boxes, one permeability, one porosity.  The
    // analogue must sit at the SAME depth as the half it mirrors: the test
    // harness supplies placeholder centroids, which makes the computed
    // transmissibilities depth-sensitive, so only same-depth grids compare
    // exactly. NEWTRAN, because the dual-continuum grid has no OLDTRAN and
    // OLDTRAN does not use the centroids.
    const std::string deckData = std::string(R"(RUNSPEC
OIL
WATER
DIMENS
 2 1 2 /
GRID
NEWTRAN
DX
 4*100. /
DY
 4*100. /
DZ
 4*10. /
TOPS
 2*)") + std::to_string(topDepth) + " 2*" + std::to_string(topDepth + 10.0) + R"( /
PORO
 4*)" + std::to_string(poro) + R"( /
PERMX
 4*)" + std::to_string(permMd) + R"( /
PERMY
 4*)" + std::to_string(permMd) + R"( /
PERMZ
 4*)" + std::to_string(permzMd) + R"( /
END)";
    return Parser{}.parseString(deckData);
}


Deck dualContinuumPinchDeck(bool dualperm, bool nodppm = true)
{
    // 1x1x6: matrix cells cart 0-2 (k=0..2), fracture cells cart 3-5 (k=3..5), co-located
    // twins.  The middle layer of each continuum is thin and inactive, and PINCH item 4 is
    // ALL, so each continuum gets a pinch-out connection across it.  Active cells in
    // compressed order: matrix 0 (cart 0), 1 (cart 2); fracture 2 (cart 3), 3 (cart 5).
    const std::string deckData = std::string(R"(RUNSPEC
OIL
WATER
DIMENS
 1 1 6 /
)") + (dualperm ? "DUALPERM\n" : "DUALPORO\n") + (nodppm ? "NODPPM\n" : "") + R"(GRID
DX
 6*100. /
DY
 6*100. /
DZ
 10. 0.1 10. 10. 0.1 10. /
TOPS
 2000. 2010. 2010.1 2000. 2010. 2010.1 /
ACTNUM
 1 0 1 1 0 1 /
PINCH
 0.5 GAP 1* ALL /
PORO
 3*0.20 3*0.01 /
PERMX
 3*1.0 3*1000.0 /
PERMY
 3*1.0 3*1000.0 /
PERMZ
 3*0.5 3*500.0 /
SIGMA
 0.12 /
)" "END";
    return Parser{}.parseString(deckData);
}

struct TransResult {
    std::map<std::size_t, double> byId;
    double trans(std::size_t c1, std::size_t c2) const {
        auto it = byId.find(details::isId(c1, c2));
        return it == byId.end() ? 0.0 : it->second;
    }
};

TransResult computeTransFromDeck(const Deck& deck, const bool useMapping = false)
{
    using Grid = Dune::CpGrid;
    using GridView = Grid::LeafGridView;
    using ElementMapper = Dune::MultipleCodimMultipleGeomTypeMapper<GridView>;
    using CartesianIndexMapper = Dune::CartesianIndexMapper<Grid>;
    using Transmissibility = TestTransmissibility<Grid,GridView,ElementMapper,CartesianIndexMapper,double>;

    Grid grid;
    EclipseState eclState(deck);
    grid.processEclipseFormat(&eclState.getInputGrid(), &eclState, false, false, false);
    const auto& gridView = grid.leafGridView();
    CartesianIndexMapper cartMapper = Dune::CartesianIndexMapper<Grid>(grid);
    auto centroids = [](int) { return std::array<double,Dune::CpGrid::dimensionworld>{}; };

    Transmissibility eclTransmissibility(eclState, gridView, cartMapper, grid,
                                         centroids, false, false, false);
    if (useMapping) {
        // the overload that a change of the geometry in the SCHEDULE calls
        eclTransmissibility.update(true, Transmissibility::TransUpdateQuantities::All,
                                   [](const unsigned int i) { return i; });
    } else {
        eclTransmissibility.update(true);
    }

    // The compressed indices of the active cells. They coincide with the Cartesian ones in the decks
    // where all cells are active; the decks with inactive cells say how they are numbered.
    TransResult result;
    for (const auto& t : eclTransmissibility.getTransmissibilitymap()) {
        result.byId.emplace(t.first, t.second);
    }
    return result;
}

TransResult computeTrans(bool nodppm, bool dualperm = false, const std::string& editKeywords = "",
                         const std::string& gridKeywords = "")
{
    return computeTransFromDeck(dualContinuumDeck(nodppm, dualperm, editKeywords, gridKeywords));
}

// The coupling transmissibility of every twin pair:
// matrix PERMX (1 mD, SI) * bulk volume (1e5 m3) * sigma (0.12 1/m2).
constexpr double expectedCoupling = 9.869232667160130e-16 * 1.0e5 * 0.12;

// No non-zero entry may cross the halves except an exact twin pair.
void checkOnlySameHalfOrTwin(const TransResult& res)
{
    for (const auto& t : res.byId) {
        if (t.second != 0.0) {
            const auto elements = details::isIdReverse(t.first);
            const auto g1 = static_cast<std::size_t>(std::min(elements.first, elements.second));
            const auto g2 = static_cast<std::size_t>(std::max(elements.first, elements.second));
            const bool sameHalf = (g1 < 4) == (g2 < 4);
            const bool twinPair = (g2 - g1 == 4);
            BOOST_CHECK(sameHalf || twinPair);
        }
    }
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(DualPorosityTransPolicy)
{
    const auto res = computeTrans(/*nodppm=*/true);

    // Matrix-matrix connections carry NO flow (single permeability).
    for (const auto& [c1, c2] : {std::pair<std::size_t,std::size_t>{0,1}, {2,3}, {0,2}, {1,3}}) {
        BOOST_CHECK_EQUAL(res.trans(c1, c2), 0.0);
    }

    // Fracture-fracture connections flow through their real geometry: each is the connection of a
    // single porosity grid with the same cell boxes, permeability and porosity.
    const auto spFracture = computeTransFromDeck(singlePorosityDeck(1000.0, 500.0, 0.01, 2000.0));
    for (const auto& [c1, c2] : {std::pair<std::size_t,std::size_t>{0,1}, {2,3}, {0,2}, {1,3}}) {
        BOOST_CHECK_GT(spFracture.trans(c1, c2), 0.0);
        BOOST_CHECK_CLOSE(res.trans(c1 + 4, c2 + 4), spFracture.trans(c1, c2), 1e-6);
    }

    // Every twin pair is coupled with exactly the sigma-NNC transmissibility.
    for (std::size_t g = 0; g < 4; ++g) {
        BOOST_CHECK_CLOSE(res.trans(g, g + 4), expectedCoupling, 1e-4);
    }

    checkOnlySameHalfOrTwin(res);
}

BOOST_AUTO_TEST_CASE(DualPorosityPinchOutConnectionsFollowThePolicy)
{
    // Dual porosity: the matrix has no internal flow, also across a pinched-out layer;
    // the fracture flows across it.
    const auto dp = computeTransFromDeck(dualContinuumPinchDeck(/*dualperm=*/false));
    BOOST_CHECK_EQUAL(dp.trans(0, 1), 0.0);
    BOOST_CHECK_GT(dp.trans(2, 3), 0.0);

    // Dual permeability: the matrix flows, so its pinch-out connection is kept.
    const auto dk = computeTransFromDeck(dualContinuumPinchDeck(/*dualperm=*/true));
    BOOST_CHECK_GT(dk.trans(0, 1), 0.0);
    BOOST_CHECK_GT(dk.trans(2, 3), 0.0);
}

BOOST_AUTO_TEST_CASE(PinchOutConnectionOfTheFractureIsScaledLikeItsFaces)
{
    // Fracture porosity 0.01 scales the fracture permeability unless NODPPM is given. The pinch-out
    // connection between the fracture cells is scaled like the fracture faces, the matrix is not.
    for (const bool dualperm : {false, true}) {
        const auto plain  = computeTransFromDeck(dualContinuumPinchDeck(dualperm, /*nodppm=*/true));
        const auto scaled = computeTransFromDeck(dualContinuumPinchDeck(dualperm, /*nodppm=*/false));
        BOOST_CHECK_GT(plain.trans(2, 3), 0.0);
        BOOST_CHECK_CLOSE(scaled.trans(2, 3), 0.01 * plain.trans(2, 3), 1e-6);
        BOOST_CHECK_EQUAL(scaled.trans(0, 1), plain.trans(0, 1));
    }
}

BOOST_AUTO_TEST_CASE(DualPorosityPermScaling)
{
    // Without NODPPM the fracture permeability is scaled by the fracture
    // porosity (0.01): fracture-fracture transmissibilities scale with it,
    // the coupling (computed from MATRIX permeability) does not.
    const auto plain  = computeTrans(/*nodppm=*/true);
    const auto scaled = computeTrans(/*nodppm=*/false);

    BOOST_CHECK_CLOSE(scaled.trans(4, 5), 0.01 * plain.trans(4, 5), 1e-6);
    BOOST_CHECK_CLOSE(scaled.trans(4, 6), 0.01 * plain.trans(4, 6), 1e-6);

    for (std::size_t g = 0; g < 4; ++g) {
        BOOST_CHECK_CLOSE(scaled.trans(g, g + 4), plain.trans(g, g + 4), 1e-6);
    }
}

BOOST_AUTO_TEST_CASE(DualPermeabilityTransPolicy)
{
    const auto res = computeTrans(/*nodppm=*/true, /*dualperm=*/true);

    // Matrix-to-matrix transmissibilities are calculated from the matrix
    // cells' permeability with the standard formulas: every matrix-matrix
    // value must equal the corresponding connection of a single-porosity
    // grid with the same cell boxes, permeability and porosity.
    // Matrix half occupies depths 2000-2020 in the doubled grid.
    const auto spMatrix = computeTransFromDeck(singlePorosityDeck(1.0, 0.5, 0.20, 2000.0));
    for (const auto& [c1, c2] : {std::pair<std::size_t,std::size_t>{0,1}, {2,3}, {0,2}, {1,3}}) {
        BOOST_CHECK_GT(res.trans(c1, c2), 0.0);
        BOOST_CHECK_CLOSE(res.trans(c1, c2), spMatrix.trans(c1, c2), 1e-6);
    }

    // The fracture half likewise matches its own single-porosity analogue.
    // The fracture cells are co-located with the matrix, depths 2000-2020.
    const auto spFracture = computeTransFromDeck(singlePorosityDeck(1000.0, 500.0, 0.01, 2000.0));
    for (const auto& [c1, c2] : {std::pair<std::size_t,std::size_t>{0,1}, {2,3}, {0,2}, {1,3}}) {
        BOOST_CHECK_CLOSE(res.trans(c1 + 4, c2 + 4), spFracture.trans(c1, c2), 1e-6);
    }

    // Twin coupling is unchanged: still exactly the sigma-NNC value.
    for (std::size_t g = 0; g < 4; ++g) {
        BOOST_CHECK_CLOSE(res.trans(g, g + 4), expectedCoupling, 1e-4);
    }

    checkOnlySameHalfOrTwin(res);
}

BOOST_AUTO_TEST_CASE(PositiveTranOfTheMatrixKeepsTheMatrixClosedInDualPorosity)
{
    // TRANX of the EDIT section gives every cell with a neighbour in the X direction a transmissibility.
    const std::string tranx = "TRANX\n 8*3.0 /\n";

    // Dual porosity: the matrix has no internal flow, whatever the deck says. The fracture takes
    // its values from the array.
    const auto dp = computeTrans(true, /* dualperm = */ false, tranx);
    BOOST_CHECK_EQUAL(dp.trans(0, 1), 0.0);
    BOOST_CHECK_EQUAL(dp.trans(2, 3), 0.0);
    const double tranxSI = UnitSystem::newMETRIC().to_si(UnitSystem::measure::transmissibility, 3.0);
    BOOST_CHECK_CLOSE(dp.trans(4, 5), tranxSI, 1e-6);
    BOOST_CHECK_CLOSE(dp.trans(6, 7), tranxSI, 1e-6);
    for (std::size_t g = 0; g < 4; ++g) {
        BOOST_CHECK_CLOSE(dp.trans(g, g + 4), expectedCoupling, 1e-4);
    }

    // Dual permeability: the matrix flows, with the value of the array.
    const auto dk = computeTrans(true, /* dualperm = */ true, tranx);
    BOOST_CHECK_CLOSE(dk.trans(0, 1), tranxSI, 1e-6);
    BOOST_CHECK_CLOSE(dk.trans(0, 1), dk.trans(4, 5), 1e-6);
    BOOST_CHECK_CLOSE(dk.trans(2, 3), dk.trans(6, 7), 1e-6);
    // The array has an effect: the values are not those of the permeability.
    BOOST_CHECK_GT(std::abs(dk.trans(0, 1) - computeTrans(true, true).trans(0, 1)), 0.0);
}

BOOST_AUTO_TEST_CASE(MatrixNncKeepsTheMatrixClosedInDualPorosity)
{
    // An NNC between two matrix cells that are not neighbours: cell (1,1,1) and cell (2,1,2), cart 0 and 3.
    const std::string nnc = "NNC\n 1 1 1 2 1 2 5.0 /\n/\n";

    const auto dp = computeTrans(true, /* dualperm = */ false, "", nnc);
    BOOST_CHECK_EQUAL(dp.trans(0, 3), 0.0);
    for (std::size_t g = 0; g < 4; ++g) {
        BOOST_CHECK_CLOSE(dp.trans(g, g + 4), expectedCoupling, 1e-4);
    }

    const auto dk = computeTrans(true, /* dualperm = */ true, "", nnc);
    BOOST_CHECK_GT(dk.trans(0, 3), 0.0);
}

BOOST_AUTO_TEST_CASE(TranzDoesNotChangeTheCouplingWithOneLayerPerContinuum)
{
    for (const bool dualperm : {false, true}) {
        const auto plain = computeTransFromDeck(singleLayerDeck(dualperm, ""));
        const auto tranz = computeTransFromDeck(singleLayerDeck(dualperm, "TRANZ\n 4*3.0 /\n"));
        for (std::size_t g = 0; g < 2; ++g) {
            BOOST_CHECK_GT(plain.trans(g, g + 2), 0.0);
            BOOST_CHECK_EQUAL(tranz.trans(g, g + 2), plain.trans(g, g + 2));
        }
    }
}

BOOST_AUTO_TEST_CASE(TwinRemovedByMinpvDropsOnlyItsCouplingAndIsReportedOnce)
{
    // The porosity of the matrix cell 0 is so small that MINPV removes it; its twin, cell 4, stays.
    const std::string grid = "MINPV\n 1000 /\nEQUALS\n 'PORO' 0.001 1 1 1 1 1 1 /\n/\n";

    std::ostringstream log;
    Opm::OpmLog::addBackend("dualtwins", std::make_shared<Opm::StreamLog>(log, Opm::Log::MessageType::Info));
    const auto res = computeTransFromDeck(dualContinuumDeck(true, false, "", grid));
    Opm::OpmLog::removeBackend("dualtwins");

    // compressed indices: the cells 1-3 and 4-7 are active, the cell 0 is not
    std::size_t couplings = 0;
    for (const auto& t : res.byId) {
        const auto elements = details::isIdReverse(t.first);
        const auto g1 = std::min(elements.first, elements.second);
        const auto g2 = std::max(elements.first, elements.second);
        if (t.second != 0.0 && g1 < 3 && g2 >= 3 && g2 - g1 == 4) {
            ++couplings;
        }
    }
    BOOST_CHECK_EQUAL(couplings, 3u);

    const auto text = log.str();
    const std::string message = "1 matrix-fracture coupling(s) dropped";
    const auto first = text.find(message);
    BOOST_CHECK(first != std::string::npos);
    BOOST_CHECK(text.find(message, first + 1) == std::string::npos);
}

BOOST_AUTO_TEST_CASE(PermeabilityScalingEqualsPrescaledPermeability)
{
    // The scaling multiplies the permeability of each fracture cell by its own porosity. Giving each
    // fracture cell its permeability times its porosity, with NODPPM, must give every face and every
    // coupling of the run with the scaling.
    const std::array<double,4> fracPoro{0.01, 0.02, 0.03, 0.05};
    for (const bool dualperm : {false, true}) {
        const auto scaled = computeTransFromDeck(variablePoroDeck(dualperm, false, fracPoro, false));
        const auto prescaled = computeTransFromDeck(variablePoroDeck(dualperm, true, fracPoro, true));

        BOOST_REQUIRE_EQUAL(scaled.byId.size(), prescaled.byId.size());
        for (const auto& [id, value] : scaled.byId) {
            const auto other = prescaled.byId.find(id);
            BOOST_REQUIRE(other != prescaled.byId.end());
            if (value == 0.0) {
                BOOST_CHECK_EQUAL(other->second, 0.0);
            } else {
                BOOST_CHECK_CLOSE(value, other->second, 1e-8);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(SmallCouplingIsKeptAndAnOrdinaryNncOfTheSameSizeIsPruned)
{
    // SIGMA 1e-9 gives couplings far below the threshold that prunes small non-neighbour connections.
    // An ordinary NNC of the same size, between the fracture cells 4 and 7, is pruned.
    const std::string tinySigma = "SIGMA\n 1e-9 /\nNNC\n 1 1 3 2 1 4 1e-9 /\n/\n";
    const auto res = computeTrans(true, /* dualperm = */ false, "", tinySigma);

    for (std::size_t g = 0; g < 4; ++g) {
        BOOST_CHECK_GT(res.trans(g, g + 4), 0.0);
        BOOST_CHECK_CLOSE(res.trans(g, g + 4), expectedCoupling * 1e-9 / 0.12, 1e-4);
    }
    BOOST_CHECK_EQUAL(res.trans(4, 7), 0.0);

    // The same NNC with a normal size is kept, so the zero above is the pruning.
    const auto big = computeTrans(true, /* dualperm = */ false, "", "NNC\n 1 1 3 2 1 4 5.0 /\n/\n");
    BOOST_CHECK_GT(big.trans(4, 7), 0.0);
}

BOOST_AUTO_TEST_CASE(EditnncrOfAMatrixNncFollowsThePolicy)
{
    // An NNC between the matrix cells 0 and 3, and an EDITNNCR that sets its value.
    const std::string nnc = "NNC\n 1 1 1 2 1 2 5.0 /\n/\n";
    const std::string editnncr = "EDITNNCR\n 1 1 1 2 1 2 7.0 /\n/\n";

    // Dual porosity: the matrix has no flow, whatever the deck says.
    const auto dp = computeTrans(true, /* dualperm = */ false, editnncr, nnc);
    BOOST_CHECK_EQUAL(dp.trans(0, 3), 0.0);

    // Dual permeability: the value of EDITNNCR replaces the one of the NNC.
    const auto withNnc = computeTrans(true, /* dualperm = */ true, "", nnc);
    const auto edited = computeTrans(true, /* dualperm = */ true, editnncr, nnc);
    BOOST_CHECK_GT(withNnc.trans(0, 3), 0.0);
    BOOST_CHECK_CLOSE(edited.trans(0, 3) / withNnc.trans(0, 3), 7.0 / 5.0, 1e-6);
}

BOOST_AUTO_TEST_CASE(UpdateThroughTheElementMappingGivesTheSameTransmissibilities)
{
    for (const bool dualperm : {false, true}) {
        for (const bool nodppm : {false, true}) {
            const auto first = computeTransFromDeck(dualContinuumDeck(nodppm, dualperm));
            const auto mapped = computeTransFromDeck(dualContinuumDeck(nodppm, dualperm), /* useMapping = */ true);
            BOOST_REQUIRE_EQUAL(first.byId.size(), mapped.byId.size());
            for (const auto& [id, value] : first.byId) {
                const auto other = mapped.byId.find(id);
                BOOST_REQUIRE(other != mapped.byId.end());
                BOOST_CHECK_EQUAL(value, other->second);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(FieldUnitsGiveTheTransmissibilitiesOfTheMetricDeck)
{
    // The deck of dualContinuumDeck() with the lengths in feet and SIGMA in 1/ft2: the same
    // transmissibilities in SI units, for the faces and for the couplings.
    constexpr double ft = 0.3048;
    std::ostringstream deck;
    deck.precision(15);
    deck << "RUNSPEC\nOIL\nWATER\nDIMENS\n 2 1 4 /\nDUALPORO\nNODPPM\nFIELD\nGRID\n"
         << "DX\n 8*" << 100.0 / ft << " /\nDY\n 8*" << 100.0 / ft << " /\nDZ\n 8*" << 10.0 / ft << " /\n"
         << "TOPS\n 2*" << 2000.0 / ft << " 2*" << 2010.0 / ft << " 2*" << 2000.0 / ft << " 2*" << 2010.0 / ft << " /\n"
         << "PORO\n 4*0.20 4*0.01 /\nPERMX\n 4*1.0 4*1000.0 /\nPERMY\n 4*1.0 4*1000.0 /\nPERMZ\n 4*0.5 4*500.0 /\n"
         << "SIGMA\n " << 0.12 * ft * ft << " /\nEND";

    const auto field = computeTransFromDeck(Parser{}.parseString(deck.str()));
    const auto metric = computeTrans(true);

    BOOST_REQUIRE_EQUAL(field.byId.size(), metric.byId.size());
    for (const auto& [id, value] : metric.byId) {
        const auto other = field.byId.find(id);
        BOOST_REQUIRE(other != field.byId.end());
        if (value == 0.0) {
            BOOST_CHECK_EQUAL(other->second, 0.0);
        } else {
            BOOST_CHECK_CLOSE(other->second, value, 1e-6);
        }
    }
}

int main(int argc, char** argv)
{
    Dune::MPIHelper::instance(argc, argv);
    return boost::unit_test::unit_test_main(&init_unit_test_func, argc, argv);
}
