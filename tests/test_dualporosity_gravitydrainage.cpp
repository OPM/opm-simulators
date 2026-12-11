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

#define BOOST_TEST_MODULE TestDualPorosityGravityDrainage
#define BOOST_TEST_NO_MAIN

#include <boost/test/unit_test.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>

#include <opm/material/densead/Evaluation.hpp>

#include <dune/grid/common/mcmgmapper.hh>

#include <opm/grid/CpGrid.hpp>

#include <opm/models/blackoil/blackoildualporositygravitydrainage.hh>

#include <opm/simulators/flow/Transmissibility.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <string>
#include <type_traits>
#include <vector>

#include <boost/mpl/list.hpp>

using namespace Opm;

bool
init_unit_test_func()
{
    return true;
}

namespace {

using ScalarTypes = boost::mpl::list<double, float>;

// Relative tolerance, in percent, for checks that hold to rounding.
template <class Scalar>
constexpr double tolerance = std::is_same_v<Scalar, float> ? 1e-4 : 1e-10;

// End points used by the fraction tests: the mobile water fraction moves
// between swco = 0.2 and 1 - scrhy = 0.7 while the level rises, and between
// swcr = 0.25 and 1 - scohy = 0.85 while it falls.
template <class Scalar>
constexpr DualPorosityFractions::WaterFractionEndPoints<Scalar>
waterEndPoints{Scalar(0.2), Scalar(0.25), Scalar(0.15), Scalar(0.3)};

} // anonymous namespace

BOOST_AUTO_TEST_CASE_TEMPLATE(InitialWaterFractionLocatesTheContact, Scalar, ScalarTypes)
{
    using DualPorosityFractions::initialWaterFraction;
    const auto& ep = waterEndPoints<Scalar>;

    // (swi - swco) / (1 - scohy - swco), clamped to [0, 1].
    BOOST_CHECK_CLOSE(initialWaterFraction(Scalar(0.525), ep), Scalar(0.5), tolerance<Scalar>);
    BOOST_CHECK_EQUAL(initialWaterFraction(Scalar(0.2), ep), Scalar(0));
    BOOST_CHECK_EQUAL(initialWaterFraction(Scalar(0.1), ep), Scalar(0));
    BOOST_CHECK_EQUAL(initialWaterFraction(Scalar(0.9), ep), Scalar(1));
}

BOOST_AUTO_TEST_CASE_TEMPLATE(WaterFractionIsContinuousAtTheInitialSaturation, Scalar, ScalarTypes)
{
    using DualPorosityFractions::waterFraction;
    using Eval = DenseAd::Evaluation<Scalar, 1>;
    const auto& ep = waterEndPoints<Scalar>;

    const Scalar swi = 0.525;
    const Scalar xwi = 0.5;

    // Both branches give the initial fraction at the initial saturation.
    const Scalar below = swi - 4 * std::numeric_limits<Scalar>::epsilon();
    BOOST_CHECK_CLOSE(waterFraction(swi, swi, xwi, ep), xwi, tolerance<Scalar>);
    BOOST_CHECK_CLOSE(waterFraction(below, swi, xwi, ep), xwi, 1e3 * tolerance<Scalar>);

    // Rising level: (sw - xwi (scrhy - scohy) - swco) / (1 - scrhy - swco),
    // slope 1 / 0.5 = 2.
    const Eval rising = waterFraction(Eval::createVariable(Scalar(0.6), 0), swi, xwi, ep);
    BOOST_CHECK_CLOSE(rising.value(), Scalar((0.6 - 0.5 * 0.15 - 0.2) / 0.5), tolerance<Scalar>);
    BOOST_CHECK_CLOSE(rising.derivative(0), Scalar(2), tolerance<Scalar>);

    // Falling level: (sw - xwi (swcr - swco) - swco) / (1 - scohy - swcr),
    // slope 1 / 0.6.
    const Eval falling = waterFraction(Eval::createVariable(Scalar(0.4), 0), swi, xwi, ep);
    BOOST_CHECK_CLOSE(falling.value(), Scalar((0.4 - 0.5 * 0.05 - 0.2) / 0.6), tolerance<Scalar>);
    BOOST_CHECK_CLOSE(falling.derivative(0), Scalar(1.0 / 0.6), tolerance<Scalar>);

    // Clamped to [0, 1], with no slope where clamped.
    const Eval full = waterFraction(Eval::createVariable(Scalar(1), 0), swi, xwi, ep);
    BOOST_CHECK_EQUAL(full.value(), Scalar(1));
    BOOST_CHECK_EQUAL(full.derivative(0), Scalar(0));
    BOOST_CHECK_EQUAL(waterFraction(Scalar(0), swi, xwi, ep), Scalar(0));
}

BOOST_AUTO_TEST_CASE_TEMPLATE(DegenerateEndPointsKeepTheInitialFraction, Scalar, ScalarTypes)
{
    using namespace DualPorosityFractions;

    // No room between the end points: 1 - scohy - swco = 0 and
    // 1 - scrhy - swco = 0, 1 - scohy - swcr = 0.
    const WaterFractionEndPoints<Scalar> water{Scalar(0.4), Scalar(0.4), Scalar(0.6), Scalar(0.6)};
    BOOST_CHECK_EQUAL(initialWaterFraction(Scalar(0.5), water), Scalar(0));
    BOOST_CHECK_EQUAL(waterFraction(Scalar(0.7), Scalar(0.5), Scalar(0.25), water), Scalar(0.25));
    BOOST_CHECK_EQUAL(waterFraction(Scalar(0.3), Scalar(0.5), Scalar(0.25), water), Scalar(0.25));

    const GasFractionEndPoints<Scalar> gas{Scalar(0.4), Scalar(0.4), Scalar(0.6), Scalar(0.6)};
    BOOST_CHECK_EQUAL(initialGasFraction(Scalar(0.5), gas), Scalar(0));
    BOOST_CHECK_EQUAL(gasFraction(Scalar(0.7), Scalar(0.5), Scalar(0.25), gas), Scalar(0.25));
    BOOST_CHECK_EQUAL(gasFraction(Scalar(0.3), Scalar(0.5), Scalar(0.25), gas), Scalar(0.25));
}

BOOST_AUTO_TEST_CASE_TEMPLATE(GasFractionMirrorsTheWaterFraction, Scalar, ScalarTypes)
{
    using namespace DualPorosityFractions;
    const auto& ep = waterEndPoints<Scalar>;

    // The same numbers in the gas roles give the same fractions.
    const GasFractionEndPoints<Scalar> gasEndPoints{Scalar(0.2), Scalar(0.25), Scalar(0.15), Scalar(0.3)};
    BOOST_CHECK_CLOSE(initialGasFraction(Scalar(0.525), gasEndPoints), Scalar(0.5), tolerance<Scalar>);
    BOOST_CHECK_CLOSE(gasFraction(Scalar(0.6), Scalar(0.525), Scalar(0.5), gasEndPoints),
                      waterFraction(Scalar(0.6), Scalar(0.525), Scalar(0.5), ep), tolerance<Scalar>);
    BOOST_CHECK_CLOSE(gasFraction(Scalar(0.4), Scalar(0.525), Scalar(0.5), gasEndPoints),
                      waterFraction(Scalar(0.4), Scalar(0.525), Scalar(0.5), ep), tolerance<Scalar>);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(GravityHeadsAndTheirPhaseShares, Scalar, ScalarTypes)
{
    using namespace DualPorosityFractions;
    const Scalar g = 9.81;
    const Scalar dz = 10;

    // g dz (rho_o - rho_g) (xg_a - xg_b) = 9.81 * 10 * 600 * 0.4
    const Scalar gasOil = gasOilGravityHead(g, dz, Scalar(800), Scalar(200), Scalar(0.6), Scalar(0.2));
    BOOST_CHECK_CLOSE(gasOil, Scalar(23544), tolerance<Scalar>);

    // g dz (rho_w - rho_o) (xw_a - xw_b) = 9.81 * 10 * 200 * 0.2
    const Scalar waterOil = waterOilGravityHead(g, dz, Scalar(1000), Scalar(800), Scalar(0.3), Scalar(0.1));
    BOOST_CHECK_CLOSE(waterOil, Scalar(3924), tolerance<Scalar>);

    // A head changes sign with the order of the two cells, and vanishes for a
    // zero block height.
    BOOST_CHECK_CLOSE(gasOilGravityHead(g, dz, Scalar(800), Scalar(200), Scalar(0.2), Scalar(0.6)),
                      -gasOil, tolerance<Scalar>);
    BOOST_CHECK_EQUAL(waterOilGravityHead(g, Scalar(0), Scalar(1000), Scalar(800), Scalar(0.3), Scalar(0.1)),
                      Scalar(0));

    // Each pair head is shared half and half; oil takes part in both pairs.
    const auto shares = phaseGravityHeads(gasOil, waterOil);
    BOOST_CHECK_CLOSE(shares.gas, Scalar(11772), tolerance<Scalar>);
    BOOST_CHECK_CLOSE(shares.water, Scalar(1962), tolerance<Scalar>);
    BOOST_CHECK_CLOSE(shares.oil, Scalar(-13734), tolerance<Scalar>);
}

namespace {

// A three-phase fluid system and cells with fixed saturations and densities,
// enough for gravityDrainagePressure().
struct TestFluidSystem
{
    static constexpr unsigned oilPhaseIdx = 0;
    static constexpr unsigned gasPhaseIdx = 1;
    static constexpr unsigned waterPhaseIdx = 2;
    static inline bool oilIsActive = true;

    static bool phaseIsActive(const unsigned phaseIdx)
    { return phaseIdx != oilPhaseIdx || oilIsActive; }
};

struct TestFluidState
{
    std::array<double, 3> saturations{};
    std::array<double, 3> densities{};

    double saturation(const unsigned phaseIdx) const { return saturations[phaseIdx]; }
    double density(const unsigned phaseIdx) const { return densities[phaseIdx]; }
};

struct TestCell
{
    TestFluidState fs;
    const TestFluidState& fluidState() const { return fs; }
};

double pressureOf(const TestCell& in, const TestCell& ex, const unsigned phaseIdx,
                  const unsigned idxIn, const unsigned idxEx,
                  const DualPorosityGravityDrainageParam<double>& param)
{
    return gravityDrainagePressure<TestFluidSystem, double>(in, ex, phaseIdx, idxIn, idxEx, param);
}

// Cell 0 is a matrix cell with block height 10 m, cell 1 its fracture twin,
// cell 2 a matrix cell without a twin.  Zero end points: the mobile fractions
// are the saturations.  Densities: oil 800, gas 200, water 1000 in both cells.
DualPorosityGravityDrainageParam<double> twinParam()
{
    DualPorosityGravityDrainageParam<double> param;
    param.gravity = 10.0;
    param.cell.resize(3);
    param.cell[0].dzMatrix = 10.0;
    param.cell[0].isMatrix = true;
    param.cell[0].twin = 1;
    param.cell[1].twin = 0;
    param.cell[2].isMatrix = true;
    param.cell[2].dzMatrix = 10.0;
    return param;
}

TestCell cell(const double so, const double sg, const double sw)
{
    return TestCell{TestFluidState{{so, sg, sw}, {800.0, 200.0, 1000.0}}};
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(GravityDrainagePressureOfEachPhase)
{
    const auto param = twinParam();
    const TestCell matrix = cell(0.5, 0.1, 0.4);    // xw 0.4, xg 0.1
    const TestCell fracture = cell(0.2, 0.6, 0.2);  // xw 0.2, xg 0.6

    // Matrix interior, fracture exterior: water-oil head g h (rho_w - rho_o)
    // (xw_ex - xw_in) = 10 * 10 * 200 * (0.2 - 0.4) = -4000, gas-oil head
    // g h (rho_o - rho_g) (xg_ex - xg_in) = 10 * 10 * 600 * (0.6 - 0.1) = 30000.
    constexpr auto oil = TestFluidSystem::oilPhaseIdx;
    constexpr auto gas = TestFluidSystem::gasPhaseIdx;
    constexpr auto water = TestFluidSystem::waterPhaseIdx;
    BOOST_CHECK_CLOSE(pressureOf(matrix, fracture, water, 0, 1, param), -2000.0, 1e-10);
    BOOST_CHECK_CLOSE(pressureOf(matrix, fracture, gas, 0, 1, param), 15000.0, 1e-10);
    BOOST_CHECK_CLOSE(pressureOf(matrix, fracture, oil, 0, 1, param), -13000.0, 1e-10);

    // Seen from the fracture the heads change sign, with the block height of
    // the matrix cell, now the exterior one.
    BOOST_CHECK_CLOSE(pressureOf(fracture, matrix, water, 1, 0, param), 2000.0, 1e-10);
    BOOST_CHECK_CLOSE(pressureOf(fracture, matrix, gas, 1, 0, param), -15000.0, 1e-10);
    BOOST_CHECK_CLOSE(pressureOf(fracture, matrix, oil, 1, 0, param), 13000.0, 1e-10);
}

BOOST_AUTO_TEST_CASE(NoGravityDrainagePressureOffTwinConnections)
{
    const TestCell matrix = cell(0.5, 0.1, 0.4);
    const TestCell fracture = cell(0.2, 0.6, 0.2);
    constexpr auto oil = TestFluidSystem::oilPhaseIdx;

    // A run without gravity drainage has no per-cell data.
    BOOST_CHECK_EQUAL(pressureOf(matrix, fracture, oil, 0, 1, DualPorosityGravityDrainageParam<double>{}), 0.0);

    // Two cells that are not twins.
    const auto param = twinParam();
    BOOST_CHECK_EQUAL(pressureOf(matrix, fracture, oil, 2, 1, param), 0.0);
    BOOST_CHECK_EQUAL(pressureOf(fracture, matrix, oil, 1, 2, param), 0.0);

    // Without oil there are no pair heads.
    TestFluidSystem::oilIsActive = false;
    BOOST_CHECK_EQUAL(pressureOf(matrix, fracture, TestFluidSystem::waterPhaseIdx, 0, 1, param), 0.0);
    TestFluidSystem::oilIsActive = true;

    // Problems without gravity drainage data.
    BOOST_CHECK_EQUAL((gravityDrainagePressure<TestFluidSystem, double>(matrix, fracture, oil, 0, 1,
                                                                        NoDualPorosityGravityDrainageParam{})),
                      0.0);
}

namespace {

Deck gravityDrainageDeck(const std::string& runspecKeywords, const std::string& gridKeywords = "")
{
    // 2x1x4: matrix cells cart 0-3 (k = 1, 2), fracture cells cart 4-7 (k = 3, 4),
    // co-located twins.
    return Parser{}.parseString(std::string(R"(RUNSPEC
OIL
WATER
DIMENS
 2 1 4 /
)") + runspecKeywords + R"(GRID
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
DZMTRX
 5.0 /
)" + gridKeywords + "END");
}

template <class Check>
void withTransmissibility(const Deck& deck, Check&& check)
{
    using Grid = Dune::CpGrid;
    using GridView = Grid::LeafGridView;
    using ElementMapper = Dune::MultipleCodimMultipleGeomTypeMapper<GridView>;
    using CartesianIndexMapper = Dune::CartesianIndexMapper<Grid>;
    using Trans = Transmissibility<Grid, GridView, ElementMapper, CartesianIndexMapper, double>;

    Grid grid;
    EclipseState eclState(deck);
    grid.processEclipseFormat(&eclState.getInputGrid(), &eclState, false, false, false);
    const auto& gridView = grid.leafGridView();
    CartesianIndexMapper cartMapper(grid);
    auto centroids = [](int) { return std::array<double, Dune::CpGrid::dimensionworld>{}; };

    Trans trans(eclState, gridView, cartMapper, grid, centroids, false, false, false);
    trans.update(true);

    check(trans);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(TwinsAreRegisteredForGravityDrainage)
{
    // All cells are active, so element indices coincide with Cartesian ones.
    withTransmissibility(gravityDrainageDeck("DUALPORO\nGRAVDR\n"), [](const auto& trans)
    {
        const std::vector<int> expected{4, 5, 6, 7, 0, 1, 2, 3};
        const auto& twins = trans.dualPorosityTwins();
        BOOST_CHECK_EQUAL_COLLECTIONS(twins.begin(), twins.end(), expected.begin(), expected.end());
    });
}

BOOST_AUTO_TEST_CASE(NoTwinsWithoutGravityDrainage)
{
    withTransmissibility(gravityDrainageDeck("DUALPORO\n"), [](const auto& trans)
    {
        BOOST_CHECK(trans.dualPorosityTwins().empty());
    });
}

int main(int argc, char** argv)
{
    Dune::MPIHelper::instance(argc, argv);
    return boost::unit_test::unit_test_main(&init_unit_test_func, argc, argv);
}
