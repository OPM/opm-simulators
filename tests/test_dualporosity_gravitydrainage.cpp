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

#include <config.h>

#define BOOST_TEST_MODULE TestDualPorosityGravityDrainage
#define BOOST_TEST_NO_MAIN

#include <boost/test/unit_test.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidmatrixinteractions/EclEpsScalingPoints.hpp>
#include <opm/material/fluidsystems/BlackOilFluidSystem.hpp>

#include <dune/grid/common/mcmgmapper.hh>

#include <opm/grid/CpGrid.hpp>

#include <opm/models/blackoil/blackoildualporositygravitydrainage.hh>
#include <opm/models/blackoil/blackoiltwophaseindices.hh>
#include <opm/models/utils/parametersystem.hpp>
#include <opm/models/utils/start.hh>

#include <opm/simulators/flow/BlackoilModelParameters.hpp>
#include <opm/simulators/flow/DisabledTracerModel.hpp>
#include <opm/simulators/flow/FlowGenericVanguard.hpp>
#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/flow/FlowProblemBlackoilProperties.hpp>
#include <opm/simulators/flow/Transmissibility.hpp>
#include <opm/simulators/linalg/parallelbicgstabbackend.hh>
#include <opm/simulators/timestepping/AdaptiveTimeStepping.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>

#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <type_traits>
#include <vector>

#include <boost/mpl/list.hpp>

namespace Opm::Properties {

namespace TTag {
struct TestGravityDrainage
{ using InheritsFrom = std::tuple<FlowBaseProblemBlackoil, BlackOilModel>; };
struct TestGravityDrainageOilWater
{ using InheritsFrom = std::tuple<TestGravityDrainage>; };
struct TestGravityDrainageGasOil
{ using InheritsFrom = std::tuple<TestGravityDrainage>; };
} // namespace TTag

template<class TypeTag>
struct WellModel<TypeTag, TTag::TestGravityDrainage>
{ using type = BlackoilWellModel<TypeTag>; };

template<class TypeTag>
struct EnableConvectiveMixing<TypeTag, TTag::TestGravityDrainage>
{ static constexpr bool value = false; };

template<class TypeTag>
struct EnableDiffusion<TypeTag, TTag::TestGravityDrainage>
{ static constexpr bool value = false; };

// The tracer model needs the TpfaLinearizer
template<class TypeTag>
struct TracerModel<TypeTag, TTag::TestGravityDrainage>
{ using type = DisabledTracerModel<TypeTag>; };

// The two-phase indices of flow_oilwater and flow_gasoil.
template<class TypeTag>
struct Indices<TypeTag, TTag::TestGravityDrainageOilWater>
{ using type = BlackOilTwoPhaseIndices<0, 0, 0, 0, false, false, 0, BlackOilFluidSystem<double>::gasCompIdx, 0>; };

template<class TypeTag>
struct Indices<TypeTag, TTag::TestGravityDrainageGasOil>
{ using type = BlackOilTwoPhaseIndices<0, 0, 0, 0, false, false, 0, BlackOilFluidSystem<double>::waterCompIdx, 0>; };

} // namespace Opm::Properties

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

BOOST_AUTO_TEST_CASE(EndPointsLeaveTheThirdPhaseAtItsConnateSaturation)
{
    using namespace DualPorosityFractions;

    // Critical saturations above the connate ones, so that a critical value in
    // place of a connate one shows.
    EclEpsScalingPointsInfo<double> eps{};
    eps.Swl = 0.20;
    eps.Swcr = 0.25;
    eps.Swu = 0.90;
    eps.Sgl = 0.02;
    eps.Sgcr = 0.05;
    eps.Sgu = 0.80;
    eps.Sowcr = 0.30;
    eps.Sogcr = 0.10;

    // Rising water level: critical oil, gas at connate, Sowcr + Sgl = 0.32
    // (not Sowcr + Sgcr = 0.35).
    const auto water = waterFractionEndPoints<double>(eps);
    BOOST_CHECK_EQUAL(water.swco, 0.20);
    BOOST_CHECK_EQUAL(water.swcr, 0.25);
    BOOST_CHECK_CLOSE(water.scohy, 0.10, 1e-10);
    BOOST_CHECK_CLOSE(water.scrhy, 0.32, 1e-10);

    // Rising gas level: critical oil, water at connate, Sogcr + Swl = 0.30
    // (not Sogcr + Swcr = 0.35).
    const auto gas = gasFractionEndPoints<double>(eps);
    BOOST_CHECK_EQUAL(gas.sgco, 0.02);
    BOOST_CHECK_EQUAL(gas.sgcr, 0.05);
    BOOST_CHECK_CLOSE(gas.slco, 0.20, 1e-10);
    BOOST_CHECK_CLOSE(gas.slcr, 0.30, 1e-10);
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

BOOST_AUTO_TEST_CASE(TwinRemovedByMinpvLeavesNoTwinForItsFractureCell)
{
    // Matrix cart 0 has a pore volume of 100 m3 < MINPV 500 and is removed; its
    // twin, fracture cart 4 (1000 m3), stays.  Compressed: matrix cart 1-3 ->
    // elements 0-2, fracture cart 4-7 -> elements 3-6.
    withTransmissibility(gravityDrainageDeck("DUALPORO\nGRAVDR\n",
                                             "MINPV\n 500 /\nEQUALS\n 'PORO' 0.001 1 1 1 1 1 1 /\n/\n"),
                         [](const auto& trans)
    {
        const std::vector<int> expected{4, 5, 6, -1, 0, 1, 2};
        const auto& twins = trans.dualPorosityTwins();
        BOOST_CHECK_EQUAL_COLLECTIONS(twins.begin(), twins.end(), expected.begin(), expected.end());
    });
}

namespace {

// Registered once for both test type tags: the parameters do not depend on them.
void registerSimulatorParameters()
{
    static const bool registered = [] {
        using TypeTag = Properties::TTag::TestGravityDrainageOilWater;
        FlowGenericVanguard::setCommunication(std::make_unique<Parallel::Communication>());
        ThreadManager::registerParameters();
        // Registered in opm/models/nonlinear/newtonmethodparams.cpp, not reached from here.
        Parameters::Register<Parameters::NewtonMaxIterations>("The maximum number of Newton iterations per time step");
        BlackoilModelParameters<double>::registerParameters();
        AdaptiveTimeStepping<TypeTag>::registerParameters();
        Parameters::Register<Parameters::EnableTerminalOutput>("Dummy added for the well model to compile.");
        registerAllParameters_<TypeTag>(true);
        return true;
    }();
    static_cast<void>(registered);
}

template <class TypeTag>
std::unique_ptr<GetPropType<TypeTag, Properties::Simulator>> initSimulator(const std::string& deck)
{
    registerSimulatorParameters();
    const auto filenameArg = "--ecl-deck-file-name=" + deck;
    const char* argv[] = {
        "test_dualporosity_gravitydrainage",
        filenameArg.c_str(),
        "--check-satfunc-consistency=false",
        "--enable-ecl-output=false",
        "--enable-vtk-output=false",
    };
    setupParameters_<TypeTag>(/*argc=*/sizeof(argv) / sizeof(argv[0]), argv,
                              /*registerParams=*/false, /*allowUnused=*/false,
                              /*handleHelp=*/true, /*myRank=*/0);
    FlowGenericVanguard::readDeck(deck, /*ignoredKeywords=*/"");
    return std::make_unique<GetPropType<TypeTag, Properties::Simulator>>();
}

//! Volume flux [m3/s] of a phase across the connection from the matrix cell
//! (Cartesian index 0) to its fracture twin (Cartesian index 1) at the
//! initial state: positive from the matrix to the fracture.
template <class TypeTag>
double matrixToFractureFlux(const GetPropType<TypeTag, Properties::Simulator>& simulator,
                            const unsigned phaseIdx)
{
    using ElementContext = GetPropType<TypeTag, Properties::ElementContext>;
    ElementContext context(simulator);
    for (const auto& elem : elements(simulator.gridView())) {
        context.updatePrimaryStencil(elem);
        if (simulator.vanguard().cartesianIndex(context.globalSpaceIndex(0, 0)) != 0) {
            continue;
        }
        context.updateStencil(elem);
        context.updateAllIntensiveQuantities();
        context.updateAllExtensiveQuantities();
        const auto& stencil = context.stencil(0);
        for (std::size_t faceIdx = 0; faceIdx < context.numInteriorFaces(0); ++faceIdx) {
            const auto& face = stencil.interiorFace(faceIdx);
            if (simulator.vanguard().cartesianIndex(stencil.globalSpaceIndex(face.exteriorIndex())) == 1) {
                return context.extensiveQuantities(faceIdx, 0).volumeFlux(phaseIdx).value() * face.area();
            }
        }
    }
    throw std::logic_error("No connection between the matrix cell and its fracture twin");
}

//! The deck starts with the matrix full of the heavy phase and the fracture
//! full of the light one, at 100 bar in both: the gravity drainage moves the
//! heavy phase from the matrix to the fracture, and the light phase back, at
//! T (kr / mu) 0.5 g (rho_heavy - rho_light) h (x_matrix - x_fracture) with
//! the upstream relative permeability 1, the viscosity 1 Pa s of both phases,
//! the block height h = 10 m and a mobile fraction difference of 1.
template <class TypeTag>
void checkInitialGravityDrainageFlux(const std::string& deck,
                                     const unsigned heavyPhaseIdx,
                                     const unsigned lightPhaseIdx)
{
    const auto simulator = initSimulator<TypeTag>(deck);
    simulator->model().applyInitialSolution();

    // T = k_matrix V_bulk SIGMA: 10 mD, a 1 x 1 x 10 m block, 8 (1/1 + 1/1 + 1/100).
    const double trans = 10.0 * prefix::milli * unit::darcy * 10.0 * 16.08;
    BOOST_CHECK_CLOSE(simulator->problem().transmissibility(0, 1), trans, 1e-10);

    const auto& fsMatrix = simulator->model().intensiveQuantities(0, 0).fluidState();
    const auto& fsFracture = simulator->model().intensiveQuantities(1, 0).fluidState();
    const auto rhoAvg = [&](const unsigned phaseIdx)
    { return 0.5 * (fsMatrix.density(phaseIdx).value() + fsFracture.density(phaseIdx).value()); };
    const double deltaRho = rhoAvg(heavyPhaseIdx) - rhoAvg(lightPhaseIdx);
    BOOST_CHECK_CLOSE(deltaRho, 999.0, 1e-6);

    const double viscosity = 1.0;
    const double blockHeight = 10.0;
    const double gravity = simulator->problem().gravity()[2];
    const double expected = trans / viscosity * 0.5 * gravity * deltaRho * blockHeight * 1.0;

    BOOST_CHECK_CLOSE(matrixToFractureFlux<TypeTag>(*simulator, heavyPhaseIdx), expected, 1e-8);
    BOOST_CHECK_CLOSE(matrixToFractureFlux<TypeTag>(*simulator, lightPhaseIdx), -expected, 1e-8);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(WaterLeavesTheMatrixAndOilEntersAtTheWaterOilHead)
{
    using TypeTag = Properties::TTag::TestGravityDrainageOilWater;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    checkInitialGravityDrainageFlux<TypeTag>("DP_GRAVDR_OW.DATA",
                                             FluidSystem::waterPhaseIdx, FluidSystem::oilPhaseIdx);
}

BOOST_AUTO_TEST_CASE(OilLeavesTheMatrixAndGasEntersAtTheGasOilHead)
{
    using TypeTag = Properties::TTag::TestGravityDrainageGasOil;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    checkInitialGravityDrainageFlux<TypeTag>("DP_GRAVDR_GO.DATA",
                                             FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx);
}

int main(int argc, char** argv)
{
    Dune::MPIHelper::instance(argc, argv);
    return boost::unit_test::unit_test_main(&init_unit_test_func, argc, argv);
}
