/*
  Copyright 2026 SINTEF Digital

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 2 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM. If not, see <http://www.gnu.org/licenses/>.
*/

#include "config.h"

#define BOOST_TEST_MODULE FlashPhasePresence
#include <boost/test/unit_test.hpp>

#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/models/utils/parametersystem.hpp>
#include <opm/models/ptflash/flashintensivequantities.hh>

#include <array>

namespace {

using Evaluation = Opm::DenseAd::Evaluation<double, 3>;

// Fixed phase split and molar volumes isolate saturation bookkeeping from the
// EOS. The production intensive-quantity update still computes its AD values,
// applies the hydrocarbon floor, and provides the reporting accessors.
template<bool waterEnabled>
struct TestFluidSystem
{
    using Scalar = double;
    static constexpr int numComponents = 2;
    static constexpr int numPhases = waterEnabled ? 3 : 2;
    static constexpr unsigned oilPhaseIdx = 0;
    static constexpr unsigned gasPhaseIdx = 1;
    static constexpr unsigned waterPhaseIdx = 2;

    static bool phaseIsActive(unsigned phase) { return phase < numPhases; }
    static double molarMass(unsigned) { return 0.02; }

    // The critical pressure is 1 MPa higher in each further EOS region.
    struct EosRegion {
        unsigned index;
        double acentricFactor(unsigned) const { return 0.0; }
        double criticalTemperature(unsigned) const { return 300.0; }
        double criticalPressure(unsigned) const { return 1.0e6 * (index + 1); }
    };
    static EosRegion eosRegion(unsigned eosRegionIdx) { return {eosRegionIdx}; }

    template<class Eval>
    struct ParameterCache {
        explicit ParameterCache(unsigned) {}
        template<class FluidState>
        void updatePhase(const FluidState&, unsigned) {}
        Eval molarVolume(unsigned) const { return Eval{1.0}; }
        Eval correctedMolarVolume(unsigned) const { return Eval{1.0}; }
        void setPvtRegionIndex(unsigned pvtRegionIdx) { pvtRegionIdx_ = pvtRegionIdx; }
        unsigned pvtRegionIndex() const { return pvtRegionIdx_; }
        unsigned pvtRegionIdx_ = 0;
    };

    // Water is 100 kg/m3 denser in each further PVT region. With a non-zero
    // compressibility its density changes with its pressure about 10 MPa.
    static inline double waterCompressibility = 0.0; // 1/Pa

    template<class FluidState, class Cache>
    static auto density(const FluidState& fs, const Cache& cache, unsigned phase)
    {
        using Value = typename FluidState::ValueType;
        if (phase != waterPhaseIdx) {
            return Value{1000.0};
        }
        return Value{1000.0 + 100.0 * cache.pvtRegionIndex()}
            * (1.0 + waterCompressibility * (fs.pressure(waterPhaseIdx) - 1.0e7));
    }

    template<class FluidState, class Cache>
    static auto viscosity(const FluidState&, const Cache&, unsigned)
    { return typename FluidState::ValueType{0.001}; }
};

struct FixedFlash
{
    static inline double liquidFraction = 0.4;
    // the EOS region and first K-value of the last flash
    static inline unsigned eosRegion = 0;
    static inline double initialK = 0.0;

    template<class FluidState, class Method>
    static void solve(FluidState& fs, Method, double, int)
    {
        eosRegion = fs.eosRegionIndex();
        initialK = fs.K(0).value();
        fs.setLvalue(Evaluation{liquidFraction});
        for (unsigned phase = 0; phase < 2; ++phase) {
            for (unsigned comp = 0; comp < 2; ++comp) {
                fs.setMoleFraction(phase, comp, fs.moleFraction(comp));
            }
        }
    }
};

struct TestMaterialLaw
{
    struct Params {};
    template<class Values, class FluidState>
    static void relativePermeabilities(Values& values, const Params&, const FluidState& fs)
    {
        for (unsigned phase = 0; phase < values.size(); ++phase) {
            values[phase] = fs.saturation(phase);
        }
    }

    // Pcow falls linearly from pcowAtNoWater at Sw = 0 to zero at Sw = 1, and
    // the gas-oil capillary pressure is pcgo. Each phase pressure is the oil
    // pressure plus its entry less the oil entry, as in the material laws.
    static inline double pcowAtNoWater = 0.0;
    static inline double pcgo = 0.0;

    template<class Values, class FluidState>
    static void capillaryPressures(Values& values, const Params&, const FluidState& fs)
    {
        values[0] = 0.0;
        values[1] = pcgo;
        values[2] = -pcowAtNoWater * (1.0 - fs.saturation(2));
    }
};

struct TestDiscretization
{
    template<class Context>
    void update(const Context&, unsigned, unsigned) {}
    double extrusionFactor_ = 1.0;
};

struct TestFluxModule
{
    struct FluxIntensiveQuantities {
        template<class Context>
        void update_(const Context&, unsigned, unsigned) {}
    };
};

struct TestGridView { static constexpr int dimensionworld = 3; };

template<bool waterEnabled>
struct TestContext;

} // namespace

namespace Opm::Properties {
namespace TTag {
template<bool waterEnabled>
struct FlashPresenceTest {};
} // namespace TTag

#define TEST_TYPE_PROPERTY(Name, ...) \
    template<class TypeTag, bool W> \
    struct Name<TypeTag, TTag::FlashPresenceTest<W>> { using type = __VA_ARGS__; }
TEST_TYPE_PROPERTY(Scalar, double);
TEST_TYPE_PROPERTY(Evaluation, ::Evaluation);
TEST_TYPE_PROPERTY(FluidSystem, TestFluidSystem<W>);
TEST_TYPE_PROPERTY(ElementContext, TestContext<W>);
TEST_TYPE_PROPERTY(DiscIntensiveQuantities, TestDiscretization);
TEST_TYPE_PROPERTY(FluxModule, TestFluxModule);
TEST_TYPE_PROPERTY(MaterialLaw, TestMaterialLaw);
TEST_TYPE_PROPERTY(MaterialLawParams, TestMaterialLaw::Params);
TEST_TYPE_PROPERTY(GridView, TestGridView);
TEST_TYPE_PROPERTY(ThreadManager, void);
TEST_TYPE_PROPERTY(FlashSolver, FixedFlash);
TEST_TYPE_PROPERTY(Indices, Opm::FlashIndices<TypeTag, 0>);
#undef TEST_TYPE_PROPERTY

#define TEST_VALUE_PROPERTY(Name, Value) \
    template<class TypeTag, bool W> \
    struct Name<TypeTag, TTag::FlashPresenceTest<W>> { static constexpr auto value = Value; }
TEST_VALUE_PROPERTY(NumComponents, 2);
TEST_VALUE_PROPERTY(NumPhases, W ? 3 : 2);
TEST_VALUE_PROPERTY(EnableEnergy, false);
TEST_VALUE_PROPERTY(EnableDiffusion, false);
TEST_VALUE_PROPERTY(EnableWater, W);
#undef TEST_VALUE_PROPERTY
} // namespace Opm::Properties

namespace {

template<bool waterEnabled>
using IntensiveQuantities = Opm::FlashIntensiveQuantities<
    Opm::Properties::TTag::FlashPresenceTest<waterEnabled>>;

struct TestPrimaryVariables
{
    std::array<double, 3> values{1.0e7, 0.3, 1.0};
    Evaluation makeEvaluation(unsigned index, unsigned) const
    { return Evaluation{values[index], static_cast<int>(index)}; }
};

struct TestProblem
{
    template<class Context>
    double temperature(const Context&, unsigned, unsigned) const { return 300.0; }
    unsigned eosRegionIndex(unsigned) const { return eosRegion; }
    template<class Context>
    TestMaterialLaw::Params materialLawParams(const Context&, unsigned, unsigned) const { return {}; }
    template<class Context>
    double porosity(const Context&, unsigned, unsigned) const { return 0.2; }
    template<class Context>
    double rockCompressibility(const Context&, unsigned, unsigned) const { return compressibility; }
    template<class Context>
    double rockReferencePressure(const Context&, unsigned, unsigned) const { return 5.0e6; }
    template<class Context>
    unsigned pvtRegionIndex(const Context&, unsigned, unsigned) const { return pvtRegion; }

    double compressibility = 0.0; // 1/Pa
    unsigned pvtRegion = 0;
    unsigned eosRegion = 0;
    template<class Context>
    Dune::FieldMatrix<double, 3, 3> intrinsicPermeability(const Context&, unsigned, unsigned) const
    { return Dune::FieldMatrix<double, 3, 3>{1.0}; }

    // the same cell for the update without an element context
    double extrusionFactor() const { return 1.0; }
    double temperature(unsigned, unsigned) const { return 300.0; }
    TestMaterialLaw::Params materialLawParams(unsigned) const { return {}; }
    double porosity(unsigned, unsigned) const { return 0.2; }
    double rockCompressibility(unsigned) const { return compressibility; }
    double rockReferencePressure(unsigned) const { return 5.0e6; }
    unsigned pvtRegionIndex(unsigned) const { return pvtRegion; }
    Dune::FieldMatrix<double, 3, 3> intrinsicPermeability(unsigned) const
    { return Dune::FieldMatrix<double, 3, 3>{1.0}; }
};

template<bool waterEnabled>
struct TestContext
{
    TestPrimaryVariables priVars;
    TestProblem problem_;
    const TestPrimaryVariables& primaryVars(unsigned, unsigned) const { return priVars; }
    const TestProblem& problem() const { return problem_; }
    const IntensiveQuantities<waterEnabled>* thermodynamicHint(unsigned, unsigned) const
    { return nullptr; }
    unsigned globalSpaceIndex(unsigned, unsigned) const { return 0; }
};

struct ParametersFixture
{
    ParametersFixture()
    {
        Opm::Parameters::Register<Opm::Parameters::FlashTolerance<double>>("Flash tolerance");
        Opm::Parameters::Register<Opm::Parameters::FlashVerbosity>("Flash verbosity");
        Opm::Parameters::Register<Opm::Parameters::FlashTwoPhaseMethod>("Flash method");
        Opm::Parameters::endRegistration();
    }
};

} // namespace

BOOST_GLOBAL_FIXTURE(ParametersFixture);

BOOST_AUTO_TEST_CASE(PureWaterKeepsSolverDerivativesButReportsNoHydrocarbon)
{
    TestContext<true> context;
    IntensiveQuantities<true> iq;
    FixedFlash::liquidFraction = 0.4;
    iq.update(context, 0, 0);

    BOOST_CHECK(!iq.hasHydrocarbon());
    for (unsigned phase = 0; phase < 2; ++phase) {
        BOOST_CHECK_GT(iq.fluidState().saturation(phase).value(), 0.0);
        BOOST_CHECK_LT(iq.fluidState().saturation(phase).derivative(2), 0.0);
        BOOST_CHECK(!iq.phaseIsPresent(phase));
        BOOST_CHECK_EQUAL(iq.saturationForOutput(phase), 0.0);
    }
    BOOST_CHECK(iq.phaseIsPresent(2));
    BOOST_CHECK_EQUAL(iq.saturationForOutput(2), 1.0);

    // A component's storage retains composition sensitivity in the solver.
    const auto storage = iq.fluidState().saturation(0) * iq.fluidState().moleFraction(0, 0);
    BOOST_CHECK_GT(storage.derivative(1), 0.0);
}

BOOST_AUTO_TEST_CASE(PositiveHydrocarbonBelowTheFloorIsStillPresent)
{
    TestContext<true> context;
    context.priVars.values[2] = 1.0 - 1.0e-10;
    IntensiveQuantities<true> iq;
    FixedFlash::liquidFraction = 0.4;
    iq.update(context, 0, 0);

    BOOST_CHECK(iq.hasHydrocarbon());
    for (unsigned phase = 0; phase < 3; ++phase) {
        BOOST_CHECK(iq.phaseIsPresent(phase));
        BOOST_CHECK_EQUAL(iq.saturationForOutput(phase), iq.fluidState().saturation(phase).value());
    }
}

BOOST_AUTO_TEST_CASE(WaterFreeTraceGasIsNotSuppressed)
{
    TestContext<false> context;
    IntensiveQuantities<false> iq;
    FixedFlash::liquidFraction = 1.0 - 5.0e-8;
    iq.update(context, 0, 0);

    BOOST_CHECK(iq.hasHydrocarbon());
    BOOST_CHECK(iq.phaseIsPresent(0));
    BOOST_CHECK(iq.phaseIsPresent(1));
    BOOST_CHECK_CLOSE(iq.saturationForOutput(1), 5.0e-8, 1e-6);
    // Querying the inactive water phase must not index its missing phase slot.
    BOOST_CHECK(!iq.phaseIsPresent(2));
    BOOST_CHECK_EQUAL(iq.saturationForOutput(2), 0.0);
}

BOOST_AUTO_TEST_CASE(PresenceIsRefreshedWhenHydrocarbonEntersAndLeaves)
{
    TestContext<true> context;
    IntensiveQuantities<true> iq;
    FixedFlash::liquidFraction = 0.0; // All gas when hydrocarbon is present.
    iq.update(context, 0, 0);
    BOOST_CHECK(!iq.hasHydrocarbon());

    context.priVars.values[2] = 0.8;
    iq.update(context, 0, 0);
    BOOST_CHECK(iq.hasHydrocarbon());
    BOOST_CHECK(!iq.phaseIsPresent(0));
    BOOST_CHECK(iq.phaseIsPresent(1));
    BOOST_CHECK_CLOSE(iq.saturationForOutput(1), 0.2, 1e-10);
    const auto copied = iq;
    BOOST_CHECK(copied.phaseIsPresent(1));

    context.priVars.values[2] = 1.0;
    iq.update(context, 0, 0);
    BOOST_CHECK(!iq.hasHydrocarbon());
    BOOST_CHECK(!iq.phaseIsPresent(1));
    BOOST_CHECK_EQUAL(iq.saturationForOutput(2), 1.0);
}

BOOST_AUTO_TEST_CASE(PorosityFollowsTheRockCompressibility)
{
    // The pore volume grows with the pressure over the reference pressure,
    // with the second-order expansion of exp(x) the black-oil model uses.
    TestContext<true> context;
    context.problem_.compressibility = 1.0e-9;
    context.priVars.values[2] = 0.5;
    IntensiveQuantities<true> iq;
    iq.update(context, 0, 0);

    const double x = 1.0e-9 * (1.0e7 - 5.0e6);
    BOOST_CHECK_CLOSE(iq.porosity().value(), 0.2 * (1.0 + x + 0.5 * x * x), 1e-12);
    BOOST_CHECK_CLOSE(iq.porosity().derivative(0), 0.2 * 1.0e-9 * (1.0 + x), 1e-10);

    context.problem_.compressibility = 0.0;
    iq.update(context, 0, 0);
    BOOST_CHECK_EQUAL(iq.porosity().value(), 0.2);
    BOOST_CHECK_EQUAL(iq.porosity().derivative(0), 0.0);
}

BOOST_AUTO_TEST_CASE(WaterPropertiesTakeTheCellsPvtRegion)
{
    TestContext<true> context;
    context.priVars.values[2] = 0.5;
    IntensiveQuantities<true> iq;
    iq.update(context, 0, 0);
    BOOST_CHECK_EQUAL(iq.fluidState().density(2).value(), 1000.0);

    context.problem_.pvtRegion = 1;
    iq.update(context, 0, 0);
    BOOST_CHECK_EQUAL(iq.fluidState().density(2).value(), 1100.0);
    BOOST_CHECK_EQUAL(iq.fluidState().density(0).value(), 1000.0);
}

BOOST_AUTO_TEST_CASE(BothUpdatesFlashInTheCellsEosRegion)
{
    // At the critical temperature, a Wilson K-value is the critical pressure
    // over the pressure, here that of the second EOS region.
    const double wilsonK = 2.0e6 / 1.0e7;
    TestContext<true> context;
    context.priVars.values[2] = 0.5;
    context.problem_.eosRegion = 1;

    FixedFlash::eosRegion = 0;
    IntensiveQuantities<true> iq;
    iq.update(context, 0, 0);
    BOOST_CHECK_EQUAL(FixedFlash::eosRegion, 1u);
    BOOST_CHECK_CLOSE(FixedFlash::initialK, wilsonK, 1e-10);

    // flow_comp updates its cells without an element context.
    FixedFlash::eosRegion = 0;
    IntensiveQuantities<true> direct;
    direct.update(context.problem_, context.priVars, 0, 0,
                  IntensiveQuantities<true>::FlashSettings::fromParameters());
    BOOST_CHECK_EQUAL(FixedFlash::eosRegion, 1u);
    BOOST_CHECK_CLOSE(FixedFlash::initialK, wilsonK, 1e-10);
    BOOST_CHECK_EQUAL(direct.fluidState().eosRegionIndex(), 1u);
}

namespace {

// Capillary pressures and a compressible water for one test.
struct CapillaryPressureSetup
{
    CapillaryPressureSetup(const double pcowAtNoWater, const double pcgo)
    {
        TestMaterialLaw::pcowAtNoWater = pcowAtNoWater;
        TestMaterialLaw::pcgo = pcgo;
        TestFluidSystem<true>::waterCompressibility = 1.0e-9;
    }

    ~CapillaryPressureSetup()
    {
        TestMaterialLaw::pcowAtNoWater = 0.0;
        TestMaterialLaw::pcgo = 0.0;
        TestFluidSystem<true>::waterCompressibility = 0.0;
    }
};

} // namespace

BOOST_AUTO_TEST_CASE(WaterPressureIsTheHydrocarbonPressureLessPcow)
{
    // Pcow(0.5) = 1 bar, and a gas-oil capillary pressure of 1 bar.
    const CapillaryPressureSetup setup(2.0e5, 1.0e5);
    TestContext<true> context;
    context.priVars.values[2] = 0.5;
    IntensiveQuantities<true> iq;
    FixedFlash::liquidFraction = 0.4;
    iq.update(context, 0, 0);
    const auto& fs = iq.fluidState();

    // Oil and gas take the primary pressure the flash runs at.
    for (unsigned phase = 0; phase < 2; ++phase) {
        BOOST_CHECK_EQUAL(fs.pressure(phase).value(), 1.0e7);
        BOOST_CHECK_EQUAL(fs.pressure(phase).derivative(0), 1.0);
        BOOST_CHECK_EQUAL(fs.pressure(phase).derivative(2), 0.0);
    }

    // The water pressure is that less Pcow(Sw), which falls with the water.
    BOOST_CHECK_CLOSE(fs.pressure(2).value(), 1.0e7 - 1.0e5, 1e-12);
    BOOST_CHECK_EQUAL(fs.pressure(2).derivative(0), 1.0);
    BOOST_CHECK_CLOSE(fs.pressure(2).derivative(2), 2.0e5, 1e-12);

    // The water density is taken at the water pressure.
    BOOST_CHECK_CLOSE(fs.density(2).value(), 1000.0 * (1.0 - 1.0e-4), 1e-12);
    BOOST_CHECK_CLOSE(fs.density(2).derivative(2), 1000.0 * 1.0e-9 * 2.0e5, 1e-10);
}

BOOST_AUTO_TEST_CASE(PureWaterTakesThePrimaryPressure)
{
    // At Sw = 1 the curve has no capillary pressure left, apart from the
    // hydrocarbon floor's share of the pore space.
    const CapillaryPressureSetup setup(2.0e5, 0.0);
    TestContext<true> context;
    IntensiveQuantities<true> iq;
    iq.update(context, 0, 0);
    BOOST_CHECK_CLOSE(iq.fluidState().pressure(2).value(), 1.0e7, 1e-6);
    BOOST_CHECK_CLOSE(iq.fluidState().density(2).value(), 1000.0, 1e-6);
}

BOOST_AUTO_TEST_CASE(WithoutWaterOilAndGasShareThePrimaryPressure)
{
    const CapillaryPressureSetup setup(2.0e5, 1.0e5);
    TestContext<false> context;
    IntensiveQuantities<false> iq;
    FixedFlash::liquidFraction = 0.4;
    iq.update(context, 0, 0);
    for (unsigned phase = 0; phase < 2; ++phase) {
        BOOST_CHECK_EQUAL(iq.fluidState().pressure(phase).value(), 1.0e7);
    }
}
