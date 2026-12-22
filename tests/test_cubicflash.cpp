// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 NORCE Research AS

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 2 of the License, or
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
 * \brief Tests of the cubic p-h flash of the generic p-h model (Opm::CubicFlash) with two components (C1 and nC10) and with three
 *        (C1, CO2 and nC10), oil and gas.
 *
 * The AD variables of the flash are slot 0 = pressure, slot 1 = molar enthalpy, slots 2.. = overall mole fractions of the first N - 1 components.
 */
#include "config.h"

#define BOOST_TEST_MODULE CubicFlash
#include <boost/mpl/list.hpp>
#include <boost/test/unit_test.hpp>

#include <opm/common/Exceptions.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/C10.hpp>
#include <opm/material/components/SimpleCO2.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/models/ph/cubicflash.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <type_traits>

using Scalar = double;

namespace {

template <class FluidSystem, class Component>
void registerComponent()
{
    using Param = typename FluidSystem::ComponentParam;
    FluidSystem::addComponent(Param{Component::name(), Component::molarMass(), Component::criticalTemperature(),
                                    Component::criticalPressure(), Component::criticalVolume(), Component::acentricFactor()});
}

//! the fluid, the flash and the test points of N components
template <int N>
struct Fluid;

template <>
struct Fluid<2>
{
    using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 2, false>;
    static void setup()
    {
        registerComponent<FluidSystem, Opm::C1<Scalar>>();
        registerComponent<FluidSystem, Opm::C10<Scalar>>();
        Opm::CubicFlash<Scalar, FluidSystem>::setHeatCapacities({Opm::C1<Scalar>::idealGasHeatCapacityPolynomial(),
                                                                 Opm::C10<Scalar>::idealGasHeatCapacityPolynomial()});
    }
    // z, T, expected region (0 liquid, 1 two phases, 2 gas) at 50 bar
    static constexpr std::array<std::array<Scalar, 2>, 3> z = {{{0.5, 0.5}, {0.9, 0.1}, {0.1, 0.9}}};
    static constexpr std::array<Scalar, 3> T = {300.0, 540.0, 280.0};
    static constexpr std::array<int, 3> region = {1, 2, 0};
};

template <>
struct Fluid<3>
{
    using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 3, false>;
    static void setup()
    {
        registerComponent<FluidSystem, Opm::C1<Scalar>>();
        registerComponent<FluidSystem, Opm::SimpleCO2<Scalar>>();
        registerComponent<FluidSystem, Opm::C10<Scalar>>();
        Opm::CubicFlash<Scalar, FluidSystem>::setHeatCapacities({Opm::C1<Scalar>::idealGasHeatCapacityPolynomial(),
                                                                 Opm::SimpleCO2<Scalar>::idealGasHeatCapacityPolynomial(),
                                                                 Opm::C10<Scalar>::idealGasHeatCapacityPolynomial()});
    }
    static constexpr std::array<std::array<Scalar, 3>, 3> z = {{{0.4, 0.2, 0.4}, {0.6, 0.35, 0.05}, {0.05, 0.05, 0.9}}};
    static constexpr std::array<Scalar, 3> T = {300.0, 540.0, 280.0};
    static constexpr std::array<int, 3> region = {1, 2, 0};
};

constexpr Scalar p0 = 50e5;

template <int N>
struct Context
{
    using FluidSystem = typename Fluid<N>::FluidSystem;
    using Flash = Opm::CubicFlash<Scalar, FluidSystem>;
    using Eval = Opm::DenseAd::Evaluation<Scalar, N + 1>;
    using Sw = std::array<Scalar, N - 1>;
    using SwEval = std::array<Eval, N - 1>;

    struct Point
    {
        Scalar p, T;
        std::array<Scalar, N> z;
        int expectedRegion;
        Sw s() const { Sw r{}; for (int k = 0; k < N - 1; ++k) { r[k] = z[k]; } return r; }
    };

    static std::array<Point, 3> points()
    {
        std::array<Point, 3> r{};
        for (int i = 0; i < 3; ++i) {
            r[i] = Point{p0, Fluid<N>::T[i], Fluid<N>::z[i], Fluid<N>::region[i]};
        }
        return r;
    }

    static Scalar enthalpyOf(const Point& pt)
    {
        Scalar h;
        Sw s;
        int meaning;
        Flash::initialVariables(pt.p, pt.T, pt.z, h, s, meaning);
        return h;
    }

    static typename Flash::template State<Eval> solveAt(const Point& pt, const Scalar h)
    {
        SwEval s{};
        for (int k = 0; k < N - 1; ++k) {
            s[k] = Eval::createVariable(pt.z[k], 2 + k);
        }
        return Flash::solve(Eval::createVariable(pt.p, 0), Eval::createVariable(h, 1), s);
    }

    static typename Flash::template State<Eval> solveValues(const Scalar p, const Scalar h, const Sw& sv, const typename Flash::Hint* hint = nullptr)
    {
        SwEval s{};
        for (int k = 0; k < N - 1; ++k) {
            s[k] = Eval::createConstant(sv[k]);
        }
        return Flash::solve(Eval::createConstant(p), Eval::createConstant(h), s, 0, hint);
    }

    static typename Flash::Fractions fractions(const Sw& s)
    {
        typename Flash::Fractions z{};
        Scalar sum = 0.0;
        for (int k = 0; k < N - 1; ++k) { z[k] = s[k]; sum += s[k]; }
        z[N - 1] = 1.0 - sum;
        return z;
    }
};

struct Setup
{
    Setup()
    {
        Fluid<2>::setup();
        Fluid<3>::setup();
    }
};

} // namespace

BOOST_GLOBAL_FIXTURE(Setup);

using Components = boost::mpl::list<std::integral_constant<int, 2>, std::integral_constant<int, 3>>;

BOOST_AUTO_TEST_CASE_TEMPLATE(RoundTripAndConsistency, NC, Components)
{
    constexpr int N = NC::value;
    using C = Context<N>;
    using FluidSystem = typename C::FluidSystem;
    for (const auto& pt : C::points()) {
        const Scalar h = C::enthalpyOf(pt);
        const auto st = C::solveAt(pt, h);
        BOOST_CHECK_EQUAL(st.regionId(), pt.expectedRegion);
        BOOST_CHECK_SMALL(Opm::getValue(st.temperature()) - pt.T, 1e-5);

        const unsigned oil = FluidSystem::oilPhaseIdx, gas = FluidSystem::gasPhaseIdx;
        BOOST_CHECK_SMALL(Opm::getValue(st.saturation(oil) + st.saturation(gas)) - 1.0, 1e-12);

        // the molar amounts of the phases give back the overall composition and the molar enthalpy
        Scalar nTotal = 0.0, energy = 0.0;
        std::array<Scalar, N> nComponent{};
        for (const unsigned phaseIdx : {oil, gas}) {
            const Scalar n = Opm::getValue(st.saturation(phaseIdx) * st.basisDensity(phaseIdx));
            const Scalar molarMass = Opm::getValue(st.density(phaseIdx) / st.basisDensity(phaseIdx));
            nTotal += n;
            energy += n * Opm::getValue(st.enthalpy(phaseIdx)) * molarMass;
            Scalar massSum = 0.0, moleSum = 0.0;
            for (int k = 0; k < N; ++k) {
                nComponent[k] += n * Opm::getValue(st.basisFraction(phaseIdx, k));
                massSum += Opm::getValue(st.massFraction(phaseIdx, k));
                moleSum += Opm::getValue(st.basisFraction(phaseIdx, k));
            }
            BOOST_CHECK_SMALL(massSum - 1.0, 1e-12);
            BOOST_CHECK_SMALL(moleSum - 1.0, 1e-9);
        }
        for (int k = 0; k < N; ++k) {
            BOOST_CHECK_SMALL(nComponent[k] / nTotal - pt.z[k], 1e-7);
        }
        BOOST_CHECK_SMALL((energy / nTotal - h) / (1.0 + std::abs(h)), 1e-7);
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(DerivativesAgreeWithFiniteDifferences, NC, Components)
{
    constexpr int N = NC::value;
    using C = Context<N>;
    using FluidSystem = typename C::FluidSystem;
    for (const auto& pt : C::points()) {
        const Scalar h = C::enthalpyOf(pt);
        const auto st = C::solveAt(pt, h);
        const unsigned oil = FluidSystem::oilPhaseIdx, gas = FluidSystem::gasPhaseIdx;

        const auto quantities = [&](const auto& s) {
            return std::array<typename C::Eval, 6>{s.temperature(), s.saturation(oil), s.density(oil), s.density(gas),
                                                   s.basisDensity(gas), s.enthalpy(gas)};
        };
        const auto analytic = quantities(st);
        const std::array<const char*, 6> names = {"T", "So", "rho_oil", "rho_gas", "n_gas", "h_gas"};

        for (int v = 0; v < N + 1; ++v) {
            const Scalar step = v == 0 ? 1e-4 * pt.p : (v == 1 ? 20.0 : 1e-5);
            std::array<Scalar, N + 1> up{}, down{};
            up[0] = down[0] = pt.p;
            up[1] = down[1] = h;
            for (int k = 0; k < N - 1; ++k) { up[2 + k] = down[2 + k] = pt.z[k]; }
            up[v] += step;
            down[v] -= step;
            const auto at = [&](const std::array<Scalar, N + 1>& x) {
                typename C::Sw sv{};
                for (int k = 0; k < N - 1; ++k) { sv[k] = x[2 + k]; }
                return quantities(C::solveValues(x[0], x[1], sv));
            };
            const auto a = at(up);
            const auto b = at(down);
            for (std::size_t q = 0; q < analytic.size(); ++q) {
                const Scalar fd = (a[q].value() - b[q].value()) / (2.0 * step);
                const Scalar an = analytic[q].derivative(v);
                const Scalar tolerance = 2e-3 * std::max(std::abs(fd), std::abs(an)) + 1e-9 * std::abs(analytic[q].value()) / step;
                BOOST_CHECK_MESSAGE(std::abs(an - fd) <= tolerance,
                                    "N = " << N << ", point T = " << pt.T << ", " << names[q] << " d/dvariable " << v
                                           << ": analytic " << an << ", finite difference " << fd);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(UpdateLimiter, NC, Components)
{
    constexpr int N = NC::value;
    using C = Context<N>;
    using Flash = typename C::Flash;
    const auto twoPhase = C::points()[0];
    const Scalar h = C::enthalpyOf(twoPhase);
    const auto s0 = twoPhase.s();

    // a modest update inside the region is not changed
    {
        Scalar p = twoPhase.p * 1.01, hNew = h + 50.0;
        auto s = s0;
        for (auto& x : s) { x += 0.01; }
        const auto sWanted = s;
        int meaning = 0;
        Flash::limitUpdate(twoPhase.p, h, s0, twoPhase.expectedRegion, p, hNew, s, meaning);
        BOOST_CHECK_CLOSE(p, twoPhase.p * 1.01, 1e-9);
        BOOST_CHECK_CLOSE(hNew, h + 50.0, 1e-9);
        for (int k = 0; k < N - 1; ++k) {
            BOOST_CHECK_CLOSE(s[k], sWanted[k], 1e-9);
        }
    }

    // an update that goes far into the vapour region lands just beyond the phase boundary, and the state exists there
    {
        Scalar p = twoPhase.p, hNew = h + 1.0e5;
        auto s = s0;
        int meaning = 0;
        Flash::limitUpdate(twoPhase.p, h, s0, twoPhase.expectedRegion, p, hNew, s, meaning);
        BOOST_CHECK(std::abs(hNew - h) <= Flash::maxEnthalpyStep(twoPhase.p) * (1.0 + 1e-12));
        BOOST_CHECK(hNew > h);
        BOOST_CHECK_NO_THROW(C::solveValues(p, hNew, s));
    }

    // a huge change of the pressure and the composition is limited: every fraction by 0.2 at most, and the last component stays positive
    {
        Scalar p = 10.0 * twoPhase.p, hNew = h;
        typename C::Sw s{};
        for (auto& x : s) { x = 5.0; }
        int meaning = 0;
        Flash::limitUpdate(twoPhase.p, h, s0, twoPhase.expectedRegion, p, hNew, s, meaning);
        BOOST_CHECK(p <= 1.2 * twoPhase.p * (1.0 + 1e-12));
        Scalar sum = 0.0;
        for (int k = 0; k < N - 1; ++k) {
            BOOST_CHECK(s[k] <= s0[k] + 0.2 + 1e-12);
            BOOST_CHECK(s[k] > 0.0);
            sum += s[k];
        }
        BOOST_CHECK(sum < 1.0);
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(UpdateLimiterWithAndWithoutTheRegionOfTheOldState, NC, Components)
{
    constexpr int N = NC::value;
    using C = Context<N>;
    using Flash = typename C::Flash;
    const auto twoPhase = C::points()[0];
    const Scalar h = C::enthalpyOf(twoPhase);
    const auto s0 = twoPhase.s();
    for (const Scalar dh : {50.0, 1.0e5, -1.0e5}) {
        Scalar p1 = twoPhase.p, h1 = h + dh, p2 = p1, h2 = h1;
        auto s1 = s0, s2 = s0;
        int known = 0, unknown = 0;
        Flash::limitUpdate(twoPhase.p, h, s0, twoPhase.expectedRegion, p1, h1, s1, known);
        Flash::limitUpdate(twoPhase.p, h, s0, -1, p2, h2, s2, unknown);
        BOOST_CHECK_SMALL(h1 - h2, 1e-9 * (1.0 + std::abs(h1)));
        BOOST_CHECK_EQUAL(known, unknown);
        // the region that the limiter returns is that of the state it lands on
        BOOST_CHECK_EQUAL(known, C::solveValues(p1, h1, s1).regionId());
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(UpdateLimiterReturnsTheHintOfTheStateItLandsOn, NC, Components)
{
    constexpr int N = NC::value;
    using C = Context<N>;
    using Flash = typename C::Flash;
    const auto twoPhase = C::points()[0];
    const Scalar h = C::enthalpyOf(twoPhase);
    const auto s0 = twoPhase.s();
    for (const Scalar dh : {50.0, 1.0e5, -1.0e5}) {
        Scalar p1 = twoPhase.p, h1 = h + dh;
        auto s1 = s0;
        int meaning = 0;
        typename Flash::Hint resultHint;
        Flash::limitUpdate(twoPhase.p, h, s0, twoPhase.expectedRegion, p1, h1, s1, meaning, nullptr, &resultHint);
        const auto direct = C::solveValues(p1, h1, s1);
        BOOST_REQUIRE(resultHint.valid);
        BOOST_CHECK_SMALL(resultHint.temperature - Opm::getValue(direct.temperature()), 1e-6);
        BOOST_CHECK_EQUAL(resultHint.hasSplit, direct.hint().hasSplit);
        if (resultHint.hasSplit) {
            BOOST_CHECK_SMALL(resultHint.L - direct.hint().L, 1e-8);
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(StartingValuesFromTheHintDoNotChangeTheResult, NC, Components)
{
    constexpr int N = NC::value;
    using C = Context<N>;
    using Flash = typename C::Flash;
    using FluidSystem = typename C::FluidSystem;
    for (const auto& pt : C::points()) {
        const Scalar h = C::enthalpyOf(pt);
        const auto cold = C::solveAt(pt, h);

        // the hint of a neighbouring state (a Newton iterate), of the state itself, and a hint that is far off
        auto sn = pt.s();
        for (auto& x : sn) { x += 0.005; }
        const auto neighbour = C::solveValues(pt.p * 1.02, h + 200.0, sn);
        typename Flash::Hint farOff;
        farOff.valid = true;
        farOff.temperature = 590.0;
        farOff.hasSplit = true;
        for (int k = 0; k < N; ++k) {
            farOff.K[k] = k == 0 ? 50.0 : 1e-6;
        }
        farOff.L = 0.01;
        const std::array<typename Flash::Hint, 3> hints = {neighbour.hint(), cold.hint(), farOff};
        for (const auto& hint : hints) {
            typename C::SwEval s{};
            for (int k = 0; k < N - 1; ++k) { s[k] = C::Eval::createVariable(pt.z[k], 2 + k); }
            const auto st = Flash::solve(C::Eval::createVariable(pt.p, 0), C::Eval::createVariable(h, 1), s, 0, &hint);
            BOOST_CHECK_EQUAL(st.regionId(), cold.regionId());
            BOOST_CHECK_SMALL(Opm::getValue(st.temperature()) - Opm::getValue(cold.temperature()), 1e-6);
            for (int v = 0; v < N + 1; ++v) {
                BOOST_CHECK_SMALL(st.temperature().derivative(v) - cold.temperature().derivative(v),
                                  1e-6 * (1.0 + std::abs(cold.temperature().derivative(v))));
                BOOST_CHECK_SMALL(st.saturation(FluidSystem::oilPhaseIdx).derivative(v) - cold.saturation(FluidSystem::oilPhaseIdx).derivative(v),
                                  1e-5 * (1.0 + std::abs(cold.saturation(FluidSystem::oilPhaseIdx).derivative(v))));
            }
        }
    }
}

BOOST_AUTO_TEST_CASE_TEMPLATE(ProbeAgreesWithSolve, NC, Components)
{
    constexpr int N = NC::value;
    using C = Context<N>;
    using Flash = typename C::Flash;
    for (const auto& pt : C::points()) {
        const Scalar h = C::enthalpyOf(pt);
        const auto full = C::solveValues(pt.p, h, pt.s());
        const auto probed = Flash::probe(pt.p, h, pt.z);
        BOOST_REQUIRE(probed.has_value());
        BOOST_CHECK_EQUAL(probed->region, full.regionId());
        BOOST_CHECK(probed->hint.valid);
        BOOST_CHECK_SMALL(probed->hint.temperature - full.hint().temperature, 1e-5);
        BOOST_CHECK_EQUAL(probed->hint.hasSplit, full.hint().hasSplit);
        if (full.hint().hasSplit) {
            BOOST_CHECK_SMALL(probed->hint.L - full.hint().L, 1e-6);
        }
        // from the hint of a neighbouring state the same
        auto sn = pt.s();
        for (auto& x : sn) { x += 0.005; }
        const auto neighbour = C::solveValues(pt.p * 1.02, h + 200.0, sn);
        const auto again = Flash::probe(pt.p, h, pt.z, &neighbour.hint());
        BOOST_REQUIRE(again.has_value());
        BOOST_CHECK_EQUAL(again->region, full.regionId());
        BOOST_CHECK_SMALL(again->hint.temperature - full.hint().temperature, 1e-5);
    }
    // no solution where the enthalpy is not attained
    BOOST_CHECK(!Flash::probe(C::points()[0].p, 1.0e7, C::points()[0].z).has_value());
}

BOOST_AUTO_TEST_CASE_TEMPLATE(NoSolutionThrows, NC, Components)
{
    constexpr int N = NC::value;
    using C = Context<N>;
    const auto pt = C::points()[0];
    // an enthalpy far above what the temperature interval of the cp tables gives
    BOOST_CHECK_THROW(C::solveValues(pt.p, 1.0e7, pt.s()), Opm::NumericalProblem);
}

BOOST_AUTO_TEST_CASE(InitialVariablesChecksTheComposition)
{
    using C = Context<3>;
    Scalar h;
    C::Sw s;
    int meaning;
    BOOST_CHECK_THROW(C::Flash::initialVariables(p0, 300.0, std::array<Scalar, 3>{0.5, 0.2, 0.2}, h, s, meaning), std::invalid_argument);
    BOOST_CHECK_THROW(C::Flash::initialVariables(p0, 300.0, std::array<Scalar, 3>{1.2, -0.2, 0.0}, h, s, meaning), std::invalid_argument);
    BOOST_CHECK_NO_THROW(C::Flash::initialVariables(p0, 300.0, std::array<Scalar, 3>{0.5, 0.2, 0.3}, h, s, meaning));
    BOOST_CHECK_CLOSE(s[0], 0.5, 1e-9);
    BOOST_CHECK_CLOSE(s[1], 0.2, 1e-9);
}

// A pure component is a valid initial state (ZMF = 1 for one component): the PT flash fails for exact zeros (all equilibrium
// ratios are one), so the initial state and the solve keep every component at the floor of the Newton update.
BOOST_AUTO_TEST_CASE(PureDecaneInitialState)
{
    using C = Context<2>;
    const C::Point pt{1.0e5, 300.0, {0.0, 1.0}, 0};
    const auto h = C::enthalpyOf(pt);
    const auto state = C::solveAt(pt, h);
    BOOST_CHECK_SMALL(state.temperature().value() - pt.T, 1e-5);
}

BOOST_AUTO_TEST_CASE(PureMethaneInitialState)
{
    using C = Context<2>;
    const C::Point pt{1.0e5, 300.0, {1.0, 0.0}, 0};
    const auto h = C::enthalpyOf(pt);
    const auto state = C::solveAt(pt, h);
    BOOST_CHECK_SMALL(state.temperature().value() - pt.T, 1e-5);
}

namespace {

// the part of the intensive quantities of a cell that componentPartialEnthalpy reads
template <class Eval, int N>
struct CellQuantities
{
    struct FluidState
    {
        Eval T, p;
        const Eval& temperature(unsigned) const { return T; }
        const Eval& pressure(unsigned) const { return p; }
    };
    FluidState fs;
    std::array<std::array<Eval, N>, 2> x;
    std::array<bool, 2> present;
    const FluidState& fluidState() const { return fs; }
    const Eval& basisFraction(unsigned phaseIdx, unsigned compIdx) const { return x[phaseIdx][compIdx]; }
    bool phaseIsPresent(unsigned phaseIdx) const { return present[phaseIdx]; }
};

} // namespace

// The enthalpy that a component takes with it from a phase: the mass fractions of the phase weight the partial specific
// enthalpies to the specific enthalpy of the phase (the enthalpy of a phase is homogeneous of degree one in the mole numbers),
// in the two-phase state and on the stable root of each single-phase state.
BOOST_AUTO_TEST_CASE_TEMPLATE(ComponentPartialEnthalpiesAddUpToThePhaseEnthalpy, NC, Components)
{
    constexpr int N = NC::value;
    using C = Context<N>;
    using FluidSystem = typename C::FluidSystem;
    for (const auto& pt : C::points()) {
        const Scalar h = C::enthalpyOf(pt);
        const auto st = C::solveAt(pt, h);

        CellQuantities<typename C::Eval, N> iq;
        iq.fs.T = st.temperature();
        iq.fs.p = typename C::Eval(pt.p);
        for (unsigned phaseIdx = 0; phaseIdx < 2; ++phaseIdx) {
            iq.present[phaseIdx] = Opm::getValue(st.saturation(phaseIdx)) > 0.0;
            for (int c = 0; c < N; ++c) {
                iq.x[phaseIdx][c] = st.basisFraction(phaseIdx, c);
            }
        }
        for (unsigned phaseIdx = 0; phaseIdx < 2; ++phaseIdx) {
            if (!iq.present[phaseIdx]) {
                continue;
            }
            Scalar sum = 0.0;
            for (int c = 0; c < N; ++c) {
                sum += Opm::getValue(st.massFraction(phaseIdx, c)) * Opm::getValue(C::Flash::componentPartialEnthalpy(c, phaseIdx, iq));
            }
            BOOST_CHECK_CLOSE(sum, Opm::getValue(st.enthalpy(phaseIdx)), 1e-6);
        }
    }
}
