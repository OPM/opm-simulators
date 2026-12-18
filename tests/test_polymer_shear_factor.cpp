/*
  Copyright 2026, SINTEF Digital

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
 *
 * \brief Checks the derivatives of the polymer shear factors with respect to the
 *        polymer concentration, the water velocity and the face flux.
 */
#include <config.h>

#include "TestTypeTag.hpp"

#include <opm/models/blackoil/blackoilpolymermodules.hh>

#include <opm/material/densead/Evaluation.hpp>

#define BOOST_TEST_MODULE PolymerShearFactor
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <tuple>
#include <utility>
#include <vector>

namespace {

// The quantities the shear factors of a face read from a cell.
template <class Evaluation>
struct StubIntensiveQuantities
{
    struct FluidState
    {
        Evaluation sw;
        const Evaluation& saturation(unsigned) const { return sw; }
    };

    FluidState fs;
    Evaluation poro;
    Evaluation krw;
    Evaluation c;
    Evaluation viscosityCorrection;

    const FluidState& fluidState() const { return fs; }
    const Evaluation& porosity() const { return poro; }
    double Swcr() const { return 0.1; }
    unsigned pvtRegionIndex() const { return 0; }
    const Evaluation& relativePermeability(unsigned) const { return krw; }
    const Evaluation& polymerConcentration() const { return c; }
    const Evaluation& polymerViscosityCorrection() const { return viscosityCorrection; }
};

} // namespace

namespace Opm::Properties {
namespace TTag {
struct TestPolymerTypeTag
{
    using InheritsFrom = std::tuple<TestTypeTag>;
};
}

template<class TypeTag>
struct EnablePolymer<TypeTag, TTag::TestPolymerTypeTag>
{
    static constexpr bool value = true;
};

template<class TypeTag>
struct IntensiveQuantities<TypeTag, TTag::TestPolymerTypeTag>
{
    using type = StubIntensiveQuantities<GetPropType<TypeTag, Properties::Evaluation>>;
};
} // namespace Opm::Properties

namespace {

using TypeTag = Opm::Properties::TTag::TestPolymerTypeTag;
using PolymerModule = Opm::BlackOilPolymerModule<TypeTag, true>;
using PolymerExtensiveQuantities = Opm::BlackOilPolymerExtensiveQuantities<TypeTag, true>;
using IntQuants = Opm::GetPropType<TypeTag, Opm::Properties::IntensiveQuantities>;
using FluxEval = Opm::GetPropType<TypeTag, Opm::Properties::Evaluation>;
using Eval = Opm::DenseAd::Evaluation<double, 2>;

// Viscosity multiplier P(c) with P(0) = 1, and shear multiplier M(v).
constexpr std::array concentrations {0.0, 0.5, 1.0, 2.0};
constexpr std::array viscosityMultipliers {1.0, 5.0, 15.0, 40.0};
constexpr std::array velocities {1e-6, 1e-5, 1e-4, 1e-3, 1e-2};
constexpr std::array shearMultipliers {1.0, 0.9, 0.6, 0.3, 0.2};

void setPolymerParams(const bool withShrate)
{
    Opm::BlackOilPolymerParams<double> params;
    params.plyviscViscosityMultiplierTable_.emplace_back(concentrations.size(), concentrations,
                                                         viscosityMultipliers,
                                                         /*sortInputs=*/false);
    std::vector<double> logVelocities(velocities.size());
    std::ranges::transform(velocities, logVelocities.begin(),
                           [](const double v) { return std::log(v); });
    params.plyshlogShearEffectRefLogVelocity_ = {logVelocities};
    params.plyshlogShearEffectRefMultiplier_ = {{shearMultipliers.begin(), shearMultipliers.end()}};
    params.hasPlyshlog_ = true;
    params.hasShrate_ = withShrate;
    params.shrate_ = {1.0};
    PolymerModule::setParams(std::move(params));
}

Eval shearFactor(const double c, const double v0)
{
    constexpr unsigned concentrationIdx = 0;
    constexpr unsigned velocityIdx = 1;
    return PolymerModule::computeShearFactor(Eval::createVariable(c, concentrationIdx), 0u,
                                             Eval::createVariable(v0, velocityIdx));
}

double shearFactorValue(const double c, const double v0)
{
    return shearFactor(c, v0).value();
}

// Variables of a face: the water flux and the porosity, water saturation and polymer
// concentration of a cell, in derivative slots 0 to 3.
constexpr std::size_t numFaceVars = 4;
using FaceVars = std::array<double, numFaceVars>;
static_assert(FluxEval::numVars >= static_cast<int>(numFaceVars));

FluxEval faceVariable(const FaceVars& x, const unsigned idx, const bool withDerivatives)
{
    return withDerivatives ? FluxEval::createVariable(x[idx], idx)
                           : FluxEval::createConstant(x[idx]);
}

IntQuants cellQuantities(const FaceVars& x, const bool withDerivatives)
{
    IntQuants iq;
    iq.poro = faceVariable(x, 1, withDerivatives);
    iq.fs.sw = faceVariable(x, 2, withDerivatives);
    iq.krw = iq.fs.sw * iq.fs.sw;
    iq.c = faceVariable(x, 3, withDerivatives);
    iq.viscosityCorrection = 1.0 + 0.2 * iq.c;
    return iq;
}

// Water and polymer shear factors of a face. The interior cell and the flux depend on x; the
// exterior cell depends on y, which uses the same derivative slots as x and must therefore
// not contribute derivatives.
std::pair<FluxEval, FluxEval>
faceShearFactors(const FaceVars& x, const FaceVars& y, const bool upIsIn, const bool withDerivatives)
{
    FluxEval waterShearFactor;
    FluxEval polymerShearFactor;
    PolymerExtensiveQuantities::updateShearMultipliers(waterShearFactor, polymerShearFactor,
                                                       faceVariable(x, 0, withDerivatives),
                                                       cellQuantities(x, withDerivatives),
                                                       cellQuantities(y, withDerivatives),
                                                       upIsIn, /*trans=*/2.0, /*faceArea=*/4.0,
                                                       /*dist=*/2.0);
    return {waterShearFactor, polymerShearFactor};
}

} // namespace

BOOST_AUTO_TEST_CASE(DerivativesMatchFiniteDifferences)
{
    setPolymerParams(/*withShrate=*/false);
    for (const double c : {0.0, 0.3, 0.8, 1.5}) {
        for (const double v0 : {3e-6, 5e-5, 2e-4, 5e-3, 5e-2, -2e-4}) {
            const Eval z = shearFactor(c, v0);
            const double hc = 1e-6 * std::max(c, 1.0);
            const double hv = 1e-6 * std::abs(v0);
            const double dZdc =
                (shearFactorValue(c + hc, v0) - shearFactorValue(c - hc, v0)) / (2 * hc);
            const double dZdv =
                (shearFactorValue(c, v0 + hv) - shearFactorValue(c, v0 - hv)) / (2 * hv);
            BOOST_TEST_CONTEXT("c = " << c << ", v0 = " << v0) {
                BOOST_CHECK_SMALL(z.derivative(0) - dZdc, 1e-6 * std::max(std::abs(dZdc), 1.0));
                BOOST_CHECK_SMALL(z.derivative(1) - dZdv, 1e-6 * std::max(std::abs(dZdv), 1.0));
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(ConcentrationDerivativeWithoutPolymer)
{
    setPolymerParams(/*withShrate=*/false);
    // Z = 1 without polymer, but dZ/dc = P'(0) * (M(v0) - 1), with M interpolated
    // linearly in log(v).
    for (const double v0 : {2e-4, 5e-2}) {
        const Eval z = shearFactor(0.0, v0);

        // segment 2 holds v0 = 2e-4, and v0 = 5e-2 extrapolates the last segment
        const std::size_t i = v0 < velocities[3] ? 2 : 3;
        const double t = std::log(v0 / velocities[i]) / std::log(velocities[i + 1] / velocities[i]);
        const double M = shearMultipliers[i] + (shearMultipliers[i + 1] - shearMultipliers[i]) * t;
        const double dPdc = (viscosityMultipliers[1] - viscosityMultipliers[0])
                          / (concentrations[1] - concentrations[0]);

        BOOST_TEST_CONTEXT("v0 = " << v0) {
            BOOST_CHECK_CLOSE(z.value(), 1.0, 1e-12);
            BOOST_CHECK_CLOSE(z.derivative(0), dPdc * (M - 1.0), 1e-8);
            BOOST_CHECK_SMALL(z.derivative(1), 1e-12);
        }
    }
}

BOOST_AUTO_TEST_CASE(FaceShearFactorsKeepOnlyInteriorDerivatives)
{
    const FaceVars x {1e-5, 0.25, 0.6, 0.8};
    const FaceVars y {0.0, 0.2, 0.5, 0.4};
    for (const bool withShrate : {false, true}) {
        setPolymerParams(withShrate);
        for (const bool upIsIn : {true, false}) {
            const auto [waterZ, polymerZ] = faceShearFactors(x, y, upIsIn, true);
            for (unsigned k = 0; k < numFaceVars; ++k) {
                const double h = 1e-6 * x[k];
                FaceVars xPlus = x;
                FaceVars xMinus = x;
                xPlus[k] += h;
                xMinus[k] -= h;
                const auto [waterPlus, polymerPlus] = faceShearFactors(xPlus, y, upIsIn, false);
                const auto [waterMinus, polymerMinus] = faceShearFactors(xMinus, y, upIsIn, false);
                const double dWater = (waterPlus.value() - waterMinus.value()) / (2 * h);
                const double dPolymer = (polymerPlus.value() - polymerMinus.value()) / (2 * h);
                BOOST_TEST_CONTEXT("SHRATE = " << withShrate << ", upIsIn = " << upIsIn
                                   << ", variable " << k) {
                    BOOST_CHECK_SMALL(waterZ.derivative(k) - dWater,
                                      1e-6 * std::max(std::abs(dWater), 1.0));
                    BOOST_CHECK_SMALL(polymerZ.derivative(k) - dPolymer,
                                      1e-6 * std::max(std::abs(dPolymer), 1.0));
                }
            }
        }
    }
}
