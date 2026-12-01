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
 * \brief Checks the derivatives of the polymer shear factor with respect to the
 *        polymer concentration and the water velocity.
 */
#include <config.h>

#include "TestTypeTag.hpp"

#include <opm/material/densead/Evaluation.hpp>
#include <opm/models/blackoil/blackoilpolymermodules.hh>

#define BOOST_TEST_MODULE PolymerShearFactor
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <tuple>
#include <vector>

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
} // namespace Opm::Properties

namespace {

using PolymerModule = Opm::BlackOilPolymerModule<Opm::Properties::TTag::TestPolymerTypeTag, true>;
using Eval = Opm::DenseAd::Evaluation<double, 2>;

constexpr unsigned concentrationIdx = 0;
constexpr unsigned velocityIdx = 1;

// Viscosity multiplier P(c) with P(0) = 1, and shear multiplier M(v).
constexpr std::array concentrations {0.0, 0.5, 1.0, 2.0};
constexpr std::array viscosityMultipliers {1.0, 5.0, 15.0, 40.0};
constexpr std::array velocities {1e-6, 1e-5, 1e-4, 1e-3, 1e-2};
constexpr std::array shearMultipliers {1.0, 0.9, 0.6, 0.3, 0.2};

struct PolymerParamsFixture
{
    PolymerParamsFixture()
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
        PolymerModule::setParams(std::move(params));
    }
};

Eval shearFactor(const double c, const double v0)
{
    return PolymerModule::computeShearFactor(Eval::createVariable(c, concentrationIdx), 0u,
                                             Eval::createVariable(v0, velocityIdx));
}

double shearFactorValue(const double c, const double v0)
{
    return shearFactor(c, v0).value();
}

} // namespace

BOOST_GLOBAL_FIXTURE(PolymerParamsFixture);

BOOST_AUTO_TEST_CASE(DerivativesMatchFiniteDifferences)
{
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
                BOOST_CHECK_SMALL(z.derivative(concentrationIdx) - dZdc,
                                  1e-6 * std::max(std::abs(dZdc), 1.0));
                BOOST_CHECK_SMALL(z.derivative(velocityIdx) - dZdv,
                                  1e-6 * std::max(std::abs(dZdv), 1.0));
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(ConcentrationDerivativeWithoutPolymer)
{
    // Z = 1 without polymer, but dZ/dc = P'(0) * (M(v0) - 1), with M interpolated
    // linearly in log(v).
    const double v0 = 2e-4;
    const Eval z = shearFactor(0.0, v0);

    const double t = std::log(v0 / velocities[2]) / std::log(velocities[3] / velocities[2]);
    const double M = shearMultipliers[2] + (shearMultipliers[3] - shearMultipliers[2]) * t;
    const double dPdc = (viscosityMultipliers[1] - viscosityMultipliers[0])
                      / (concentrations[1] - concentrations[0]);

    BOOST_CHECK_CLOSE(z.value(), 1.0, 1e-12);
    BOOST_CHECK_CLOSE(z.derivative(concentrationIdx), dPdc * (M - 1.0), 1e-8);
    BOOST_CHECK_SMALL(z.derivative(velocityIdx), 1e-12);
}
