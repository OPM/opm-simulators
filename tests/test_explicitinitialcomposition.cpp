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

#include "config.h"

#define BOOST_TEST_MODULE ExplicitInitialComposition
#include <boost/test/unit_test.hpp>

#include <opm/simulators/flow/ExplicitInitialComposition.hpp>

#include <array>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace
{

using Composition = std::array<double, 3>;

void
checkNormalized(Composition input, const Composition& expected, const double expectedDeviation)
{
    const double deviation = Opm::normalizeExplicitComposition(input);
    BOOST_CHECK_SMALL(deviation - expectedDeviation, 1.0e-12);
    for (std::size_t comp = 0; comp < input.size(); ++comp) {
        BOOST_CHECK_SMALL(input[comp] - expected[comp], 1.0e-12);
    }
    BOOST_CHECK_SMALL(input[0] + input[1] + input[2] - 1.0, 1.0e-12);
}

bool
sumIs115(const std::invalid_argument& error)
{
    return std::string_view(error.what()).find("sum to 1.15,") != std::string_view::npos;
}

} // namespace

BOOST_AUTO_TEST_CASE(AUnitSumIsKept)
{
    checkNormalized({0.32, 0.60, 0.08}, {0.32, 0.60, 0.08}, 0.0);
    checkNormalized({0.5, 0.5, 0.0}, {0.5, 0.5, 0.0}, 0.0);
}

BOOST_AUTO_TEST_CASE(SumsWithinTenPercentAreNormalized)
{
    // Every component is scaled; the excess does not go to the last one.
    checkNormalized({0.35, 0.60, 0.08}, {0.35 / 1.03, 0.60 / 1.03, 0.08 / 1.03}, 0.03);
    checkNormalized({0.30, 0.55, 0.07}, {0.30 / 0.92, 0.55 / 0.92, 0.07 / 0.92}, 0.08);

    // Both bounds are included despite binary roundoff in the sum.
    checkNormalized({0.352, 0.66, 0.088}, {0.32, 0.60, 0.08}, 0.1);
    checkNormalized({0.288, 0.54, 0.072}, {0.32, 0.60, 0.08}, 0.1);
}

BOOST_AUTO_TEST_CASE(RoundedInputIsNormalizedWithoutADeviation)
{
    checkNormalized({0.3333333, 0.3333333, 0.3333333}, {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0}, 0.0);

    Composition rounded {double {0.32f}, double {0.60f}, double {0.08f}};
    BOOST_CHECK_EQUAL(Opm::normalizeExplicitComposition(rounded), 0.0);
    BOOST_CHECK_SMALL(rounded[0] + rounded[1] + rounded[2] - 1.0, 1.0e-15);
}

BOOST_AUTO_TEST_CASE(SumsBeyondTenPercentAreRejected)
{
    for (Composition input : {Composition {0.352, 0.66, 0.0881},
                              Composition {0.288, 0.54, 0.0719},
                              Composition {0.0, 0.0, 0.0}}) {
        BOOST_CHECK_THROW(Opm::normalizeExplicitComposition(input), std::invalid_argument);
    }
    BOOST_CHECK_THROW(Opm::normalizeExplicitComposition({}), std::invalid_argument);

    Composition excess {0.35, 0.60, 0.20};
    BOOST_CHECK_EXCEPTION(
        Opm::normalizeExplicitComposition(excess), std::invalid_argument, sumIs115);
}

BOOST_AUTO_TEST_CASE(InvalidMoleFractionsAreRejected)
{
    for (const double invalid : {-0.01,
                                 std::numeric_limits<double>::infinity(),
                                 -std::numeric_limits<double>::infinity(),
                                 std::numeric_limits<double>::quiet_NaN()}) {
        Composition input {invalid, 0.61, 0.40};
        BOOST_CHECK_THROW(Opm::normalizeExplicitComposition(input), std::invalid_argument);
    }

    // Finite mole fractions must also be rejected if their sum overflows.
    const double largest = std::numeric_limits<double>::max();
    Composition overflow {largest, largest, 0.0};
    BOOST_CHECK_THROW(Opm::normalizeExplicitComposition(overflow), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(AnyNumberOfComponents)
{
    std::vector<double> single {1.05};
    BOOST_CHECK_SMALL(Opm::normalizeExplicitComposition(single) - 0.05, 1.0e-12);
    BOOST_CHECK_EQUAL(single[0], 1.0);

    std::vector<double> seven(7, 0.15);
    BOOST_CHECK_SMALL(Opm::normalizeExplicitComposition(seven) - 0.05, 1.0e-12);
    for (const double fraction : seven) {
        BOOST_CHECK_SMALL(fraction - 1.0 / 7.0, 1.0e-12);
    }
}
