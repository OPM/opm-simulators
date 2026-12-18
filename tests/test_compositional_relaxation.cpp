/*
  Copyright 2026 SINTEF Digital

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

#define BOOST_TEST_MODULE CompositionalRelaxation
#include <boost/test/unit_test.hpp>

#include <opm/simulators/flow/NonlinearSolver.hpp>

#include <vector>

namespace {

using History = std::vector<std::vector<double>>;
constexpr double tolerance = 0.2;

} // namespace

BOOST_AUTO_TEST_CASE(LastEquationOscillates)
{
    // Three components and water. The maximum decreases, but water returns
    // to its value two iterations ago and must prevent recovery.
    History history{{10.0, 4.0, 2.0, 1.0},
                    { 8.0, 2.0, 1.0, 3.0},
                    { 5.0, 1.0, 0.5, 1.0}};
    BOOST_CHECK(!Opm::detail::canIncreaseRelaxation(history, tolerance));

    history.back().back() = 1.5;
    BOOST_CHECK(Opm::detail::canIncreaseRelaxation(history, tolerance));
}

BOOST_AUTO_TEST_CASE(LargestResidualMustDecrease)
{
    // The equation with the largest residual can change between iterations.
    History history{{12.0, 1.0, 0.0}, {8.0, 2.0, 0.0}, {4.0, 9.0, 0.0}};
    BOOST_CHECK(!Opm::detail::canIncreaseRelaxation(history, tolerance));

    history.back()[1] = 8.0;
    BOOST_CHECK(!Opm::detail::canIncreaseRelaxation(history, tolerance));

    history.back()[1] = 7.0;
    BOOST_CHECK(Opm::detail::canIncreaseRelaxation(history, tolerance));
}

BOOST_AUTO_TEST_CASE(IntermediateComponentOscillates)
{
    // The fourth hydrocarbon component is beyond the first three phase
    // entries and is not the last equation either.
    const History history{{9.0, 4.0, 3.0, 2.0, 4.0},
                          {6.0, 3.0, 2.0, 4.0, 2.0},
                          {3.0, 2.0, 1.0, 2.1, 1.0}};
    BOOST_CHECK(!Opm::detail::canIncreaseRelaxation(history, tolerance));
}

BOOST_AUTO_TEST_CASE(TooEarlyToDetectOscillation)
{
    const History history{{2.0, 1.0}, {1.0, 0.5}};
    BOOST_CHECK(!Opm::detail::canIncreaseRelaxation(history, tolerance));
}
