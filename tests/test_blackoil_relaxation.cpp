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

#define BOOST_TEST_MODULE BlackOilRelaxation
#include <boost/test/unit_test.hpp>

#include <opm/simulators/flow/NonlinearSolver.hpp>

#include <vector>

namespace {

using History = std::vector<std::vector<double>>;
constexpr double tolerance = 0.2;

} // namespace

BOOST_AUTO_TEST_CASE(RecoverAfterPhaseOscillation)
{
    History history{{10.0, 1.0, 4.0},
                    { 8.0, 3.0, 2.0},
                    { 6.0, 1.0, 1.0}};

    bool oscillate = false;
    bool stagnate = false;
    Opm::detail::detectOscillations(history, 2, 3, tolerance, 1, oscillate, stagnate);
    BOOST_CHECK(oscillate);
    BOOST_CHECK(!Opm::detail::canIncreaseRelaxation(history, tolerance));

    // A plateau in the largest CNV keeps the update damped.
    history.push_back({6.0, 0.5, 0.5});
    BOOST_CHECK(!Opm::detail::canIncreaseRelaxation(history, tolerance));

    history.push_back({3.0, 0.2, 0.0});
    BOOST_CHECK(Opm::detail::canIncreaseRelaxation(history, tolerance));
}

BOOST_AUTO_TEST_CASE(AdditionalEquationCanBlockRecovery)
{
    // The three phase CNVs decrease, but an extra equation oscillates.
    History history{{10.0, 4.0, 2.0, 1.0},
                    { 8.0, 2.0, 1.0, 3.0},
                    { 5.0, 1.0, 0.5, 1.0}};

    bool oscillate = false;
    bool stagnate = false;
    Opm::detail::detectOscillations(history, 2, 3, tolerance, 1, oscillate, stagnate);
    BOOST_CHECK(!oscillate);
    BOOST_CHECK(!Opm::detail::canIncreaseRelaxation(history, tolerance));

    history.push_back({2.5, 0.5, 0.25, 0.5});
    BOOST_CHECK(Opm::detail::canIncreaseRelaxation(history, tolerance));
}
