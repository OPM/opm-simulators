/*
  Copyright Equinor ASA 2026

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
#define BOOST_TEST_MODULE OPM_test_MswCyclePeriod
#include <boost/test/unit_test.hpp>

#include <opm/simulators/wells/MSWellHelpers.hpp>

#include <vector>

using Opm::mswellhelpers::cyclePeriod;

BOOST_AUTO_TEST_CASE(ShortHistory)
{
    // A cycle of period p needs 2p + 1 values.
    BOOST_CHECK_EQUAL(cyclePeriod(std::vector<double>{}, 6, 0.05), 0);
    BOOST_CHECK_EQUAL(cyclePeriod(std::vector<double>{1.0, 2.0, 1.0, 2.0}, 6, 0.05), 0);
}

BOOST_AUTO_TEST_CASE(PeriodTwo)
{
    const std::vector<double> history{5.0, 1.0, 2.0, 1.01, 2.02};
    BOOST_CHECK_EQUAL(cyclePeriod(history, 6, 0.05), 2);
}

BOOST_AUTO_TEST_CASE(PeriodFour)
{
    // Residual measures of a stagnating inner solve of a multisegment well whose
    // Newton iterations cycle through four states.
    const std::vector<double> history{6276.0, 2582.0, 10320.0, 4307.0,
                                      6289.0, 2648.0, 10330.0, 4325.0, 6283.0};
    BOOST_CHECK_EQUAL(cyclePeriod(history, 6, 0.05), 4);
    BOOST_CHECK_EQUAL(cyclePeriod(history, 3, 0.05), 0);
    // The values repeat within 2.5%, which is within 5% but not within 2%.
    BOOST_CHECK_EQUAL(cyclePeriod(history, 6, 0.02), 0);
}

BOOST_AUTO_TEST_CASE(Converging)
{
    std::vector<double> history{1.0e6};
    for (int i = 0; i < 20; ++i) {
        history.push_back(0.3 * history.back());
    }
    BOOST_CHECK_EQUAL(cyclePeriod(history, 6, 0.05), 0);
}

BOOST_AUTO_TEST_CASE(SlowlyConverging)
{
    // Values two iterations apart differ by about 4%, within the tolerance, but the
    // history decreases steadily and is not a cycle.
    std::vector<double> history{1.0e6};
    for (int i = 0; i < 20; ++i) {
        history.push_back(0.98 * history.back());
    }
    BOOST_CHECK_EQUAL(cyclePeriod(history, 6, 0.05), 0);

    std::vector<double> increasing(history.rbegin(), history.rend());
    BOOST_CHECK_EQUAL(cyclePeriod(increasing, 6, 0.05), 0);
}

BOOST_AUTO_TEST_CASE(Stagnating)
{
    // A stagnating residual measure is left to the stagnation check, which first tries
    // to regularize the equations, so it must not be taken as a cycle (which regularizes
    // as well).
    BOOST_CHECK_EQUAL(cyclePeriod(std::vector<double>(7, 3.0), 6, 0.05), 0);
    BOOST_CHECK_EQUAL(cyclePeriod(std::vector<double>{100.0, 100.0, 102.0, 102.0, 102.0}, 6, 0.05), 0);
    // Oscillation with an amplitude within the tolerance.
    BOOST_CHECK_EQUAL(cyclePeriod(std::vector<double>{100.0, 101.0, 100.0, 101.0, 100.0, 101.0}, 6, 0.05), 0);
}
