/*
  Copyright 2026 Equinor ASA.
  Created by Artur Castiel.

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

#define BOOST_TEST_MODULE WellSolveDamping

#include <boost/test/unit_test.hpp>

#include <opm/simulators/wells/WellSolveDamping.hpp>

#include <stdexcept>

namespace {

using Damping = Opm::WellSolveDamping<double>;

constexpr double tol = 1e-10; // per cent

// The term can help at every iterate.
constexpr auto can_help = [] { return false; };

// 1 / delta for a residual norm, if the term can help.
double inverseDelta(Damping& damping, const double residual_norm)
{
    return damping.inverseDelta(residual_norm, can_help);
}

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(OnOnlyDuringASolveThatUsesIt)
{
    Damping damping;
    const auto allowed = damping.allow();
    BOOST_CHECK(!damping.active());
    {
        const auto scope = damping.startSolve(/*enable=*/false);
        BOOST_CHECK(!damping.active());
    }
    {
        const auto scope = damping.startSolve(/*enable=*/true);
        BOOST_CHECK(damping.active());
    }
    BOOST_CHECK(!damping.active());

    try {
        const auto scope = damping.startSolve(/*enable=*/true);
        throw std::runtime_error("The solve fails");
    } catch (const std::runtime_error&) {
        BOOST_CHECK(!damping.active());
    }
}

BOOST_AUTO_TEST_CASE(DeltaGrowsAsTheResidualFalls)
{
    Damping damping;
    const auto allowed = damping.allow();
    const auto scope = damping.startSolve(/*enable=*/true);

    // Delta starts at 0.1, whatever the residual is.
    BOOST_CHECK_CLOSE(inverseDelta(damping, 8.0), 1.0 / 0.1, tol);
    // Half the residual: twice the delta.
    BOOST_CHECK_CLOSE(inverseDelta(damping, 4.0), 1.0 / 0.2, tol);
    // A tenth of that: ten times the delta.
    BOOST_CHECK_CLOSE(inverseDelta(damping, 0.4), 1.0 / 2.0, tol);
    // The residual doubles: half the delta.
    BOOST_CHECK_CLOSE(inverseDelta(damping, 0.8), 1.0 / 1.0, tol);
    BOOST_CHECK(damping.active());
}

BOOST_AUTO_TEST_CASE(DeltaHasBounds)
{
    Damping damping;
    const auto allowed = damping.allow();
    const auto scope = damping.startSolve(/*enable=*/true);

    // A growing residual does not make delta smaller than its first value.
    BOOST_CHECK_CLOSE(inverseDelta(damping, 1.0), 1.0 / 0.1, tol);
    BOOST_CHECK_CLOSE(inverseDelta(damping, 5.0), 1.0 / 0.1, tol);
    // It grows from the bound, not from the value without the bound.
    BOOST_CHECK_CLOSE(inverseDelta(damping, 2.5), 1.0 / 0.2, tol);

    // The upper bound, also without a residual.
    BOOST_CHECK_CLOSE(inverseDelta(damping, 1e-20), 1e-10, tol);
    BOOST_CHECK_CLOSE(inverseDelta(damping, 0.0), 1e-10, tol);
}

BOOST_AUTO_TEST_CASE(DeltaStartsAgainAfterASwitch)
{
    Damping damping;
    const auto allowed = damping.allow();
    const auto scope = damping.startSolve(/*enable=*/true);

    BOOST_CHECK_CLOSE(inverseDelta(damping, 1.0), 1.0 / 0.1, tol);
    BOOST_CHECK_CLOSE(inverseDelta(damping, 0.1), 1.0 / 1.0, tol);

    damping.restart();
    BOOST_CHECK(damping.active());
    BOOST_CHECK_CLOSE(inverseDelta(damping, 0.01), 1.0 / 0.1, tol);
    BOOST_CHECK_CLOSE(inverseDelta(damping, 0.005), 1.0 / 0.2, tol);
}

BOOST_AUTO_TEST_CASE(GivesUpWithoutProgress)
{
    Damping damping;
    const auto allowed = damping.allow();
    {
        const auto scope = damping.startSolve(/*enable=*/true);
        inverseDelta(damping, 1.0);
        // The first ten iterations are free, even if the residual rises.
        for (int it = 2; it <= 10; ++it) {
            BOOST_CHECK_GT(inverseDelta(damping, 3.0), 0.0);
        }
        BOOST_CHECK(damping.active());
        // Then more than half of the first residual is too much.
        BOOST_CHECK_EQUAL(inverseDelta(damping, 0.51), 0.0);
        BOOST_CHECK(!damping.active());
    }
    {
        // The next solve has its own ten iterations and its own first residual.
        const auto scope = damping.startSolve(/*enable=*/true);
        BOOST_CHECK(damping.active());
        BOOST_CHECK_CLOSE(inverseDelta(damping, 4.0), 1.0 / 0.1, tol);
        for (int it = 2; it <= 10; ++it) {
            BOOST_CHECK_GT(inverseDelta(damping, 4.0), 0.0);
        }
        // Half of the first residual is enough.
        BOOST_CHECK_GT(inverseDelta(damping, 2.0), 0.0);
        BOOST_CHECK(damping.active());
    }
}

BOOST_AUTO_TEST_CASE(LeftOutWhereItCannotHelp)
{
    Damping damping;
    const auto allowed = damping.allow();
    const auto scope = damping.startSolve(/*enable=*/true);

    BOOST_CHECK_GT(inverseDelta(damping, 1.0), 0.0);
    BOOST_CHECK_EQUAL(damping.inverseDelta(0.9, [] { return true; }), 0.0);
    BOOST_CHECK(!damping.active());
}

BOOST_AUTO_TEST_CASE(RemembersDampedIterations)
{
    Damping damping;
    const auto allowed = damping.allow();
    {
        // The term is left out at the first iterate, so no iteration is damped.
        const auto scope = damping.startSolve(/*enable=*/true);
        damping.inverseDelta(1.0, [] { return true; });
        BOOST_CHECK(!damping.used());
    }
    {
        const auto scope = damping.startSolve(/*enable=*/true);
        inverseDelta(damping, 1.0);
        BOOST_CHECK(damping.used());
        damping.inverseDelta(1.0, [] { return true; });
    }
    // Also after the solve, and in the next one.
    BOOST_CHECK(damping.used());
    {
        const auto scope = damping.startSolve(/*enable=*/false);
        BOOST_CHECK(damping.used());
    }
    damping.resetUsed();
    BOOST_CHECK(!damping.used());
}

BOOST_AUTO_TEST_CASE(CanBeSuspended)
{
    Damping damping;
    const auto allowed = damping.allow();
    {
        const auto undamped = damping.suspend();
        const auto scope = damping.startSolve(/*enable=*/true);
        BOOST_CHECK(!damping.active());
    }
    const auto scope = damping.startSolve(/*enable=*/true);
    BOOST_CHECK(damping.active());
}

BOOST_AUTO_TEST_CASE(OnlyIfAFailedSolveIsRepeated)
{
    Damping damping;
    {
        const auto scope = damping.startSolve(/*enable=*/true);
        BOOST_CHECK(!damping.active());
    }

    {
        const auto allowed = damping.allow();
        const auto scope = damping.startSolve(/*enable=*/true);
        BOOST_CHECK(!damping.repeatUndamped());
        inverseDelta(damping, 1.0);
        BOOST_CHECK(damping.repeatUndamped());

        // the repeated solve is not repeated again
        const auto undamped = damping.suspend();
        BOOST_CHECK(!damping.repeatUndamped());
    }
    BOOST_CHECK(damping.used());
    BOOST_CHECK(!damping.repeatUndamped());
}
