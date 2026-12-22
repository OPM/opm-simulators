/*
  Copyright 2026 Equinor ASA.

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

#define BOOST_TEST_MODULE LocalLinearResidualCorrectionTest
#include <boost/test/unit_test.hpp>

#include <opm/simulators/flow/LocalLinearResidualCorrection.hpp>

#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>
#include <dune/istl/bcrsmatrix.hh>
#include <dune/istl/bvector.hh>

#include <algorithm>
#include <cmath>

namespace {

using Vector = Dune::BlockVector<Dune::FieldVector<double, 1>>;
using Matrix = Dune::BCRSMatrix<Dune::FieldMatrix<double, 1, 1>>;

// Tridiagonal (-1, 4, -1): one Jacobi sweep is a weak but convergent solve.
Matrix tridiagonal(const int n)
{
    Matrix A(n, n, 3 * n, Matrix::row_wise);
    for (auto row = A.createbegin(); row != A.createend(); ++row) {
        const int i = row.index();
        for (int j = std::max(0, i - 1); j <= std::min(n - 1, i + 1); ++j) {
            row.insert(j);
        }
    }
    for (int i = 0; i < n; ++i) {
        A[i][i] = 4.0;
        if (i > 0) {
            A[i][i - 1] = -1.0;
        }
        if (i < n - 1) {
            A[i][i + 1] = -1.0;
        }
    }
    return A;
}

double maxAbs(const Vector& v)
{
    double m = 0.0;
    for (const auto& b : v) {
        m = std::max(m, std::abs(b[0]));
    }
    return m;
}

struct Fixture
{
    Matrix A = tridiagonal(20);
    Vector b0 = Vector(20);
    Vector x = Vector(20);
    int solves = 0;

    Fixture()
    {
        b0 = 0.0;
        b0[7] = 10.0;  // a large residual in a single cell
        x = 0.0;
    }

    auto applyOperator()
    {
        return [this](const Vector& in, Vector& out) { A.mv(in, out); return true; };
    }

    auto jacobi()
    {
        return [this](const Vector& r, Vector& dx) {
            ++solves;
            for (std::size_t i = 0; i < r.size(); ++i) {
                dx[i] = r[i] / A[i][i];
            }
            return true;
        };
    }

    double residual() const
    {
        Vector r(b0);
        A.mmv(x, r);
        return maxAbs(r);
    }
};

} // namespace

BOOST_AUTO_TEST_CASE(CorrectsUntilReduced)
{
    Fixture f;
    const auto result = Opm::correctLocalLinearResidual(f.x, f.b0, 0.3, 10, 1e-6, f.applyOperator(),
                                                        f.jacobi(), maxAbs);
    BOOST_CHECK_EQUAL(result.history.front(), 10.0);
    BOOST_CHECK_LE(result.history.back(), 3.0);
    BOOST_CHECK_GT(result.corrections, 0);
    BOOST_CHECK_EQUAL(f.solves, result.corrections);
    BOOST_CHECK_EQUAL(result.history.size(), static_cast<std::size_t>(result.corrections) + 2);
    BOOST_CHECK_CLOSE(result.history.back(), f.residual(), 1e-12);
    // The residual is only checked until the target is reached.
    for (std::size_t k = 1; k + 1 < result.history.size(); ++k) {
        BOOST_CHECK_GT(result.history[k], 3.0);
    }
}

BOOST_AUTO_TEST_CASE(DisabledDoesNothing)
{
    for (const double reduction : {0.0, -0.5}) {
        Fixture f;
        const auto result = Opm::correctLocalLinearResidual(f.x, f.b0, reduction, 3, 1e-6,
                                                            f.applyOperator(), f.jacobi(), maxAbs);
        BOOST_CHECK(result.history.empty());
        BOOST_CHECK_EQUAL(result.corrections, 0);
        BOOST_CHECK_EQUAL(f.solves, 0);
        BOOST_CHECK_EQUAL(maxAbs(f.x), 0.0);
    }
}

BOOST_AUTO_TEST_CASE(CapsCorrections)
{
    for (const int cap : {0, -1, 1}) {
        Fixture f;
        const auto result = Opm::correctLocalLinearResidual(f.x, f.b0, 1e-6, cap, 1e-12,
                                                            f.applyOperator(), f.jacobi(), maxAbs);
        const int expected = std::max(cap, 0);
        BOOST_CHECK_EQUAL(result.corrections, expected);
        BOOST_CHECK_EQUAL(f.solves, expected);
        BOOST_CHECK_EQUAL(result.history.size(), static_cast<std::size_t>(expected) + 2);
    }
}

BOOST_AUTO_TEST_CASE(WithinToleranceDoesNothing)
{
    Fixture f;
    const auto result = Opm::correctLocalLinearResidual(f.x, f.b0, 0.3, 3, 20.0, f.applyOperator(),
                                                        f.jacobi(), maxAbs);
    BOOST_CHECK(result.history.empty());
    BOOST_CHECK_EQUAL(f.solves, 0);
}

BOOST_AUTO_TEST_CASE(FailedSolveKeepsSolution)
{
    Fixture f;
    f.x[7] = 1.0;
    int calls = 0;
    const auto failing = [&calls](const Vector&, Vector& dx) { ++calls; dx = 1.0; return false; };
    const auto result = Opm::correctLocalLinearResidual(f.x, f.b0, 0.3, 3, 1e-6, f.applyOperator(),
                                                        failing, maxAbs);
    BOOST_CHECK_EQUAL(calls, 1);
    BOOST_CHECK_EQUAL(result.corrections, 0);
    BOOST_CHECK_EQUAL(f.x[7], 1.0);
    BOOST_CHECK_EQUAL(f.x[6], 0.0);
}

BOOST_AUTO_TEST_CASE(NoOperatorKeepsSolution)
{
    Fixture f;
    const auto noOperator = [](const Vector&, Vector&) { return false; };
    const auto result = Opm::correctLocalLinearResidual(f.x, f.b0, 0.3, 3, 1e-6, noOperator,
                                                        f.jacobi(), maxAbs);
    BOOST_CHECK_EQUAL(result.history.size(), 1u);
    BOOST_CHECK_EQUAL(f.solves, 0);
    BOOST_CHECK_EQUAL(maxAbs(f.x), 0.0);
}
