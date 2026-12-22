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

#ifndef OPM_LOCAL_LINEAR_RESIDUAL_CORRECTION_HPP
#define OPM_LOCAL_LINEAR_RESIDUAL_CORRECTION_HPP

#include <algorithm>
#include <vector>

namespace Opm {

/// Outcome of correctLocalLinearResidual().
template <class Scalar>
struct LocalLinearResidualCorrection
{
    /// The measure of the residual: of the right hand side, after the solve, and after each
    /// correction. Empty if nothing was checked.
    std::vector<Scalar> history;
    /// Number of corrections added to the solution.
    int corrections = 0;
};

/// \brief Correction solves for the local accuracy of the solution of a linear system.
///
/// A linear solver that stops on a global criterion (e.g. the reduction of the 2-norm of the
/// residual) can leave large residuals in a few unknowns. Given the solution x of A x = b0, this
/// measures the residual r = b0 - A x with maxScaled(r), e.g. the largest CNV-scaled entry. While
/// it is above max(reduction * maxScaled(b0), tolerance), and at most maxCorrections times,
/// solve(r, dx) computes a correction, which is added to x.
///
/// \param applyOperator  applyOperator(x, y) sets y = A x; false if the operator is not available,
///                       then x is left as it is.
/// \param solve          solve(r, dx) solves A dx = r approximately (dx is zero on entry); false if
///                       the solve failed, which ends the corrections (dx is then not used).
/// \param maxScaled      maxScaled(v): the measure of a residual v.
///
/// A non-positive reduction disables the check, and a non-positive maxCorrections only measures
/// the residual.
template <class Vector, class Scalar, class ApplyOperator, class Solve, class MaxScaled>
LocalLinearResidualCorrection<Scalar>
correctLocalLinearResidual(Vector& x,
                           const Vector& b0,
                           const Scalar reduction,
                           const int maxCorrections,
                           const Scalar tolerance,
                           ApplyOperator&& applyOperator,
                           Solve&& solve,
                           MaxScaled&& maxScaled)
{
    LocalLinearResidualCorrection<Scalar> result;
    if (!(reduction > 0)) {
        return result;
    }
    const Scalar r0 = maxScaled(b0);
    if (r0 <= tolerance) {
        return result;
    }
    const Scalar target = std::max(reduction * r0, tolerance);
    result.history.push_back(r0);

    Vector y(x.size());
    Vector dx(x.size());
    while (true) {
        if (!applyOperator(x, y)) {
            break;
        }
        Vector r(b0);
        r -= y;
        result.history.push_back(maxScaled(r));
        if (result.history.back() <= target || result.corrections >= maxCorrections) {
            break;
        }
        dx = 0.0;
        if (!solve(r, dx)) {
            break;
        }
        x += dx;
        ++result.corrections;
    }
    return result;
}

} // namespace Opm

#endif // OPM_LOCAL_LINEAR_RESIDUAL_CORRECTION_HPP
