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
 * \brief Residual metrics of the Newton convergence check that do not hide a non-finite residual.
 */
#ifndef OPM_FINITE_RESIDUAL_METRICS_HH
#define OPM_FINITE_RESIDUAL_METRICS_HH

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace Opm {

/*!
 * \brief Take a residual into the maximum norm of its equation.
 *
 * std::max(metric, std::abs(NaN)) keeps the previous finite value, so a NaN residual in one cell would pass the
 * convergence check when all other residuals are below the tolerance. A non-finite residual is therefore recorded in
 * a flag and not in the maximum.
 *
 * \param metric The maximum of the absolute weighted residuals of the equation so far; updated.
 * \param nonFinite Set to one if the residual is not finite; otherwise unchanged.
 * \param weightedResidual The weighted residual of the equation in one cell.
 */
template <class Scalar>
void accumulateResidualMetric(Scalar& metric, Scalar& nonFinite, const Scalar weightedResidual)
{
    if (std::isfinite(weightedResidual)) {
        metric = std::max(metric, std::abs(weightedResidual));
    }
    else {
        nonFinite = Scalar{1};
    }
}

/*!
 * \brief Make the metrics NaN on every rank if a residual of any rank was not finite.
 *
 * The convergence report treats a NaN metric as a NaN residual and rejects the step. The flag is the last element of
 * the vector that is reduced over the ranks with the maximum, so that all ranks reject the step.
 *
 * \param metrics The maximum norms of the equations followed by the non-finite flag (one or zero), after the
 *                reduction over the ranks; the flag is removed and the metrics are set to NaN if it was set.
 */
template <class Scalar>
void applyNonFiniteFlag(std::vector<Scalar>& metrics)
{
    const bool nonFinite = metrics.back() > Scalar{0};
    metrics.pop_back();
    if (nonFinite) {
        std::fill(metrics.begin(), metrics.end(), std::numeric_limits<Scalar>::quiet_NaN());
    }
}

} // namespace Opm

#endif // OPM_FINITE_RESIDUAL_METRICS_HH
