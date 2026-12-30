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

#ifndef OPM_CNV_RELAXATION_HPP
#define OPM_CNV_RELAXATION_HPP

#include <opm/simulators/flow/NewtonIterationContext.hpp>
#include <opm/simulators/timestepping/ConvergenceReport.hpp>

#include <algorithm>
#include <cstddef>
#include <vector>

/// Decision logic for when the relaxed CNV tolerance may be used to
/// accept a reservoir state.
namespace Opm::CnvRelaxation {

/// Strict CNV tolerances, per component.
template <class Scalar>
struct StrictCnvTolerances
{
    Scalar cnv;          //!< Tolerance for mass components.
    Scalar cnvEnergy;    //!< Tolerance for the energy equation.
    int energyIdx = -1;  //!< Index of the energy equation, or -1 if none.
};

/// Largest CNV value relative to its strict tolerance.
template <class Scalar>
Scalar maxScaledCnv(const std::vector<Scalar>& cnv,
                    const StrictCnvTolerances<Scalar>& tol)
{
    Scalar maxScaled = 0.0;
    for (std::size_t compIdx = 0; compIdx < cnv.size(); ++compIdx) {
        const Scalar t = (static_cast<int>(compIdx) == tol.energyIdx)
            ? tol.cnvEnergy : tol.cnv;
        maxScaled = std::max(maxScaled, cnv[compIdx] / t);
    }
    return maxScaled;
}

/// Whether the first Newton update of the global solve increased the
/// tolerance-scaled maximum CNV compared to the initial state.
///
/// \param[in] iterCtx  Current Newton iteration context.
/// \param[in] history  Per-iteration CNV values of the current time step,
///                     not including the current iteration.
/// \param[in] cnv      CNV values of the current iteration.
/// \param[in] tol      Strict CNV tolerances.
template <class Scalar>
bool firstUpdateIncreasedCnv(const NewtonIterationContext& iterCtx,
                             const std::vector<std::vector<Scalar>>& history,
                             const std::vector<Scalar>& cnv,
                             const StrictCnvTolerances<Scalar>& tol)
{
    return iterCtx.iteration() == 1 && !iterCtx.inLocalSolve()
        && history.size() == 1
        && history.front().size() == cnv.size()
        && maxScaledCnv(cnv, tol) > maxScaledCnv(history.front(), tol);
}

/// Conditions that may allow the relaxed CNV tolerance.
struct Conditions
{
    bool finalIteration = false;           //!< Last allowed Newton iteration.
    bool iterationCount = false;           //!< Past the strict CNV iteration count.
    bool pvFractionSmall = false;          //!< CNV violated in a small pore-volume fraction.
    bool firstUpdateIncreasedCnv = false;  //!< First Newton update made CNV worse.
    bool solutionChange = false;           //!< TUNINGDP solution-change targets met.
};

/// Which condition, if any, grants the relaxed CNV tolerance.
///
/// The pore-volume fraction relaxation is not used if the first Newton
/// update increased CNV.  Otherwise, a state made worse by a single
/// (inexact) update could be accepted although the strict CNV tolerance
/// was never met, e.g. when slow pressure transients are not resolved
/// by the first linear solve with large time steps.
inline ConvergenceReport::CnvRelaxSource
relaxationSource(const Conditions& c)
{
    using RS = ConvergenceReport::CnvRelaxSource;
    if (c.solutionChange) {
        return RS::SolChange;
    }
    if (c.pvFractionSmall && !c.firstUpdateIncreasedCnv) {
        return RS::PvFraction;
    }
    if (c.finalIteration) {
        return RS::FinalIter;
    }
    if (c.iterationCount) {
        return RS::IterCount;
    }
    return RS::None;
}

} // namespace Opm::CnvRelaxation

#endif // OPM_CNV_RELAXATION_HPP
