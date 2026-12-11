/*
  Copyright 2019 Equinor AS.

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
#ifndef PARALLEL_RESTART_HPP
#define PARALLEL_RESTART_HPP

#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <algorithm>
#include <limits>
#include <string>
#include <vector>

namespace Opm {

class EclipseIO;
namespace data { class Solution; }
class SummaryState;
class RestartKey;
class RestartValue;

namespace Action
{
class State;
}

RestartValue loadParallelRestart(const EclipseIO* eclIO,
                                 Action::State& actionState,
                                 SummaryState& summaryState,
                                 const std::vector<RestartKey>& solutionKeys,
                                 const std::vector<RestartKey>& extraKeys,
                                 Parallel::Communication comm);

data::Solution loadParallelRestartSolution(const EclipseIO* eclIO,
                                           const std::vector<RestartKey>& solutionKeys,
                                           Parallel::Communication comm,
                                           const int step);

/// Precision of the saturation arrays at one report step of a restart file.
/// Broadcast as an int.
enum class RestartSaturationPrecision : int
{
    /// Single precision, or unknown: no file, no such report step, or no
    /// saturation arrays.
    Single = 0,
    /// Double precision in a formatted file, which stores 14 significant
    /// digits.
    FormattedDouble = 1,
    /// Double precision in an unformatted file.
    Double = 2,
};

/// Smallest saturation read from a restart file that is not rounding noise.
///
/// Single-precision arrays near one are accurate to about 6e-8, so smaller
/// saturations computed from them, such as 1 - SWAT - SGAS, are noise.
/// Arrays stored in double precision resolve much smaller saturations, such
/// as trace oil left in a cell that is otherwise filled with water.  Keep
/// those, so that the restarted run continues from the same state.
///
/// The cut-off is 1e-6 for single-precision files.  For unformatted
/// double-precision files it is ten machine epsilons of \p Scalar, about
/// 2e-15 for double.  Formatted files store 14 significant digits, so for
/// them it is 1e-13.  None of these is allowed above 1e-6: with Scalar =
/// float, ten epsilons are 1.2e-6.
///
/// \tparam Scalar Floating-point type of the simulator.
/// \param[in] precision Precision of the saturations in the restart file.
template <class Scalar>
Scalar restartSaturationTolerance(const RestartSaturationPrecision precision)
{
    const Scalar singlePrecisionTolerance = 1.0e-6;
    const Scalar formattedTolerance = 1.0e-13;
    const Scalar roundingTolerance = Scalar{10} * std::numeric_limits<Scalar>::epsilon();

    switch (precision) {
    case RestartSaturationPrecision::Double:
        return std::min(singlePrecisionTolerance, roundingTolerance);
    case RestartSaturationPrecision::FormattedDouble:
        return std::min(singlePrecisionTolerance,
                        std::max(formattedTolerance, roundingTolerance));
    case RestartSaturationPrecision::Single:
        break;
    }

    return singlePrecisionTolerance;
}

/// Precision of the saturations of a report step in a restart file.
/// Reads the file.
///
/// \param[in] filename Restart file, unified or separate.
/// \param[in] step Report step.
///
/// \return Double or FormattedDouble if the file exists, has \p step,
///   has at least one of the saturation arrays SWAT and SGAS there, and
///   all of them, and the solvent saturation SSOLVENT (or SSOL) if present,
///   are of type DOUB.  Single otherwise.
RestartSaturationPrecision restartSaturationPrecision(const std::string& filename,
                                                      const int step);

/// Precision of the saturations of a report step in a restart file.
/// Reads the file on the I/O rank and broadcasts the answer to all ranks
/// of \p comm.
///
/// \param[in] isIORank Whether this is the I/O rank, rank 0 of \p comm.
/// \param[in] filename Restart file.  Read on the I/O rank only; all
///   ranks use it in the message of an exception.
/// \param[in] comm Communicator.
/// \param[in] step Report step.
RestartSaturationPrecision restartSaturationPrecision(const bool isIORank,
                                                      const std::string& filename,
                                                      Parallel::Communication comm,
                                                      const int step);

} // end namespace Opm

#endif // PARALLEL_RESTART_HPP
