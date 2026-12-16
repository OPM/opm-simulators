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
#include <config.h>
#include "ParallelRestart.hpp"

#if HAVE_MPI
#include <mpi.h>
#endif

#if HAVE_MPI
#include <opm/simulators/utils/MPISerializer.hpp>
#endif

#include <opm/simulators/utils/DeferredLoggingErrorHelpers.hpp>

#include <opm/io/eclipse/EclIOdata.hpp>
#include <opm/io/eclipse/ERst.hpp>
#include <opm/output/eclipse/EclipseIO.hpp>
#include <opm/input/eclipse/EclipseState/Util/OrderedMap.hpp>
#include <opm/output/eclipse/RestartValue.hpp>
#include <opm/input/eclipse/Schedule/SummaryState.hpp>

#include <cassert>
#include <filesystem>
#include <string>

namespace Opm {

RestartValue loadParallelRestart(const EclipseIO* eclIO,
                                 Action::State& actionState,
                                 SummaryState& summaryState,
                                 const std::vector<Opm::RestartKey>& solutionKeys,
                                 const std::vector<Opm::RestartKey>& extraKeys,
                                 [[maybe_unused]] Parallel::Communication comm)
{
#if HAVE_MPI
    RestartValue restartValues{};

    if (eclIO != nullptr)
    {
        assert(comm.rank() == 0);
        restartValues = eclIO->loadRestart(actionState, summaryState, solutionKeys, extraKeys);
    }

    Parallel::MpiSerializer ser(comm);
    ser.broadcast(Parallel::RootRank{0}, restartValues, summaryState);
    return restartValues;
#else
    return eclIO->loadRestart(actionState, summaryState, solutionKeys, extraKeys);
#endif
}

data::Solution loadParallelRestartSolution(const EclipseIO* eclIO,
                                           const std::vector<Opm::RestartKey>& solutionKeys,
                                           [[maybe_unused]] Parallel::Communication comm,
                                           const int step)
{
#if HAVE_MPI
    data::Solution sol{};

    if (eclIO != nullptr)
    {
        assert(comm.rank() == 0);
        sol = eclIO->loadRestartSolution(solutionKeys, step);
    }

    Parallel::MpiSerializer ser(comm);
    ser.broadcast(Parallel::RootRank{0}, sol);
    return sol;
#else
    return eclIO->loadRestartSolution(solutionKeys, step);
#endif
}

RestartSaturationPrecision restartSaturationPrecision(const std::string& filename,
                                                      const int step)
{
    // Separate restart files exist only for the report steps written.
    if (!std::filesystem::exists(filename)) {
        return RestartSaturationPrecision::Single;
    }

    EclIO::ERst rstFile(filename);
    if (!rstFile.hasReportStepNumber(step)) {
        return RestartSaturationPrecision::Single;
    }

    // The oil saturation is computed as 1 - SWAT - SGAS - SSOLVENT, so all
    // of these must be in double precision.  SSOL is an older name of
    // SSOLVENT.
    bool anySaturation = false;
    bool allDouble = true;
    for (const auto& [name, type, size] : rstFile.listOfRstArrays(step)) {
        if ((name == "SWAT") || (name == "SGAS")) {
            anySaturation = true;
        }
        if ((name == "SWAT") || (name == "SGAS") || (name == "SSOLVENT") || (name == "SSOL")) {
            allDouble = allDouble && (type == EclIO::DOUB);
        }
    }

    if (!anySaturation || !allDouble) {
        return RestartSaturationPrecision::Single;
    }

    // Formatted files write double-precision values with 14 significant
    // digits, so 1 - SWAT - SGAS has a rounding error of about 1e-14, well
    // above that of unformatted double-precision values.
    return rstFile.formattedInput()
        ? RestartSaturationPrecision::FormattedDouble
        : RestartSaturationPrecision::Double;
}

RestartSaturationPrecision restartSaturationPrecision(const bool isIORank,
                                                      const std::string& filename,
                                                      Parallel::Communication comm,
                                                      const int step)
{
    assert(isIORank == (comm.rank() == 0));

    auto precision = static_cast<int>(RestartSaturationPrecision::Single);

    OPM_BEGIN_PARALLEL_TRY_CATCH();
    if (isIORank) {
        precision = static_cast<int>(restartSaturationPrecision(filename, step));
    }
    OPM_END_PARALLEL_TRY_CATCH("Reading the precision of restart file " + filename + ": ", comm);

#if HAVE_MPI
    comm.broadcast(&precision, 1, 0);
#endif

    return static_cast<RestartSaturationPrecision>(precision);
}

} // end namespace Opm
