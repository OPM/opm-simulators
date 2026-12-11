/*
  Copyright 2016 SINTEF ICT, Applied Mathematics.
  Copyright 2016 - 2017 Statoil ASA.
  Copyright 2017 Dr. Blatt - HPC-Simulation-Software & Services
  Copyright 2016 - 2018 IRIS AS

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

#include <opm/common/ErrorMacros.hpp>

#include <opm/material/fluidsystems/BlackOilDefaultFluidSystemIndices.hpp>

#include <opm/simulators/utils/DeferredLogger.hpp>

#include <opm/simulators/wells/BlackoilWellModelGasLift.hpp>
#include <opm/simulators/wells/GasLiftStage2.hpp>
#include <opm/simulators/wells/ParallelWellInfo.hpp>
#include <opm/simulators/wells/WellInterfaceGeneric.hpp>
#include <opm/simulators/wells/WellState.hpp>

#if HAVE_MPI
#include <mpi.h>
#endif

#include <fmt/format.h>

#include <stdexcept>
#include <tuple>
#include <vector>

namespace Opm {

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGasLiftGeneric<Scalar, IndexTraits>::
gliftDebug([[maybe_unused]] const std::string& msg,
           [[maybe_unused]] DeferredLogger& deferred_logger) const
{
    if constexpr (glift_debug) {
        if (terminal_output_) {
            const std::string message =
                fmt::format("  GLIFT (DEBUG) : BlackoilWellModel : {}", msg);
            deferred_logger.debug(message);
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGasLiftGeneric<Scalar, IndexTraits>::
gliftDebugShowALQ(const std::vector<WellInterfaceGeneric<Scalar, IndexTraits>*>& well_container,
                  const WellState<Scalar, IndexTraits>& wellState,
                  DeferredLogger& deferred_logger)
{
    for (const auto& well : well_container) {
        if (well->isProducer()) {
            const auto alq = wellState.well(well->name()).alq_state.get();
            const std::string msg = fmt::format("ALQ_REPORT : {} : {}",
                                                well->name(), alq);
            gliftDebug(msg, deferred_logger);
        }
    }
}

// If a group has any production rate constraints, and/or a limit
// on its total rate of lift gas supply,  allocate lift gas
// preferentially to the wells that gain the most benefit from
// it. Lift gas increments are allocated in turn to the well that
// currently has the largest weighted incremental gradient. The
// procedure takes account of any limits on the group production
// rate or lift gas supply applied to any level of group.
template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGasLiftGeneric<Scalar, IndexTraits>::
gasLiftOptimizationStage2(const Parallel::Communication& comm,
                          const Schedule& schedule,
                          const SummaryState& summaryState,
                          WellState<Scalar, IndexTraits>& wellState,
                          GroupState<Scalar>& groupState,
                          GLiftProdWells& prod_wells,
                          GLiftOptWells& glift_wells,
                          GasLiftGroupInfo<Scalar, IndexTraits>& group_info,
                          GLiftWellStateMap& glift_well_state_map,
                          const int episodeIndex,
                          DeferredLogger& deferred_logger)

{
    OPM_TIMEFUNCTION();
    GasLiftStage2 glift {episodeIndex,
                         comm,
                         schedule,
                         summaryState,
                         deferred_logger,
                         wellState,
                         groupState,
                         prod_wells,
                         glift_wells,
                         group_info,
                         glift_well_state_map,
                         this->glift_debug
    };
    glift.runOptimize();
}

template<typename Scalar, typename IndexTraits>
int BlackoilWellModelGasLiftGeneric<Scalar, IndexTraits>::
stage1Round(const WellInterfaceGeneric<Scalar, IndexTraits>& well,
            const Parallel::Communication& comm)
{
#if HAVE_MPI
    const auto& well_comm = well.parallelWellInfo().communication();
    if (well_comm.size() > 1) {
        // Rank 0 of the well's communicator is its owner. The translation is local.
        MPI_Group well_group;
        MPI_Group group;
        MPI_Comm_group(static_cast<MPI_Comm>(well_comm), &well_group);
        MPI_Comm_group(static_cast<MPI_Comm>(comm), &group);
        const int owner_well_rank = 0;
        int owner_rank = MPI_UNDEFINED;
        MPI_Group_translate_ranks(well_group, 1, &owner_well_rank, group, &owner_rank);
        MPI_Group_free(&well_group);
        MPI_Group_free(&group);
        if (owner_rank == MPI_UNDEFINED) {
            OPM_THROW(std::logic_error,
                      fmt::format("The owner of the distributed well {} is not in "
                                  "the communicator of the gas lift optimization", well.name()));
        }
        return owner_rank;
    }
#else
    static_cast<void>(well);
#endif
    return comm.rank();
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGasLiftGeneric<Scalar, IndexTraits>::
syncGroupRatesFromWellOwner(const WellInterfaceGeneric<Scalar, IndexTraits>& well,
                            GasLiftGroupInfo<Scalar, IndexTraits>& group_info)
{
    const auto& well_comm = well.parallelWellInfo().communication();
    if (well_comm.size() == 1) {
        return;
    }
    const int num_groups = group_info.numGroups();
    std::vector<Scalar> rates(4 * num_groups);
    if (well_comm.rank() == 0) {
        for (int idx = 0; idx < num_groups; ++idx) {
            std::tie(rates[4 * idx], rates[4 * idx + 1], rates[4 * idx + 2], rates[4 * idx + 3])
                = group_info.getRates(idx);
        }
    }
    well_comm.broadcast(rates.data(), rates.size(), 0);
    if (well_comm.rank() != 0) {
        for (int idx = 0; idx < num_groups; ++idx) {
            group_info.updateRate(idx, rates[4 * idx], rates[4 * idx + 1],
                                  rates[4 * idx + 2], rates[4 * idx + 3]);
        }
    }
}

template class BlackoilWellModelGasLiftGeneric<double, BlackOilDefaultFluidSystemIndices>;

#if FLOW_INSTANTIATE_FLOAT
template class BlackoilWellModelGasLiftGeneric<float, BlackOilDefaultFluidSystemIndices>;
#endif

}
