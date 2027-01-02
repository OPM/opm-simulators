/*
  Copyright 2024 Equinor ASA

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

#ifndef OPM_RESERVOIR_COUPLING_SPAWN_SLAVES_HPP
#define OPM_RESERVOIR_COUPLING_SPAWN_SLAVES_HPP

#include <opm/simulators/utils/ParallelCommunication.hpp>
#include <opm/simulators/flow/rescoup/ReservoirCoupling.hpp>
#include <opm/simulators/flow/rescoup/ReservoirCouplingMaster.hpp>

#include <opm/input/eclipse/Schedule/ResCoup/ReservoirCouplingInfo.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/common/OpmLog/OpmLog.hpp>

#include <mpi.h>

#include <string>
#include <vector>

namespace Opm {

template <class Scalar>
class ReservoirCouplingSpawnSlaves {
public:
    using MessageTag = ReservoirCoupling::MessageTag;

    ReservoirCouplingSpawnSlaves(
        ReservoirCouplingMaster<Scalar> &master,
        const ReservoirCoupling::CouplingInfo &rescoup
    );

    void spawn();

private:
    void createMasterGroupNameOrder_();
    void createMasterGroupToSlaveNameMap_();
    void createSlaveNameToMasterGroupsMap_();
    std::pair<std::vector<char>, std::size_t>
        getMasterGroupNamesForSlave_(std::size_t slave_idx) const;
    /// @brief Return the validated value of --openmpi-bind-to, lower-cased.
    /// @details Empty if the option was not given, in which case the caller must not
    ///   set the "bind_to" info key so that Open MPI applies its own default binding.
    ///   When built against Open MPI < 5, "package" is translated to "socket".
    /// @throws std::invalid_argument if the value is not one of the supported options.
    std::string getOpenMpiBindTo_() const;
    std::vector<char *> getSlaveArgv_(
        const std::string &data_file,
        const std::string &slave_name,
        std::string &log_filename) const;
    void receiveActivationDateFromSlaves_();
    void receiveSimulationStartDateFromSlaves_();
    /// @brief Receive initialization status from each slave process.
    /// @details After spawning, each slave sends a status code (0 = OK, non-zero = failed).
    ///   If any slave reports failure, disconnects all slave communicators and throws
    ///   std::runtime_error to prevent the master from hanging on subsequent MPI calls.
    /// @note Currently only covers failures during readDeck() (parse errors). Exceptions
    ///   between readDeck() and SimulatorFullyImplicitBlackoil::init() (where the slave
    ///   sends its OK status) are not yet caught.
    void receiveSlaveStatus_();
    void sendMasterGroupNamesToSlaves_();
    void sendSlaveNamesToSlaves_();
    void spawnSlaveProcesses_();
    ReservoirCoupling::Logger& logger() { return this->logger_; }
    ReservoirCoupling::Logger& logger() const { return this->logger_; }

    ReservoirCouplingMaster<Scalar> &master_;
    const ReservoirCoupling::CouplingInfo &rescoup_;
    const Parallel::Communication &comm_;
    mutable ReservoirCoupling::Logger logger_;
};

} // namespace Opm
#endif // OPM_RESERVOIR_COUPLING_SPAWN_SLAVES_HPP
