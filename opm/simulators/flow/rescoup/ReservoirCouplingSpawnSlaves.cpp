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

#include <config.h>

#include <opm/simulators/flow/rescoup/ReservoirCouplingSpawnSlaves.hpp>
#include <opm/simulators/flow/rescoup/ReservoirCouplingErrorMacros.hpp>

#include <opm/input/eclipse/Schedule/ResCoup/ReservoirCouplingInfo.hpp>
#include <opm/input/eclipse/Schedule/ResCoup/MasterGroup.hpp>
#include <opm/input/eclipse/Schedule/ResCoup/Slaves.hpp>

#include <opm/models/utils/parametersystem.hpp>
#include <opm/simulators/flow/BlackoilModelParameters.hpp>
#include <opm/simulators/timestepping/EclTimeSteppingParams.hpp>
#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <opm/input/eclipse/Schedule/Schedule.hpp>

#include <dune/common/parallel/mpitraits.hh>

#include <algorithm>
#include <array>
#include <cctype>
#include <filesystem>
#include <stdexcept>
#include <string_view>
#include <vector>

#include <fmt/format.h>

namespace Opm {
// NOTE: All slave-master communicators have set a custom error handler, which eventually
//   will call MPI_Abort() so there is no need to check the return value of any MPI_Recv()
//   or MPI_Send() calls below.

// ------------------
// Public methods
// ------------------

template <class Scalar>
ReservoirCouplingSpawnSlaves<Scalar>::
ReservoirCouplingSpawnSlaves(
    ReservoirCouplingMaster<Scalar> &master,
    const ReservoirCoupling::CouplingInfo &rescoup
) :
    master_{master},
    rescoup_{rescoup},
    comm_{master.getComm()},
    logger_{comm_}
{
}

template <class Scalar>
void
ReservoirCouplingSpawnSlaves<Scalar>::
spawn()
{
    // Spawn slave processes and exchange initial data.
    // Communication order is important - slaves need master group names
    // before they can determine their activation date (for history mode detection).
    this->spawnSlaveProcesses_();
    this->receiveSlaveStatus_();
    this->receiveSimulationStartDateFromSlaves_();
    this->sendSlaveNamesToSlaves_();
    // These methods handle empty masterGroups gracefully (history mode)
    this->createMasterGroupNameOrder_();
    this->createMasterGroupToSlaveNameMap_();
    this->createSlaveNameToMasterGroupsMap_();
    this->sendMasterGroupNamesToSlaves_();
    // Activation date received last - slaves can now check numMasterGroups()
    this->receiveActivationDateFromSlaves_();
    this->logger_.info("Reservoir coupling slave processes was spawned successfully");
}


// ------------------
// Private methods
// ------------------

template <class Scalar>
void
ReservoirCouplingSpawnSlaves<Scalar>::
createMasterGroupNameOrder_()
{
    // When the slaves send master/slave group potentials to us, we need to know
    // which master group corresponds to which potentials. We will use the convention
    // that the slaves will send the potentials in the order of lexicographically sorted
    // slave group names
    auto num_slaves = this->master_.numSlavesStarted();
    const auto& master_groups = this->rescoup_.masterGroups();
    for (unsigned int i = 0; i < num_slaves; i++) {
        auto slave_name = this->master_.getSlaveName(i);
        std::vector<std::pair<std::string, std::string>> slave_group_names;
        for (const auto& [master_group_name, master_group] : master_groups) {
            if (master_group.slaveName() == slave_name) {
                slave_group_names.push_back({master_group_name, master_group.slaveGroupName()});
            }
        }
        // Sort the vector based on the slave group names in lexicographical order
        std::ranges::sort(slave_group_names,
                          [](const auto &lhs, const auto &rhs)
                          { return lhs.second < rhs.second; });
        // Create a map from the master group name to the index in the vector
        // This is used to determine the order in which the slaves will send the potentials
        std::map<std::string, std::size_t> master_group_map;
        for (std::size_t j = 0; j < slave_group_names.size(); ++j) {
            master_group_map[slave_group_names[j].first] = j;
        }
        this->master_.updateMasterGroupNameOrderMap(slave_name, master_group_map);
    }
}
template <class Scalar>
void
ReservoirCouplingSpawnSlaves<Scalar>::
createMasterGroupToSlaveNameMap_()
{
    // When the slaves send master/slave group potentials to us, we need to know
    // which master group corresponds to which potentials. The potentials are associated
    // with a slave name. So we make lookup table: master_group_name -> slave_name.
    const auto& master_groups = this->rescoup_.masterGroups();
    auto& master_group_slave_names = this->master_.getMasterGroupToSlaveNameMap();
    for (const auto& [master_group_name, master_group] : master_groups) {
        master_group_slave_names[master_group_name] = master_group.slaveName();
    }
}

template <class Scalar>
void
ReservoirCouplingSpawnSlaves<Scalar>::
createSlaveNameToMasterGroupsMap_()
{
    // Creates a map from slave name to master groups
    // This is used by the master to send master group targets to the slaves
    // NOTE: The order of the master groups in the vector is important,
    //   as the slaves will communicate the indices of the master groups in
    //   this vector instead of the group names.
    auto& slave_name_to_master_groups = this->master_.getSlaveNameToMasterGroupsMap();
    const auto& master_groups = this->rescoup_.masterGroups();
    for (const auto& [group_name, master_group] : master_groups) {
        slave_name_to_master_groups[master_group.slaveName()].push_back(group_name);
    }
    // Also build an index-based vector as an O(1) performance optimization
    this->master_.rebuildSlaveIdxToMasterGroupsVector();
}

template <class Scalar>
std::vector<char *> ReservoirCouplingSpawnSlaves<Scalar>::
getSlaveArgv_(
    const std::string &data_file,
    const std::string &slave_name,
    std::string &log_filename) const
{
    // Calculate the size of the slave_argv vector like this:
    // - We will not use the first argument in argv, as it is the program name
    // - Replace the data file name in argv with the data_file path
    // - Insert as first argument --slave-log-file=<slave_name>.log
    // - Also add the argument "--slave=true" to the argv
    // - Add a nullptr at the end of the argv
    // So the size of the slave_argv vector will be argc + 2
    //
    // Assume: All parameters will be on the form --parameter=value (as a string without spaces)
    //
    // Important: The returned vector will have pointers to argv pointers,
    //   data_file string buffer, and slave_name string buffer. So the caller
    //   must ensure that these buffers are not deallocated before the slave_argv has
    //   been used.
    auto argc = this->master_.getArgc();
    auto argv = this->master_.getArgv();
    std::vector<char *> slave_argv(argc + 2);
    log_filename = "--slave-log-file=" + slave_name;  // .log extension will be added by the slave process
    slave_argv[0] = const_cast<char*>(log_filename.c_str());
    for (int i = 1; i < argc; i++) {
        // Check if the argument starts with "--", if not, we will assume it is a positional argument
        //   and we will replace it with the data file path
        if (std::string(argv[i]).substr(0, 2) == "--") {
            slave_argv[i] = argv[i];
        } else {
            slave_argv[i] = const_cast<char*>(data_file.c_str());
        }
    }
    slave_argv[argc] = const_cast<char *>("--slave=true");
    slave_argv[argc+1] = nullptr;
    return slave_argv;
}

template <class Scalar>
std::pair<std::vector<char>, std::size_t>
ReservoirCouplingSpawnSlaves<Scalar>::
getMasterGroupNamesForSlave_(std::size_t slave_idx) const
{
    // For the given slave name, get all pairs of master group names and slave group names
    // Serialize the data such that it can be sent over MPI in one chunk
    // NOTE: The order of the names in the vector is important, as the slaves will
    //       use this order to establish an index mapping. Later, when sending group targets,
    //       the master will send indices instead of group names for efficiency. See:
    //       - ReservoirCouplingSpawnSlaves::createSlaveNameToMasterGroupsMap_() which creates
    //          the index-based mapping
    //       - ReservoirCouplingSlave::saveMasterGroupNamesAsMap_() which establishes the same mapping
    //          on the slave side
    //       - RescoupConstraintsCalculator::calculateMasterGroupConstraintsAndSendToSlaves() which uses
    //          the index-based mapping to send the group constraints to the slaves
    auto master_groups = this->rescoup_.masterGroups();
    std::vector<std::string> data;
    const auto& master_group_names = this->master_.getMasterGroupNamesForSlave(slave_idx);
    for (std::size_t group_idx = 0; group_idx < master_group_names.size(); ++group_idx) {
        const auto& group_name = master_group_names[group_idx];
        data.push_back(group_name);
        const auto& slave_group_name = master_groups[group_name].slaveGroupName();
        data.push_back(slave_group_name);
    }
    // NOTE: data.size() can be 0 for history mode (no GRUPMAST, hence no master groups)
    assert(data.size() % 2 == 0);
    return ReservoirCoupling::serializeStrings(data);
}

template <class Scalar>
std::string
ReservoirCouplingSpawnSlaves<Scalar>::
getOpenMpiBindTo_() const
{
    std::string bind_to = Parameters::Get<Parameters::OpenmpiBindTo>();
    if (bind_to.empty()) {
        return bind_to;
    }
    std::ranges::transform(bind_to, bind_to.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    static constexpr std::array<std::string_view, 8> valid_options {
        "none", "hwthread", "core", "l1cache", "l2cache", "l3cache", "package", "numa"
    };
    if (std::ranges::find(valid_options, bind_to) == valid_options.end()) {
        RCOUP_LOG_THROW(std::invalid_argument, fmt::format(
            "Invalid value '{}' for --openmpi-bind-to. Available options: none, hwthread, "
            "core, L1cache, L2cache, L3cache, package, numa.",
            Parameters::Get<Parameters::OpenmpiBindTo>()));
    }
#if defined(OMPI_MAJOR_VERSION) && OMPI_MAJOR_VERSION < 5
    // Open MPI 4.x does not know the (Open MPI 5) name "package"; it calls it "socket".
    if (bind_to == "package") {
        bind_to = "socket";
    }
#endif
    return bind_to;
}

template <class Scalar>
void
ReservoirCouplingSpawnSlaves<Scalar>::
receiveActivationDateFromSlaves_()
{
    // Currently, we only use the activation date to check that no slave process
    // starts before the master process.
    auto num_slaves = this->master_.numSlavesStarted();
    if (this->comm_.rank() == 0) {
        for (unsigned int i = 0; i < num_slaves; i++) {
            double slave_activation_date;
            // NOTE: See comment about error handling at the top of this file.
            MPI_Recv(
                &slave_activation_date,
                /*count=*/1,
                /*datatype=*/MPI_DOUBLE,
                /*source_rank=*/0,
                /*tag=*/static_cast<int>(MessageTag::SlaveActivationDate),
                this->master_.getSlaveComm(i),
                MPI_STATUS_IGNORE
            );
            if (slave_activation_date < this->master_.getActivationDate()) {
                RCOUP_LOG_THROW(std::runtime_error, "Slave process activation date is earlier than "
                                              "the master process' activation date");
            }
            this->master_.addSlaveActivationDate(slave_activation_date);
            this->logger_.debug(fmt::format(
                "Received activation date from {}: {}",
                this->master_.getSlaveName(i),
                ReservoirCoupling::formatDays(slave_activation_date)
            ));
        }
    }
    if (this->comm_.rank() != 0) {
        // Ensure that all ranks have the same number of slave activation dates
        this->master_.resizeSlaveActivationDates(num_slaves);
    }
    const double* data = this->master_.getSlaveActivationDates();
    this->comm_.broadcast(const_cast<double *>(data), /*count=*/num_slaves, /*emitter_rank=*/0);
    this->logger_.debug("Broadcasted slave activation dates to all ranks");
}

template <class Scalar>
void
ReservoirCouplingSpawnSlaves<Scalar>::
receiveSlaveStatus_()
{
    auto num_slaves = this->master_.numSlavesStarted();
    if (this->comm_.rank() == 0) {
        // Step 1: receive the init status from every slave that finished spawning.
        // We must receive from all slaves before disconnecting any communicator:
        // a slave that reported OK proceeds with the rest of the handshake and is
        // not sitting at MPI_Comm_disconnect, so disconnecting its (collective)
        // communicator out from under it would deadlock. See step 2.
        std::vector<int> statuses(num_slaves, 0);
        bool any_failed = false;
        unsigned int first_failed = 0;
        for (unsigned int i = 0; i < num_slaves; i++) {
            MPI_Recv(
                &statuses[i],
                /*count=*/1,
                /*datatype=*/MPI_INT,
                /*source_rank=*/0,
                /*tag=*/static_cast<int>(MessageTag::SlaveStatus),
                this->master_.getSlaveComm(i),
                MPI_STATUS_IGNORE
            );
            if (statuses[i] != 0) {
                this->logger_.error(fmt::format(
                    "Received FAILED status from slave '{}': it failed to initialize "
                    "(parse error or other failure). The master cannot continue "
                    "without all slaves.",
                    this->master_.getSlaveName(i)
                ));
                if (!any_failed) {
                    any_failed = true;
                    first_failed = i;
                }
            }
            else {
                this->logger_.debug(fmt::format(
                    "Received OK status from slave '{}'", this->master_.getSlaveName(i)
                ));
            }
        }
        // Step 2: tell every slave that reported OK whether to proceed (0) or
        // abort (1). A slave that reported FAILED has already disconnected its
        // parent communicator (see Main::notifyMasterSlaveInitFailed_()) and is
        // not waiting for a reply, so we do not send it one. An OK slave blocks
        // on this reply right after sending its status, so on abort it will reach
        // MPI_Comm_disconnect and the disconnect below is collectively matched.
        int reply = any_failed ? 1 : 0;
        for (unsigned int i = 0; i < num_slaves; i++) {
            if (statuses[i] == 0) {
                MPI_Send(
                    &reply,
                    /*count=*/1,
                    /*datatype=*/MPI_INT,
                    /*dest_rank=*/0,
                    /*tag=*/static_cast<int>(MessageTag::MasterInitStatus),
                    this->master_.getSlaveComm(i)
                );
            }
        }
        if (any_failed) {
            // Disconnect from all slave communicators. Failed slaves are already in MPI_Comm_disconnect;
            // OK slaves received the abort reply and disconnect in response.
            for (unsigned int i = 0; i < num_slaves; i++) {
                // MPI_Comm is a copyable handle, so disconnecting a copy releases the underlying communicator.
                auto comm = this->master_.getSlaveComm(i);
                if (comm != MPI_COMM_NULL) {
                    MPI_Comm_disconnect(&comm);
                    this->logger_.debug(fmt::format(
                        "Disconnected from slave '{}'", this->master_.getSlaveName(i)
                    ));
                }
            }
            RCOUP_LOG_THROW(std::runtime_error,
                "Reservoir coupling slave '" + this->master_.getSlaveName(first_failed) +
                "' failed to initialize"
            );
        }
    }
}

template <class Scalar>
void
ReservoirCouplingSpawnSlaves<Scalar>::
receiveSimulationStartDateFromSlaves_()
{
    auto num_slaves = this->master_.numSlavesStarted();
    if (this->comm_.rank() == 0) {
        for (unsigned int i = 0; i < num_slaves; i++) {
            double slave_start_date;
            // NOTE: See comment about error handling at the top of this file.
            MPI_Recv(
                &slave_start_date,
                /*count=*/1,
                /*datatype=*/MPI_DOUBLE,
                /*source_rank=*/0,
                /*tag=*/static_cast<int>(MessageTag::SlaveSimulationStartDate),
                this->master_.getSlaveComm(i),
                MPI_STATUS_IGNORE
            );
            this->master_.addSlaveStartDate(slave_start_date);
            this->logger_.debug(fmt::format(
                "Received start date from {}: {}",
                this->master_.getSlaveName(i),
                ReservoirCoupling::formatDays(slave_start_date)
            ));
        }
    }
    if (this->comm_.rank() != 0) {
        // Ensure that all ranks have the same number of slave start dates
        this->master_.resizeSlaveStartDates(num_slaves);
    }
    const double* data = this->master_.getSlaveStartDates();
    this->comm_.broadcast(const_cast<double *>(data), /*count=*/num_slaves, /*emitter_rank=*/0);
    this->logger_.debug("Broadcasted slave start dates to all ranks");
}

template <class Scalar>
void
ReservoirCouplingSpawnSlaves<Scalar>::
sendMasterGroupNamesToSlaves_()
{
    if (this->comm_.rank() == 0) {
        auto num_slaves = this->master_.numSlavesStarted();
        for (unsigned int slave_idx = 0; slave_idx < num_slaves; slave_idx++) {
            auto slave_name = this->master_.getSlaveName(slave_idx);
            auto [group_names, size] = this->getMasterGroupNamesForSlave_(slave_idx);
            static_assert(std::is_same_v<decltype(size), std::size_t>, "size must be of type std::size_t");
            auto MPI_SIZE_T_TYPE = Dune::MPITraits<std::size_t>::getType();
            // NOTE: See comment about error handling at the top of this file.
            // Always send size (can be 0 for history matching mode)
            MPI_Send(
                &size,
                /*count=*/1,
                /*datatype=*/MPI_SIZE_T_TYPE,
                /*dest_rank=*/0,
                /*tag=*/static_cast<int>(MessageTag::MasterGroupNamesSize),
                this->master_.getSlaveComm(slave_idx)
            );
            // Only send group names if there are any
            if (size > 0) {
                MPI_Send(
                    group_names.data(),
                    /*count=*/size,
                    /*datatype=*/MPI_CHAR,
                    /*dest_rank=*/0,
                    /*tag=*/static_cast<int>(MessageTag::MasterGroupNames),
                    this->master_.getSlaveComm(slave_idx)
                );
            }
            this->logger_.debug(fmt::format(
                "Sent master group names to {} (size: {})",
                slave_name, size)
            );
        }
   }
}

template <class Scalar>
void
ReservoirCouplingSpawnSlaves<Scalar>::
sendSlaveNamesToSlaves_()
{
    if (this->comm_.rank() == 0) {
        auto num_slaves = this->master_.numSlavesStarted();
        for (unsigned int i = 0; i < num_slaves; i++) {
            const auto& slave_name = this->master_.getSlaveName(i);
            auto slave_name_size = slave_name.size();
            auto MPI_SIZE_T_TYPE = Dune::MPITraits<std::size_t>::getType();
            // NOTE: See comment about error handling at the top of this file.
            MPI_Send(
                &slave_name_size,
                /*count=*/1,
                /*datatype=*/MPI_SIZE_T_TYPE,
                /*dest_rank=*/0,
                /*tag=*/static_cast<int>(MessageTag::SlaveNameSize),
                this->master_.getSlaveComm(i)
            );
            MPI_Send(
                slave_name.c_str(),
                /*count=*/slave_name_size,
                /*datatype=*/MPI_CHAR,
                /*dest_rank=*/0,
                /*tag=*/static_cast<int>(MessageTag::SlaveName),
                this->master_.getSlaveComm(i)
            );
            this->logger_.debug(fmt::format("Sent slave name to {}", slave_name));
        }
    }
}


// NOTE: This functions is executed for all ranks, but only rank 0 will spawn
//   the slave processes
template <class Scalar>
void
ReservoirCouplingSpawnSlaves<Scalar>::
spawnSlaveProcesses_()
{
    char *flow_program_name = this->master_.getArgv(0);
    const std::string bind_to = this->getOpenMpiBindTo_();
    for (const auto& [slave_name, slave] : this->rescoup_.slaves()) {
        MPI_Comm master_slave_comm = MPI_COMM_NULL;
        const auto& data_file_name = slave.dataFilename();
        const auto& directory_path = slave.directoryPath();
        // Concatenate the directory path and the data file name to get the full path.
        // A relative slave directory (SLAVES item 4) is relative to the directory of
        // the master deck, not to the working directory the master was started from,
        // so that the coupled case runs the same from any working directory.
        std::filesystem::path dir_path{directory_path};
        if (dir_path.is_relative()) {
            const std::filesystem::path master_deck{Parameters::Get<Parameters::EclDeckFileName>()};
            dir_path = master_deck.parent_path() / dir_path;
        }
        std::filesystem::path data_file{data_file_name};
        std::filesystem::path full_path = dir_path / data_file;
        // Kept alive for as long as slave_argv, which points into it.
        const std::string full_path_str = full_path.string();
        std::string log_filename; // the getSlaveArgv() function will set this
        std::vector<char *> slave_argv = this->getSlaveArgv_(
            full_path_str, slave_name, log_filename
        );
        auto num_procs = slave.numprocs();
        std::vector<int> errcodes(num_procs);
        // Debugging aid: with --rescoup-spawn-wrapper=<path>, spawn that executable
        // instead of the simulator. Every rank of the slave then runs its own copy of
        // the wrapper, called as
        //
        //   <wrapper> <simulator> --slave-log-file=<slave name> <slave arguments...>
        //
        // i.e. with the simulator path first and then exactly the arguments the
        // simulator would have been given (see getSlaveArgv_()). The wrapper must start
        // the simulator with those arguments, and must keep running as the spawned
        // process until the simulator exits, because the MPI runtime watches the
        // process it started; the simplest way is to exec it. The slave name is in the
        // --slave-log-file argument, the rank within the slave in the MPI runtime's
        // environment (OMPI_COMM_WORLD_RANK for Open MPI). A minimal wrapper that
        // starts rank 2 of slave RES-1 under gdb in its own terminal, and every other
        // rank as usual:
        //
        //   #!/bin/bash
        //   flow="$1"; shift
        //   if [[ "$1" == --slave-log-file=RES-1 && "$OMPI_COMM_WORLD_RANK" == 2 ]]; then
        //       exec xterm -e gdb -ex run --args "$flow" "$@"
        //   fi
        //   exec "$flow" "$@"
        //
        // The slaves receive this parameter too, as they receive every other one, and
        // ignore it: they never spawn.
        const std::string& spawn_wrapper = Parameters::Get<Parameters::RescoupSpawnWrapper>();
        const char* spawn_command = flow_program_name;
        std::vector<char*> wrapper_argv;
        if (!spawn_wrapper.empty()) {
            spawn_command = spawn_wrapper.c_str();
            wrapper_argv.reserve(slave_argv.size() + 1);
            wrapper_argv.push_back(flow_program_name);
            wrapper_argv.insert(wrapper_argv.end(), slave_argv.begin(), slave_argv.end());
            this->logger_.info(fmt::format(
                "Spawning slave {} through wrapper {}", slave_name, spawn_wrapper));
        }
        // NOTE: The MPI runtime does not redirect the spawned processes' output. Each
        //   slave rank does that itself, early in Main::initMPI(): it redirects its
        //   stdout and stderr to <slave name>.<rank>.log, where <slave name> is the
        //   value of the --slave-log-file argument given first in slave_argv above.
        //   See Main::maybeRedirectReservoirCouplingSlaveOutput_().
        //
        // "bind_to" is an Open MPI info key; MPI implementations that do not know it
        // ignore it. Without it, Open MPI applies its own default binding.
        MPI_Info spawn_info = MPI_INFO_NULL;
        if (!bind_to.empty()) {
            MPI_Info_create(&spawn_info);
            MPI_Info_set(spawn_info, "bind_to", bind_to.c_str());
            this->logger_.info(fmt::format(
                "Spawning slave {} with Open MPI bind_to={}", slave_name, bind_to));
        }
        int spawn_result = MPI_Comm_spawn(
            spawn_command,
            wrapper_argv.empty() ? slave_argv.data() : wrapper_argv.data(),
            /*maxprocs=*/num_procs,
            /*info=*/spawn_info,
            /*root=*/0,  // Rank 0 spawns the slave processes
            /*comm=*/this->comm_,
            /*intercomm=*/&master_slave_comm,
            /*array_of_errcodes=*/errcodes.data()
        );
        if (spawn_info != MPI_INFO_NULL) {
            MPI_Info_free(&spawn_info);
        }
        if (spawn_result != MPI_SUCCESS || (master_slave_comm == MPI_COMM_NULL)) {
            for (unsigned int i = 0; i < num_procs; i++) {
                if (errcodes[i] != MPI_SUCCESS) {
                    char error_string[MPI_MAX_ERROR_STRING];
                    int length_of_error_string;
                    MPI_Error_string(errcodes[i], error_string, &length_of_error_string);
                    this->logger_.info(fmt::format("Error spawning process {}: {}", i, error_string));
                }
            }
            RCOUP_LOG_THROW(std::runtime_error, "Failed to spawn slave process");
        }
        // NOTE: By installing a custom error handler for all slave-master communicators, which
        //   eventually will call MPI_Abort(), there is no need to check the return value of any
        //   MPI_Recv() or MPI_Send() calls as errors will be caught by the error handler.
        ReservoirCoupling::setErrhandler(master_slave_comm, /*is_master=*/true);
        this->logger_.info(
            fmt::format(
                "Spawned reservoir coupling slave simulation for slave with name: "
                "{}. Standard output logfile name: {}.log", slave_name, slave_name
            )
        );
        this->master_.addSlaveCommunicator(master_slave_comm);
        this->master_.addSlaveName(slave_name);
    }
}

// Explicit template instantiations
template class ReservoirCouplingSpawnSlaves<double>;

#if FLOW_INSTANTIATE_FLOAT
template class ReservoirCouplingSpawnSlaves<float>;
#endif

}  // namespace Opm
