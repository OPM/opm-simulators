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

#ifndef OPM_RESERVOIR_COUPLING_SLAVE_HPP
#define OPM_RESERVOIR_COUPLING_SLAVE_HPP

#include <opm/simulators/flow/rescoup/ReservoirCoupling.hpp>
#include <opm/simulators/flow/rescoup/ReservoirCouplingSlaveReportStep.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/simulators/utils/ParallelCommunication.hpp>
#include <opm/simulators/timestepping/SimulatorTimer.hpp>
#include <opm/common/OpmLog/OpmLog.hpp>

#include <mpi.h>

#include <vector>

namespace Opm {

template <class Scalar>
class ReservoirCouplingSlaveReportStep;

template <class Scalar>
class ReservoirCouplingSlave {
public:
    using MessageTag = ReservoirCoupling::MessageTag;
    using Potentials = ReservoirCoupling::Potentials<Scalar>;
    using SlaveGroupInjectionData = ReservoirCoupling::SlaveGroupInjectionData<Scalar>;
    using SlaveGroupProductionData = ReservoirCoupling::SlaveGroupProductionData<Scalar>;
    using InjectionGroupTarget = ReservoirCoupling::InjectionGroupTarget<Scalar>;
    using MasterGroupNodePressure = ReservoirCoupling::MasterGroupNodePressure<Scalar>;
    using MasterProductionLimits = typename ReservoirCoupling::MasterProductionLimits<Scalar>;
    using ProductionGroupConstraints = ReservoirCoupling::ProductionGroupConstraints<Scalar>;

    ReservoirCouplingSlave(
        const Parallel::Communication &comm, const Schedule &schedule, const SimulatorTimer &timer
    );
    bool activated() const { return activated_; }
    void clearDeferredLogger() { logger_.clearDeferredLogger(); }
    /// @brief The surface injection rate target in force for each slave group
    ///   and phase this sync step (SI): the master's target combined with the
    ///   deck's own limit as the GRUPSLAV flag says.  Rebuilt every sync step
    ///   by the well model; reported to the summary output as GGIRT/GWIRT.
    const std::map<std::string, std::map<Phase, Scalar>>& effectiveInjectionTargets() const
    { return effective_injection_targets_; }
    std::map<std::string, std::map<Phase, Scalar>>& effectiveInjectionTargets()
    { return effective_injection_targets_; }
    /// @brief The production rate limit in force for each slave group and rate
    ///   type (ORAT, WRAT, GRAT, LRAT) this sync step (SI): the master's limit
    ///   combined with the deck's own as the GRUPSLAV flag says.  Rebuilt every
    ///   sync step by the well model; reported to the summary output as GOPRT,
    ///   GWPRT, GGPRT and GLPRT.
    const std::map<std::string, std::map<Group::ProductionCMode, Scalar>>& effectiveProductionTargets() const
    { return effective_production_targets_; }
    std::map<std::string, std::map<Group::ProductionCMode, Scalar>>& effectiveProductionTargets()
    { return effective_production_targets_; }

    const Parallel::Communication& getComm() const { return comm_; }
    MPI_Comm getMasterComm() const { return slave_master_comm_; }
    const std::string& getSlaveName() const { return slave_name_; }
    const std::map<std::string, std::string>& getSlaveToMasterGroupNameMap() const {
        return slave_to_master_group_map_; }
    /// @brief Check if a master-computed network-leaf node pressure exists for a master group
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    bool hasMasterGroupNodePressure(const std::string& gname) const;

    /// @brief Check if a master-imposed injection target exists for a group and phase
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    bool hasMasterInjectionTarget(const std::string& gname, const Phase phase) const;

    /// @brief Check if master-imposed per-rate-type production limits exist for a group
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    bool hasMasterProductionLimits(const std::string& gname) const;

    /// @brief Check if a master-imposed production target exists for a group
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    bool hasMasterProductionTarget(const std::string& gname) const;
    void initTimeStepping();
    bool isFirstSubstepOfSyncTimestep() const;
    /// @brief Check if this is the last substep within a "sync" timestep.
    /// @details This flag is used to control reservoir coupling synchronization of
    ///          summary data sent from the slave to the master process.
    ///          The slave should send production data to the master at the end of
    ///          its "sync" timestep, while master is waiting for it in timeStepSucceeded()
    ///          of the first substep of the sync step.
    /// @return true if this is the last substep of a "sync" timestep, false if not
    bool isLastSubstepOfSyncTimestep() const;
    bool isSlaveGroup(const std::string& group_name) const;

    /// @brief Whether the most recent master-group-node-pressures receive
    ///   carried the `is_final` flag.
    /// @details Delegates to ReservoirCouplingSlaveReportStep.
    bool lastReceivedMasterGroupNodePressuresIsFinal() const;

    /// @brief Whether this slave is connected to the master's cross-rescoup
    ///   network this sync step.
    /// @details Delegates to ReservoirCouplingSlaveReportStep.
    bool connectedToMasterCoupledNetwork() const;
    /// @brief Forget every master injection target held from an earlier receive
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    void clearMasterInjectionTargets();
    /// @brief Forget every master production target and limit held from an earlier receive
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    void clearMasterProductionConstraints();

    ReservoirCoupling::Logger& logger() { return this->logger_; }
    ReservoirCoupling::Logger& logger() const { return this->logger_; }
    /// @brief Time spent communicating with (i.e. waiting for) the master. See ReservoirCoupling::WaitTimer.
    ReservoirCoupling::WaitTimer& waitTimer() const { return this->wait_timer_; }
    /// @brief Gas lift limits the master imposes on a slave group, or nullptr if none
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    const ReservoirCoupling::GasLiftGroupLimits<Scalar>* masterGasLiftLimits(const std::string& gname) const;
    /// @brief Get the master-computed network-leaf node pressure for a master group
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    Scalar masterGroupNodePressure(const std::string& gname) const;

    /// @brief Get the full map of master-computed network-leaf node pressures
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    const std::map<std::string, Scalar>& masterGroupNodePressures() const;

    /// @brief Get the master-imposed injection target and control mode for a group and phase
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    std::pair<Scalar, Group::InjectionCMode> masterInjectionTarget(
        const std::string& gname, const Phase phase) const;

    /// @brief Get the master-imposed per-rate-type production limits for a group
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    const MasterProductionLimits& masterProductionLimits(const std::string& gname) const;

    /// @brief Get the master-imposed production target and control mode for a group
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    std::pair<Scalar, Group::ProductionCMode> masterProductionTarget(const std::string& gname) const;
    void maybeActivate(int report_step);
    std::size_t numSlaveGroups() const { return this->slave_group_order_.size(); }
    /// @brief Receive the master's single-bool flag for the current sync
    ///   timestep and mirror it into the slave's local is_final state.
    /// @details Delegates to ReservoirCouplingSlaveReportStep.  Side effect:
    ///   updates last_received_master_group_node_pressures_is_final_; query
    ///   it via lastReceivedMasterGroupNodePressuresIsFinal().
    void receiveCoupledNetworkActiveStatusFromMaster();
    double receiveNextTimeStepFromMaster();
    std::tuple<std::size_t, std::size_t, std::size_t> receiveNumGroupConstraintsFromMaster() const;
    /// @brief Receive the gas lift limits for the slave groups from master and store them
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    void receiveGasLiftGroupLimitsFromMaster(std::size_t num_limits);
    /// @brief Receive injection group targets from master and store them locally
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    void receiveInjectionGroupTargetsFromMaster(std::size_t num_targets);

    /// @brief Receive master-computed network-leaf node pressures from master
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    void receiveMasterGroupNodePressuresFromMaster(std::size_t num_pressures);

    /// @brief Receive the master-group-node-pressures header from master.
    /// @details Delegates to ReservoirCouplingSlaveReportStep.  Returns
    ///   (num_pressures, is_final).
    std::pair<std::size_t, bool> receiveNumMasterGroupNodePressuresFromMaster();

    /// @brief Receive production group constraints from master and store them locally
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    void receiveProductionGroupConstraintsFromMaster(std::size_t num_targets);

    void sendAndReceiveInitialData();
    void sendInjectionDataToMaster(const std::vector<SlaveGroupInjectionData> &injection_data) const;
    void sendNextReportDateToMasterProcess() const;
    void sendProductionDataToMaster(const std::vector<SlaveGroupProductionData> &production_data) const;
    void setDeferredLogger(DeferredLogger *deferred_logger) {
        this->logger_.setDeferredLogger(deferred_logger);
    }
    void setFirstSubstepOfSyncTimestep(bool value);
    /// @brief Set whether this is the last substep within a "sync" timestep.
    /// @details See isLastSubstepOfSyncTimestep() for details.
    /// @param value true if this is the last substep of a "sync" timestep, false if not
    void setLastSubstepOfSyncTimestep(bool value);

    /// @brief Mark slave groups in the Schedule as production/injection groups.
    /// @details Delegates to ReservoirCouplingSlaveReportStep.
    void markSlaveGroupsInSchedule(Schedule& schedule, int report_step_idx);

    /// @brief Record whether the initial well solve for this sync step has run
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    void setWellsSolvedThisSyncStep(bool value);

    const std::string& slaveGroupIdxToGroupName(std::size_t group_idx) const {
        return this->slave_group_order_.at(group_idx);
    }
    bool terminated() const { return this->terminated_; }

    /// @brief Blocking receive for terminate/continue signal from master.
    ///
    /// This method is called at the start of each timestep iteration in the slave's
    /// substep loop. Master sends 0 (continue) or 1 (terminate) at each iteration.
    /// If terminate signal (value != 0) is received, disconnects the intercommunicator,
    /// sets the terminated flag, and returns true.
    ///
    /// @return true if terminate signal received and disconnect completed, false to continue.
    bool maybeReceiveTerminateSignalFromMaster();

    /// @brief Wind up the coupling after the slave has run out of report steps of its own.
    ///
    /// Called once, when the slave's own schedule is exhausted, to shut down the MPI
    /// intercommunicator created when the slave was spawned. Two cases have to be told apart,
    /// and the terminate signal from the master is what tells them apart:
    ///
    /// 1. **The master finished too.** The signal is non-zero. Nothing more is expected of
    ///    us; disconnect and return.
    /// 2. **The master is still running.** The signal is zero ("keep going"), sent because
    ///    the master has begun another sync step and expects a next report date from us.
    ///    There is none, so we answer with ReservoirCoupling::slave_end_of_run_sentinel on
    ///    the next-report-date channel. That tells the master our run has ended, and it
    ///    replies with a terminate signal before joining the disconnect.
    ///
    /// Both master and slave must call their respective disconnect methods for
    /// MPI_Comm_disconnect() to complete - it is a collective operation.
    ///
    /// @see ReservoirCouplingTimeStepper::receiveNextReportDateFromSlaves() and
    ///   ReservoirCouplingMaster::markSlaveEndedAndDisconnect() for the master's half.
    void notifyEndOfRunAndDisconnect();

    /// @brief True once the initial well solve for this sync step has run
    /// @details Delegates to ReservoirCouplingSlaveReportStep
    bool wellsSolvedThisSyncStep() const;

private:
    void checkGrupSlavGroupNames_();
    std::pair<double, bool> getGrupSlavActivationDateAndCheckHistoryMatchingMode_() const;
    bool historyMatchingMode_() const { return this->history_matching_mode_; }

    std::size_t numMasterGroups_() const { return this->slave_to_master_group_map_.size(); }
    //! \brief Receive the master's go-ahead after reporting our OK status.
    //!
    //! Blocks until the master replies "proceed" (continue the handshake) or
    //! "abort" (another slave failed to initialize). On abort, all slave ranks
    //! disconnect the master communicator collectively and throw, so the master
    //! can tear down cleanly instead of deadlocking on the disconnect.
    void receiveInitStatusFromMasterProcess_();
    void receiveMasterGroupNamesFromMasterProcess_();
    void receiveSlaveNameFromMasterProcess_();
    void saveMasterGroupNamesAsMapAndEstablishOrder_(const std::vector<char>& group_names);
    void sendActivationDateToMasterProcess_();
    void sendActivationHandshakeToMasterProcess_() const;
    void sendSimulationStartDateToMasterProcess_() const;
    void sendStatusToMasterProcess_(bool ok);

    const Parallel::Communication &comm_;
    const Schedule& schedule_;
    const SimulatorTimer &timer_;
    // MPI parent communicator for a slave process
    MPI_Comm slave_master_comm_{MPI_COMM_NULL};
    std::map<std::string, std::string> slave_to_master_group_map_;
    bool activated_{false};
    // True if the slave was terminated by the master process
    bool terminated_{false};
    // True if no GRUPMAST keyword in the master schedule and no GRUPSLAV keyword in the slave schedule
    bool history_matching_mode_{false};
    std::string slave_name_;  // This is the slave name as defined in the master process
    mutable ReservoirCoupling::Logger logger_;
    mutable ReservoirCoupling::WaitTimer wait_timer_;
    // Order of the slave groups. A mapping from slave group index to slave group name.
    // The indices are determined by the order the master process sends us the group names, see
    // receiveMasterGroupNamesFromMasterProcess_()
    // Later, the master process will send us group name indices, and not the group names themselves,
    // so we use this mapping to recover the slave group names from the indices.
    std::map<std::size_t, std::string> slave_group_order_;
    // See effectiveInjectionTargets().
    std::map<std::string, std::map<Phase, Scalar>> effective_injection_targets_;
    // See effectiveProductionTargets().
    std::map<std::string, std::map<Group::ProductionCMode, Scalar>> effective_production_targets_;
    // Stores data that changes for a single report step or for timesteps within a report step.
    std::unique_ptr<ReservoirCouplingSlaveReportStep<Scalar>> report_step_data_{nullptr};
};

} // namespace Opm

#endif // OPM_RESERVOIR_COUPLING_SLAVE_HPP
