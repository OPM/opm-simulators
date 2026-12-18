/*
  Copyright 2025 Equinor ASA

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
#include <opm/simulators/flow/rescoup/ReservoirCoupling.hpp>
#include <opm/simulators/flow/rescoup/ReservoirCouplingErrorMacros.hpp>
#include <opm/simulators/flow/rescoup/ReservoirCouplingMpiTraits.hpp>
#include <opm/simulators/flow/rescoup/ReservoirCouplingMaster.hpp>
#include <opm/simulators/flow/rescoup/ReservoirCouplingMasterReportStep.hpp>

#include <opm/input/eclipse/Schedule/ResCoup/ReservoirCouplingInfo.hpp>
#include <opm/input/eclipse/Schedule/ResCoup/MasterGroup.hpp>
#include <opm/input/eclipse/Schedule/ResCoup/Slaves.hpp>
#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <dune/common/parallel/mpitraits.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>
#include <fmt/format.h>

namespace Opm {

template <class Scalar>
ReservoirCouplingMasterReportStep<Scalar>::
ReservoirCouplingMasterReportStep(
    ReservoirCouplingMaster<Scalar> &master
) :
    master_{master}
{
}

// ------------------
// Public methods
// ------------------

template <class Scalar>
std::size_t
ReservoirCouplingMasterReportStep<Scalar>::
getMasterGroupCanonicalIdx(const std::string &slave_name, const std::string &master_group_name) const
{
    return this->master_.getMasterGroupCanonicalIdx(slave_name, master_group_name);
}

template <class Scalar>
Scalar
ReservoirCouplingMasterReportStep<Scalar>::
getMasterGroupInjectionSurfaceRate(const std::string &group_name, ReservoirCoupling::Phase phase) const
{
    return this->getMasterGroupRate_(group_name, phase, ReservoirCoupling::RateKind::InjectionSurface);
}

template <class Scalar>
Scalar
ReservoirCouplingMasterReportStep<Scalar>::
getMasterGroupInjectionReservoirRate(const std::string &group_name, ReservoirCoupling::Phase phase) const
{
    return this->getMasterGroupRate_(group_name, phase, ReservoirCoupling::RateKind::InjectionReservoir);
}

template <class Scalar>
Scalar
ReservoirCouplingMasterReportStep<Scalar>::
getMasterGroupProductionSurfaceRate(const std::string &group_name, ReservoirCoupling::Phase phase) const
{
    return this->getMasterGroupRate_(group_name, phase, ReservoirCoupling::RateKind::ProductionSurface);
}

template <class Scalar>
Scalar
ReservoirCouplingMasterReportStep<Scalar>::
getMasterGroupNetworkProductionSurfaceRate(
    const std::string &group_name, ReservoirCoupling::Phase phase
) const
{
    return this->getMasterGroupRate_(group_name, phase, ReservoirCoupling::RateKind::ProductionNetworkSurface);
}

template <class Scalar>
Scalar
ReservoirCouplingMasterReportStep<Scalar>::
getMasterGroupProductionReservoirRate(const std::string &group_name, ReservoirCoupling::Phase phase) const
{
    return this->getMasterGroupRate_(group_name, phase, ReservoirCoupling::RateKind::ProductionReservoir);
}

template <class Scalar>
bool
ReservoirCouplingMasterReportStep<Scalar>::
hasSlaveGroupProductionData(const std::string &group_name) const
{
    const auto it = this->getMasterGroupToSlaveNameMap().find(group_name);
    return it != this->getMasterGroupToSlaveNameMap().end()
        && this->slave_group_production_data_.count(it->second) > 0;
}

template <class Scalar>
Scalar
ReservoirCouplingMasterReportStep<Scalar>::
getMasterGroupGasLiftRate(const std::string &group_name, bool network) const
{
    const auto* data = this->slaveGroupProductionDataOrNull_(group_name);
    if (data == nullptr) {
        return 0.0;
    }
    return network ? data->network_gas_lift_rate : data->gas_lift_rate;
}

template <class Scalar>
int
ReservoirCouplingMasterReportStep<Scalar>::
getSlaveGroupNumGroupControlledProducers(const std::string &master_group_name) const
{
    auto it = this->getMasterGroupToSlaveNameMap().find(master_group_name);
    if (it != this->getMasterGroupToSlaveNameMap().end()) {
        auto& slave_name = it->second;
        auto group_idx = this->getMasterGroupCanonicalIdx(slave_name, master_group_name);
        return this->slave_group_production_data_.at(slave_name)[group_idx]
            .num_group_controlled_producers;
    }
    else {
        RCOUP_LOG_THROW(
            std::runtime_error,
            fmt::format(
                "Master group name {} not found in master-to-slave-group-name mapping",
                master_group_name
            )
        );
    }
}

template <class Scalar>
int
ReservoirCouplingMasterReportStep<Scalar>::
getSlaveGroupNumGroupControlledInjectors(const std::string &master_group_name,
                                         ReservoirCoupling::Phase phase) const
{
    auto it = this->getMasterGroupToSlaveNameMap().find(master_group_name);
    if (it != this->getMasterGroupToSlaveNameMap().end()) {
        auto& slave_name = it->second;
        auto group_idx = this->getMasterGroupCanonicalIdx(slave_name, master_group_name);
        return this->slave_group_injection_data_.at(slave_name)[group_idx]
            .num_group_controlled_injectors[static_cast<std::size_t>(phase)];
    }
    else {
        RCOUP_LOG_THROW(
            std::runtime_error,
            fmt::format(
                "Master group name {} not found in master-to-slave-group-name mapping",
                master_group_name
            )
        );
    }
}

template <class Scalar>
Scalar
ReservoirCouplingMasterReportStep<Scalar>::
getMasterGroupGasLiftHeadroom(const std::string &group_name) const
{
    const auto* data = this->slaveGroupProductionDataOrNull_(group_name);
    return (data == nullptr) ? Scalar{0} : data->gas_lift_headroom;
}

template <class Scalar>
const ReservoirCoupling::Potentials<Scalar>&
ReservoirCouplingMasterReportStep<Scalar>::
getSlaveGroupPotentials(const std::string &master_group_name) const
{
    auto it = this->getMasterGroupToSlaveNameMap().find(master_group_name);
    if (it != this->getMasterGroupToSlaveNameMap().end()) {
        auto& slave_name = it->second;
        auto group_idx = this->getMasterGroupCanonicalIdx(slave_name, master_group_name);
        return this->slave_group_production_data_.at(slave_name)[group_idx].potentials;
    }
    else {
        RCOUP_LOG_THROW(
            std::runtime_error,
            fmt::format(
                "Master group name {} not found in master-to-slave-group-name mapping",
                master_group_name
            )
        );
    }
}

template <class Scalar>
void
ReservoirCouplingMasterReportStep<Scalar>::
receiveInjectionDataFromSlaves()
{
    ReservoirCoupling::ScopedWaitTimer wait_guard{this->master_.waitTimer()};
    auto num_slaves = this->numSlaves();
    this->logger().debug("Receiving injection data from slave processes");
    for (unsigned int i = 0; i < num_slaves; i++) {
        auto num_slave_groups = this->numSlaveGroups(i);
        if (num_slave_groups == 0) {
            // History mode: no slave groups defined, skip data exchange
            this->logger().debug(fmt::format(
                "Slave {} has no slave groups (history mode), skipping injection data exchange",
                this->slaveName(i)
            ));
            continue;
        }
        std::vector<SlaveGroupInjectionData> injection_data(num_slave_groups);
        if (this->comm().rank() == 0) {
            if (this->slaveIsCoupled(i)) {
                // NOTE: See comment about error handling at the top of this file.
                auto MPI_INJECTION_DATA_TYPE = Dune::MPITraits<SlaveGroupInjectionData>::getType();
                MPI_Recv(
                    injection_data.data(),
                    /*count=*/num_slave_groups,
                    /*datatype=*/MPI_INJECTION_DATA_TYPE,
                    /*source_rank=*/0,
                    /*tag=*/static_cast<int>(MessageTag::SlaveInjectionData),
                    this->getSlaveComm(i),
                    MPI_STATUS_IGNORE
                );
                this->logger().debug(fmt::format(
                    "Received injection data for {} groups from {}",
                    num_slave_groups, this->slaveName(i)
                ));
            }
            else {
                // Either the slave has not activated yet, or it has reached the end of its own
                // schedule and left the coupling. In both cases the master continues with no
                // injection from this slave.
                this->logger().debug(fmt::format(
                    "Slave {} is not coupled, skipping injection data",
                    this->slaveName(i)
                ));
                injection_data.assign(num_slave_groups, SlaveGroupInjectionData{}); // Set to zero injection data
            }
        }
        // NOTE: The dune broadcast() below will do something like:
        //    MPI_Bcast(inout,len,MPITraits<SlaveGroupInjectionData>::getType(),root,communicator)
        //  so it should use the custom SlaveGroupInjectionData MPI type that we defined in
        //  ReservoirCouplingMpiTraits.hpp
        this->comm().broadcast(injection_data.data(), /*count=*/num_slave_groups, /*emitter_rank=*/0);
        this->slave_group_injection_data_[this->slaveName(i)] = injection_data;
    }
}

template <class Scalar>
void
ReservoirCouplingMasterReportStep<Scalar>::
receiveProductionDataFromSlaves()
{
    ReservoirCoupling::ScopedWaitTimer wait_guard{this->master_.waitTimer()};
    auto num_slaves = this->numSlaves();
    this->logger().debug("Receiving production data from slave processes");
    for (unsigned int i = 0; i < num_slaves; i++) {
        auto num_slave_groups = this->numSlaveGroups(i);
        if (num_slave_groups == 0) {
            // History mode: no slave groups defined, skip data exchange
            this->logger().debug(fmt::format(
                "Slave {} has no slave groups (history mode), skipping production data exchange",
                this->slaveName(i)
            ));
            continue;
        }
        std::vector<SlaveGroupProductionData> production_data(num_slave_groups);
        if (this->comm().rank() == 0) {
            if (this->slaveIsCoupled(i)) {
                // NOTE: See comment about error handling at the top of this file.
                auto MPI_PRODUCTION_DATA_TYPE = Dune::MPITraits<SlaveGroupProductionData>::getType();
                MPI_Recv(
                    production_data.data(),
                    /*count=*/num_slave_groups,
                    /*datatype=*/MPI_PRODUCTION_DATA_TYPE,
                    /*source_rank=*/0,
                    /*tag=*/static_cast<int>(MessageTag::SlaveProductionData),
                    this->getSlaveComm(i),
                    MPI_STATUS_IGNORE
                );
                this->logger().debug(fmt::format(
                    "Received production data for {} groups from {}",
                    num_slave_groups, this->slaveName(i)
                ));
            }
            else {
                // Either the slave has not activated yet, or it has reached the end of its own
                // schedule and left the coupling. In both cases the master continues with no
                // production from this slave.
                this->logger().debug(fmt::format(
                    "Slave {} is not coupled, skipping production data",
                    this->slaveName(i)
                ));
                production_data.assign(num_slave_groups, SlaveGroupProductionData{}); // Set to zero production data
            }
        }
        // NOTE: The dune broadcast() below will do something like:
        //    MPI_Bcast(inout,len,MPITraits<SlaveGroupProductionData>::getType(),root,communicator)
        //  so it should use the custom SlaveGroupProductionData MPI type that we defined in
        //  ReservoirCouplingMpiTraits.hpp
        this->comm().broadcast(production_data.data(), /*count=*/num_slave_groups, /*emitter_rank=*/0);
        this->slave_group_production_data_[this->slaveName(i)] = production_data;
    }
}

// Send a single boolean telling the slave whether the master will iterate the
// cross-rescoup network exchange this sync timestep.  Encoded as a single
// size_t (0 = inactive, 1 = active) so the slave can mirror the value into its
// `last_received_master_group_node_pressures_is_final_` flag.
template <class Scalar>
void
ReservoirCouplingMasterReportStep<Scalar>::
sendCoupledNetworkActiveStatusToSlave(std::size_t slave_idx, bool active) const
{
    ReservoirCoupling::ScopedWaitTimer wait_guard{this->master_.waitTimer()};
    // Only rank 0 sends data to slaves. Other ranks in the master's MPI
    // communicator do not participate in master-slave communication.
    if (this->comm().rank() == 0) {
        std::size_t payload = active ? 1u : 0u;
        auto MPI_SIZE_T_TYPE = Dune::MPITraits<std::size_t>::getType();
        // NOTE: See comment about error handling at the top of this file.
        MPI_Send(
            &payload,
            /*count=*/1,
            /*datatype=*/MPI_SIZE_T_TYPE,
            /*dest_rank=*/0,
            /*tag=*/static_cast<int>(MessageTag::CoupledNetworkActiveStatus),
            this->getSlaveComm(slave_idx)
        );
        this->logger().debug(fmt::format(
            "Sent coupled-network active status (active={}) to {}",
            active, this->slaveName(slave_idx)
        ));
    }
}

template <class Scalar>
void
ReservoirCouplingMasterReportStep<Scalar>::
sendInjectionTargetsToSlave(std::size_t slave_idx,
                            const std::vector<InjectionGroupTarget>& injection_targets) const
{
    ReservoirCoupling::ScopedWaitTimer wait_guard{this->master_.waitTimer()};
    // Only rank 0 sends data to slaves. Other ranks in the master's MPI communicator
    // do not participate in master-slave communication (no else branch needed).
    if (this->comm().rank() == 0) {
        auto num_injection_targets = injection_targets.size();
        auto MPI_INJECTION_TARGETS_TYPE = Dune::MPITraits<InjectionGroupTarget>::getType();
        // NOTE: See comment about error handling at the top of this file.
        MPI_Send(
            injection_targets.data(),
            /*count=*/num_injection_targets,
            /*datatype=*/MPI_INJECTION_TARGETS_TYPE,
            /*dest_rank=*/0,
            /*tag=*/static_cast<int>(MessageTag::InjectionGroupTargets),
            this->getSlaveComm(slave_idx)
        );
        this->logger().debug(fmt::format(
            "Sent {} injection targets to {}",
            num_injection_targets, this->slaveName(slave_idx)
        ));
    }
}

template <class Scalar>
void
ReservoirCouplingMasterReportStep<Scalar>::
sendMasterGroupNodePressuresToSlave(std::size_t slave_idx,
                                    const std::vector<MasterGroupNodePressure>& pressures) const
{
    ReservoirCoupling::ScopedWaitTimer wait_guard{this->master_.waitTimer()};
    // Only rank 0 sends data to slaves. Other ranks in the master's MPI communicator
    // do not participate in master-slave communication (no else branch needed).
    if (this->comm().rank() == 0) {
        auto num_pressures = pressures.size();
        auto MPI_MASTER_GROUP_NODE_PRESSURE_TYPE =
            Dune::MPITraits<MasterGroupNodePressure>::getType();
        // NOTE: See comment about error handling at the top of this file.
        MPI_Send(
            pressures.data(),
            /*count=*/num_pressures,
            /*datatype=*/MPI_MASTER_GROUP_NODE_PRESSURE_TYPE,
            /*dest_rank=*/0,
            /*tag=*/static_cast<int>(MessageTag::MasterGroupNodePressures),
            this->getSlaveComm(slave_idx)
        );
        this->logger().debug(fmt::format(
            "Sent {} master group node pressures to {}",
            num_pressures, this->slaveName(slave_idx)
        ));
    }
}

// The slave process will use this information to determine how many targets to expect
template <class Scalar>
void
ReservoirCouplingMasterReportStep<Scalar>::
sendNumGroupConstraintsToSlave(std::size_t slave_idx,
                           std::size_t num_injection_targets,
                           std::size_t num_production_constraints,
                           std::size_t num_gas_lift_limits) const
{
    ReservoirCoupling::ScopedWaitTimer wait_guard{this->master_.waitTimer()};
    // Only rank 0 sends data to slaves. Other ranks in the master's MPI communicator
    // do not participate in master-slave communication (no else branch needed).
    if (this->comm().rank() == 0) {
        std::vector<std::size_t> num_targets(3);
        num_targets[0] = num_injection_targets;
        num_targets[1] = num_production_constraints;
        num_targets[2] = num_gas_lift_limits;
        auto MPI_SIZE_T_TYPE = Dune::MPITraits<std::size_t>::getType();
        // NOTE: See comment about error handling at the top of this file.
        MPI_Send(
            num_targets.data(),
            /*count=*/3,
            /*datatype=*/MPI_SIZE_T_TYPE,
            /*dest_rank=*/0,
            /*tag=*/static_cast<int>(MessageTag::NumSlaveGroupConstraints),
            this->getSlaveComm(slave_idx)
        );
        this->logger().debug(fmt::format(
            "Sent constraint counts (inj={}, prod={}, gaslift={}) to {}",
            num_injection_targets, num_production_constraints, num_gas_lift_limits,
            this->slaveName(slave_idx)
        ));
    }
}

// The slave process will use this information to determine how many node
// pressures to expect, and whether the master is sending its final pressure
// update for the current sync timestep (is_final = 1) or expects another
// round of slave rates back (is_final = 0).  Carries both values in a
// 2-element size_t vector to keep the wire format symmetric with
// sendNumGroupConstraintsToSlave.
template <class Scalar>
void
ReservoirCouplingMasterReportStep<Scalar>::
sendNumMasterGroupNodePressuresToSlave(std::size_t slave_idx,
                                       std::size_t num_pressures,
                                       bool is_final) const
{
    ReservoirCoupling::ScopedWaitTimer wait_guard{this->master_.waitTimer()};
    // Only rank 0 sends data to slaves. Other ranks in the master's MPI communicator
    // do not participate in master-slave communication (no else branch needed).
    if (this->comm().rank() == 0) {
        std::vector<std::size_t> header(2);
        header[0] = num_pressures;
        header[1] = is_final ? 1u : 0u;
        auto MPI_SIZE_T_TYPE = Dune::MPITraits<std::size_t>::getType();
        // NOTE: See comment about error handling at the top of this file.
        MPI_Send(
            header.data(),
            /*count=*/2,
            /*datatype=*/MPI_SIZE_T_TYPE,
            /*dest_rank=*/0,
            /*tag=*/static_cast<int>(MessageTag::NumMasterGroupNodePressures),
            this->getSlaveComm(slave_idx)
        );
        this->logger().debug(fmt::format(
            "Sent master-group-node-pressure header (count={}, is_final={}) to {}",
            num_pressures, is_final, this->slaveName(slave_idx)
        ));
    }
}

template <class Scalar>
void
ReservoirCouplingMasterReportStep<Scalar>::
sendGasLiftGroupLimitsToSlave(std::size_t slave_idx,
                              const std::vector<GasLiftGroupLimits>& gas_lift_limits) const
{
    ReservoirCoupling::ScopedWaitTimer wait_guard{this->master_.waitTimer()};
    // Only rank 0 sends data to slaves. Other ranks in the master's MPI communicator
    // do not participate in master-slave communication (no else branch needed).
    if (this->comm().rank() == 0) {
        auto MPI_GAS_LIFT_LIMITS_TYPE = Dune::MPITraits<GasLiftGroupLimits>::getType();
        // NOTE: See comment about error handling at the top of this file.
        MPI_Send(
            gas_lift_limits.data(),
            /*count=*/gas_lift_limits.size(),
            /*datatype=*/MPI_GAS_LIFT_LIMITS_TYPE,
            /*dest_rank=*/0,
            /*tag=*/static_cast<int>(MessageTag::GasLiftGroupLimits),
            this->getSlaveComm(slave_idx)
        );
        this->logger().debug(fmt::format(
            "Sent {} gas lift group limits to {}",
            gas_lift_limits.size(), this->slaveName(slave_idx)
        ));
    }
}

template <class Scalar>
void
ReservoirCouplingMasterReportStep<Scalar>::
sendProductionConstraintsToSlave(std::size_t slave_idx,
                             const std::vector<ProductionGroupConstraints>& production_constraints) const
{
    ReservoirCoupling::ScopedWaitTimer wait_guard{this->master_.waitTimer()};
    // Only rank 0 sends data to slaves. Other ranks in the master's MPI communicator
    // do not participate in master-slave communication (no else branch needed).
    if (this->comm().rank() == 0) {
        auto num_production_constraints = production_constraints.size();
        auto MPI_PRODUCTION_CONSTRAINTS_TYPE = Dune::MPITraits<ProductionGroupConstraints>::getType();
        // NOTE: See comment about error handling at the top of this file.
        MPI_Send(
            production_constraints.data(),
            /*count=*/num_production_constraints,
            /*datatype=*/MPI_PRODUCTION_CONSTRAINTS_TYPE,
            /*dest_rank=*/0,
            /*tag=*/static_cast<int>(MessageTag::ProductionGroupConstraints),
            this->getSlaveComm(slave_idx)
        );
        this->logger().debug(fmt::format(
            "Sent {} production constraints to {}",
            num_production_constraints, this->slaveName(slave_idx)
        ));
    }
}

template <class Scalar>
void
ReservoirCouplingMasterReportStep<Scalar>::
setReportStepIdx(int report_step_idx)
{
    this->report_step_idx_ = report_step_idx;
}

template <class Scalar>
void
ReservoirCouplingMasterReportStep<Scalar>::
saveGroupFlowsAtStartOfSyncStep()
{
    this->group_flows_at_start_of_sync_step_.clear();
    for (const auto& [group_name, slave_name] : this->getMasterGroupToSlaveNameMap()) {
        if (this->slave_group_production_data_.count(slave_name) > 0
            && this->slave_group_injection_data_.count(slave_name) > 0) {
            this->group_flows_at_start_of_sync_step_[group_name] = this->getMasterGroupFlows_(group_name);
        }
    }
}

template <class Scalar>
void
ReservoirCouplingMasterReportStep<Scalar>::
updateFlowChangeTimeStepLimit()
{
    this->flow_change_time_step_limit_ = std::numeric_limits<Scalar>::infinity();
    const auto& report_step = this->schedule()[this->report_step_idx_];
    const auto& rescoup = report_step.rescoup();
    // RCMASTS is 0 if not given, then the master's minimum time step applies
    const Scalar rcmasts = rescoup.masterMinTimeStep();
    const Scalar min_step = rcmasts > 0 ? rcmasts : report_step.tuning().TSMINZ;
    auto as_vector = [](const GroupFlows& flows) {
        std::vector<Scalar> result{flows.production_reservoir};
        result.insert(result.end(), flows.injection_surface.begin(), flows.injection_surface.end());
        return result;
    };
    for (const auto& [group_name, start] : this->group_flows_at_start_of_sync_step_) {
        const auto [limit, max_change] = ReservoirCoupling::flowChangeTimeStepLimit(
            static_cast<Scalar>(rescoup.masterGroup(group_name).flowLimitFraction()),
            this->sync_step_length_,
            min_step,
            as_vector(start),
            as_vector(this->getMasterGroupFlows_(group_name)));
        if (limit < this->flow_change_time_step_limit_) {
            this->flow_change_time_step_limit_ = limit;
            this->flow_change_limiting_group_ = group_name;
            this->flow_change_limiting_change_ = max_change;
            this->flow_change_limiting_fraction_ = rescoup.masterGroup(group_name).flowLimitFraction();
        }
    }
}

template <class Scalar>
data::ReservoirCouplingGroupRates
ReservoirCouplingMasterReportStep<Scalar>::
collectGroupRatesForSummary() const
{
    using RcPhase = ReservoirCoupling::Phase;
    using RateKind = ReservoirCoupling::RateKind;

    data::ReservoirCouplingGroupRates result;

    const auto numSlaves = this->numSlaves();
    for (unsigned int i = 0; i < numSlaves; ++i) {
        const auto& slaveName = this->slaveName(i);
        const auto& masterGroupNames = this->getMasterGroupNamesForSlave(i);
        for (const auto& groupName : masterGroupNames) {
            const auto groupIdx = this->getMasterGroupCanonicalIdx(slaveName, groupName);
            const auto& prodData = this->slave_group_production_data_.at(slaveName)[groupIdx];
            const auto& injData = this->slave_group_injection_data_.at(slaveName)[groupIdx];

            // Production rates (positive values, SI units)
            data::ReservoirCouplingGroupRates::ProductionRates prod;
            prod.oil = this->getMasterGroupRate_(groupName, RcPhase::Oil, RateKind::ProductionSurface);
            prod.gas = this->getMasterGroupRate_(groupName, RcPhase::Gas, RateKind::ProductionSurface);
            prod.water = this->getMasterGroupRate_(groupName, RcPhase::Water, RateKind::ProductionSurface);
            prod.resv_oil = this->getMasterGroupRate_(groupName, RcPhase::Oil, RateKind::ProductionReservoir);
            prod.resv_gas = this->getMasterGroupRate_(groupName, RcPhase::Gas, RateKind::ProductionReservoir);
            prod.resv_water = this->getMasterGroupRate_(groupName, RcPhase::Water, RateKind::ProductionReservoir);
            prod.resv = prod.resv_oil + prod.resv_gas + prod.resv_water;
            prod.gas_lift = prodData.gas_lift_rate;
            prod.potential_oil = prodData.well_potentials[RcPhase::Oil];
            prod.potential_gas = prodData.well_potentials[RcPhase::Gas];
            prod.potential_water = prodData.well_potentials[RcPhase::Water];
            prod.history_oil = prodData.history_rates[RcPhase::Oil];
            prod.history_gas = prodData.history_rates[RcPhase::Gas];
            prod.history_water = prodData.history_rates[RcPhase::Water];
            result.production[groupName] = prod;

            // Injection rates (positive values, SI units)
            for (const auto phase : {RcPhase::Oil, RcPhase::Gas, RcPhase::Water}) {
                const data::ReservoirCouplingGroupRates::InjectionRates inj {
                    .surface = this->getMasterGroupRate_(groupName, phase, RateKind::InjectionSurface),
                    .reservoir = this->getMasterGroupRate_(groupName, phase, RateKind::InjectionReservoir),
                    .potential = injData.well_potentials[phase],
                    .history = injData.history_rates[phase],
                };
                if (inj.surface != 0.0 || inj.reservoir != 0.0
                    || inj.potential != 0.0 || inj.history != 0.0)
                {
                    result.injection[groupName][convertToOpmPhase(phase)] = inj;
                }
            }

            result.flowing_wells[groupName] = {
                .producers = prodData.num_flowing_producers,
                .injectors = injData.num_flowing_injectors,
            };
        }
    }
    return result;
}


// ------------------
// Private methods
// ------------------

template <class Scalar>
const ReservoirCoupling::SlaveGroupProductionData<Scalar>*
ReservoirCouplingMasterReportStep<Scalar>::
slaveGroupProductionDataOrNull_(const std::string &group_name) const
{
    const auto it = this->getMasterGroupToSlaveNameMap().find(group_name);
    if (it == this->getMasterGroupToSlaveNameMap().end()) {
        RCOUP_LOG_THROW(
            std::runtime_error,
            fmt::format(
                "Master group name {} not found in master-to-slave-group-name mapping",
                group_name
            )
        );
    }
    const auto& slave_name = it->second;
    const auto data_it = this->slave_group_production_data_.find(slave_name);
    if (data_it == this->slave_group_production_data_.end()) {
        // The slave has sent no production data, e.g. it has no slave groups yet
        return nullptr;
    }
    return &data_it->second[this->getMasterGroupCanonicalIdx(slave_name, group_name)];
}

template <class Scalar>
typename ReservoirCouplingMasterReportStep<Scalar>::GroupFlows
ReservoirCouplingMasterReportStep<Scalar>::
getMasterGroupFlows_(const std::string& group_name) const
{
    using RcPhase = ReservoirCoupling::Phase;
    using RateKind = ReservoirCoupling::RateKind;
    GroupFlows flows;
    for (const auto phase : {RcPhase::Oil, RcPhase::Gas, RcPhase::Water}) {
        flows.production_reservoir +=
            this->getMasterGroupRate_(group_name, phase, RateKind::ProductionReservoir);
        flows.injection_surface[static_cast<std::size_t>(phase)] =
            this->getMasterGroupRate_(group_name, phase, RateKind::InjectionSurface);
    }
    return flows;
}

template <class Scalar>
Scalar
ReservoirCouplingMasterReportStep<Scalar>::
getMasterGroupRate_(const std::string &group_name, ReservoirCoupling::Phase phase,
                    ReservoirCoupling::RateKind kind) const
{
    using RateKind = ReservoirCoupling::RateKind;
    auto it = this->getMasterGroupToSlaveNameMap().find(group_name);
    if (it != this->getMasterGroupToSlaveNameMap().end()) {
        auto& slave_name = it->second;
        auto group_idx = this->getMasterGroupCanonicalIdx(slave_name, group_name);
        switch (kind) {
        case RateKind::InjectionSurface:
            return this->slave_group_injection_data_.at(slave_name)[group_idx].surface_rates[phase];
        case RateKind::InjectionReservoir:
            return this->slave_group_injection_data_.at(slave_name)[group_idx].reservoir_rates[phase];
        case RateKind::ProductionSurface:
            return this->slave_group_production_data_.at(slave_name)[group_idx].surface_rates[phase];
        case RateKind::ProductionNetworkSurface:
            return this->slave_group_production_data_.at(slave_name)[group_idx].network_surface_rates[phase];
        case RateKind::ProductionReservoir:
            return this->slave_group_production_data_.at(slave_name)[group_idx].reservoir_rates[phase];
        }
        RCOUP_LOG_THROW(std::logic_error, "Unknown RateKind");
    }
    else {
        RCOUP_LOG_THROW(
            std::runtime_error,
            fmt::format(
                "Master group name {} not found in master-to-slave-group-name mapping",
                group_name
            )
        );
    }
}

// Explicit instantiations
template class ReservoirCouplingMasterReportStep<double>;
#if FLOW_INSTANTIATE_FLOAT
template class ReservoirCouplingMasterReportStep<float>;
#endif

} // namespace Opm
