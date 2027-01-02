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

#ifndef OPM_BLACKOILWELLMODEL_RESCOUP_HEADER_INCLUDED
#define OPM_BLACKOILWELLMODEL_RESCOUP_HEADER_INCLUDED

#include <opm/simulators/flow/rescoup/ReservoirCouplingEnabled.hpp>

#ifdef RESERVOIR_COUPLING_ENABLED

#include <opm/models/utils/basicproperties.hh>

#include <opm/simulators/flow/rescoup/ReservoirCoupling.hpp>

#include <optional>

namespace Opm {
    class DeferredLogger;
    enum class Phase;
    class Schedule;
    class SummaryState;
    class UDQDefine;
    template<class TypeTag> class BlackoilWellModel;
    template<class Scalar, class IndexTraits> class GroupStateHelper;
    template<class Scalar, class IndexTraits> class WellState;
    template<class Scalar> class ReservoirCouplingMaster;
    template<class Scalar> class ReservoirCouplingSlave;
}

namespace Opm::ReservoirCoupling { class CouplingInfo; }

namespace Opm {

/// \brief Reservoir-coupling flow helper bound to a BlackoilWellModel.
///
/// All methods reach back to the parent BlackoilWellModel via well_model_
/// (and a few cached references to commonly-accessed sub-objects) and
/// forward to the helpers in opm/simulators/wells/rescoup/.  Construct
/// once per BlackoilWellModel.
///
/// The mode-query, accessor and reservoir-coupling-facade wrappers in
/// the public section are pure forwarders -- they exist so the method
/// bodies in BlackoilWellModelRescoup_impl.hpp read as `this->X()`
/// rather than `this->well_model_.X()`.
template<typename TypeTag>
class BlackoilWellModelRescoup {
    using FluidSystem     = GetPropType<TypeTag, Properties::FluidSystem>;
    using Scalar          = GetPropType<TypeTag, Properties::Scalar>;
    using IndexTraits     = typename FluidSystem::IndexTraitsType;
    using Simulator       = GetPropType<TypeTag, Properties::Simulator>;
    using ModelParameters = BlackoilModelParameters<Scalar>;
    using WellInterfacePtr = typename BlackoilWellModel<TypeTag>::WellInterfacePtr;

public:
    explicit BlackoilWellModelRescoup(BlackoilWellModel<TypeTag>& well_model);

    // === Mode queries and rescoup-facade forwarders ===

    bool isReservoirCouplingMaster() const { return well_model_.isReservoirCouplingMaster(); }
    bool isReservoirCouplingSlave()  const { return well_model_.isReservoirCouplingSlave(); }

    ReservoirCouplingMaster<Scalar>& reservoirCouplingMaster()
    { return well_model_.reservoirCouplingMaster(); }
    const ReservoirCouplingMaster<Scalar>& reservoirCouplingMaster() const
    { return well_model_.reservoirCouplingMaster(); }

    ReservoirCouplingSlave<Scalar>& reservoirCouplingSlave()
    { return well_model_.reservoirCouplingSlave(); }
    const ReservoirCouplingSlave<Scalar>& reservoirCouplingSlave() const
    { return well_model_.reservoirCouplingSlave(); }

    // === Common-state accessor forwarders ===

    GroupStateHelper<Scalar, IndexTraits>& groupStateHelper()
    { return well_model_.groupStateHelper(); }
    const GroupStateHelper<Scalar, IndexTraits>& groupStateHelper() const
    { return well_model_.groupStateHelper(); }

    WellState<Scalar, IndexTraits>& wellState()
    { return well_model_.wellState(); }
    const WellState<Scalar, IndexTraits>& wellState() const
    { return well_model_.wellState(); }

    const Schedule& schedule() const { return well_model_.schedule(); }

    std::vector<WellInterfacePtr>& wellContainer()
    { return well_model_.wellContainer(); }

    // === Rescoup flow methods ===

    /// \brief Slave-side: evaluate the group and field level UDQs now, so that
    ///   a UDQ that reads a target the master just imposed is current before
    ///   the wells are solved, instead of one step behind.  Well and segment
    ///   level UDQs, and any "UPDATE NEXT" DEFINE, are left to the ordinary
    ///   end-of-step evaluation.
    void evalGroupAndFieldUDQs();

    /// \brief True if the most recent sendMasterGroupNodePressuresToSlaves
    ///   carried is_final = true (or if no send has happened yet).  Used
    ///   to gate redundant sends and to decide whether a trailing-final
    ///   send is needed when the master's outer loop exits.  Default true:
    ///   the slave is in the "not waiting for master" state until the
    ///   first non-final send happens.
    bool lastSentMasterGroupNodePressuresIsFinal() const
    { return last_sent_master_group_node_pressures_is_final_; }

    /// \brief True if at least one master group is a leaf node in the
    ///   master's extended network.  False when (a) the master is not
    ///   in rescoup-master mode, (b) the master has no active extended
    ///   network, or (c) the master's network has leaves but none of
    ///   them correspond to a master group of any slave.
    ///
    /// Used as the gate for the cross-rescoup network exchange.
    /// Queries the parsed Schedule topology so the answer is correct
    /// at every call site including the very first beginTimeStep call.
    bool masterNetworkHasMasterGroupLeaves() const;

    /// \brief True when this process is the reservoir-coupling master on the
    ///   first substep of a sync step, its network has master-group leaves,
    ///   and it has not yet sent the terminating (is_final) node-pressure
    ///   message.  Gates the cross-rescoup node-pressure exchange (both the
    ///   per-outer-iteration send and the per-sub-iteration tight exchange).
    bool masterIsInCoupledNetworkIteration() const;

    /// \brief Slave-side counterpart of sendCoupledNetworkActiveStatus().
    ///
    /// Blocking receive of the master's per-sync-step "is the cross-rescoup
    /// network exchange active?" flag.  Mirrored into the slave's
    /// lastReceivedMasterGroupNodePressuresIsFinal() so the slave's updateWellControlsAndNetworkIteration()
    /// gates see the master's iteration decision before updateWellControlsAndNetworkIteration() runs.
    /// Called from the slave's beginTimeStep first-substep handshake.
    void receiveCoupledNetworkActiveStatus();

    /// \brief Slave-side counterpart of sendMasterGroupConstraintsToSlaves().
    ///
    /// Blocking receive of the per-master-group production targets and
    /// injection limits computed by the master.  The received values are
    /// written into the slave's group state via the receiver helper.
    /// Called from the slave's beginTimeStep first-substep handshake, and
    /// once per network iteration from maybeSendSlaveGroupFlowToMaster_(),
    /// where the master sends the refreshed constraints.
    void receiveGroupConstraintsFromMaster();

    /// \brief Receive master-computed network-leaf node pressures and
    ///   apply them as dynamic THP limits on every slave producer
    ///   whose group has a master-supplied pressure.
    void receiveMasterGroupNodePressuresFromMaster();

    /// \brief Master-side blocking receive of per-slave production data
    ///   (rates, potentials, and injection data) from every activated slave.
    ///
    /// The data is integrated into the master's group state so it is
    /// available to the constraint calculator and summary output.
    /// Called from the master's beginTimeStep first-substep handshake and
    /// from rescoupSyncSummaryData() when a slave has fresh data to deliver.
    void receiveSlaveGroupData();

    /// \brief Slave-side counterpart of refreshAndSendGroupConstraints():
    ///   receive the recomputed constraints and bring the slave group control
    ///   modes and the targets and limits in force in line with them.
    void receiveRefreshedGroupConstraintsFromMaster();

    /// \brief Master-side: recompute the master's group state from the slave
    ///   rates just received and send the resulting group constraints on,
    ///   replacing the ones the slaves are holding.
    ///
    /// Called immediately after each receiveSlaveGroupData() within a sync
    /// step: the one after the slaves' initial well solve in beginTimeStep(),
    /// and each non-final one inside the network iteration.  This way a group
    /// whose rate is subtracted from its parent's target, and a target derived
    /// from slave production (GCONINJE REIN, SALE or VREP), keep up with the
    /// rates the slaves report.  Its slave-side counterpart is
    /// receiveRefreshedGroupConstraintsFromMaster().
    void refreshAndSendGroupConstraints();

    /// \brief Slave-side: recompute the injection targets and production
    ///   limits in force for each slave group from the constraints just
    ///   received, and re-evaluate the group and field level UDQs that may
    ///   read them.  Called after every receive of group constraints: the
    ///   handshake at the start of a sync step and the replacement
    ///   constraints a master sends later in the sync step (see
    ///   receiveRefreshedGroupConstraintsFromMaster()).
    void refreshSlaveGroupTargets();

    /// \brief End-of-substep summary-data synchronisation.
    ///
    /// On the master, blocks for any pending slave production data so that
    /// the subsequent evalSummaryState() call sees up-to-date rates.  On
    /// the slave, ships production data to the master on the last substep
    /// of the sync step.  Called from timeStepSucceeded.
    void rescoupSyncSummaryData();

    /// \brief Master-side: send a single boolean to every activated slave
    ///   telling it whether the master will iterate the cross-rescoup
    ///   network exchange this sync timestep.  active = true iff at least
    ///   one master group is a leaf in the master's extended network (see
    ///   masterNetworkHasMasterGroupLeaves()).  Called from the master's
    ///   beginTimeStep first-substep handshake.
    ///
    /// Side effect: updates last_sent_master_group_node_pressures_is_final_
    /// (is_final = !active) so the master's own updateWellControlsAndNetworkIteration()
    /// gates pick up the initial state.
    void sendCoupledNetworkActiveStatus();

    /// \brief Master-side: compute per-master-group production targets and
    ///   injection limits, then dispatch them to each activated slave.
    ///
    /// Drives the full master-side target-distribution flow (pre-phase +
    /// Phase 1/2/3) via the constraint calculator helper.  Called from the
    /// master's beginTimeStep first-substep handshake, and again from
    /// refreshAndSendGroupConstraints() later in the sync step.
    void sendMasterGroupConstraintsToSlaves();

    /// \brief Send master-computed network-leaf node pressures to each
    ///   activated slave so the slave can apply them as dynamic THP
    ///   limits on its producers in the corresponding master groups.
    /// \param is_final True if this is the master's final pressure
    ///   send for the current sync timestep; false if the master is
    ///   iterating and expects updated rates back from the slave.
    ///
    /// Side effect: updates last_sent_master_group_node_pressures_is_final_.
    void sendMasterGroupNodePressuresToSlaves(bool is_final);

    /// \brief Master-side, tight reservoir-coupling only: from inside the
    ///   network inner sub-iteration loop, ship the freshly-computed node
    ///   pressures to the slaves and receive their updated rates, so the next
    ///   updatePressures() sees fresh leaf-node rates -- the per-iteration rate
    ///   feedback the loose (per-outer-iteration) coupling lacks.  Always a
    ///   non-final exchange: the inner loop cannot know whether the master's
    ///   outer network loop will iterate again, so termination (is_final=true)
    ///   is owned by the per-outer send in updateWellControlsAndNetworkIteration()
    ///   and by sendSlaveNetworkLoopTerminationSignal_().  No-op unless tight
    ///   coupling is active and masterIsInCoupledNetworkIteration().
    void maybeExchangeNetworkSubIterationWithSlaves();

    /// \brief Master-side: per master OUTER network iteration exchange, the
    ///   counterpart of maybeExchangeNetworkSubIterationWithSlaves().  In tight
    ///   coupling it emits only the single terminating (is_final) message --
    ///   the inner sub-loop already performed every non-final exchange, and a
    ///   non-final send here would just resend the same node pressures.  In
    ///   loose coupling it is the sole master<->slave exchange and runs every
    ///   outer iteration (send + receive while not final).  No-op unless
    ///   masterIsInCoupledNetworkIteration().
    /// \param more_network_update True if the master's outer network loop will
    ///   iterate again (network_.update() reported more updates needed); the
    ///   send is final when this is false.
    void maybeExchangeNetworkOuterIterationWithSlaves(bool more_network_update);

    /// \brief Slave-side counterpart of receiveSlaveGroupData().
    ///
    /// Collects current production rates, potentials and injection data
    /// from the slave's local groups and ships them to the master.  Called
    /// from the slave's beginTimeStep first-substep handshake and from
    /// rescoupSyncSummaryData() on the last substep of a sync step.
    void sendSlaveGroupDataToMaster();

    /// \brief RAII guard for the deferred-logger binding.
    /// Replaces the previous BlackoilWellModel::setupRescoupScopedLogger().
    std::optional<ReservoirCoupling::ScopedLoggerGuard> setupScopedLogger(DeferredLogger& local_logger);

    /// \brief Slave-side: store each slave group's effective injection target
    ///   as its GGIRT/GWIRT summary value, so that UDQs and the summary output
    ///   can use it.  The effective target is the master's, the deck's own, or
    ///   the smaller of the two, as the group's GRUPSLAV flag says; when the
    ///   deck's own applies, or no master target exists, the entry is erased.
    void storeSlaveGroupInjectionTargets();

    /// \brief Slave-side: store each slave group's production limits in force
    ///   as its GOPRT, GWPRT, GGPRT and GLPRT summary values, so that UDQs and
    ///   the summary output can use them.  The limit in force for a rate type
    ///   is the master's, the deck's own, or the smaller of the two, as the
    ///   group's GRUPSLAV flag says; when the deck's own applies, or the
    ///   master has no limit of that type, the entry is erased.
    void storeSlaveGroupProductionTargets();

    /// \brief Slave-side: give the slave groups the control modes of the master
    ///   targets they hold, after beginTimeStep() has restored the well and group
    ///   state committed after the previous time step.  The modes from the master
    ///   are otherwise set only in the first substep of a sync step, so a retried
    ///   substep would keep the old ones.
    void updateSlaveGroupCmodesAfterStateReset();

private:
    /// \brief The injection target in force for a slave group and phase, in SI:
    ///   the master's, the deck's, or the smaller of the two, as the GRUPSLAV
    ///   flag says.  Empty when the deck's own limit applies or no surface-rate
    ///   master target exists -- the summary evaluator then reads the schedule.
    std::optional<Scalar>
    effectiveSlaveGroupInjectionTarget_(const std::string& gname,
                                        const Phase phase,
                                        const int reportStepIdx,
                                        const ReservoirCoupling::CouplingInfo& rescoup,
                                        const SummaryState& summary_state) const;

    /// \brief The production limit in force for a slave group and rate type
    ///   (ORAT, WRAT, GRAT or LRAT), in SI: the master's, the deck's, or the
    ///   smaller of the two, as the GRUPSLAV flag says.  Empty when the
    ///   deck's own limit applies or the master has no limit of that type --
    ///   the summary evaluator then reads the schedule.
    std::optional<Scalar>
    effectiveSlaveGroupProductionTarget_(const std::string& gname,
                                         const Group::ProductionCMode cmode,
                                         const int reportStepIdx,
                                         const ReservoirCoupling::CouplingInfo& rescoup,
                                         const SummaryState& summary_state) const;

    /// \brief Per-slave variant of masterNetworkHasMasterGroupLeaves():
    ///   true iff at least one of the given slave's master groups is a
    ///   leaf node in the master's extended network.  This is what
    ///   determines whether *that* slave participates in the cross-rescoup
    ///   network exchange; the (public) global version is the OR over all
    ///   activated slaves and gates the master's own iteration.
    bool masterNetworkHasMasterGroupLeavesForSlave_(std::size_t slave_idx) const;

    /// \brief The surface injection rate target the slave's own schedule gives
    ///   a group for a phase (SI), 0 when the group has no injection control
    ///   for that phase.  What the summary evaluator reports for a group
    ///   without a target in force from the master.
    Scalar scheduleInjectionTarget_(const std::string& gname,
                                    const Phase phase,
                                    const int reportStepIdx,
                                    const SummaryState& summary_state) const;

    /// \brief The production rate limit the slave's own schedule gives a
    ///   group for a rate type (SI), as the summary evaluator reads it.  What
    ///   is reported for a group without a limit in force from the master.
    Scalar scheduleProductionTarget_(const std::string& gname,
                                     const Group::ProductionCMode cmode,
                                     const int reportStepIdx,
                                     const SummaryState& summary_state) const;

    /// \brief Slave-side: true iff this slave's own deck put the named group
    ///   into its own surface network as a fixed-pressure node.
    ///
    /// This is the condition under which a master-supplied node pressure may
    /// be imposed on the group at all: the pressure is the fixed pressure of
    /// the slave group's node in the *slave's* network, so the deck must have
    /// declared such a node (GRUPNET item 2, or NODEPROP item 2 for an
    /// extended network).  A slave that declares no network keeps its wells
    /// on their WCONPROD THP limits.
    bool slaveGroupIsFixedPressureNodeInOwnNetwork_(const std::string& group_name) const;

    /// \brief Slave-side: true iff every summary vector a UDQ DEFINE reads is
    ///   already in the summary state, so the DEFINE can be evaluated ahead of
    ///   the ordinary end-of-step evaluation (see evalGroupAndFieldUDQs()).
    ///
    /// The summary state is empty until the summary has been evaluated at
    /// the end of the first time step, apart from the group targets the slave
    /// primes before the early evaluation.  A DEFINE that reads a vector not
    /// there yet -- FGIP, say -- would fail, so it has to be left for the
    /// end-of-step evaluation, by which time the vector is in place.  The
    /// check errs on the side of leaving a DEFINE out: that only defers it,
    /// whereas evaluating it would abort the run.
    bool udqInputsAvailable_(const UDQDefine& def) const;

    /// \brief Slave-side: true iff the node of the group, or a node above it in the slave's
    ///   network that no node with a fixed pressure of its own lies between, is one of the
    ///   overridden nodes, i.e. the pressure of the group's node follows from the master's
    ///   pressure.  A well in such a group has the master's
    ///   pressure, plus the pressure drops in the branches below the overridden node, as
    ///   its THP limit.
    bool wellIsBelowOverriddenNode_(const std::string& group_name,
                                    const std::map<std::string, Scalar>& overrides) const;

    BlackoilWellModel<TypeTag>& well_model_;
    BlackoilWellModelNetwork<TypeTag>& network_;
    Simulator& simulator_;
    const ModelParameters& param_;

    // See lastSentMasterGroupNodePressuresIsFinal().
    bool last_sent_master_group_node_pressures_is_final_{true};
};

} // namespace Opm

#include "BlackoilWellModelRescoup_impl.hpp"

#endif // RESERVOIR_COUPLING_ENABLED
#endif // OPM_BLACKOILWELLMODEL_RESCOUP_HEADER_INCLUDED
