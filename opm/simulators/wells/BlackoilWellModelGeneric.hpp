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

#ifndef OPM_BLACKOILWELLMODEL_GENERIC_HEADER_INCLUDED
#define OPM_BLACKOILWELLMODEL_GENERIC_HEADER_INCLUDED

#include <opm/common/ErrorMacros.hpp>

#include <opm/output/data/GuideRateValue.hpp>

#include <opm/input/eclipse/Schedule/Group/GuideRate.hpp>
#include <opm/input/eclipse/Schedule/Well/PAvg.hpp>
#include <opm/input/eclipse/Schedule/Well/PAvgCalculator.hpp>
#include <opm/input/eclipse/Schedule/Well/PAvgCalculatorCollection.hpp>
#include <opm/input/eclipse/Schedule/Well/WellTestState.hpp>

#include <opm/simulators/flow/NewtonIterationContext.hpp>
#include <opm/simulators/utils/DeferredLoggingErrorHelpers.hpp>
#include <opm/simulators/wells/BlackoilWellModelGenericParameters.hpp>
#include <opm/simulators/wells/BlackoilWellModelWBP.hpp>
#include <opm/simulators/wells/ConnectionIndexMap.hpp>
#include <opm/simulators/wells/ParallelPAvgDynamicSourceData.hpp>
#include <opm/simulators/wells/ParallelWBPCalculation.hpp>
#include <opm/simulators/wells/ParallelWellInfo.hpp>
#include <opm/simulators/wells/PerforationData.hpp>
#include <opm/simulators/wells/WellFilterCake.hpp>
#include <opm/simulators/wells/WellPerformanceEventTracker.hpp>
#include <opm/simulators/wells/GroupStateHelper.hpp>
#include <opm/simulators/wells/WellProdIndexCalculator.hpp>
#include <opm/simulators/wells/WellTracerRate.hpp>
#include <opm/simulators/wells/WGState.hpp>

#include <algorithm>
#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include <fmt/format.h>


namespace Opm {
    class DeferredLogger;
    class EclipseState;
    template<typename Scalar, typename IndexTraits> class BlackoilWellModelGasLiftGeneric;
    template<typename Scalar, typename IndexTraits> class BlackoilWellModelNetworkGeneric;
    template<typename Scalar, typename IndexTraits> class GasLiftGroupInfo;
    template<typename Scalar, typename IndexTraits> class GasLiftSingleWellGeneric;
    template<class Scalar> class GasLiftWellState;
    class Events;
    class Group;
    class GuideRateConfig;
    class RegionVariableCollection;
    class RestartValue;
    class Schedule;
    struct SimulatorUpdate;
    class SummaryConfig;
    template<typename Scalar, typename IndexTraits> class VFPProperties;
    template<typename Scalar, typename IndexTraits> class WellInterfaceGeneric;
    template<typename Scalar, typename IndexTraits> class WellState;
} // namespace Opm

namespace Opm { namespace data {
    struct GroupData;
    struct GroupGuideRates;
    class GroupAndNetworkValues;
    struct NodeData;
}} // namespace Opm::data

namespace Opm::Parameters {

struct EnableTerminalOutput { static constexpr bool value = true; };

} // namespace Opm::Parameters

namespace Opm {

/// Class for handling the blackoil well model.
template<typename ScalarT, typename IndexTraitsT>
class BlackoilWellModelGeneric
{
    using GroupStateHelperType =  GroupStateHelper<ScalarT, IndexTraitsT>;
public:
    using Scalar = ScalarT;
    using IndexTraits = IndexTraitsT;

    BlackoilWellModelGeneric(Schedule& schedule,
                             BlackoilWellModelGasLiftGeneric<Scalar, IndexTraits>& gaslift,
                             BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>& network,
                             const SummaryState& summaryState,
                             const EclipseState& eclState,
                             const PhaseUsageInfo<IndexTraits>& phase_usage,
                             const Parallel::Communication& comm,
                             const NewtonIterationContext& iter_ctx);

    virtual ~BlackoilWellModelGeneric() = default;
    /// Leaf cell of a connection: its own LGR when it carries a grid number,
    /// the global grid otherwise.
    virtual int compressedIndexForConnection(const Connection& conn) const
    {
        if (conn.get_lgr_level() > 0) {
            throw std::runtime_error("compressedIndexForConnection: LGR connections need a CpGrid vanguard");
        }
        return this->compressedIndexForInterior(conn.global_index());
    }

    virtual int compressedIndexForInteriorLGR([[maybe_unused]] const std::string& lgr_tag,
                                              [[maybe_unused]] const Connection& conn) const
    {
        throw std::runtime_error("compressedIndexForInteriorLGR not implemented");
    }

    int numLocalWells() const;
    int numLocalWellsEnd() const;
    int numLocalNonshutWells() const;
    int numPhases() const;

    /// return true if wells are available in the reservoir
    bool wellsActive() const;

    //! \brief Returns true if well is defined and has connections on current rank.
    bool hasLocalWell(const std::string& wname) const;

    //! \brief Returns true if well is defined, open and has connections on current rank.
    bool hasOpenLocalWell(const std::string& well_name) const;

    // whether there exists any multisegment well open on this process
    bool anyMSWellOpenLocal() const;

    const std::vector<Well>& eclWells() const
    { return wells_ecl_; }

    bool terminalOutput() const
    { return terminal_output_; }

    const Well& getWellEcl(const std::string& well_name) const;
    std::vector<Well> getLocalWells(const int timeStepIdx) const;
    const Schedule& schedule() const { return schedule_; }
    const PhaseUsageInfo<IndexTraits>& phaseUsage() const { return phase_usage_info_; }
    const GroupState<Scalar>& groupState() const { return this->active_wgstate_.group_state; }
    std::vector<const WellInterfaceGeneric<Scalar, IndexTraits>*> genericWells() const
    { return {well_container_generic_.begin(), well_container_generic_.end()}; }

    std::vector<WellInterfaceGeneric<Scalar, IndexTraits>*> genericWells()
    { return well_container_generic_; }

    /*
      Immutable version of the currently active wellstate.
    */
    const WellState<Scalar, IndexTraits>& wellState() const
    {
        return this->active_wgstate_.well_state;
    }

    /*
      Mutable version of the currently active wellstate.
    */
    WellState<Scalar, IndexTraits>& wellState()
    {
        return this->active_wgstate_.well_state;
    }

    /*
      Snapshot / restore the full active well+group state (well_state,
      group_state, well_test_state).  Used to make a throwaway setup
      iteration state-neutral: the geomechanics fracture coupling re-runs a
      parent nonlinear iteration purely for its per-step setup side-effects
      and then restores solution(0) and the storage cache -- but that
      iteration also solves the wells, mutating the WGState.  For a
      MultisegmentWell that leaves the segment state inconsistent with the
      restored solution (the reported rate collapses to zero while the
      perforations keep injecting).  Wrapping the setup iteration in
      snapshotWGState()/restoreWGState() reverses the well solve too.
      Uses a separate local copy on purpose -- NOT last_valid_wgstate_,
      which is reserved for timestep-cut recovery.
    */
    WGState<Scalar, IndexTraits> snapshotWGState() const
    {
        return this->active_wgstate_;
    }

    void restoreWGState(WGState<Scalar, IndexTraits> wgstate)
    {
        this->active_wgstate_ = std::move(wgstate);
        // Update helper pointers to reference the restored active state.
        this->group_state_helper_.updateState(this->wellState(), this->groupState());
    }

    /*
      Will return the currently active nupcolWellState; must update
      the internal nupcol wellstate with updateNupcolWGState() first.

      Both const and non-const accessors are provided. The non-const
      accessor is required for the WellStateGuard pattern and pushWellState()
      in WellGroupHelper, which temporarily switches WellGroupHelper to use this state.
    */
    const WellState<Scalar, IndexTraits>& nupcolWellState() const
    {
        return this->nupcol_wgstate_.well_state;
    }
    WellState<Scalar, IndexTraits>& nupcolWellState()
    {
        return this->nupcol_wgstate_.well_state;
    }
    GroupState<Scalar>& groupState() { return this->active_wgstate_.group_state; }

    WellTestState& wellTestState() { return this->active_wgstate_.well_test_state; }

    const WellTestState& wellTestState() const { return this->active_wgstate_.well_test_state; }

    Scalar wellPI(const int well_index) const;
    Scalar wellPI(const std::string& well_name) const;

    void updateEclWells(const int timeStepIdx,
                        const SimulatorUpdate& sim_update,
                        const SummaryState& st);

    void initFromRestartFile(const RestartValue& restartValues,
                             std::unique_ptr<WellTestState> wtestState,
                             const std::size_t numCells,
                             bool enable_distributed_wells);

    void prepareDeserialize(int report_step,
                            const std::size_t numCells,
                            bool enable_distributed_wells);

    /*
      Will assign the internal member last_valid_well_state_ to the
      current value of the this->active_well_state_. The state stored
      with storeWellState() can then subsequently be recovered with the
      resetWellState() method.
    */
    void commitWGState();

    data::GroupAndNetworkValues groupAndNetworkData(const int reportStepIdx) const;

    // Snapshot dynamic state at start of timestep for failure recovery.
    //! \brief Snapshot the mutable well-model state at the start of a timestep.
    //!
    //! Everything a timestep can modify and that the next attempt must not
    //! inherit goes in here; see PrevTimestepState for what each member is for.
    //! Guide rates are deliberately absent: they are updated between timesteps,
    //! not during the Newton iterations, so a failed step leaves them untouched
    //! (GuideRate is also non-copyable).
    void advanceTimeLevel()
    {
        if (enable_state_rollback_) {
            this->prev_timestep_state_.wgstate = this->active_wgstate_;
            this->prev_timestep_state_.nupcol_wgstate = this->nupcol_wgstate_;
            this->prev_timestep_state_.closed_this_step = this->closed_this_step_;
            this->prev_timestep_state_.well_open_times = this->well_open_times_;
            this->prev_timestep_state_.well_close_times = this->well_close_times_;
            this->genNetwork_.commitState();
        }
    }

    //! \brief Restore the state captured at the start of the failing timestep.
    void updateFailed()
    {
        if (enable_state_rollback_) {
            this->active_wgstate_ = this->prev_timestep_state_.wgstate;
            this->nupcol_wgstate_ = this->prev_timestep_state_.nupcol_wgstate;
            this->closed_this_step_ = this->prev_timestep_state_.closed_this_step;
            this->well_open_times_ = this->prev_timestep_state_.well_open_times;
            this->well_close_times_ = this->prev_timestep_state_.well_close_times;
            this->genNetwork_.resetState();
            this->group_state_helper_.updateState(this->wellState(), this->groupState());
        }
    }

    void reportIntervalConnectionOilProduction(const double              dt,
                                               const std::size_t         conn_opt_ix,
                                               RegionVariableCollection& regVars) const;
    /// Shut down any single well
    /// Returns true if the well was actually found and shut.
    bool forceShutWellByName(const std::string& wellname,
                             const double simulation_time,
                             const bool dont_shut_grup_wells);

    const std::vector<PerforationData<Scalar>>& perfData(const int well_idx) const
    { return well_perf_data_[well_idx]; }

    const Parallel::Communication& comm() const { return comm_; }

    const EclipseState& eclipseState() const { return eclState_; }

    const SummaryState& summaryState() const { return summaryState_; }

    const GuideRate& guideRate() const { return guideRate_; }
    GuideRate& guideRate() { return guideRate_; }

    const std::map<std::string, double>& wellOpenTimes() const { return well_open_times_; }
    const std::map<std::string, double>& wellCloseTimes() const { return well_close_times_; }
    const WellGroupEvents& reportStepStartEvents() const { return report_step_start_events_; }

    std::vector<int> getCellsForConnections(const Well& well) const;

    /*!
     * \brief Register perforations of degrees of freedom that have no schedule
     *        connection.
     *
     * A fracture represented as auxiliary cells is perforated directly by degree of
     * freedom index; there is no COMPDAT record to route it through.  The perforations
     * are appended after the well's schedule connections when the perforation data is
     * (re)built, and registering them flags the well structure as dynamically changed so
     * the next beginTimeStep() rebuilds the local wells, their state and their equations
     * through the same path an ACTIONX-driven COMPDAT does.
     *
     * An empty list clears the well's auxiliary perforations.
     */
    void setAuxiliaryPerforations(const std::string& well,
                                  std::vector<PerforationData<Scalar>> perfs)
    {
        // Called for every well on every rank, so the reduction is collective.
        if (comm_.size() > 1 && comm_.max(static_cast<int>(!perfs.empty())) > 0) {
            OPM_THROW(std::runtime_error,
                      fmt::format("Well {}: perforations of auxiliary cells (embedded "
                                  "fracture cells) are not supported in parallel, for "
                                  "standard or multi-segment wells. Run on one process.",
                                  well));
        }

        auto& stored = this->auxiliary_perforations_[well];
        if (stored == perfs) {
            return; // nothing changed; do not force a structure rebuild
        }

        stored = std::move(perfs);
        this->wellStructureChangedDynamically_ = true;
    }

    bool reportStepStarts() const { return report_step_starts_; }

    void updateClosedWellsThisStep(const std::string& well_name) const
    {
        this->closed_this_step_.insert(well_name);
    }
    bool wasDynamicallyShutThisTimeStep(const std::string& well_name) const;

    /// A closure imposed to retry a failed timestep must survive OPEN requests.
    bool wasClosedForRetry(const std::string& well_name) const
    {
        return this->retry_shut_wells_.count(well_name) != 0;
    }

    void logPrimaryVars() const;

    template<class Serializer>
    void serializeOp(Serializer& serializer)
    {
        serializer(initial_step_);
        serializer(report_step_starts_);
        serializer(last_run_wellpi_);
        serializer(well_perf_data_);
        serializer(local_shut_wells_);
        serializer(closed_this_step_);
        serializer(guideRate_);
        serializer(genNetwork_);
        serializer(prev_inj_multipliers_);
        serializer(filter_cake_);
        serializer(active_wgstate_);
        serializer(last_valid_wgstate_);
        serializer(nupcol_wgstate_);
        serializer(switched_prod_groups_);
        serializer(switched_inj_groups_);
        serializer(closed_offending_wells_);
        serializer(gen_gaslift_);
        serializer(well_performance_event_tracker_);
    }

    bool operator==(const BlackoilWellModelGeneric& rhs) const;

    const ParallelWellInfo<Scalar>&
    parallelWellInfo(const std::size_t idx) const
    { return local_parallel_well_info_[idx].get(); }

    bool isOwner(const std::string& wname) const
    {
        return this->parallelWellSatisfies
            (wname, [](const auto& pwInfo) { return pwInfo.isOwner(); });
    }

    bool hasLocalCells(const std::string& wname) const
    {
        return this->parallelWellSatisfies
            (wname, [](const auto& pwInfo) { return pwInfo.hasLocalCells(); });
    }

    const ConnectionIndexMap& connectionIndexMap(const std::size_t idx)
    { return conn_idx_map_[idx]; }

    GroupStateHelperType& groupStateHelper() { return group_state_helper_; }
    const GroupStateHelperType& groupStateHelper() const { return group_state_helper_; }
    std::pair<int, int> getGroupFipnumAndPvtreg() const;

    virtual void calcResvCoeff(const int fipnum,
                               const int pvtreg,
                               const std::vector<Scalar>& production_rates,
                               std::vector<Scalar>& resv_coeff) const = 0;
    virtual void calcInjResvCoeff(const int fipnum,
                                  const int pvtreg,
                                  std::vector<Scalar>& resv_coeff) const = 0;

    const VFPProperties<Scalar,IndexTraits>& getVFPProperties() const
    {
        return *vfp_properties_;
    }

    void updateAndCommunicateGroupData(const int reportStepIdx,
                                       // we only want to update the wellgroup target
                                       // after the groups have found their controls
                                       const bool update_wellgrouptarget);

    /// @brief Recompute the group rates from the current well state.
    /// @details updateAndCommunicateGroupData() computes the group rates from
    ///   the NUPCOL well state, which is frozen after the first NUPCOL Newton
    ///   iterations of a time step.  Once the step has converged, this computes
    ///   them, and the group target reductions, from the converged well rates
    ///   instead, e.g. for a reservoir coupling slave to send to its master at
    ///   the end of a sync step.  Must be called on all ranks.
    void updateGroupRatesFromWellState(const int reportStepIdx);

    /// @brief Recompute the limited gas consumption of each group from the
    ///   current well state.
    /// @details updateAndCommunicateGroupData() limits the consumption to the
    ///   gas production of the NUPCOL well state.  Once the step has converged,
    ///   this limits it to the converged production, which is what the sales
    ///   check and the summary output use.  The other group rates, including
    ///   the reinjection rates, are not changed.  Must be called on all ranks.
    void updateGasConsumptionFromWellState(const int reportStepIdx);

    const NewtonIterationContext& iterationContext() const
    { return iter_ctx_; }

    const EclipseState& eclState() const
    { return eclState_; }

protected:
    /*
      The dynamic state of the well model is maintained with an instance
      of the WellState class. Currently we have
      three different wellstate instances:

       1. The currently active wellstate is in the active_well_state_
          member. That is the state which is mutated by the simulator.

       2. In the case timestep fails to converge and we must go back and
          try again with a smaller timestep we need to recover the last
          valid wellstate. This is maintained with the
          last_valid_well_state_ member and the functions
          commitWGState() and resetWellState().

        3. For the NUPCOL functionality we should either use the
           currently active wellstate or a wellstate frozen at max
           nupcol iterations. This is handled with the member
           nupcol_well_state_ and the updateNupcolWGState() function.
    */

    /*
      Will return the last good wellstate. This is typcially used when
      initializing a new report step where the Schedule object might
      have introduced new wells. The wellstate returned by
      prevWellState() must have been stored with the commitWGState()
      function first.
    */
    const WellState<Scalar, IndexTraits>& prevWellState() const
    {
        return this->last_valid_wgstate_.well_state;
    }

    const WGState<Scalar, IndexTraits>& prevWGState() const
    {
        return this->last_valid_wgstate_;
    }

    /*
      Will store a copy of the input argument well_state in the
      last_valid_well_state_ member, that state can then be recovered
      with a subsequent call to resetWellState().
    */
    void commitWGState(WGState<Scalar, IndexTraits> wgstate)
    {
        this->last_valid_wgstate_ = std::move(wgstate);
    }

    /*
      Will update the internal variable active_well_state_ to whatever
      was stored in the last_valid_well_state_ member. This function
      works in pair with commitWellState() which should be called first.
    */
    void resetWGState()
    {
        this->active_wgstate_ = this->last_valid_wgstate_;
        this->genNetwork_.resetState();
        // Update helper pointers to reference the restored active state
        this->group_state_helper_.updateState(this->wellState(), this->groupState());
    }

    /*
      Will store the current active wellstate in the nupcol_well_state_
      member. This can then be subsequently retrieved with accessor
      nupcolWellState().
    */
    void updateNupcolWGState()
    {
        this->nupcol_wgstate_ = this->active_wgstate_;
    }

    void reportGroupSwitching(DeferredLogger& local_deferredLogger) const;

    /// \brief Create the parallel well information
    /// \param wells The local wells from ECL schedule
    std::vector<std::reference_wrapper<ParallelWellInfo<Scalar>>>
    createLocalParallelWellInfo(const std::vector<Well>& wells);

    /// \brief Look up a well's parallel well information
    /// \param wname Well name
    /// \return Pointer to the well's information, or nullptr if the well is
    ///         not known to the parallel well bookkeeping.
    const ParallelWellInfo<Scalar>* findParallelWellInfo(const std::string& wname) const;

    /// \brief Look up a well's parallel well information for modification
    ///
    /// A non-const handle is genuinely needed: initializeWellPerfData() calls
    /// beginReset(), pushBackEclIndex() and endReset() on the entries that
    /// createLocalParallelWellInfo() hands it.
    /// \param wname Well name
    /// \return Pointer to the well's information, or nullptr if the well is
    ///         not known to the parallel well bookkeeping.
    ParallelWellInfo<Scalar>* findParallelWellInfo(const std::string& wname);

    /// \brief Add parallel well information for wells that entered the model
    ///        after start-up
    ///
    /// The parallel well bookkeeping is built once, from the wells known at
    /// the end of the schedule.  Wells introduced by WELSPECS inside an
    /// ACTIONX block are not among those, so they need an entry of their own
    /// before they can be used.
    ///
    /// Collective.  The schedule is replicated on all ranks, so every rank
    /// visits the same new wells in the same order, which is what the
    /// communicator split in ParallelWellInfo's constructor requires.
    ///
    /// \param reportStepIdx Report step whose well set to register
    void registerNewParallelWells(int reportStepIdx);
    void initializeWellProdIndCalculators();
    void initializeWellPerfData();

    /// Well models that add connections at run time may accept connection
    /// cells missing from the grid; by default that is an error.
    virtual bool continueOnMissingWellConnections() const
    { return false; }

    bool wasDynamicallyShutThisTimeStep(const std::size_t well_index) const;

    void updateWsolvent(const Group& group,
                        const int reportStepIdx,
                        const WellState<Scalar, IndexTraits>& wellState);
    void setWsolvent(const Group& group,
                     const int reportStepIdx,
                     Scalar wsolvent);

    /// Assign dynamic well status for each well owned by current rank
    ///
    /// \param[in,out] wsrpt Well solution object.  On exit, holds current
    /// values for \code data::Well::dynamicStatus \endcode.
    void assignDynamicWellStatus(data::Wells& wsrpt) const;

    /// Assign well performance evaluation indicators (WPWE0 .. WPWE7) for
    /// each well owned by the current rank.
    ///
    /// \param[in,out] wsrpt Well solution object.  On exit, holds current
    /// values for \code data::Well::performanceEvents \endcode.
    void assignWellPerformanceEventTracker(data::Wells& wsrpt) const;

    /// Dynamic status of the wells owned by the current rank, covering every
    /// connection of each well, including those in cells on other ranks.
    ///
    /// The deck status of each well and connection amended by the runtime
    /// decisions in WellState and WellTestState.
    WellStatusSnapshot wellStatusSnapshot() const;

    /// Assign basic result quantities for shut connections of wells owned
    /// by current rank.
    ///
    /// Mostly provided for summary file output purposes.  Applies to fully
    /// shut/stopped wells and shut connections of open/flowing wells.
    ///
    /// \param[in,out] wsrpt Well solution object.  On exit, also contains a
    /// few quantities, like the D factor, the Kh product and the CTF, for
    /// shut connections.
    ///
    /// \param[in] reportStepIndex Zero-based index of current report step.
    void assignShutConnections(data::Wells& wsrpt,
                               const int reportStepIndex) const;

    void assignWellTargets(data::Wells& wsrpt) const;
    void assignProductionWellTargets(const Well& well, data::WellControlLimits& limits) const;
    void assignInjectionWellTargets(const Well& well, data::WellControlLimits& limits) const;

    void assignGroupControl(const Group& group,
                            data::GroupData& gdata) const;
    void assignGroupValues(const int reportStepIdx,
                           std::map<std::string, data::GroupData>& gvalues) const;

    void calculateEfficiencyFactors(const int reportStepIdx);

    void checkGconsaleLimits(const Group& group,
                             WellState<Scalar, IndexTraits>& well_state,
                             const int reportStepIdx,
                             DeferredLogger& deferred_logger);

    void checkGEconLimits(const Group& group,
                          const double simulation_time,
                          const int report_step_idx,
                          DeferredLogger& deferred_logger);

    bool checkGroupHigherConstraints(const Group& group,
                                     DeferredLogger& deferred_logger,
                                     const int reportStepIdx,
                                     const bool update_group_switching_log);

    void inferLocalShutWells();

    void setRepRadiusPerfLength();

    virtual void computePotentials(const std::size_t widx,
                                   const WellState<Scalar, IndexTraits>& well_state_copy,
                                   std::string& exc_msg,
                                   ExceptionType::ExcEnum& exc_type) = 0;

    // Calculating well potentials for each well
    void updateWellPotentials(const int reportStepIdx,
                              const bool onlyAfterEvent,
                              const SummaryConfig& summaryConfig,
                              DeferredLogger& deferred_logger);

    void initInjMult();

    void updateInjMult(DeferredLogger& deferred_logger);
    void updateInjFCMult(DeferredLogger& deferred_logger);

    //! \brief Inverse formation volume factor of a canonical phase in a
    //! (local) cell, used to convert filtration concentrations given on a
    //! reservoir volume basis (WINJFCNC item 3 = RES).
    using InvBFunction = std::function<Scalar(int cell_index, unsigned canonical_phase)>;

    void updateFiltrationModelsPostStep(const double dt,
                                        const InvBFunction& inv_b,
                                        DeferredLogger& deferred_logger);

    void updateFiltrationModelsPreStep(DeferredLogger& deferred_logger);

    // create the well container
    virtual void createWellContainer(const int time_step) = 0;
    virtual void initWellContainer(const int reportStepIdx) = 0;

    virtual void calculateProductivityIndexValuesShutWells(const int reportStepIdx,
                                                           DeferredLogger& deferred_logger) = 0;
    virtual void calculateProductivityIndexValues(DeferredLogger& deferred_logger) = 0;

    void runWellPIScaling(const int reportStepIdx,
                          DeferredLogger& local_deferredLogger);

    /// \brief get compressed index for interior cells (-1, otherwise
    virtual int compressedIndexForInterior(int cartesian_cell_idx) const = 0;

    std::vector<std::vector<int>> getMaxWellConnections() const;

    std::vector<std::string> getWellsForTesting(const int timeStepIdx,
                                                const double simulationTime);

    using WellTracerRates = std::unordered_map<int, std::vector<WellTracerRate<Scalar>>>;
    void assignWellTracerRates(data::Wells& wsrpt,
                               const WellTracerRates& wellTracerRates,
                               const unsigned reportStep) const;

    using MswTracerRates = std::unordered_map<int, std::vector<MSWellTracerRate<Scalar>>>;
    void assignMswTracerRates(data::Wells& wsrpt,
                              const MswTracerRates& mswTracerRates,
                              const unsigned reportStep) const;

    void assignMassGasRate(data::Wells& wsrpt,
                           const Scalar gasDensity) const;

    Schedule& schedule_;

    const SummaryState& summaryState_;
    const EclipseState& eclState_;
    const Parallel::Communication& comm_;
    const BlackoilWellModelGenericParameters<Scalar> param_;
    const NewtonIterationContext& iter_ctx_;
    BlackoilWellModelGasLiftGeneric<Scalar, IndexTraits>& gen_gaslift_;
    BlackoilWellModelWBP<Scalar, IndexTraits> wbp_;

    const PhaseUsageInfo<IndexTraits>& phase_usage_info_;
    bool terminal_output_{false};
    bool wells_active_{false};
    bool initial_step_{};
    bool report_step_starts_{};
    bool deserialized_state_pending_{false};

    std::optional<int> last_run_wellpi_{};

    std::vector<Well> wells_ecl_;
    std::vector<std::vector<PerforationData<Scalar>>> well_perf_data_;

    // Times at which wells were opened (for WCYCLE)
    std::map<std::string, double> well_open_times_;

    // Times at which wells were shut (for WCYCLE)
    std::map<std::string, double> well_close_times_;

    std::vector<ConnectionIndexMap> conn_idx_map_{};
    std::function<bool(const std::string&)> not_on_process_{};

    // a vector of all the wells.
    std::vector<WellInterfaceGeneric<Scalar, IndexTraits>*> well_container_generic_{};

    std::vector<int> local_shut_wells_{};

    // Sorted on well name.  Held by pointer so that entries added for wells
    // that appear mid-run (ACTIONX) do not invalidate references handed out
    // earlier, e.g. those held by the well container and the well state.
    std::vector<std::unique_ptr<ParallelWellInfo<Scalar>>> parallel_well_info_;
    std::vector<std::reference_wrapper<ParallelWellInfo<Scalar>>> local_parallel_well_info_;

    std::vector<WellProdIndexCalculator<Scalar>> prod_index_calc_;

    std::vector<int> pvt_region_idx_;

    mutable std::unordered_set<std::string> closed_this_step_;

    // Wells force-shut between attempts of the current timestep. Deliberately
    // retained across rollback, and cleared on timestep success. Unlike a
    // timestamp, this distinguishes retry closures from restored closures and
    // closures made at the end of the previous accepted timestep. Checkpoints
    // are written after success, so this transient marker is not serialized.
    std::unordered_set<std::string> retry_shut_wells_;

    void closeWellForRetry(const std::string& well_name, double simulation_time);

    /// Consume an OPEN request for a closed well. Reopen the well and its
    /// completions unless the closure was imposed to retry the current timestep.
    void honorOpenRequest(const std::string& well_name,
                          Events& well_events,
                          double simulation_time);

    WellPerformanceEventTracker well_performance_event_tracker_;

    GuideRate guideRate_;
    std::unique_ptr<VFPProperties<Scalar, IndexTraits>> vfp_properties_{};

    // previous injection multiplier, it is used in the injection multiplier calculation for WINJMULT keyword
    std::unordered_map<std::string, std::vector<Scalar>> prev_inj_multipliers_;

    // Handling for filter cake injection multipliers
    std::unordered_map<std::string, WellFilterCake<Scalar, IndexTraits>> filter_cake_;

    /*
      The various wellState members should be accessed and modified
      through the accessor functions wellState(), prevWellState(),
      commitWellState(), resetWellState(), nupcolWellState() and
      updateNupcolWGState().
    */
    WGState<Scalar, IndexTraits> active_wgstate_;
    WGState<Scalar, IndexTraits> last_valid_wgstate_;
    WGState<Scalar, IndexTraits> nupcol_wgstate_;

    //! \brief Well-model state as it was at the start of the current timestep.
    //!
    //! Retaken by advanceTimeLevel() at the start of every timestep and only
    //! read by updateFailed(), so it never has to survive a restart and is not
    //! serialized.
    struct PrevTimestepState
    {
        explicit PrevTimestepState(const PhaseUsageInfo<IndexTraits>& pu)
            : wgstate(pu), nupcol_wgstate(pu)
        {}

        WGState<Scalar, IndexTraits> wgstate;        //!< well and group rates, pressures, controls
        WGState<Scalar, IndexTraits> nupcol_wgstate; //!< NUPCOL: the state group control targets are computed from
        std::unordered_set<std::string> closed_this_step; //!< wells shut by the solver during this step
        std::map<std::string, double> well_open_times;    //!< WCYCLE
        std::map<std::string, double> well_close_times;   //!< WCYCLE
    };

    PrevTimestepState prev_timestep_state_;
    GroupStateHelperType group_state_helper_;
    WellGroupEvents report_step_start_events_; //!< Well group events at start of report step

    bool wellStructureChangedDynamically_{false};

    //! Perforations of degrees of freedom outside the grid (fracture cells
    //! represented as auxiliary DOFs), per well.  Appended after the schedule
    //! connections in initializeWellPerfData().
    std::unordered_map<std::string, std::vector<PerforationData<Scalar>>> auxiliary_perforations_;

    // Store maps of group name and new group controls for output
    std::map<std::string, std::vector<Group::ProductionCMode>> switched_prod_groups_;
    std::map<std::string, std::array<std::vector<Group::InjectionCMode>, 3>> switched_inj_groups_;
    // Store map of group name and close offending well for output
    std::map<std::string, std::pair<std::string, std::string>> closed_offending_wells_;

    BlackoilWellModelNetworkGeneric<Scalar,IndexTraits>& genNetwork_;
    bool enable_state_rollback_{false};

    /// Effective status applied during time-step setup to a well closed in
    /// WellTestState.
    WellStatus closedWellStatus(const Well& well_ecl) const;

private:
    WellInterfaceGeneric<Scalar, IndexTraits>* getGenWell(const std::string& well_name);

    /// @brief Compute the group rates (REIN, VREP, injection reservoir and
    ///   surface, network leaf node and production rates) from the well state
    ///   the group state helper currently uses.  Rank-local; the caller sums
    ///   them over the ranks with GroupState::communicate_rates().
    void updateGroupRates_(const Group& fieldGroup);

    /// @brief Limit the gas consumption of each group to its production plus
    ///   import, and take it out of the reinjection rates.  Call after
    ///   GroupState::communicate_rates(), which makes those rates global.
    void updateGasConsumption_(const int reportStepIdx);

    template <typename Iter, typename Body>
    void wellUpdateLoop(Iter first, Iter last, const int timeStepIdx, Body&& body);

    void updateEclWellsConstraints(const int timeStepIdx,
                                   const SimulatorUpdate& sim_update,
                                   const SummaryState& st);

    void updateEclWellsCTFFromAction(const int timeStepIdx,
                                     const SimulatorUpdate& sim_update);

    /// Check if a well satisfies a particular MPI condition
    ///
    /// Common conditions in this context are whether or not a named well is
    /// owned by the current rank or has connections on the current rank.
    ///
    /// \tparam Predicate Condition predicate function type.
    ///
    /// \param[in] wname Well name.
    ///
    /// \param[in] p Predicate function implementing the specific condition.
    ///
    /// \return Whether or not \p wname is a parallel well and, if so, if it
    /// satisfies the condition \p p.
    template <typename Predicate>
    bool parallelWellSatisfies(const std::string& wname, Predicate&& p) const
    {
        const auto* pwInfo = this->findParallelWellInfo(wname);

        return (pwInfo != nullptr) && p(*pwInfo);
    }

    /// Run caller-defined code for each well owned by current rank
    ///
    /// 'const' version.
    ///
    /// \tparam LoopBody Call-back type for user-defined code.  Expected to
    /// support a function call operator of the form
    /// \code
    ///   void operator()(const std::size_t i, const Well& well) const
    /// \endcode
    /// which will be invoked for each well owned by the local process.  The
    /// parameters are the index into \c wells_ecl_ and the object at that
    /// index, respectively.
    ///
    /// \param[in] loopBody Call-back function.  Typically defined as a
    /// lambda expression.
    template <typename LoopBody>
    void loopOwnedWells(LoopBody&& loopBody) const;
};

} // namespace Opm

#endif
