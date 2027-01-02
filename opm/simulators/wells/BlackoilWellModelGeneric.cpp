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

#include <opm/simulators/wells/BlackoilWellModelGeneric.hpp>

#include <opm/common/ErrorMacros.hpp>
#include <opm/common/TimingMacros.hpp>

#include <opm/output/data/GuideRateValue.hpp>
#include <opm/output/data/Groups.hpp>
#include <opm/output/data/Wells.hpp>

#include <opm/output/eclipse/RegionVariableCollection.hpp>
#include <opm/output/eclipse/RestartValue.hpp>

#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/EclipseState/SummaryConfig/SummaryConfig.hpp>

#include <opm/input/eclipse/Schedule/Action/SimulatorUpdate.hpp>
#include <opm/input/eclipse/Schedule/MSW/makeMSWellFromStandardWell.hpp>
#include <opm/input/eclipse/Schedule/Group/GConSale.hpp>
#include <opm/input/eclipse/Schedule/Group/GroupEconProductionLimits.hpp>
#include <opm/input/eclipse/Schedule/Group/GConSump.hpp>
#include <opm/input/eclipse/Schedule/Group/GuideRateConfig.hpp>
#include <opm/input/eclipse/Schedule/Group/GuideRate.hpp>
#include <opm/input/eclipse/Schedule/Network/Balance.hpp>
#include <opm/input/eclipse/Schedule/Network/ExtNetwork.hpp>
#include <opm/input/eclipse/Schedule/Events.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/ScheduleTypes.hpp>
#include <opm/input/eclipse/Schedule/Well/NameOrder.hpp>
#include <opm/input/eclipse/Schedule/Well/WellConnections.hpp>
#include <opm/input/eclipse/Schedule/Well/WellTestConfig.hpp>

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/models/utils/parametersystem.hpp>

#include <opm/material/fluidsystems/BlackOilDefaultFluidSystemIndices.hpp>

#include <opm/simulators/flow/FlowProblemParameters.hpp>
#include <opm/simulators/utils/DeferredLogger.hpp>
#include <opm/simulators/wells/BlackoilWellModelConstraints.hpp>
#include <opm/simulators/wells/BlackoilWellModelGasLift.hpp>
#include <opm/simulators/wells/BlackoilWellModelGuideRates.hpp>
#include <opm/simulators/wells/BlackoilWellModelNetworkGeneric.hpp>
#include <opm/simulators/wells/BlackoilWellModelRestart.hpp>
#include <opm/simulators/wells/GasLiftStage2.hpp>
#include <opm/simulators/wells/GroupEconomicLimitsChecker.hpp>
#include <opm/simulators/wells/InjectedPhase.hpp>
#include <opm/simulators/wells/ParallelWBPCalculation.hpp>
#include <opm/simulators/wells/VFPProperties.hpp>
#include <opm/simulators/wells/WellFilterCake.hpp>
#include <opm/simulators/wells/GroupStateHelper.hpp>
#include <opm/simulators/wells/WellInterfaceGeneric.hpp>
#include <opm/simulators/wells/WellState.hpp>

#if HAVE_MPI
#include <opm/simulators/utils/MPISerializer.hpp>
#endif

#include <algorithm>
#include <cmath>
#include <cassert>
#include <functional>
#include <iterator>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <fmt/format.h>

namespace Opm {

template<typename Scalar, typename IndexTraits>
BlackoilWellModelGeneric<Scalar, IndexTraits>::
BlackoilWellModelGeneric(Schedule& schedule,
                         BlackoilWellModelGasLiftGeneric<Scalar, IndexTraits>& gaslift,
                         BlackoilWellModelNetworkGeneric<Scalar, IndexTraits>& network,
                         const SummaryState& summaryState,
                         const EclipseState& eclState,
                         const PhaseUsageInfo<IndexTraits>& pu,
                         const Parallel::Communication& comm,
                         const NewtonIterationContext& iter_ctx)
    : schedule_(schedule)
    , summaryState_(summaryState)
    , eclState_(eclState)
    , comm_(comm)
    , iter_ctx_(iter_ctx)
    , gen_gaslift_(gaslift)
    , wbp_(*this)
    , phase_usage_info_(pu)
    , terminal_output_(comm_.rank() == 0 &&
                       Parameters::Get<Parameters::EnableTerminalOutput>())
    , guideRate_(schedule)
    , active_wgstate_(pu)
    , last_valid_wgstate_(pu)
    , nupcol_wgstate_(pu)
    , prev_timestep_state_(pu)
    , group_state_helper_(this->wellState(),
                          this->groupState(),
                          this->schedule(),
                          summaryState,
                          guideRate_,
                          pu,
                          comm,
                          terminal_output_)
    , genNetwork_(network)
    , enable_state_rollback_(Parameters::Get<Parameters::EnableStateRollback>())
{

    const auto numProcs = comm_.size();
    this->not_on_process_ = [this, numProcs](const std::string& well) {
        if (numProcs == decltype(numProcs){1}) {
            return false;
        }

        // Recall: false indicates NOT active!
        const auto* pwInfo = this->findParallelWellInfo(well);

        return (pwInfo == nullptr) || !pwInfo->hasLocalCells();
    };
}

template<typename Scalar, typename IndexTraits>
int BlackoilWellModelGeneric<Scalar, IndexTraits>::
numLocalWells() const
{
    return wells_ecl_.size();
}

template<typename Scalar, typename IndexTraits>
int BlackoilWellModelGeneric<Scalar, IndexTraits>::
numPhases() const
{
    return phase_usage_info_.numActivePhases();
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelGeneric<Scalar, IndexTraits>::
hasLocalWell(const std::string& wname) const
{
    return std::ranges::any_of(this->wells_ecl_,
                               [&wname](const Well& well)
                               { return well.name() == wname; });
}

template<typename Scalar, typename IndexTraits>
bool
BlackoilWellModelGeneric<Scalar, IndexTraits>::
hasOpenLocalWell(const std::string& wname) const
{
    return std::ranges::any_of(well_container_generic_,
                               [&wname](const auto* elem) -> bool
                               { return elem->name() == wname; });
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelGeneric<Scalar, IndexTraits>::
wellsActive() const
{
    return wells_active_;
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelGeneric<Scalar, IndexTraits>::
anyMSWellOpenLocal() const
{
    return std::ranges::any_of(wells_ecl_,
                               [](const auto& well)
                               { return well.isMultiSegment(); });
}

template<typename Scalar, typename IndexTraits>
const Well& BlackoilWellModelGeneric<Scalar, IndexTraits>::
getWellEcl(const std::string& well_name) const
{
    // finding the iterator of the well in wells_ecl
    const auto well_ecl =
        std::ranges::find_if(wells_ecl_,
                             [&well_name](const Well& elem) -> bool
                             { return elem.name() == well_name; });

    assert(well_ecl != wells_ecl_.end());

    return *well_ecl;
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
initFromRestartFile(const RestartValue& restartValues,
                    std::unique_ptr<WellTestState> wtestState,
                    const std::size_t numCells,
                    bool enable_distributed_wells)
{
    // The restart step value is used to identify wells present at the given
    // time step. Wells that are added at the same time step as RESTART is initiated
    // will not be present in a restart file. Use the previous time step to retrieve
    // wells that have information written to the restart file.
    const int report_step = std::max(eclState_.getInitConfig().getRestartStep() - 1, 0);

    const auto& config = this->schedule()[report_step].guide_rate();

    // wells_ecl_ should only contain wells on this processor.
    this->registerNewParallelWells(report_step);
    wells_ecl_ = getLocalWells(report_step);
    this->local_parallel_well_info_ = createLocalParallelWellInfo(wells_ecl_);

    this->initializeWellProdIndCalculators();
    initializeWellPerfData();

    const bool handle_ms_well = param_.use_multisegment_well_ && anyMSWellOpenLocal();
    // Resize for restart step
    this->wellState().resize(this->wells_ecl_, this->local_parallel_well_info_,
                             this->schedule(), handle_ms_well, numCells,
                             this->well_perf_data_, this->summaryState_, enable_distributed_wells,
                             this->eclState().getSimulationConfig().isThermal());

    BlackoilWellModelRestart(*this).
        loadRestartData(restartValues.wells,
                        restartValues.grp_nwrk,
                        handle_ms_well,
                        this->wellState(),
                        this->groupState());

    // Reconstruct the retained network THP limit, which the restart file does
    // not carry. A well is attached to the network when its group is a network
    // node, and detached once it is not, for instance after WELSPECS moved it
    // to a non-network group. Attached wells recover their limit from the
    // restored node pressures; a detached well must recover it from itself: a
    // THP-controlled well enforces its limit as ws.thp, so the restart THP is
    // that limit, unless it matches the schedule limit. In that case the well
    // runs on its own limit and seeding would freeze it against later (UDA)
    // updates. A limit that was inactive when the restart was written, e.g. on
    // a rate-controlled well, cannot be recovered. A well without a VFP table
    // cannot be put under THP control, so nothing is reconstructed for it.
    // The network.active() test asks whether the deck defines a network at
    // all; without it a restart would put ordinary THP wells in network-free
    // decks on the dynamic-THP-limit path.
    if (const auto& network = this->schedule()[report_step].network(); network.active()) {
        for (const auto& well : wells_ecl_) {
            if (!well.isProducer() || !well.predictionMode() ||
                well.vfp_table_number() <= 0 ||
                network.has_node(well.groupName()))
            {
                continue;
            }
            auto& ws = this->wellState().well(well.name());
            if (ws.production_cmode != Well::ProducerCMode::THP || !(ws.thp > 0.0)) {
                continue;
            }
            const Scalar schedule_limit = well.productionControls(summaryState_).thp_limit;
            // Relative tolerance for the unit round-trip through the restart file.
            const Scalar tol = 1e-7 * std::max(std::abs(ws.thp), std::abs(schedule_limit));
            if (std::abs(ws.thp - schedule_limit) > tol) {
                ws.network_thp_limit = ws.thp;
            }
        }
    }

    if (config.has_model()) {
        // Restart files that do not hold the time of the last guide rate
        // update give zero, the start of the simulation.
        const auto last_update =
            restartValues.grp_nwrk.guideRateLastUpdate.value_or(0.0);

        BlackoilWellModelRestart(*this).
            loadRestartGuideRates(report_step,
                                  config.model().target(),
                                  restartValues.wells,
                                  last_update,
                                  this->guideRate_);

        BlackoilWellModelRestart(*this).
            loadRestartGuideRates(report_step,
                                  config,
                                  restartValues.grp_nwrk.groupData,
                                  last_update,
                                  this->guideRate_);

        this->guideRate_.updateGuideRateExpiration(this->schedule().seconds(report_step), report_step);
    }

    this->active_wgstate_.wtest_state(std::move(wtestState));
    this->commitWGState();
    initial_step_ = false;
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
prepareDeserialize(int report_step, const std::size_t numCells, bool enable_distributed_wells)
{
    // wells_ecl_ should only contain wells on this processor.
    this->registerNewParallelWells(report_step);
    wells_ecl_ = getLocalWells(report_step);
    this->local_parallel_well_info_ = createLocalParallelWellInfo(wells_ecl_);

    this->initializeWellProdIndCalculators();
    initializeWellPerfData();

    // Resize unconditionally, including when this rank has no local wells at
    // report_step. Skipping it there leaves the PREVIOUS call's well state in
    // place, so the well state no longer describes report_step and a
    // subsequent deserialization fails on the size check in
    // WellState::serializeOp.
    //
    // A forward restart never notices, because it deserializes one step into a
    // fresh model. Walking a run backwards does: a rank goes from "has wells"
    // to "has none" as it moves to earlier report steps, and a stale non-empty
    // well state survives into a step whose stored state is empty. Norne, where
    // wells are drilled progressively, hits this; decks whose wells all exist
    // from step 0 (SPE1, SPE9) never do.
    //
    // WellState::resize handles an empty well list correctly - base_init clears
    // the well container and init returns early after the bookkeeping.
    const bool handle_ms_well = param_.use_multisegment_well_ &&
                                !this->wells_ecl_.empty() && anyMSWellOpenLocal();
    this->wellState().resize(this->wells_ecl_, this->local_parallel_well_info_,
                             this->schedule(), handle_ms_well, numCells,
                             this->well_perf_data_, this->summaryState_, enable_distributed_wells,
                             this->eclState().getSimulationConfig().isThermal());
    this->wellState().clearWellRates();
    this->commitWGState();
    this->updateNupcolWGState();
    this->deserialized_state_pending_ = true;
}

template<typename Scalar, typename IndexTraits>
std::vector<Well> BlackoilWellModelGeneric<Scalar, IndexTraits>::
getLocalWells(const int timeStepIdx) const
{
    auto w = std::vector<Well>{};

    auto wnames = this->schedule().wellNames(timeStepIdx);
    std::erase_if(wnames, this->not_on_process_);

    w.reserve(wnames.size());

    std::ranges::transform(wnames, std::back_inserter(w),
                           [&st = this->schedule()[timeStepIdx]]
                           (const std::string& wname)
                           { return st.wells(wname); });

    // Optionally turn plain single-segment wells into multisegment wells so the
    // wellbore hydrostatic head is solved implicitly. No-op for wells that are
    // already multisegment.
    const auto& convert = this->param_.convert_to_multisegment_well_;
    if (convert == "per-connection") {
        // One linear tubing with a segment per connection: a pressure unknown
        // per perforation, so the head between perforations is solved for.
        constexpr double tubing_diameter = 0.1524; // 6"
        const auto& units = this->schedule().getUnits();
        for (auto& well : w) {
            well = makeMultiSegmentWellPerConnection(well, units, tubing_diameter);
        }
    }
    else if (convert != "none") {
        OPM_THROW(std::runtime_error,
                  fmt::format("Unknown value '{}' for ConvertToMultisegmentWell. "
                              "Valid values are 'none' and 'per-connection'.",
                              convert));
    }

    return w;
}

template<typename Scalar, typename IndexTraits>
std::vector<std::reference_wrapper<ParallelWellInfo<Scalar>>>
BlackoilWellModelGeneric<Scalar, IndexTraits>::
createLocalParallelWellInfo(const std::vector<Well>& wells)
{
    std::vector<std::reference_wrapper<ParallelWellInfo<Scalar>>> local_parallel_well_info;
    local_parallel_well_info.reserve(wells.size());
    for (const auto& well : wells)
    {
        auto* pwell = this->findParallelWellInfo(well.name());
        if (pwell == nullptr) {
            OPM_THROW(std::logic_error,
                      fmt::format("No parallel well information registered "
                                  "for well {}", well.name()));
        }
        local_parallel_well_info.push_back(std::ref(*pwell));
    }
    return local_parallel_well_info;
}

template<typename Scalar, typename IndexTraits>
const ParallelWellInfo<Scalar>*
BlackoilWellModelGeneric<Scalar, IndexTraits>::
findParallelWellInfo(const std::string& wname) const
{
    auto pwell = std::lower_bound(this->parallel_well_info_.begin(),
                                  this->parallel_well_info_.end(), wname,
                                  [](const auto& pwInfo, const std::string& name)
                                  { return pwInfo->name() < name; });

    return ((pwell == this->parallel_well_info_.end()) ||
            ((*pwell)->name() != wname))
        ? nullptr
        : pwell->get();
}

template<typename Scalar, typename IndexTraits>
ParallelWellInfo<Scalar>*
BlackoilWellModelGeneric<Scalar, IndexTraits>::
findParallelWellInfo(const std::string& wname)
{
    // No const_cast needed to share the const overload's lookup: the elements
    // are unique_ptrs, and constness of the pointer does not carry to the
    // pointee, so get() already yields a mutable ParallelWellInfo.
    auto pwell = std::lower_bound(this->parallel_well_info_.begin(),
                                  this->parallel_well_info_.end(), wname,
                                  [](const auto& pwInfo, const std::string& name)
                                  { return pwInfo->name() < name; });

    return ((pwell == this->parallel_well_info_.end()) ||
            ((*pwell)->name() != wname))
        ? nullptr
        : pwell->get();
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
registerNewParallelWells(const int reportStepIdx)
{
    auto added = false;

    for (const auto& wname : this->schedule().wellNames(reportStepIdx)) {
        if (this->findParallelWellInfo(wname) != nullptr) {
            continue;
        }

        const auto& well = this->schedule()[reportStepIdx].wells(wname);

        // A well drilled by an action is not part of the grid partitioning,
        // so we have to work out here whether it perforates cells on this
        // rank.
        const auto hasLocalCells = std::ranges::
            any_of(well.getConnections(), [this, &well](const Connection& conn)
            {
                const auto active_index = well.is_lgr_well()
                    ? this->compressedIndexForInteriorLGR
                        (well.get_lgr_well_tag().value(), conn)
                    : this->compressedIndexForInterior(conn.global_index());

                return active_index >= 0;
            });

        this->parallel_well_info_.push_back
            (std::make_unique<ParallelWellInfo<Scalar>>
             (std::make_pair(wname, hasLocalCells), this->comm_));

        added = true;
    }

    if (added) {
        std::ranges::sort(this->parallel_well_info_, {},
                          [](const auto& pwInfo) { return pwInfo->name(); });
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
initializeWellProdIndCalculators()
{
    this->prod_index_calc_.clear();
    this->prod_index_calc_.reserve(this->wells_ecl_.size());
    for (const auto& well : this->wells_ecl_) {
        this->prod_index_calc_.emplace_back(well);
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
initializeWellPerfData()
{
    well_perf_data_.resize(wells_ecl_.size());

    this->conn_idx_map_.clear();
    this->conn_idx_map_.reserve(wells_ecl_.size());

    int well_index = 0;

    for (const auto& well : wells_ecl_) {
        int connection_index = 0;

        // INVALID_ECL_INDEX marks no above perf available
        int connection_index_above = ParallelWellInfo<Scalar>::INVALID_ECL_INDEX;

        well_perf_data_[well_index].clear();
        well_perf_data_[well_index].reserve(well.getConnections().size());

        auto& connIdxMap = this->conn_idx_map_
            .emplace_back(well.getConnections().size());

        CheckDistributedWellConnections checker {
            well, this->local_parallel_well_info_[well_index].get()
        };

        bool hasFirstConnection = false;
        bool firstOpenConnection = true;

        auto& parallelWellInfo = this->local_parallel_well_info_[well_index].get();
        parallelWellInfo.beginReset();


        for (const auto& connection : well.getConnections()) {

            const int active_index = well.is_lgr_well()
                ? compressedIndexForInteriorLGR(well.get_lgr_well_tag().value(), connection)
                : this->compressedIndexForInterior(connection.global_index());
            const auto connIsOpen =
                connection.state() == Connection::State::OPEN;

            if (active_index >= 0) {
                connIdxMap.addActiveConnection(connection_index, connIsOpen);
            }

            if ((connIsOpen && (active_index >= 0)) || !connIsOpen) {
                checker.connectionFound(connection_index);
            }

            if (connIsOpen) {
                if (active_index >= 0) {
                    if (firstOpenConnection) {
                        hasFirstConnection = true;
                    }

                    auto& pd = well_perf_data_[well_index].emplace_back();

                    pd.cell_index = active_index;
                    pd.connection_transmissibility_factor = connection.CF();
                    pd.satnum_id = connection.satTableId();
                    pd.ecl_index = connection_index;
                    // Connection::get_lgr_level() is the Connection's grid identity
                    pd.grid_id = connection.get_lgr_level();

                    // Connection::global_index() is the linearised Cartesian cell index relative to the grid
                    pd.global_index = connection.global_index();

                    parallelWellInfo.pushBackEclIndex(connection_index_above,
                                                      connection_index);
                }

                firstOpenConnection = false;

                // Next time this index is the one above as each open
                // connection is stored somewhere.
                connection_index_above = connection_index;
            }
            else if (connection.state() != Connection::State::SHUT) {
                OPM_THROW(std::runtime_error,
                          fmt::format("Connection state '{}' not handled",
                                      Connection::State2String(connection.state())));
            }

            // Note: we rely on the connections being filtered!  I.e., there
            // are only connections to active cells in the global grid.
            ++connection_index;
        }

        parallelWellInfo.endReset();

        checker.checkAllConnectionsFound();

        parallelWellInfo.communicateFirstPerforation(hasFirstConnection);

        ++well_index;
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
checkGEconLimits(
        const Group& group,
        const double simulation_time,
        const int report_step_idx,
        DeferredLogger& deferred_logger)
{
     // call recursively down the group hiearchy
    for (const std::string& group_name : group.groups()) {
        checkGEconLimits( schedule().getGroup(group_name, report_step_idx),
                          simulation_time, report_step_idx, deferred_logger);
    }

    // check if gecon is used for this group
    if (!schedule()[report_step_idx].gecon().has_group(group.name())) {
        return;
    }

    GroupEconomicLimitsChecker<Scalar, IndexTraits> checker {
        *this, wellTestState(), group, simulation_time, report_step_idx, deferred_logger
    };
    if (checker.minOilRate() || checker.minGasRate()) {
        checker.closeWells();
    }
    else {
        const auto ratio_details = checker.ratioViolation();
        if (ratio_details.has_value()) {
            checker.doWorkOver(ratio_details.value());
        }
    }
    if (checker.endRun() && (checker.numProducersOpenInitially() >= 1)
                             && (checker.numProducersOpen() == 0))
    {
        checker.activateEndRun();
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
checkGconsaleLimits(const Group& group,
                    WellState<Scalar, IndexTraits>& well_state,
                    const int reportStepIdx,
                    DeferredLogger& deferred_logger)
{
     // call recursively down the group hiearchy
    for (const std::string& groupName : group.groups()) {
        checkGconsaleLimits( schedule().getGroup(groupName, reportStepIdx), well_state, reportStepIdx, deferred_logger);
    }

    // only for groups with gas injection controls
    if (!group.hasInjectionControl(Phase::GAS)) {
        return;
    }

    // check if gconsale is used for this group
    if (!schedule()[reportStepIdx].gconsale().has(group.name()))
        return;

    std::string ss;

    const auto& gconsale = schedule()[reportStepIdx].gconsale().get(group.name(), summaryState_);
    const Group::ProductionCMode& oldProductionControl = this->groupState().production_control(group.name());

    const int gasPos = phase_usage_info_.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx);
    Scalar production_rate = this->groupStateHelper().sumWellSurfaceRates(
        group, gasPos, /*is_injector=*/false
    );
    Scalar injection_rate = this->groupStateHelper().sumWellSurfaceRates(
        group, gasPos, /*is_injector=*/true
    );
    // sum over all nodes
    injection_rate = comm_.sum(injection_rate);
    production_rate = comm_.sum(production_rate);

    Scalar sales_rate = production_rate - injection_rate;
    Scalar production_target = gconsale.sales_target + injection_rate;

    // add import rate and subtract consumption rate for group for gas
    if (phase_usage_info_.phaseIsActive(IndexTraits::gasPhaseIdx)) {
        const auto& [requested_consumption, import_rate] = this->groupState().gconsump_rates(group.name());
        // Use the limited consumption, like the reinjection rate that the SALE
        // injection target is computed from.
        const Scalar consumption_rate = this->groupState()
            .gconsump_limited_rate(group.name()).value_or(requested_consumption);
        sales_rate += import_rate;
        sales_rate -= consumption_rate;
        production_target -= import_rate;
        production_target += consumption_rate;
    }

    if (sales_rate > gconsale.max_sales_rate) {
        switch (gconsale.max_proc) {
        case GConSale::MaxProcedure::NONE: {
            if (oldProductionControl != Group::ProductionCMode::GRAT && oldProductionControl != Group::ProductionCMode::NONE) {
                ss = fmt::format("Group sales exceed maximum limit, but the action is NONE for {}. Nothing happens",
                                 group.name());
            }
            break;
            }
        case GConSale::MaxProcedure::CON: {
            OPM_DEFLOG_THROW(std::runtime_error, "Group " + group.name() + "GCONSALE exceed limit CON not implemented", deferred_logger);
            break;
        }
        case GConSale::MaxProcedure::CON_P: {
            OPM_DEFLOG_THROW(std::runtime_error, "Group " + group.name() + "GCONSALE exceed limit CON_P not implemented", deferred_logger);
            break;
        }
        case GConSale::MaxProcedure::WELL: {
            OPM_DEFLOG_THROW(std::runtime_error, "Group " + group.name() + "GCONSALE exceed limit WELL not implemented", deferred_logger);
            break;
        }
        case GConSale::MaxProcedure::PLUG: {
            OPM_DEFLOG_THROW(std::runtime_error, "Group " + group.name() + "GCONSALE exceed limit PLUG not implemented", deferred_logger);
            break;
        }
        case GConSale::MaxProcedure::MAXR: {
            OPM_DEFLOG_THROW(std::runtime_error, "Group " + group.name() + "GCONSALE exceed limit MAXR not implemented", deferred_logger);
            break;
        }
        case GConSale::MaxProcedure::END: {
            OPM_DEFLOG_THROW(std::runtime_error, "Group " + group.name() + "GCONSALE exceed limit END not implemented", deferred_logger);
            break;
        }
        case GConSale::MaxProcedure::RATE: {
            this->groupState().production_control(group.name(), Group::ProductionCMode::GRAT);
            ss = fmt::format("Maximum GCONSALE limit violated for {}. "
                             "The group is switched from {} to {} "
                             "and limited by the maximum sales rate after "
                             "consumption and import are considered",
                             group.name(),
                             Group::ProductionCMode2String(oldProductionControl),
                             Group::ProductionCMode2String(Group::ProductionCMode::GRAT));
            this->groupState().update_grat_sales_target(group.name(), production_target);
            break;
        }
        default:
            OPM_DEFLOG_THROW(std::runtime_error,
                             "Invalid procedure for maximum rate limit selected for group " + group.name(),
                             deferred_logger);
        }
    }
    if (sales_rate < gconsale.min_sales_rate) {
        const Group::ProductionCMode& currentProductionControl = this->groupState().production_control(group.name());
        if ( currentProductionControl == Group::ProductionCMode::GRAT ) {
            ss = fmt::format("Group {} has sale rate less then minimum permitted value and is under GRAT control.\n"
                             "The GRAT is increased to meet the sales minimum rate.",
                             group.name());
            this->groupState().update_grat_sales_target(group.name(), production_target);
        //} else if () {//TODO add action for WGASPROD
        //} else if () {//TODO add action for drilling queue
        } else {
            ss = fmt::format("Group {} has sale rate less then minimum permitted value but cannot increase the group production rate \n"
                             "or adjust gas production using WGASPROD or drill new wells to meet the sales target. \n"
                             "Note that WGASPROD and drilling queues are not implemented in Flow. No action is taken.",
                             group.name());
        }
    }
    if (gconsale.sales_target < 0.0) {
        OPM_DEFLOG_THROW(std::runtime_error, "Group " + group.name() + " has sale rate target less then zero. Not implemented in Flow" , deferred_logger);
    }

    if (!ss.empty() && comm_.rank() == 0)
        deferred_logger.info(ss);
}

template<class Scalar, typename IndexTraits>
std::pair<int, int>
BlackoilWellModelGeneric<Scalar, IndexTraits>::
getGroupFipnumAndPvtreg() const
{
    // Set up coefficients for RESV <-> surface rate conversion.
    // Use the pvtRegionIdx from the top cell of the first well.
    // TODO fix this!
    // This is only used for converting RESV rates.
    //
    // Background (from opm-simulators issue #2921):
    // The fundamental problem is selecting a single PVT region for a group that may
    // include multiple wells, each potentially perforated in different PVT regions.
    // WELSPECS items 11 and 13 define well-level region mappings, but there's no
    // perfect solution for groups spanning multiple regions. The current approach
    // uses the first perforation cell of the globally first well (by Well::seqIndex())
    // for consistency across serial and parallel runs (see PR #2926).
    // See: https://github.com/OPM/opm-simulators/issues/2921
    const int fipnum = 0;
    int pvtreg = well_perf_data_.empty() || well_perf_data_[0].empty()
        ? pvt_region_idx_[0]
        : pvt_region_idx_[well_perf_data_[0][0].cell_index];

    if ( comm_.size() > 1)
    {
        // Just like in the sequential case the pvtregion is determined
        // by the first cell of the first well. What is the first well
        // is decided by the order in the Schedule using Well::seqIndex()
        int firstWellIndex = well_perf_data_.empty() ?
            std::numeric_limits<int>::max() : wells_ecl_[0].seqIndex();
        auto regIndexPair = std::make_pair(pvtreg, firstWellIndex);
        std::vector<decltype(regIndexPair)> pairs(comm_.size());
        comm_.allgather(&regIndexPair, 1, pairs.data());
        pvtreg = std::ranges::min_element(pairs,
                                          [](const auto& p1, const auto& p2)
                                          { return p1.second < p2.second; })
            ->first;
    }
    return std::make_pair(fipnum, pvtreg);
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelGeneric<Scalar, IndexTraits>::
checkGroupHigherConstraints(const Group& group,
                            DeferredLogger& deferred_logger,
                            const int reportStepIdx,
                            const bool update_group_switching_log)
{

    const int max_number_of_group_switch = param_.max_number_of_group_switches_;
    bool changed = false;
    auto [fipnum, pvtreg] = this->getGroupFipnumAndPvtreg();

    bool isField = group.name() == "FIELD";
    if (!isField && group.isInjectionGroup()) {
        // Obtain rates for group.
        std::vector<Scalar> resv_coeff_inj(this->numPhases(), 0.0);
        calcInjResvCoeff(fipnum, pvtreg, resv_coeff_inj);

        // checkGroupConstraintsInj considers 'available' rates (e.g., group rates minus reduction rates).
        // So when checking constraints, current groups rate must also be subtracted it's reduction rate
        std::vector<Scalar> rates_available =
            this->groupStateHelper().getGroupRatesAvailableForHigherLevelControl(group, /*is_injector=*/true);
        // A group on individual control without any group controlled wells has its entire rate
        // counted as reduction, i.e. nothing is 'available' and the check below can never trigger.
        // Its wells would however respond to a higher level target if the group were released to
        // FLD, as they do for a group under NONE control. In that case the group is checked as if
        // under FLD control, i.e. with its full rate and participating in the guide rate
        // distribution with all its wells. Otherwise such a group (e.g. latched on its own limit)
        // hides all higher level targets.
        std::optional<std::vector<Scalar>> rates_full;
        const auto full_group_rates = [this, &group, &rates_full]() -> const std::vector<Scalar>& {
            if (!rates_full.has_value()) {
                rates_full.emplace(this->numPhases(), 0.0);
                for (int phasePos = 0; phasePos < this->numPhases(); ++phasePos) {
                    (*rates_full)[phasePos] = this->comm_.sum(
                        this->groupStateHelper().sumWellSurfaceRates(group, phasePos, /*is_injector=*/true));
                }
            }
            return *rates_full;
        };
        for (const Phase phase : {Phase::WATER, Phase::OIL, Phase::GAS}) {
            const auto currentControl = this->groupState().injection_control(group.name(), phase);
            bool group_is_oscillating = false;
            if (auto groupPos = switched_inj_groups_.find(group.name()); groupPos != switched_inj_groups_.end()) {
                auto& ctrls = groupPos->second[static_cast<std::underlying_type_t<Phase>>(phase)];
                const int number_of_switches = std::ranges::count(ctrls, currentControl);
                group_is_oscillating = (number_of_switches >= max_number_of_group_switch);
                if (group_is_oscillating) {
                    const bool output_first_time = (number_of_switches == max_number_of_group_switch);
                    if (output_first_time) {
                        if (comm_.rank() == 0) {
                            std::ostringstream os;
                            os << phase;
                            const std::string msg =
                                fmt::format("Group control for {} injector group {} is oscillating. Group control kept at {}.",
                                            std::move(os).str(),
                                            group.name(),
                                            Group::InjectionCMode2String(currentControl));
                            deferred_logger.info(msg);
                        }
                        ctrls.push_back(currentControl);
                    }
                }
            }

            if (group_is_oscillating) {
                continue;
            }

            // Check higher up only if under individual (not FLD) control.
            if (currentControl != Group::InjectionCMode::FLD && group.injectionGroupControlAvailable(phase)) {
                const Group& parentGroup = schedule().getGroup(group.parent(), reportStepIdx);
                const bool use_full_rates = currentControl != Group::InjectionCMode::NONE
                    && this->groupStateHelper().groupControlledWells(
                        group.name(), /*always_included_child=*/"", /*is_production_group=*/false, phase) == 0;
                const std::vector<Scalar>& rates = use_full_rates
                    ? full_group_rates()
                    : rates_available;
                const auto [is_changed, scaling_factor] = this->groupStateHelper().checkGroupConstraintsInj(
                    group.name(),
                    group.parent(),
                    parentGroup,
                    rates.data(),
                    phase,
                    group.getGroupEfficiencyFactor(),
                    resv_coeff_inj,
                    /*check_guide_rate*/true,
                    /*assume_fld_control*/use_full_rates
                );
                if (is_changed) {
                    auto& group_log = switched_inj_groups_[group.name()][static_cast<std::underlying_type_t<Phase>>(phase)];
                    if (update_group_switching_log || group_log.empty()) {
                        group_log.push_back(currentControl);
                    }
                    BlackoilWellModelConstraints(*this).
                        actionOnBrokenConstraints(group, Group::InjectionCMode::FLD,
                                                  phase, this->groupState(),
                                                  deferred_logger);
                    this->groupStateHelper().updateWellRatesFromGroupTargetScale(
                        scaling_factor, group, /*is_injector=*/true, this->wellState(), phase
                    );
                    changed = true;
                }
            }
        }
    }

    if (!isField && group.isProductionGroup()) {
        const Group::ProductionCMode currentControl = this->groupState().production_control(group.name());
        if (auto groupPos = switched_prod_groups_.find(group.name()); groupPos != switched_prod_groups_.end()) {
            auto& ctrls = groupPos->second;
            const int number_of_switches = std::ranges::count(ctrls, currentControl);
            const bool group_is_oscillating = (number_of_switches >= max_number_of_group_switch);
            if (group_is_oscillating) {
                const bool output_first_time = (number_of_switches== max_number_of_group_switch);
                if (output_first_time) {
                    if (comm_.rank() == 0) {
                        const std::string msg =
                        fmt::format("Group control for production group {} is oscillating. Group control kept at {}.",
                                    group.name(),
                                    Group::ProductionCMode2String(currentControl));
                        deferred_logger.info(msg);
                    }
                    ctrls.push_back(currentControl);
                }
                return false;
            }
        }
        // Obtain rates for group.
        // checkGroupConstraintsProd considers 'available' rates (e.g., group rates minus reduction rates).
        // So when checking constraints, current groups rate must also be subtracted it's reduction rate
        std::vector<Scalar> rates_available =
            this->groupStateHelper().getGroupRatesAvailableForHigherLevelControl(group, /*is_injector=*/false);
        std::vector<Scalar> resv_coeff(this->numPhases(), 0.0);
        calcResvCoeff(fipnum, pvtreg, this->groupState().production_rates(group.name()), resv_coeff);
        // Check higher up only if under individual (not FLD) control.
        if (currentControl != Group::ProductionCMode::FLD && group.productionGroupControlAvailable()) {
            const Group& parentGroup = schedule().getGroup(group.parent(), reportStepIdx);
            // NOTE: For reservoir coupling slave groups with no GCONPROD in the slave deck,
            // checkGroupConstraintsProd() below checks if this group's rate violates
            // the parent group's constraint. But groups superior to slave groups should in
            // general not have any constraints on them to avoid interference with the master group
            // constraints, so checkGroupConstraintsProd() returns is_changed=false which is correct
            // since the group only has a single constraint imposed by the master and should not be
            // subject to actionOnBrokenConstraints() below.
            const auto [is_changed, scaling_factor] = this->groupStateHelper().checkGroupConstraintsProd(
                group.name(),
                group.parent(),
                parentGroup,
                rates_available.data(),
                group.getGroupEfficiencyFactor(),
                resv_coeff,
                /*check_guide_rate*/true
            );
            if (is_changed) {
                const auto group_limit_action = group.productionControls(summaryState_).group_limit_action;
                std::optional<std::string> worst_offending_well = std::nullopt;
                changed = BlackoilWellModelConstraints(*this).
                        actionOnBrokenConstraints(group,
                                                  group_limit_action,
                                                  Group::ProductionCMode::FLD,
                                                  worst_offending_well,
                                                  this->groupState(),
                                                  deferred_logger);

                if (changed) {
                    if (update_group_switching_log || switched_prod_groups_[group.name()].empty()) {
                        switched_prod_groups_[group.name()].push_back(currentControl);
                    }
                    this->groupStateHelper().updateWellRatesFromGroupTargetScale(
                        scaling_factor, group, /*is_injector=*/false, this->wellState()
                    );
                }
            }
        }
    }

    return changed;
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateEclWells(const int timeStepIdx,
               const SimulatorUpdate& sim_update,
               const SummaryState& st)
{
    this->updateEclWellsConstraints(timeStepIdx, sim_update, st);

    // Re-specifying THP or VFP controls in ACTIONX cancels a retained
    // network-imposed limit, even if the value is unchanged. At a report step
    // the same change arrives as WELL_THP_UPDATE and is handled in
    // WellState::init().
    for (const auto& wname : sim_update.thp_respecified_wells) {
        if (const auto well_index = this->wellState().index(wname)) {
            this->wellState().well(*well_index).network_thp_limit.reset();
        }
        auto well_it = std::ranges::find_if(this->well_container_generic_,
                                            [&wname](const auto* well)
                                            { return well->name() == wname; });
        if (well_it != this->well_container_generic_.end()) {
            (*well_it)->setDynamicThpLimit(std::nullopt);
        }
    }

    if (! sim_update.well_structure_changed &&
        ! this->wellStructureChangedDynamically_)
    {
        this->updateEclWellsCTFFromAction(timeStepIdx, sim_update);
    }

    if (sim_update.well_structure_changed) {
        // Note: Record change if this update triggered a well structure
        // change.  Otherwise, we risk setting ChangedDynamically_ to false
        // if a subsequent action at the same time step does *not* change
        // the well topology.
        this->wellStructureChangedDynamically_ = true;
    }
}

template<typename Scalar, typename IndexTraits>
template<typename Iter, typename Body>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
wellUpdateLoop(Iter first, Iter last, const int timeStepIdx, Body&& body)
{
    std::for_each(first, last,
                  [this, timeStepIdx,
                   loopBody = std::forward<Body>(body)]
                  (const auto& wname)
    {
        const auto well_iter =
            std::ranges::find_if(this->wells_ecl_,
                                 [&wname](const auto& well)
                                 { return well.name() == wname; });

        if (well_iter == this->wells_ecl_.end()) {
            return;
        }

        const auto wellIdx =
            std::distance(this->wells_ecl_.begin(), well_iter);

        const auto& well = this->wells_ecl_[wellIdx] =
            this->schedule_.getWell(wname, timeStepIdx);

        loopBody(wellIdx, well);
    });
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateEclWellsConstraints(const int              timeStepIdx,
                          const SimulatorUpdate& sim_update,
                          const SummaryState&    st)
{
    this->wellUpdateLoop(sim_update.affected_wells.begin(),
                         sim_update.affected_wells.end(),
                         timeStepIdx,
                         [this, &st]
                         (const auto wellIdx, const auto& well)
    {
        auto& ws = this->wellState().well(wellIdx);
        // whether the well was SHUT before applying the action
        ws.was_shut_before_action_applied = (ws.status == WellStatus::SHUT);

        ws.updateStatus(well.getStatus());
        ws.update_type_and_targets(well, st);
    });
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateEclWellsCTFFromAction(const int              timeStepIdx,
                            const SimulatorUpdate& sim_update)
{
    this->wellUpdateLoop(sim_update.welpi_wells.begin(),
                         sim_update.welpi_wells.end(),
                         timeStepIdx,
                         [this](const auto wellIdx, const auto& well)
    {
        auto& pd = this->well_perf_data_[wellIdx];

        {
            auto pdIter = pd.begin();

            for (const auto& conn : well.getConnections()) {
                if (conn.state() != Connection::State::SHUT) {
                    pdIter->connection_transmissibility_factor = conn.CF();
                    ++pdIter;
                }
            }
        }

        this->wellState().well(wellIdx).reset_connection_factors(pd);
        this->prod_index_calc_[wellIdx].reInit(well);
    });
}

template<typename Scalar, typename IndexTraits>
Scalar
BlackoilWellModelGeneric<Scalar, IndexTraits>::
wellPI(const int well_index) const
{
    const auto& pi = this->wellState().well(well_index).productivity_index;

    const auto preferred = this->wells_ecl_[well_index].getPreferredPhase();
    switch (preferred) { // Should really have LIQUID = OIL + WATER here too...
    case Phase::WATER:
        return phase_usage_info_.phaseIsActive(IndexTraits::waterPhaseIdx)
            ? pi[phase_usage_info_.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx)]
            : 0.0;

    case Phase::OIL:
        return phase_usage_info_.phaseIsActive(IndexTraits::oilPhaseIdx)
            ? pi[phase_usage_info_.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx)]
            : 0.0;

    case Phase::GAS:
        return phase_usage_info_.phaseIsActive(IndexTraits::gasPhaseIdx)
            ? pi[phase_usage_info_.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx)]
            : 0.0;

    default:
        throw std::invalid_argument {
            "Unsupported preferred phase " +
            std::to_string(static_cast<int>(preferred))
        };
    }
}

template<typename Scalar, typename IndexTraits>
Scalar
BlackoilWellModelGeneric<Scalar, IndexTraits>::
wellPI(const std::string& well_name) const
{
    const auto well_iter =
        std::ranges::find_if(this->wells_ecl_,
                             [&well_name](const Well& well)
                             { return well.name() == well_name; });

    if (well_iter == this->wells_ecl_.end()) {
        throw std::logic_error { "Could not find well: " + well_name };
    }

    auto well_index = std::distance(this->wells_ecl_.begin(), well_iter);
    return this->wellPI(well_index);
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelGeneric<Scalar, IndexTraits>::
wasDynamicallyShutThisTimeStep(const std::size_t well_index) const
{
    return wasDynamicallyShutThisTimeStep(this->wells_ecl_[well_index].name());
}

template<typename Scalar, typename IndexTraits>
bool
BlackoilWellModelGeneric<Scalar, IndexTraits>::
wasDynamicallyShutThisTimeStep(const std::string& well_name) const
{
    return this->closed_this_step_.find(well_name) !=
           this->closed_this_step_.end();
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateWsolvent(const Group& group,
               const int reportStepIdx,
               const WellState<Scalar, IndexTraits>& wellState)
{
    for (const std::string& groupName : group.groups()) {
        const Group& groupTmp = schedule_.getGroup(groupName, reportStepIdx);
        updateWsolvent(groupTmp, reportStepIdx, wellState);
    }

    if (group.isProductionGroup())
        return;

    auto currentGroupControl = this->groupState().injection_control(group.name(), Phase::GAS);
    if( currentGroupControl == Group::InjectionCMode::REIN ) {
        const int gasPos = phase_usage_info_.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx);
        const auto& controls = group.injectionControls(Phase::GAS, summaryState_);
        const Group& groupRein = schedule_.getGroup(controls.reinj_group, reportStepIdx);
        Scalar gasProductionRate = this->groupStateHelper().sumWellSurfaceRates(
            groupRein, gasPos, /*is_injector=*/false
        );
        Scalar solventProductionRate = this->groupStateHelper().sumSolventRates(
            groupRein, /*is_injector=*/false
        );

        solventProductionRate = comm_.sum(solventProductionRate);
        gasProductionRate = comm_.sum(gasProductionRate);

        Scalar wsolvent = 0.0;
        if (std::abs(gasProductionRate) > 1e-6)
            wsolvent = solventProductionRate / gasProductionRate;

        setWsolvent(group, reportStepIdx, wsolvent);
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
setWsolvent(const Group& group,
            const int reportStepIdx,
            Scalar wsolvent)
{
    for (const std::string& groupName : group.groups()) {
        const Group& groupTmp = schedule_.getGroup(groupName, reportStepIdx);
        setWsolvent(groupTmp, reportStepIdx, wsolvent);
    }

    for (const std::string& wellName : group.wells()) {
        if (! hasOpenLocalWell(wellName))
            continue;

        getGenWell(wellName)->setWsolvent(wsolvent);
    }
}

template<typename Scalar, typename IndexTraits>
template <typename LoopBody>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
loopOwnedWells(LoopBody&& loopBody) const
{
    auto wellIndex = 0 * this->wells_ecl_.size();

    for (const auto& pwInfo : this->local_parallel_well_info_) {
        if (pwInfo.get().isOwner()) {
            loopBody(wellIndex, this->wells_ecl_[wellIndex]);
        }

        ++wellIndex;
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
assignWellTargets(data::Wells& wsrpt) const
{
    this->loopOwnedWells([this, &wsrpt]
                         ([[maybe_unused]] const auto wellIndex,
                          const Well&                 well)
    {
        // data::Wells (i.e., 'wsrpt') is a std::map<>
        auto& limits = wsrpt[well.name()].limits;

        if (well.isProducer()) {
            this->assignProductionWellTargets(well, limits);
        }
        else {
            this->assignInjectionWellTargets(well, limits);
        }
    });
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
assignProductionWellTargets(const Well& well, data::WellControlLimits& limits) const
{
    using Item = data::WellControlLimits::Item;

    const auto ctrl = well.productionControls(this->summaryState());

    limits
        .set(Item::Bhp, ctrl.bhp_limit)
        .set(Item::OilRate, ctrl.oil_rate)
        .set(Item::WaterRate, ctrl.water_rate)
        .set(Item::GasRate, ctrl.gas_rate)
        .set(Item::ResVRate, ctrl.resv_rate)
        .set(Item::LiquidRate, ctrl.liquid_rate);
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
assignInjectionWellTargets(const Well& well, data::WellControlLimits& limits) const
{
    using Item = data::WellControlLimits::Item;

    const auto ctrl = well.injectionControls(this->summaryState());

    limits
        .set(Item::Bhp, ctrl.bhp_limit)
        .set(Item::ResVRate, ctrl.reservoir_rate);

    if (ctrl.injector_type == InjectorType::MULTI) {
        // Not supported
        return;
    }

    auto rateItem = Item::WaterRate;
    if (ctrl.injector_type == InjectorType::GAS) {
        rateItem = Item::GasRate;
    }
    else if (ctrl.injector_type == InjectorType::OIL) {
        rateItem = Item::OilRate;
    }

    limits.set(rateItem, ctrl.surface_rate);
}

namespace {

/// Rate which a production group target in mode \p cmode controls for
/// each well under that target.
WellProducerCMode groupTargetRate(const Group::ProductionCMode cmode)
{
    switch (cmode) {
    case Group::ProductionCMode::ORAT: return WellProducerCMode::ORAT;
    case Group::ProductionCMode::WRAT: return WellProducerCMode::WRAT;
    case Group::ProductionCMode::GRAT: return WellProducerCMode::GRAT;
    case Group::ProductionCMode::LRAT: return WellProducerCMode::LRAT;
    case Group::ProductionCMode::RESV: return WellProducerCMode::RESV;
    default: return WellProducerCMode::CMODE_UNDEFINED;
    }
}

/// Rate which an injection group target in mode \p cmode controls for
/// each well under that target.  Reinjection and sales targets are
/// surface rates, voidage replacement targets are reservoir rates.
WellInjectorCMode groupTargetRate(const Group::InjectionCMode cmode)
{
    switch (cmode) {
    case Group::InjectionCMode::RATE:
    case Group::InjectionCMode::REIN:
    case Group::InjectionCMode::SALE:
        return WellInjectorCMode::RATE;

    case Group::InjectionCMode::RESV:
    case Group::InjectionCMode::VREP:
        return WellInjectorCMode::RESV;

    default:
        return WellInjectorCMode::CMODE_UNDEFINED;
    }
}

/// Group which sets the target of a well in group \p wellGroup that is
/// under the target of group \p targetGroup.  This is the first group on
/// the way up from the well that receives its share of the target by a
/// guide rate of its own, or the target group itself if no group below it
/// has a guide rate.
template <typename HasGuideRate>
std::string controllingGroup(const Schedule&    schedule,
                             const int          reportStepIdx,
                             const std::string& wellGroup,
                             const std::string& targetGroup,
                             HasGuideRate&&     hasGuideRate)
{
    auto gname = wellGroup;
    while ((gname != targetGroup) && (gname != "FIELD")) {
        const auto& group = schedule.getGroup(gname, reportStepIdx);
        if (hasGuideRate(group)) {
            return gname;
        }

        gname = group.parent();
    }

    return targetGroup;
}

} // Anonymous namespace

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
assignGroupTargetControl(data::Wells& wsrpt,
                         const int reportStepIndex) const
{
    this->loopOwnedWells([this, reportStepIndex, &wsrpt]
                         ([[maybe_unused]] const auto wellIndex,
                          const Well&                 well)
    {
        if (! this->wellState().has(well.name())) {
            return;
        }

        const auto& ws = this->wellState().well(well.name());

        // A producer follows the target in its group's original control
        // mode while the group's current mode is infeasible.
        const auto& target = (ws.producer && ws.use_group_target_fallback)
            ? ws.group_target_fallback
            : ws.group_target;

        const auto underGroupControl = ws.producer
            ? ws.production_cmode == Well::ProducerCMode::GRUP
            : ws.injection_cmode == Well::InjectorCMode::GRUP;

        if (! underGroupControl || ! target.has_value()) {
            return;
        }

        auto& curr = wsrpt[well.name()].current_control;

        if (ws.producer) {
            curr.groupTargetProd = groupTargetRate(target->production_cmode);
            curr.controllingGroup =
                controllingGroup(this->schedule(), reportStepIndex,
                                 well.groupName(), target->group_name,
                                 [](const Group& group)
                                 {
                                     return group.productionProperties().guide_rate_def
                                         != Group::GuideRateProdTarget::NO_GUIDE_RATE;
                                 });
        }
        else {
            const auto phase = well.wellType().injection_phase();

            curr.groupTargetInj = groupTargetRate(target->injection_cmode);
            curr.controllingGroup =
                controllingGroup(this->schedule(), reportStepIndex,
                                 well.groupName(), target->group_name,
                                 [phase](const Group& group)
                                 {
                                     const auto& props = group.injectionProperties();
                                     const auto pos = props.find(phase);
                                     return (pos != props.end())
                                         && (pos->second.guide_rate_def
                                             != Group::GuideRateInjTarget::NO_GUIDE_RATE);
                                 });
        }
    });
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
assignDynamicWellStatus(data::Wells& wsrpt) const
{
    this->loopOwnedWells([this, &wsrpt]
                         (const auto wellID,
                          const Well& well)
    {
        auto& xwel = wsrpt[well.name()]; // data::Wells is a std::map<>
        xwel.dynamicStatus = this->wellState().well(well.name()).status;

        // Well was shut this time step we keep it open one last time
        // for output
        if (wasDynamicallyShutThisTimeStep(wellID)) {
            xwel.dynamicStatus = Well::Status::OPEN;
        }
    });
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
assignWellPerformanceEventTracker(data::Wells& wsrpt) const
{
    this->loopOwnedWells([this, &wsrpt]
                         ([[maybe_unused]] const auto wellID,
                          const Well&                 well)
    {
        wsrpt[well.name()].performanceEvents =
            this->well_performance_event_tracker_.events(well.name());
    });
}

template<typename Scalar, typename IndexTraits>
WellStatusSnapshot BlackoilWellModelGeneric<Scalar, IndexTraits>::
wellStatusSnapshot() const
{
    // Take the snapshot unconditionally.  Gating it on the summary
    // configuration would miss WPWE vectors referenced only by a UDQ or an
    // ACTIONX condition, and the walk costs far less than a linear solve.
    auto snapshot = WellStatusSnapshot{};

    // Only the owning rank reports a well's WPWE values, so only owned wells
    // are snapshot.  No MPI communication is needed: the owner has the well's
    // full scheduled connection list, and every rank sharing the well records
    // the same closure decisions in WellTestState.
    const auto& wtestState = this->wellTestState();

    this->loopOwnedWells([this, &snapshot, &wtestState]([[maybe_unused]] const auto wellIndex,
                                                        const Well& well) {
        if (!this->wellState().has(well.name())) {
            return;
        }

        auto& entry = snapshot.wells[well.name()];
        entry.status = this->wellState().well(well.name()).status;

        // Track connection state independently of well status: shutting an
        // entire well, for example with a 'WELL' workover, does not close its
        // individual connections.
        const auto& connections = well.getConnections();
        if (! connections.empty()) {
            entry.topCompletion = connections[0].complnum();
        }

        for (const auto& connection : connections) {
            const auto complnum = connection.complnum();
            const auto closedByWorkover =
                wtestState.completion_is_closed(well.name(), complnum);

            if ((connection.state() == Connection::State::OPEN) &&
                !closedByWorkover)
            {
                // The cell identifies the connection whatever COMPLUMP calls
                // it; the completion number is what WPWE3 asks about.
                entry.openConnections.emplace_back(connection.get_lgr_level(),
                                                   connection.global_index());
                entry.openCompletions.push_back(complnum);
            }
            else if (wtestState.completion_closed_below_offender(well.name(), complnum)) {
                entry.closedBelowOffender.emplace_back(connection.get_lgr_level(),
                                                       connection.global_index());
            }
        }

        std::ranges::sort(entry.openConnections);
        std::ranges::sort(entry.closedBelowOffender);
        std::ranges::sort(entry.openCompletions);

        // A closure made by an economic or physical limit check does not reach
        // WellState until the next time step is set up.  Consult WellTestState
        // so the snapshot records the closure in the time step that caused it.
        // The indicators follow the WELSPECS automatic shut-in instruction.
        // In contrast, closedWellStatus() also returns SHUT when cross-flow is
        // disabled; that simulator shortcut is not a deck-requested shut-in
        // and must not turn a WPWE4 event into WPWE7.
        if ((entry.status == WellStatus::OPEN) &&
            wtestState.well_is_closed(well.name()))
        {
            entry.status = (well.getAutomaticShutIn() || entry.openCompletions.empty())
                ? WellStatus::SHUT : WellStatus::STOP;
        }
    });

    return snapshot;
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
assignShutConnections(data::Wells& wsrpt,
                      const int reportStepIndex) const
{
    this->loopOwnedWells([this, reportStepIndex, &wsrpt]
                         ([[maybe_unused]] const auto wellID,
                          const Well&                 well)
    {
        const auto wellIsOpen =
            this->schedule()[reportStepIndex].wells(well.name())
            .getStatus() == Well::Status::OPEN;

        auto skip = [wellIsOpen](const Connection& conn)
        {
            return wellIsOpen && (conn.state() != Connection::State::SHUT);
        };

        auto& xwel = wsrpt[well.name()]; // data::Wells is a std::map<>

        auto& xcon = xwel.connections;
        for (const auto& conn : well.getConnections()) {
            if (skip(conn)) {
                continue;
            }

            auto& xc = xcon.emplace_back();
            xc.index = conn.global_index();
            xc.pressure = xc.reservoir_rate = 0.0;

            xc.effective_Kh = conn.Kh();
            xc.trans_factor = conn.CF();
            xc.d_factor = conn.dFactor();
        }
    });
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
assignGroupControl(const Group& group,
                   data::GroupData& gdata) const
{
    const auto& gname     = group.name();
    const auto  grup_type = group.getGroupType();
    auto&       cgc       = gdata.currentControl;

    cgc.currentProdConstraint = Group::ProductionCMode::NONE;

    cgc.currentGasInjectionConstraint =
    cgc.currentWaterInjectionConstraint = Group::InjectionCMode::NONE;

    if (this->groupState().has_production_control(gname)) {
        cgc.currentProdConstraint = this->groupState().production_control(gname);
    }

    if ((grup_type == ::Opm::Group::GroupType::INJECTION) ||
        (grup_type == ::Opm::Group::GroupType::MIXED))
    {
        if (this->groupState().has_injection_control(gname, Phase::WATER)) {
            cgc.currentWaterInjectionConstraint = this->groupState().injection_control(gname, Phase::WATER);
        }

        if (this->groupState().has_injection_control(gname, Phase::GAS)) {
            cgc.currentGasInjectionConstraint = this->groupState().injection_control(gname, Phase::GAS);
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
assignGroupValues(const int                               reportStepIdx,
                  std::map<std::string, data::GroupData>& gvalues) const
{
    const auto groupGuideRates =
        BlackoilWellModelGuideRates(*this).calculateAllGroupGuideRates(reportStepIdx);

    for (const auto& gname : schedule_.groupNames(reportStepIdx)) {
        const auto& grup = schedule_.getGroup(gname, reportStepIdx);

        auto& gdata = gvalues[gname];
        this->assignGroupControl(grup, gdata);
        BlackoilWellModelGuideRates(*this).assignGroupGuideRates(grup, groupGuideRates, gdata);

        if (const auto rate = this->groupState().gconsump_limited_rate(gname); rate.has_value()) {
            gdata.gasConsumptionRate = static_cast<double>(*rate);
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
commitWGState()
{
    this->last_valid_wgstate_ = this->active_wgstate_;
    this->genNetwork_.commitState();
}

template<typename Scalar, typename IndexTraits>
data::GroupAndNetworkValues
BlackoilWellModelGeneric<Scalar, IndexTraits>::
groupAndNetworkData(const int reportStepIdx) const
{
    auto grp_nwrk_values = data::GroupAndNetworkValues{};

    this->assignGroupValues(reportStepIdx, grp_nwrk_values.groupData);
    this->genNetwork_.assignNodeAndBranchValues(grp_nwrk_values.nodeData, grp_nwrk_values.branchData, grp_nwrk_values.convergedBranchData, reportStepIdx - 1); // Schedule state info at previous step

    grp_nwrk_values.guideRateLastUpdate = this->guideRate_.lastUpdateTime();

    return grp_nwrk_values;
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
reportIntervalConnectionOilProduction(const double              dt,
                                      const std::size_t         conn_opt_ix,
                                      RegionVariableCollection& regVars) const
{
    auto wasDynamicallyClosed = [this](const std::string& wname)
    {
        return this->wasDynamicallyShutThisTimeStep(wname);
    };

    auto wellEffFac = [this](const std::string& wname)
    {
        const auto wellPtrPos = std::ranges::find_if
            (this->well_container_generic_,
             [&wname](const auto* wellPtr) { return wellPtr->name() == wname; });

        return (wellPtrPos == this->well_container_generic_.end())
            ? 0.0
            : (*wellPtrPos)->wellEfficiencyFactor();
    };

    this->wellState().reportIntervalConnectionOilProduction
        (dt, wasDynamicallyClosed, wellEffFac,
         [conn_opt_ix, &regVars](const std::size_t cell_ix, const double copt)
        { regVars.addCellValue(conn_opt_ix, cell_ix, copt); });
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateGroupRates_(const Group& fieldGroup)
{
    GroupStateHelperType& group_state_helper = this->groupStateHelper();
    group_state_helper.updateREINForGroups(fieldGroup, /*sum_rank=*/comm_.rank() == 0);
    group_state_helper.updateVREPForGroups(fieldGroup);
    group_state_helper.updateReservoirRatesInjectionGroups(fieldGroup);
    group_state_helper.updateSurfaceRatesInjectionGroups(fieldGroup);
    group_state_helper.updateNetworkLeafNodeRates();
    group_state_helper.updateGroupProductionRates(fieldGroup);
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateGasConsumption_(const int reportStepIdx)
{
    if (!phase_usage_info_.phaseIsActive(IndexTraits::gasPhaseIdx)) {
        return;
    }
    const int gasPos = phase_usage_info_.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx);
    this->groupState().take_gconsump_out_of_rein_rates(schedule(), reportStepIdx,
                                                       this->summaryState_, gasPos);
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateGroupRatesFromWellState(const int reportStepIdx)
{
    OPM_TIMEFUNCTION();
    const Group& fieldGroup = schedule().getGroup("FIELD", reportStepIdx);
    // GroupState::communicate_rates() sums all the group rates, including the
    // target reductions, over the ranks, so all of them must be recomputed
    // rank-locally first, as in updateAndCommunicateGroupData().
    this->groupStateHelper().updateGroupTargetReduction(fieldGroup, /*is_injector=*/false);
    this->groupStateHelper().updateGroupTargetReduction(fieldGroup, /*is_injector=*/true);
    this->updateGroupRates_(fieldGroup);
    this->groupState().communicate_rates(comm_);
    this->updateGasConsumption_(reportStepIdx);
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateGasConsumptionFromWellState(const int reportStepIdx)
{
    if (!phase_usage_info_.phaseIsActive(IndexTraits::gasPhaseIdx) ||
        schedule()[reportStepIdx].gconsump().size() == 0)
    {
        return;
    }
    OPM_TIMEFUNCTION();
    const int gasPos = phase_usage_info_.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx);

    // Gas production plus import of each group.  The import rate is the same
    // on all ranks, so it is added after the sum.
    const auto group_names = schedule().groupNames(reportStepIdx);
    std::vector<Scalar> gas_rates;
    gas_rates.reserve(group_names.size());
    for (const auto& group_name : group_names) {
        gas_rates.push_back(this->groupStateHelper().sumWellSurfaceRates(
            schedule().getGroup(group_name, reportStepIdx), gasPos, /*is_injector=*/false));
    }
    comm_.sum(gas_rates.data(), gas_rates.size());

    std::map<std::string, Scalar> available_gas;
    for (std::size_t i = 0; i < group_names.size(); ++i) {
        available_gas.emplace(group_names[i],
                              gas_rates[i] + this->groupState().gconsump_rates(group_names[i]).second);
    }
    this->groupState().update_gconsump_limited(schedule(), reportStepIdx,
                                               this->summaryState_, available_gas);
}

template<typename Scalar, typename IndexTraits>
Scalar BlackoilWellModelGeneric<Scalar, IndexTraits>::
groupProductionRate_(const Group& group, const bool res_rates)
{
    const int np = this->wellState().numPhases();
    Scalar rate = 0.0;
    for (int phaseIdx = 0; phaseIdx < np; ++phaseIdx) {
        rate += this->groupStateHelper().sumWellPhaseRates(res_rates,
                                                           group,
                                                           phaseIdx,
                                                           /*is_injector=*/false);
    }
    // sum contributions from owned wells to everybody
    return comm_.sum(rate);
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateNupcolWGStateOnGroupRateChange_(const int reportStepIdx, const int nupcol)
{
    auto& group_state_helper = this->groupStateHelper();
    for (const auto& gr_name : schedule().groupNames(reportStepIdx)) {
        for (const Phase phase : {Phase::WATER, Phase::OIL, Phase::GAS}) {
            if (!this->groupState().has_injection_control(gr_name, phase)) {
                continue;
            }
            const auto inj_cmode = this->groupState().injection_control(gr_name, phase);
            // A sales group needs its current surplus also in other modes, to
            // switch back to SALE.
            const bool is_sales_gas = phase == Phase::GAS
                && schedule()[reportStepIdx].gconsale().has(gr_name);
            if (!is_sales_gas &&
                inj_cmode != Group::InjectionCMode::VREP &&
                inj_cmode != Group::InjectionCMode::REIN &&
                inj_cmode != Group::InjectionCMode::SALE)
            {
                continue;
            }
            OPM_TIMEBLOCK(extraIterationsAfterNupcol);
            const bool is_vrep = inj_cmode == Group::InjectionCMode::VREP;
            const Group& group = schedule().getGroup(gr_name, reportStepIdx);
            Scalar gr_rate_nupcol = 0.0;
            {
                // Temporarily use the nupcol well state for all helper functions
                // At the end of this scope, the well state will be restored to its original value
                auto guard = group_state_helper.pushWellState(this->nupcolWellState());
                gr_rate_nupcol = this->groupProductionRate_(group, /*res_rates=*/is_vrep);
            }
            const Scalar gr_rate = this->groupProductionRate_(group, /*res_rates=*/is_vrep);

            Scalar small_rate = 1e-12; // m3/s
            Scalar denominator = (0.5*gr_rate_nupcol + 0.5*gr_rate);
            Scalar rel_change = denominator > small_rate ? std::abs( (gr_rate_nupcol - gr_rate) / denominator) : 0.0;
            const Scalar tol_nupcol = param_.nupcol_group_rate_tolerance_;
            if ( rel_change > tol_nupcol) {
                this->updateNupcolWGState();
                if (comm_.rank() == 0) {
                    const std::string control_str = is_sales_gas
                        ? std::string{"SALE"} : Group::InjectionCMode2String(inj_cmode);
                    const std::string msg = fmt::format("Group production relative change {} larger than tolerance {} "
                                            "at iteration {}. Update {} for Group {} even if iteration is larger than {} given by NUPCOL." ,
                                            rel_change, tol_nupcol, iter_ctx_.iteration(), control_str, gr_name, nupcol);
                    group_state_helper.deferredLogger().debug(msg);
                }
            }
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateAndCommunicateGroupData(const int reportStepIdx,
                              const bool update_wellgrouptarget)
{
    OPM_TIMEFUNCTION();
    const Group& fieldGroup = schedule().getGroup("FIELD", reportStepIdx);
    const int nupcol = schedule()[reportStepIdx].nupcol();

    // Update accumulated group consumption/import rates for current report step
    if (iter_ctx_.isFirstGlobalIteration()) {
        this->groupState().update_gconsump(schedule(), reportStepIdx, this->summaryState_);
    }

    // This builds some necessary lookup structures, so it must be called
    // before we copy to well_state_nupcol_.
    // Wells may be temporarily stopped due to convergence or operability issues
    // during local well solves. Temporarily stopped wells do not contribute
    // to groups and are therefore not considered in the group target calculations.
    std::vector<WellStatus> well_status(this->numLocalWells(), WellStatus::SHUT);
    for (const auto& well : well_container_generic_) {
        well_status[well->indexOfWell()] = well->wellStatus();
    }

    this->wellState().updateGlobalIsGrup(comm_, well_status);

    GroupStateHelperType &group_state_helper = this->groupStateHelper();
    if (iter_ctx_.withinNupcol(nupcol)) {
        OPM_TIMEBLOCK(updateNupcol);
        this->updateNupcolWGState();
    } else {
        this->updateNupcolWGStateOnGroupRateChange_(reportStepIdx, nupcol);
    }
    {
        constexpr int num_configs = 4;
        constexpr std::array<bool, num_configs> is_production_group = {true, false, false, false};
        constexpr std::array<Phase, num_configs> phases = { Phase::OIL, Phase::WATER, Phase::OIL, Phase::GAS };
        for (int i = 0; i < num_configs; i++) {
            group_state_helper.updateGroupControlledWells(is_production_group[i], phases[i]);
        }
    }
    // the group target reduction rates needs to be update since wells may have switched to/from GRUP control
    // The group target reduction does not honor NUPCOL.
    group_state_helper.updateGroupTargetReduction(fieldGroup, /*is_injector=*/false);
    group_state_helper.updateGroupTargetReduction(fieldGroup, /*is_injector=*/true);
    {
        // Temporarily use the nupcol well state for all helper functions
        // At the end of this scope, the well state will be restored to its original value
        auto guard = group_state_helper.pushWellState(this->nupcolWellState());
        this->updateGroupRates_(fieldGroup);
    }
    group_state_helper.updateWellRates(fieldGroup, this->nupcolWellState(), this->wellState());
    this->wellState().communicateGroupRates(comm_);
    this->groupState().communicate_rates(comm_);
    this->updateGasConsumption_(reportStepIdx);

    if (iter_ctx_.isFirstGlobalIteration()) {
        group_state_helper.updatePreviousGroupProductionRates(fieldGroup);
    }

    if (update_wellgrouptarget) {
        for (const auto& well : well_container_generic_) {
            auto& ws = this->wellState().well(well->indexOfWell());
            const Group& group = this->schedule().getGroup(well->wellEcl().groupName(), reportStepIdx);
            std::vector<Scalar> resv_coeff(this->numPhases(), 0.0);
            const int fipnum = 0;
            const int pvtreg = well->pvtRegionIdx();
            if (well->isInjector()) {
                calcInjResvCoeff(fipnum, pvtreg, resv_coeff);
            } else {
                calcResvCoeff(fipnum, pvtreg, this->groupState().production_rates(group.name()), resv_coeff);
            }
            const Scalar efficiencyFactor = well->wellEcl().getEfficiencyFactor() *
                                    ws.efficiency_scaling_factor;
            auto& group_target = ws.group_target;
            // ensure group target fallback and its flag are reset
            ws.group_target_fallback = std::nullopt;
            ws.use_group_target_fallback = false;
            if (well->isProducer()) {
                group_target = group_state_helper.getWellGroupTargetProducer(
                    well->name(),
                    well->wellEcl().groupName(),
                    group,
                    ws.surface_rates.data(),
                    efficiencyFactor,
                    resv_coeff
                );
                if (!group_target.has_value() && ws.production_cmode == Well::ProducerCMode::GRUP) {
                    const std::string msg = fmt::format("Well {} is under GRUP control but no valid group target "
                        "could be determined. Switching the well to under BHP control.", well->name());
                    group_state_helper.deferredLogger().debug(msg);
                    ws.production_cmode = Well::ProducerCMode::BHP;
                }
                if (group_target.has_value()) {
                    // check whether group giving target is operating at its original cmode, and if not, compute the target
                    // corresponding to original cmode for potential later use in case current cmode is/becomes infeasible
                    const Group& target_group = this->schedule().getGroup(group_target->group_name, reportStepIdx);
                    const auto cmode_orig = target_group.productionControls(summaryState_).cmode;
                    if (cmode_orig != group_target->production_cmode &&
                        cmode_orig != Group::ProductionCMode::FLD &&
                        cmode_orig != Group::ProductionCMode::NONE) {
                        auto& group_target_fallback = ws.group_target_fallback;
                        group_target_fallback = group_state_helper.getWellGroupTargetProducer(
                            well->name(),
                            well->wellEcl().groupName(),
                            group,
                            ws.surface_rates.data(),
                            efficiencyFactor,
                            resv_coeff,
                            cmode_orig);
                    }
                }
            } else {
                const auto& well_controls = well->wellEcl().injectionControls(summaryState_);
                auto injectorType = well_controls.injector_type;
                Phase injectionPhase;
                switch (injectorType) {
                case InjectorType::WATER:
                {
                    injectionPhase = Phase::WATER;
                    break;
                }
                case InjectorType::OIL:
                {
                    injectionPhase = Phase::OIL;
                    break;
                }
                case InjectorType::GAS:
                {
                    injectionPhase = Phase::GAS;
                    break;
                }
                default:
                    throw std::logic_error("MULTI-phase injection is not supported, but was requested for well " + well->name());
                }
                group_target = group_state_helper.getWellGroupTargetInjector(
                    well->name(),
                    well->wellEcl().groupName(),
                    group,
                    ws.surface_rates.data(),
                    injectionPhase,
                    efficiencyFactor,
                    resv_coeff
                );
            }
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
closeWellForRetry(const std::string& well_name, const double simulation_time)
{
    this->wellTestState().close_well(well_name, WellTestConfig::Reason::PHYSICAL,
                                   simulation_time);
    this->retry_shut_wells_.insert(well_name);
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
honorOpenRequest(const std::string& well_name,
                 Events& well_events,
                 const double simulation_time)
{
    if (!this->wellTestState().well_is_closed(well_name)) {
        return;
    }

    // Retry closures block reopening; restored closures do not.
    const bool closed_for_retry = this->wasClosedForRetry(well_name);
    // TODO: more checking here, to make sure this standard more specific and complete
    // maybe there is some WCON keywords will not open the well
    if (well_events.hasEvent(ScheduleEvents::REQUEST_OPEN_WELL)) {
        if (!closed_for_retry) {
            this->wellTestState().open_well(well_name);
            this->wellTestState().open_completions(well_name);
            this->well_open_times_.insert_or_assign(well_name, simulation_time);
            this->well_close_times_.erase(well_name);
        }
        well_events.clearEvent(ScheduleEvents::REQUEST_OPEN_WELL);
    }
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelGeneric<Scalar, IndexTraits>::
forceShutWellByName(const std::string& wellname,
                    const double simulation_time,
                    const bool dont_shut_grup_wells)
{
    // Only add the well to the closed list on the
    // process that owns it.
    int well_was_shut = 0;
    const auto it =
        std::ranges::find_if(well_container_generic_,
                             [&wellname, &wState = this->wellState(), dont_shut_grup_wells]
                             (const auto& well)
                             {
                                 if (well->name() == wellname) {
                                     // if one well on individual control (typical thp/bhp)
                                     // in a group struggles to converge
                                     // it may lead to problems for the other wells in the group
                                     // we dont want to shut all the wells in a group only the one
                                     // creating the problems.
                                     if (dont_shut_grup_wells) {
                                         const auto& ws = wState.well(well->indexOfWell());
                                         if (well->isInjector()) {
                                             return ws.injection_cmode != Well::InjectorCMode::GRUP;
                                         }
                                         else {
                                             return ws.production_cmode != Well::ProducerCMode::GRUP;
                                         }
                                     }
                                     return true;
                                 }
                                 else {
                                     return false;
                                 }
                             });
    if (it != well_container_generic_.end()) {
        this->closeWellForRetry(wellname, simulation_time);

        // Non-owning ranks have no snapshot entry, and do not report WPWE.
        const auto snapshot = this->wellStatusSnapshot();
        if (const auto pos = snapshot.wells.find(wellname); pos != snapshot.wells.end()) {
            this->well_performance_event_tracker_.recordWellStatusChangeForRetry(
                wellname, pos->second.status);
        }

        well_was_shut = 1;
    }

    // Communicate across processes if a well was shut.
    well_was_shut = comm_.max(well_was_shut);

    // The wellTestState is updated between timesteps and we also need to update the previous WGstate.
    if (well_was_shut != 0) {
        this->commitWGState();
    }

    // Only log a message on the output rank.
    if (terminal_output_ && well_was_shut != 0) {
        const std::string msg = "Well " + wellname
            + " will be shut because it fails to converge.";
        OpmLog::info(msg);
    }

    return (well_was_shut == 1);
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
inferLocalShutWells()
{
    this->local_shut_wells_.clear();

    const auto nw = this->numLocalWells();

    auto used = std::vector<bool>(nw, false);
    for (const auto& wellPtr : this->well_container_generic_) {
        used[wellPtr->indexOfWell()] = true;
    }

    for (auto wellID = 0; wellID < nw; ++wellID) {
        if (! used[wellID]) {
            this->local_shut_wells_.push_back(wellID);
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
calculateEfficiencyFactors(const int reportStepIdx)
{
    for (auto& well : well_container_generic_) {
        const Well& wellEcl = well->wellEcl();
        Scalar well_efficiency_factor = wellEcl.getEfficiencyFactor() *
                                        wellState().getGlobalEfficiencyScalingFactor(well->name());
        this->groupStateHelper().accumulateGroupEfficiencyFactor(
            schedule().getGroup(wellEcl.groupName(), reportStepIdx),
            well_efficiency_factor
        );
        well->setWellEfficiencyFactor(well_efficiency_factor);
    }
}

template<typename Scalar, typename IndexTraits>
WellInterfaceGeneric<Scalar, IndexTraits>*
BlackoilWellModelGeneric<Scalar, IndexTraits>::
getGenWell(const std::string& well_name)
{
    // finding the iterator of the well in wells_ecl
    const auto well =
        std::ranges::find_if(well_container_generic_,
                             [&well_name](const auto* elem) -> bool
                             { return elem->name() == well_name; });

    assert(well != well_container_generic_.end());

    return *well;
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
setRepRadiusPerfLength()
{
    for (const auto& well : well_container_generic_) {
        well->setRepRadiusPerfLength();
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateWellPotentials(const int reportStepIdx,
                     const bool onlyAfterEvent,
                     const SummaryConfig& summaryConfig,
                     DeferredLogger& deferred_logger)
{
    auto well_state_copy = this->wellState();

    const bool write_restart_file = schedule().write_rst_file(reportStepIdx);
    auto exc_type = ExceptionType::NONE;
    std::string exc_msg;
    std::size_t widx = 0;
    for (const auto& well : well_container_generic_) {
        const bool needed_for_summary =
                ((summaryConfig.hasSummaryKey( "WWPI:" + well->name()) ||
                  summaryConfig.hasSummaryKey( "WOPI:" + well->name()) ||
                  summaryConfig.hasSummaryKey( "WGPI:" + well->name())) && well->isInjector()) ||
                ((summaryConfig.hasKeyword( "GWPI") ||
                  summaryConfig.hasKeyword( "GOPI") ||
                  summaryConfig.hasKeyword( "GGPI")) && well->isInjector()) ||
                ((summaryConfig.hasKeyword( "FWPI") ||
                  summaryConfig.hasKeyword( "FOPI") ||
                  summaryConfig.hasKeyword( "FGPI")) && well->isInjector()) ||
                ((summaryConfig.hasSummaryKey( "WWPP:" + well->name()) ||
                  summaryConfig.hasSummaryKey( "WOPP:" + well->name()) ||
                  summaryConfig.hasSummaryKey( "WGPP:" + well->name())) && well->isProducer()) ||
                ((summaryConfig.hasKeyword( "GWPP") ||
                  summaryConfig.hasKeyword( "GOPP") ||
                  summaryConfig.hasKeyword( "GGPP")) && well->isProducer()) ||
                ((summaryConfig.hasKeyword( "FWPP") ||
                  summaryConfig.hasKeyword( "FOPP") ||
                  summaryConfig.hasKeyword( "FGPP")) && well->isProducer());

        // At the moment, the following events are considered
        // for potentials update
        const uint64_t effective_events_mask = ScheduleEvents::WELL_STATUS_CHANGE
                                             + ScheduleEvents::COMPLETION_CHANGE
                                             + ScheduleEvents::WELL_PRODUCTIVITY_INDEX
                                             + ScheduleEvents::WELL_WELSPECS_UPDATE
                                             + ScheduleEvents::WELLGROUP_EFFICIENCY_UPDATE
                                             + ScheduleEvents::NEW_WELL
                                             + ScheduleEvents::PRODUCTION_UPDATE
                                             + ScheduleEvents::INJECTION_UPDATE;
        const auto& events = schedule()[reportStepIdx].wellgroup_events();
        const bool event = events.hasEvent(well->name(), ScheduleEvents::ACTIONX_WELL_EVENT) ||
                           (report_step_starts_ && events.hasEvent(well->name(), effective_events_mask));
        const bool needPotentialsForGuideRates = well->underPredictionMode() && (!onlyAfterEvent || event);
        const bool needPotentialsForOutput = !onlyAfterEvent && (needed_for_summary || write_restart_file);
        const bool compute_potential = needPotentialsForOutput || needPotentialsForGuideRates;
        if (compute_potential)
        {
            this->computePotentials(widx, well_state_copy, exc_msg, exc_type);
        }
        ++widx;
    }
    logAndCheckForProblemsAndThrow(deferred_logger, exc_type,
                                   "updateWellPotentials() failed: " + exc_msg,
                                   terminal_output_, comm_);
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
runWellPIScaling(const int reportStepIdx,
                 DeferredLogger& local_deferredLogger)
{
    if (this->last_run_wellpi_.has_value() && (*this->last_run_wellpi_ == reportStepIdx)) {
        // We've already run WELPI scaling for this report step.  Most
        // common for the very first report step.  Don't redo WELPI scaling.
        return;
    }

    auto hasWellPIEvent = [this, reportStepIdx](const int well_index) -> bool
    {
        return this->schedule()[reportStepIdx].wellgroup_events()
            .hasEvent(this->wells_ecl_[well_index].name(),
                      ScheduleEvents::Events::WELL_PRODUCTIVITY_INDEX);
    };

    auto updateEclWell = [this, reportStepIdx](const int well_index) -> void
    {
        const auto& schedule = this->schedule();
        const auto& wname = this->wells_ecl_[well_index].name();
        this->wells_ecl_[well_index] = schedule.getWell(wname, reportStepIdx);

        const auto& well = this->wells_ecl_[well_index];
        auto& pd     = this->well_perf_data_[well_index];
        auto  pdIter = pd.begin();
        for (const auto& conn : well.getConnections()) {
            if (conn.state() != Connection::State::SHUT) {
                pdIter->connection_transmissibility_factor = conn.CF();
                ++pdIter;
            }
        }
        auto& ws = this->wellState().well(well_index);
        ws.reset_connection_factors(pd);
        this->prod_index_calc_[well_index].reInit(well);
    };

    auto rescaleWellPI =
        [this, reportStepIdx](const int    well_index,
                              const Scalar newWellPI) -> void
    {
        const auto& wname = this->wells_ecl_[well_index].name();

        schedule_.applyWellProdIndexScaling(wname, reportStepIdx, newWellPI);
    };

    // Minimal well setup to compute PI/II values
    {
        auto saved_previous_wgstate = this->prevWGState();
        this->commitWGState();

        this->createWellContainer(reportStepIdx);
        this->inferLocalShutWells();

        this->initWellContainer(reportStepIdx);

        this->calculateProductivityIndexValues(local_deferredLogger);
        this->calculateProductivityIndexValuesShutWells(reportStepIdx, local_deferredLogger);

        this->commitWGState(std::move(saved_previous_wgstate));
    }

    const auto nw = this->numLocalWells();
    for (auto wellID = 0*nw; wellID < nw; ++wellID) {
        if (hasWellPIEvent(wellID)) {
            rescaleWellPI(wellID, this->wellPI(wellID));
            updateEclWell(wellID);
        }
    }

    this->last_run_wellpi_ = reportStepIdx;
}

template<typename Scalar, typename IndexTraits>
std::vector<int> BlackoilWellModelGeneric<Scalar, IndexTraits>::
getCellsForConnections(const Well& well) const
{
    std::vector<int> wellCells;
    // All possible connections of the well
    const auto& connectionSet = well.getConnections();
    wellCells.reserve(connectionSet.size());

    for (const auto& connection : connectionSet)
    {
        int compressed_idx = well.is_lgr_well()
            ? compressedIndexForInteriorLGR(well.get_lgr_well_tag().value(), connection)
            : this->compressedIndexForInterior(connection.global_index());

        if (compressed_idx >= 0) { // Ignore connections in inactive/remote cells.
            wellCells.push_back(compressed_idx);
        }
    }

    return wellCells;
}

template<typename Scalar, typename IndexTraits>
std::vector<std::string> BlackoilWellModelGeneric<Scalar, IndexTraits>::
getWellsForTesting(const int timeStepIdx,
                   const double simulationTime)
{
  const auto& wtest_config = schedule()[timeStepIdx].wtest_config();
  if (!wtest_config.empty()) { // there is a WTEST request
      return wellTestState().test_wells(wtest_config, simulationTime);
  } else
      return {};
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
assignMassGasRate(data::Wells& wsrpt,
                  const Scalar gasDensity) const
{
    using rt = data::Rates::opt;

    for (auto& wrpt : wsrpt) {
        auto& well_rates = wrpt.second.rates;
        const auto w_mass_rate = well_rates.get(rt::gas, 0.0) * gasDensity;

        well_rates.set(rt::mass_gas, w_mass_rate);
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
assignWellTracerRates(data::Wells& wsrpt,
                      const WellTracerRates& wellTracerRates,
                      const unsigned reportStep) const
{
    if (wellTracerRates.empty()) {
        return; // no tracers
    }

    for (const auto& wTR : wellTracerRates) {
        const auto& eclWell = schedule_.getWell(wTR.first, reportStep);
        auto xwPos = wsrpt.find(eclWell.name());
        if (xwPos == wsrpt.end()) { // No well results.
            continue;
        }
        for (const auto& tr : wTR.second) {
            xwPos->second.rates.set(data::Rates::opt::tracer, tr.rate, tr.name);
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
assignMswTracerRates(data::Wells& wsrpt,
                     const MswTracerRates& mswTracerRates,
                     const unsigned reportStep) const
{
    if (mswTracerRates.empty()) {
        return;
    }

    for (const auto& mswTR : mswTracerRates) {
        const auto& eclWell = schedule_.getWell(mswTR.first, reportStep);
        auto xwPos = wsrpt.find(eclWell.name());
        if (xwPos == wsrpt.end()) { // No well results.
            continue;
        }

        auto& wData = xwPos->second;
        for (const auto& tr : mswTR.second) {
            for (const auto& [seg, rate] : tr.rate) {
                auto segPos = wData.segments.find(seg);
                if (segPos != wData.segments.end()) {
                    segPos->second.rates.set(data::Rates::opt::tracer, rate, tr.name);
                }
            }
        }
    }
}

template<typename Scalar, typename IndexTraits>
std::vector<std::vector<int>> BlackoilWellModelGeneric<Scalar, IndexTraits>::
getMaxWellConnections() const
{
    auto wellConnections = std::vector<std::vector<int>>{};

    auto schedule_wells = this->schedule().wellNames();
    std::erase_if(schedule_wells, this->not_on_process_);

    wellConnections.reserve(schedule_wells.size());

    const auto possibleFutureConnections = schedule().getPossibleFutureConnections();

#if HAVE_MPI
    // Communicate Map to other processes, since it is only available on rank 0
    Parallel::MpiSerializer ser(comm_);
    ser.broadcast(Parallel::RootRank{0}, possibleFutureConnections);
#endif

    // initialize the additional cell connections introduced by wells.
    for (const auto& well : schedule_wells) {
        auto& compressed_well_perforations = wellConnections.emplace_back
            (this->getCellsForConnections(this->schedule().back().wells(well)));

        const auto possibleFutureConnectionSetIt = possibleFutureConnections.find(well);
        if (possibleFutureConnectionSetIt != possibleFutureConnections.end()) {
            for (const auto& global_index : possibleFutureConnectionSetIt->second) {
                const int compressed_idx = compressedIndexForInterior(global_index);
                if (compressed_idx >= 0) { // Ignore connections in inactive/remote cells.
                    compressed_well_perforations.push_back(compressed_idx);
                }
            }
        }

        // also include wells with no perforations in case
        std::ranges::sort(compressed_well_perforations);
    }

    return wellConnections;
}

template<typename Scalar, typename IndexTraits>
int BlackoilWellModelGeneric<Scalar, IndexTraits>::numLocalWellsEnd() const
{
    const auto& wnames = schedule().back().well_order().names();

    return std::ranges::count_if(wnames,
                                 [this](const std::string& wname)
                                 { return ! this->not_on_process_(wname); });
}

template<typename Scalar, typename IndexTraits>
int BlackoilWellModelGeneric<Scalar, IndexTraits>::numLocalNonshutWells() const
{
    return well_container_generic_.size();
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::initInjMult()
{
    for (auto& well : this->well_container_generic_) {
        if (well->wellEcl().hasActiveInjMult()) {
            const auto& ws = this->wellState().well(well->indexOfWell());
            const auto& perf_data = ws.perf_data;

            auto& values = this->prev_inj_multipliers_[well->name()];
            if (values.empty()) {
                values.assign(perf_data.size(), 1.0);
            }
            well->initInjMult(values);
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateFiltrationModelsPostStep(const double dt,
                               const InvBFunction& inv_b,
                               DeferredLogger& deferred_logger)
{
    for (auto& well : this->well_container_generic_) {
        if (well->isInjector()) {
            // Zero unless updated below (no concentration, MULTI injector);
            // the cake and the totals carry over.
            auto& ws = this->wellState().well(well->indexOfWell());
            std::ranges::fill(ws.perf_data.filtrate_data.rates, Scalar{0});

            const auto& well_ecl = well->wellEcl();
            const Scalar conc = well_ecl.evalFilterConc(this->summaryState_);
            if (conc > 0.) {
                // Concentration on a reservoir volume basis: convert the
                // connection surface rates of the injected phase with the
                // formation volume factor of the connection cell.
                std::vector<Scalar> conc_volume_factor;
                const auto phase = injectedCanonicalPhaseIdx<IndexTraits>(well_ecl.injectorType());
                if (well_ecl.getFilterConcBasis() == Well::FilterConcBasis::RESERVOIR
                    && phase.has_value())
                {
                    const auto& perf_data = well->perforationData();
                    conc_volume_factor.resize(well->numLocalPerfs(), Scalar{1});
                    for (int perf = 0; perf < well->numLocalPerfs(); ++perf) {
                        const Scalar b = inv_b(perf_data[perf].cell_index, *phase);
                        if (b > 0.) {
                            conc_volume_factor[perf] = 1. / b;
                        }
                    }
                }

                // Update filter cake build-ups (external to the wellbore)
                auto retval = this->filter_cake_
                        .emplace(std::piecewise_construct,
                                 std::forward_as_tuple(well->name()),
                                 std::tuple{});
                auto& fc = retval.first->second;
                fc.updatePostStep(*well, this->wellState(), dt, conc,
                                  conc_volume_factor, deferred_logger);
            }
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateInjMult(DeferredLogger& deferred_logger)
{
    for (const auto& well : this->well_container_generic_) {
        if (well->wellEcl().hasActiveInjMult()) {
            well->updateInjMult(this->prev_inj_multipliers_[well->name()], deferred_logger);
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
updateFiltrationModelsPreStep(DeferredLogger& deferred_logger)
{
    for (auto& well : this->well_container_generic_) {
        if (well->isInjector()) {
            const auto it = filter_cake_.find(well->name());
            if (it != filter_cake_.end()) {
                it->second.updatePreStep(*well, deferred_logger);
                well->updateFilterCakeMultipliers(it->second.multipliers());
            }
        }
    }
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
logPrimaryVars() const
{
    std::ostringstream os;
    for (const auto& w : this->well_container_generic_) {
        os << w->name() << ":";
        auto pv = w->getPrimaryVars();
        for (const Scalar v : pv) {
            os << ' ' << v;
        }
        os << '\n';
    }
    OpmLog::debug(os.str());
}

template<typename Scalar, typename IndexTraits>
void BlackoilWellModelGeneric<Scalar, IndexTraits>::
reportGroupSwitching(DeferredLogger& local_deferredLogger) const
{
    for (const auto& [name, ctrls] : this->switched_prod_groups_) {
        if (ctrls.empty()) {
            continue;
        }
        const Group::ProductionCMode& currentControl = this->groupState().production_control(name);
        if (ctrls[0] != currentControl) {
            const std::string msg =
                fmt::format("    Production Group {} control model changed from {} to {}",
                            name,
                            Group::ProductionCMode2String(ctrls[0]),
                            Group::ProductionCMode2String(currentControl));
            local_deferredLogger.info(msg);
        }
    }
    for (const auto& [grname, grdata] : this->switched_inj_groups_) {
        for (const Phase phase : {Phase::WATER, Phase::OIL, Phase::GAS}) {
            if (!this->groupState().has_injection_control(grname, phase)) {
                continue;
            }
            const auto& ctrls = grdata[static_cast<std::underlying_type_t<Phase>>(phase)];
            if (ctrls.empty()) {
                continue;
            }
            const Group::InjectionCMode currentControl =
                this->groupState().injection_control(grname, phase);
            if (ctrls[0] != currentControl) {
                std::ostringstream ss;
                ss << phase;
                const std::string msg =
                    fmt::format("    Injection Group {} (phase = {}) control model changed from {} to {}",
                                grname,
                                ss.str(),
                                Group::InjectionCMode2String(ctrls[0]),
                                Group::InjectionCMode2String(currentControl));
                local_deferredLogger.info(msg);
            }
        }
    }
}

template<typename Scalar, typename IndexTraits>
bool BlackoilWellModelGeneric<Scalar, IndexTraits>::
operator==(const BlackoilWellModelGeneric& rhs) const
{
    return this->initial_step_ == rhs.initial_step_
        && this->report_step_starts_ == rhs.report_step_starts_
        && this->last_run_wellpi_ == rhs.last_run_wellpi_
        && this->local_shut_wells_ == rhs.local_shut_wells_
        && this->closed_this_step_ == rhs.closed_this_step_
        && this->genNetwork_ == rhs.genNetwork_
        && this->prev_inj_multipliers_ == rhs.prev_inj_multipliers_
        && this->active_wgstate_ == rhs.active_wgstate_
        && this->last_valid_wgstate_ == rhs.last_valid_wgstate_
        && this->nupcol_wgstate_ == rhs.nupcol_wgstate_
        && this->switched_prod_groups_ == rhs.switched_prod_groups_
        && this->switched_inj_groups_ == rhs.switched_inj_groups_
        && this->closed_offending_wells_ == rhs.closed_offending_wells_
        && this->gen_gaslift_ == rhs.gen_gaslift_
        && this->well_performance_event_tracker_ == rhs.well_performance_event_tracker_;
}


template<typename Scalar, typename IndexTraits>
WellStatus BlackoilWellModelGeneric<Scalar, IndexTraits>::
closedWellStatus(const Well& well_ecl) const
{
    const bool allConnectionsClosed = std::ranges::all_of(
        well_ecl.getConnections(),
        [this, &well_name = well_ecl.name()](const auto& connection)
        {
            return connection.state() != Connection::State::OPEN
                || this->wellTestState().completion_is_closed(well_name, connection.complnum());
        });
    return (well_ecl.getAutomaticShutIn() || !well_ecl.getAllowCrossFlow() || allConnectionsClosed)
        ? WellStatus::SHUT : WellStatus::STOP;
}

template class BlackoilWellModelGeneric<double, BlackOilDefaultFluidSystemIndices>;

#if FLOW_INSTANTIATE_FLOAT
template class BlackoilWellModelGeneric<float, BlackOilDefaultFluidSystemIndices>;
#endif

}
