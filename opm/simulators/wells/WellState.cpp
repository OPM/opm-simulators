/*
  Copyright 2014 SINTEF ICT, Applied Mathematics.
  Copyright 2017 IRIS AS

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

#include <opm/simulators/wells/WellState.hpp>

#include <opm/common/ErrorMacros.hpp>

#include <opm/input/eclipse/Schedule/MSW/WellSegments.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Schedule/Well/WellConnections.hpp>

#include <opm/output/data/Wells.hpp>

#include <opm/material/fluidsystems/BlackOilDefaultFluidSystemIndices.hpp>

#include <opm/simulators/wells/ConnFracStatistics.hpp>
#include <opm/simulators/wells/ParallelWellInfo.hpp>
#include <opm/simulators/wells/PerforationData.hpp>
#include <opm/simulators/wells/RunningStatistics.hpp>

#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <opm/grid/common/p2pcommunicator.hh>

#include <algorithm>
#include <cassert>
#include <initializer_list>
#include <numeric>
#include <optional>
#include <set>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <limits>
#include <vector>

#include <fmt/format.h>

namespace {

using P2PCommunicatorType = Dune::Point2PointCommunicator<Dune::SimpleMessageBuffer>;
using MessageBufferType = P2PCommunicatorType::MessageBufferType;

/// Number of perforations to spread a well's rate over.
///
/// The schedule's open connections, plus any perforation that does not come from the
/// schedule at all -- a perforation of a degree of freedom outside the grid, which the
/// connection list cannot describe.  The count has to be the global one, because a
/// perforation's share of the rate must not depend on how the well is distributed over
/// the ranks; the schedule part already is, and the auxiliary part is summed to match.
///
/// Without the auxiliary term every perforation is given the whole well rate, so a well
/// with n perforations starts the step injecting n times its target.
template <typename Scalar, typename IndexTraits>
Scalar globalPerforationCount(const Opm::Well& ecl_well,
                              const Opm::SingleWellState<Scalar, IndexTraits>& ws)
{
    const auto& eclIndex = ws.perf_data.ecl_index;

    const auto localAux = std::count(eclIndex.begin(), eclIndex.end(),
                                     Opm::AUX_PERFORATION_ECL_INDEX);

    const auto globalAux = ws.parallel_info.get().communication()
        .sum(static_cast<int>(localAux));

    return static_cast<Scalar>(ecl_well.getConnections().num_open() + globalAux);
}

class PackUnpackXConn : public P2PCommunicatorType::DataHandleInterface
{
public:
    using XConn = std::vector<Opm::data::Connection>;

    explicit PackUnpackXConn(const bool   isOwner,
                             const XConn& local,
                             XConn&       global);

    // Pack all data associated with link.
    void pack(const int link, MessageBufferType& buffer) override;

    // Unpack all data associated with link.
    void unpack([[maybe_unused]] const int link,
                MessageBufferType&         buffer) override;

private:
    const XConn& local_;
    XConn& global_;
};

PackUnpackXConn::PackUnpackXConn(const bool   isOwner,
                                 const XConn& local,
                                 XConn&       global)
    : local_ (local)
    , global_(global)
{
    if (! isOwner) {
        return;
    }

    this->global_.insert(this->global_.end(),
                         this->local_.begin(),
                         this->local_.end());
}

void PackUnpackXConn::pack(const int          link,
                           MessageBufferType& buffer)
{
    // We should only get one link
    if (link != 0) {
        throw std::logic_error {
            "link in pack() does not match expected value 0"
        };
    }

    // Write all local connection results
    {
        const auto nconn = this->local_.size();
        buffer.write(nconn);
    }

    for (const auto& conn : this->local_) {
        conn.write(buffer);
    }
}

void PackUnpackXConn::unpack([[maybe_unused]] const int link,
                             MessageBufferType&         buffer)
{
    const auto nconn = [this, &buffer]()
    {
        auto nc = 0 * this->local_.size();
        buffer.read(nc);

        return nc;
    }();

    this->global_.reserve(this->global_.size() + nconn);

    for (auto conn = 0*nconn; conn < nconn; ++conn) {
        this->global_.emplace_back().read(buffer);
    }
}

} // Anonymous namespace

namespace {

template<class Scalar>
struct DissolvedVaporisedRates
{
    Scalar dissolved_gas{0};
    Scalar vaporized_oil{0};
    Scalar vaporized_water{0};
};

// Splits the total surface rates into free and dissolved/vaporised parts
// using the representative ratios of the well, so that free + dissolved
// equals the total exactly. A free part is limited to the interval between
// zero and its total, so that neither part can change sign (also for a zero
// total), and the dissolved/vaporised part takes the remainder.
//
// The ratios apply to hydrocarbon gas only. With solvent the gas rate of the
// well also contains the solvent (given as the argument), which is kept in the
// free gas.
template<class Scalar, class SingleWellState>
DissolvedVaporisedRates<Scalar>
splitSurfaceRates(const SingleWellState& ws, const int waterPos, const int oilPos, const int gasPos,
                  const Scalar solvent)
{
    // A negative position means that the phase is not active.
    const bool waterActive = waterPos >= 0;
    const bool oilActive = oilPos >= 0;
    const bool gasActive = gasPos >= 0;

    DissolvedVaporisedRates<Scalar> res;
    if (!ws.producer || !gasActive) {
        return res;
    }

    const auto& q = ws.surface_rates;
    const auto bounded = [](const Scalar x, const Scalar total) {
        return (total >= 0.0) ? std::clamp(x, Scalar{0.0}, total)
                              : std::clamp(x, total, Scalar{0.0});
    };

    // Hydrocarbon gas rate: the gas rate without the solvent.
    const Scalar qg = bounded(q[gasPos] - solvent, q[gasPos]);

    if (oilActive) {
        const Scalar d = 1.0 - ws.rs_rep * ws.rv_rep;
        if (d > 0.0) {
            const Scalar free_oil = bounded((q[oilPos] - ws.rv_rep * qg) / d, q[oilPos]);
            const Scalar free_gas = bounded((qg - ws.rs_rep * q[oilPos]) / d, qg);
            res.dissolved_gas = qg - free_gas;
            res.vaporized_oil = q[oilPos] - free_oil;
            if (waterActive) {
                // Vaporised water is carried by the free gas.
                res.vaporized_water = bounded(ws.rvw_rep * free_gas, q[waterPos]);
            }
        }
    }
    else if (waterActive) {
        const Scalar d = 1.0 - ws.rsw_rep * ws.rvw_rep;
        if (d > 0.0) {
            const Scalar free_water = bounded((q[waterPos] - ws.rvw_rep * qg) / d, q[waterPos]);
            const Scalar free_gas = bounded((qg - ws.rsw_rep * q[waterPos]) / d, qg);
            res.dissolved_gas = qg - free_gas; // dissolved in water
            res.vaporized_water = q[waterPos] - free_water;
        }
    }

    return res;
}

// Summary rate slot for the injected phase routed into a fracture.  A well
// whose split has not been computed yet (phase -1) reports as water, the
// historical behaviour.
template<class IndexTraits>
Opm::data::Rates::opt fractureRateOption(const int injected_phase)
{
    if (injected_phase == static_cast<int>(IndexTraits::gasPhaseIdx)) {
        return Opm::data::Rates::opt::gas_frac;
    }
    if (injected_phase == static_cast<int>(IndexTraits::oilPhaseIdx)) {
        return Opm::data::Rates::opt::oil_frac;
    }
    return Opm::data::Rates::opt::wat_frac;
}

} // Anonymous namespace

namespace Opm {

template<typename Scalar, typename IndexTraits>
WellState<Scalar, IndexTraits>::WellState(const ParallelWellInfo<Scalar>& pinfo)
{
    PhaseUsageInfo<IndexTraits> pu {};
    wells_.add("test4",
               SingleWellState<Scalar, IndexTraits>{"dummy", pinfo, pu,
                                                     false, 0.0, {}, 0.0});
}

template<typename Scalar, typename IndexTraits>
WellState<Scalar, IndexTraits> WellState<Scalar, IndexTraits>::
serializationTestObject(const ParallelWellInfo<Scalar>& pinfo)
{
    WellState result{PhaseUsageInfo<IndexTraits>{}};
    result.well_rates = {{"test2", {true, {1.0}}}, {"test3", {false, {2.0}}}};
    result.wells_.add("test4", SingleWellState<Scalar, IndexTraits>::serializationTestObject(pinfo));

    return result;
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
base_init(const std::vector<Scalar>& cellPressures,
          const std::vector<Scalar>& cellTemperatures,
          const std::vector<Well>& wells_ecl,
          const std::vector<std::reference_wrapper<ParallelWellInfo<Scalar>>>& parallel_well_info,
          const std::vector<std::vector<PerforationData<Scalar>>>& well_perf_data,
          const SummaryState& summary_state)
{
    // clear old name mapping
    this->wells_.clear();
    {
        // const int nw = wells->number_of_wells;
        const auto nw = wells_ecl.size();
        // const int np = wells->number_of_phases;
        for (std::size_t w = 0; w < nw; ++w) {
            const Well& well = wells_ecl[w];

            // Initialize bhp(), thp(), wellRates(), temperature().
            initSingleWell(cellPressures, cellTemperatures, well, well_perf_data[w], parallel_well_info[w], summary_state);
        }
    }
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
initSingleProducer(const Well& well,
                   const ParallelWellInfo<Scalar>& well_info,
                   Scalar pressure_first_connection,
                   Scalar temperature_first_connection,
                   const std::vector<PerforationData<Scalar>>& well_perf_data,
                   const SummaryState& summary_state)
{
    auto& ws = this->wells_.add(well.name(),
                                SingleWellState<Scalar, IndexTraits>{well.name(),
                                                well_info,
                                                this->phaseUsageInfo(),
                                                true,
                                                pressure_first_connection,
                                                well_perf_data,
                                                temperature_first_connection});

    // the rest of the code needs to executed even if ws.perf_data is empty
    // as this does not say anything for the whole well if it is distributed.
    // Hence never ever return here!
    if (well.getStatus() == Well::Status::OPEN) {
        ws.status = Well::Status::OPEN;
    }

    ws.update_producer_targets(well, summary_state);
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
initSingleInjector(const Well& well,
                   const ParallelWellInfo<Scalar>& well_info,
                   Scalar pressure_first_connection,
                   Scalar temperature_first_connection,
                   const std::vector<PerforationData<Scalar>>& well_perf_data,
                   const SummaryState& summary_state)
{
    const Scalar temperature = well.hasInjTemperature() ? well.inj_temperature() : temperature_first_connection;
    auto& ws = this->wells_.add(well.name(), SingleWellState<Scalar, IndexTraits>{well.name(),
                                             well_info,
                                             this->phaseUsageInfo(),
                                             false,
                                             pressure_first_connection,
                                             well_perf_data,
                                             temperature});

    // the rest of the code needs to executed even if ws.perf_data is empty
    // as this does not say anything for the whole well if it is distributed.
    // Hence never ever return here!
    if (well.getStatus() == Well::Status::OPEN) {
        ws.status = Well::Status::OPEN;
    }

    ws.update_injector_targets(well, summary_state);
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
initSingleWell(const std::vector<Scalar>& cellPressures,
               const std::vector<Scalar>& cellTemperatures,
               const Well& well,
               const std::vector<PerforationData<Scalar>>& well_perf_data,
               const ParallelWellInfo<Scalar>& well_info,
               const SummaryState& summary_state)
{
    Scalar pressure_first_connection = -1;
    Scalar temperature_first_connection = -1;
    if (!well_perf_data.empty()) {
        const auto first_cell_index = well_perf_data[0].cell_index;
        pressure_first_connection = cellPressures[first_cell_index];
        temperature_first_connection = cellTemperatures[first_cell_index];
    }
    // The following call is necessary to ensure that processes that do not contain the first perforation get the correct value
    pressure_first_connection = well_info.broadcastFirstPerforationValue(pressure_first_connection);
    temperature_first_connection = well_info.broadcastFirstPerforationValue(temperature_first_connection);

    if (well.isInjector()) {
        this->initSingleInjector(well, well_info, pressure_first_connection, temperature_first_connection,
                                 well_perf_data, summary_state);
    } else {
        this->initSingleProducer(well, well_info, pressure_first_connection, temperature_first_connection,
                                 well_perf_data, summary_state);
    }
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
init(const std::vector<Scalar>& cellPressures,
     const std::vector<Scalar>& cellTemperatures,
     const Schedule& schedule,
     const std::vector<Well>& wells_ecl,
     const std::vector<std::reference_wrapper<ParallelWellInfo<Scalar>>>& parallel_well_info,
     const int report_step,
     const WellState* prevState,
     const std::vector<std::vector<PerforationData<Scalar>>>& well_perf_data,
     const SummaryState& summary_state,
     const bool enableDistributedWells)
{
    // Call init on base class.
    this->base_init(cellPressures, cellTemperatures,
                    wells_ecl, parallel_well_info,
                    well_perf_data, summary_state);

    this->enableDistributedWells_ = enableDistributedWells;

    this->global_well_info.emplace(schedule, report_step, wells_ecl);

    well_rates.clear();

    this->permanently_inactive_well_names_ = schedule.getInactiveWellNamesAtEnd();

    for (const auto& wname : schedule.wellNames(report_step)) {
        well_rates.insert({wname, std::make_pair(false, std::vector<Scalar>(this->numPhases()))});
    }

    for (const auto& winfo : parallel_well_info) {
        well_rates[winfo.get().name()].first = winfo.get().isOwner();
    }

    if (wells_ecl.empty()) {
        return;
    }

    const auto nw = wells_ecl.size();

    // Initialize perfphaserates_, which must be done here.
    const int np = this->numPhases();

    {
        const auto& wg_events = schedule[report_step].wellgroup_events();
        for (const auto& ecl_well : wells_ecl) {
            const auto& wname = ecl_well.name();
            if (wg_events.has(wname))
                this->well(wname).events = wg_events.at(wname);
        }
    }

    for (std::size_t w = 0; w < nw; ++w) {
        // Initialize perfphaserates_ to well
        // rates divided by the number of perforations.
        const auto& ecl_well = wells_ecl[w];
        auto& ws = this->well(w);
        auto& perf_data = ws.perf_data;
        const int num_perf_this_well = perf_data.size();
        const auto global_num_perf_this_well = globalPerforationCount<Scalar>(ecl_well, ws);

        for (int perf = 0; perf < num_perf_this_well; ++perf) {
            if (wells_ecl[w].getStatus() == Well::Status::OPEN) {
                for (int p = 0; p < this->numPhases(); ++p) {
                    perf_data.phase_rates[this->numPhases()*perf + p] = ws.surface_rates[p] / Scalar(global_num_perf_this_well);
                }
            }
            const auto cell_index = well_perf_data[w][perf].cell_index;
            perf_data.pressure[perf] = cellPressures[cell_index];
            perf_data.temperature[perf] = cellTemperatures[cell_index];
        }
    }

    for (std::size_t w = 0; w < nw; ++w) {
        auto& ws = this->well(w);
        if (wells_ecl[w].isProducer()) {
            const auto controls = wells_ecl[w].productionControls(summary_state);
            if (controls.cmode == Well::ProducerCMode::GRUP && !wells_ecl[w].isAvailableForGroupControl()) {
                ws.production_cmode = Well::ProducerCMode::BHP; // wells always has a BHP control
            } else {
                ws.production_cmode = controls.cmode;
            }
        }
        else {
            const auto controls = wells_ecl[w].injectionControls(summary_state);
            if (controls.cmode == Well::InjectorCMode::GRUP && !wells_ecl[w].isAvailableForGroupControl()) {
                ws.injection_cmode = Well::InjectorCMode::BHP; // wells always has a BHP control
            } else {
                ws.injection_cmode = controls.cmode;
            }
        }
    }

    for (std::size_t w = 0; w < nw; ++w) {
        switch (wells_ecl[w].getStatus()) {
        case Well::Status::SHUT:
            this->shutWell(w);
            break;

        case Well::Status::STOP:
            this->stopWell(w);
            break;

        default:
            this->openWell(w);
            break;
        }
    }

    // intialize wells that have been there before
    // order may change so the mapping is based on the well name
    if ((prevState != nullptr) && (prevState->size() > 0)) {
        for (std::size_t w = 0; w < nw; ++w) {
            const auto old_index = prevState->index(wells_ecl[w].name());
            if (! old_index.has_value()) {
                continue;
            }

            const auto& prev_well = prevState->well(*old_index);

            auto& new_well = this->well(w);
            new_well.init_timestep(prev_well);
            // Keep the lift gas rate (ALQ) set by gas lift optimisation across report steps,
            // unless the schedule changes the well (new targets, status etc.), in which case
            // the optimisation starts over from the default ALQ.
            // updateWellsDefaultALQ() below also resets it if the schedule changes the default.
            if (!new_well.events.hasEvent(WellState::event_mask)) {
                new_well.alq_state = prev_well.alq_state;
            }

            // Preserve the retained limit across time steps and shut periods
            // unless the schedule explicitly re-specifies THP or VFP controls.
            // ACTIONX raises no event here, it is handled from
            // thp_respecified_wells in BlackoilWellModelGeneric::updateEclWells().
            if (prev_well.network_thp_limit.has_value() &&
                new_well.producer == prev_well.producer && new_well.producer &&
                !new_well.events.hasEvent(ScheduleEvents::WELL_THP_UPDATE))
            {
                new_well.network_thp_limit = prev_well.network_thp_limit;
            }

            if (prev_well.status == Well::Status::SHUT || prev_well.was_shut_before_action_applied) {
                // Well was shut in previous state, do not use its values.
                continue;
            }

            // A current schedule STOP/OPEN must take precedence over the previous runtime status.
            if (!new_well.events.hasEvent(ScheduleEvents::WELL_STATUS_CHANGE)) {
                new_well.status = prev_well.status;
            }

            if (new_well.producer != prev_well.producer) {
                // Well changed to/from injector from/to producer, do not
                // use its previous values.
                continue;
            }

            // If new target is set using WCONPROD, WCONINJE etc. we use the new control
            if (!new_well.events.hasEvent(WellState::event_mask)) {
                new_well.injection_cmode = prev_well.injection_cmode;
                new_well.production_cmode = prev_well.production_cmode;
            }

            new_well.surface_rates = prev_well.surface_rates;
            new_well.prev_surface_rates = prev_well.prev_surface_rates;
            new_well.reservoir_rates = prev_well.reservoir_rates;
            new_well.well_potentials = prev_well.well_potentials;
            new_well.group_target = prev_well.group_target;

            // perfPhaseRates
            //
            // Copy perforation rates when the number of perforations is
            // equal, otherwise initialize perfphaserates to well rates
            // divided by the number of perforations.
            //
            // TODO: we might still need the values from the prev_well if
            // the connection structure changes.
            const int unchanged_locally =  (new_well.perf_data.cell_index ==
                                            prev_well.perf_data.cell_index);
            // Make it global
            const int unchanged_globally = new_well.parallel_info.get().communication()
                .min(unchanged_locally);

            if (unchanged_globally != 0) {
                new_well.perf_data.try_assign(prev_well.perf_data);
            } else {
                const auto num_perf_this_well = new_well.perf_data.size();
                const auto global_num_perf_this_well =
                    globalPerforationCount<Scalar>(wells_ecl[w], new_well);

                auto target_rate = new_well.perf_data.phase_rates.begin();
                for (auto perf_index = 0*num_perf_this_well; perf_index < num_perf_this_well; ++perf_index) {
                    for (int p = 0; p < np; ++p, ++target_rate) {
                        *target_rate = new_well.surface_rates[p] / global_num_perf_this_well;
                    }
                }
            }

            // Productivity index.
            new_well.productivity_index = prev_well.productivity_index;

            // If there is no valid VFP table associated, we set the THP
            // value to zero.
            if (wells_ecl[w].vfp_table_number() == 0) {
                new_well.thp = Scalar{};
            }
        }
    }

    updateWellsDefaultALQ(schedule, report_step, summary_state);
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
resize(const std::vector<Well>& wells_ecl,
       const std::vector<std::reference_wrapper<ParallelWellInfo<Scalar>>>& parallel_well_info,
       const Schedule& schedule,
       const bool handle_ms_well,
       const std::size_t numCells,
       const std::vector<std::vector<PerforationData<Scalar>>>& well_perf_data,
       const SummaryState& summary_state,
       const bool enable_distributed_wells,
       const bool thermal)
{
    this->enableDistributedWells_ = enable_distributed_wells;
    const std::vector<Scalar> tmp(numCells, 0.0); // <- UGLY HACK to pass the size
    init(tmp, tmp, schedule, wells_ecl, parallel_well_info, 0, nullptr, well_perf_data, summary_state, this->enableDistributedWells_);

    if (handle_ms_well) {
        initWellStateMSWell(wells_ecl, nullptr, thermal);
    }
}

template<typename Scalar, typename IndexTraits>
const std::vector<Scalar>&
WellState<Scalar, IndexTraits>::currentWellRates(const std::string& wellName) const
{
    auto it = well_rates.find(wellName);

    if (it == well_rates.end())
        OPM_THROW(std::logic_error,
                  "Could not find any rates for well " + wellName);

    return it->second.second;
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
gatherVectorsOnRoot(const std::vector<data::Connection>& from_connections,
                    std::vector<data::Connection>& to_connections,
                    const Parallel::Communication& comm) const
{
    auto send = std::set<int>{};
    auto recv = std::set<int>{};

    const auto isOwner = comm.rank() == 0;
    if (isOwner) {
        for (auto other = 0*comm.size() + 1; other < comm.size(); ++other) {
            recv.insert(other);
        }
    }
    else {
        send.insert(0);
    }

    auto toOwnerComm = P2PCommunicatorType{ comm };
    toOwnerComm.insertRequest(send, recv);

    PackUnpackXConn lineariser { isOwner, from_connections, to_connections };
    toOwnerComm.exchange(lineariser);
}

template<typename Scalar, typename IndexTraits>
data::Wells
WellState<Scalar, IndexTraits>::
report(const int*                            globalCellIdxMap,
       const std::function<bool(const std::size_t)>& wasDynamicallyClosed,
       const RsConstInfo&                    rsConst) const
{
    if (this->numWells() == 0) {
        return {};
    }

    const auto useRsConst = rsConst.enabled
        && this->phaseUsageInfo_.phaseIsActive(oilPhaseIdx);

    using rt = data::Rates::opt;

    data::Wells res;
    for (std::size_t well_index = 0; well_index < this->size(); ++well_index) {
        const auto& ws = this->well(well_index);
        if ((ws.status == Well::Status::SHUT) && !wasDynamicallyClosed(well_index))
        {
            continue;
        }

        const auto& reservoir_rates = ws.reservoir_rates;
        const auto& well_potentials = ws.well_potentials;
        const auto& wpi = ws.productivity_index;
        const auto& wv = ws.surface_rates;
        const auto frac_rate = ws.sum_fracture_rate();
        const auto frac_rate_opt =
            fractureRateOption<IndexTraits>(ws.perf_data.fracture_data.injected_phase);
        const auto& wname = this->name(well_index);

        auto dummyWell = data::Well{};
        auto& well = ws.parallel_info.get().isOwner() ? res[wname] : dummyWell;

        well.bhp = ws.bhp;
        well.thp = ws.thp;
        well.temperature = ws.temperature;
        well.efficiency_scaling_factor = ws.efficiency_scaling_factor;
        well.filtrate.rate = ws.sum_filtrate_rate();
        well.filtrate.total = ws.sum_filtrate_total();
        well.filtrate.concentration = ws.filtrate_conc;

        const auto& pu = this->phaseUsageInfo_;

        if (pu.phaseIsActive(waterPhaseIdx)) {
            const int phase_pos = pu.canonicalToActivePhaseIdx(waterPhaseIdx);
            well.rates.set(rt::wat, wv[phase_pos]);
            well.rates.set(rt::wat_frac, (frac_rate_opt == rt::wat_frac) ? frac_rate : 0.0);
            well.rates.set(rt::reservoir_water, reservoir_rates[phase_pos]);
            well.rates.set(rt::productivity_index_water, wpi[phase_pos]);
            well.rates.set(rt::well_potential_water, well_potentials[phase_pos]);
            well.rates.set(rt::mass_wat, ws.sum_wat_mass_rates());
        }

        if (pu.phaseIsActive(oilPhaseIdx)) {
            const int phase_pos = pu.canonicalToActivePhaseIdx(oilPhaseIdx);
            well.rates.set(rt::oil, wv[phase_pos]);
            well.rates.set(rt::oil_frac, (frac_rate_opt == rt::oil_frac) ? frac_rate : 0.0);
            well.rates.set(rt::reservoir_oil, reservoir_rates[phase_pos]);
            well.rates.set(rt::productivity_index_oil, wpi[phase_pos]);
            well.rates.set(rt::well_potential_oil, well_potentials[phase_pos]);
        }

        if (useRsConst && ws.producer) {
            // Gas production rates are Rs * oil rate for dead-oil runs with
            // constant Rs values.
            const auto qg = rsConst.value *
                wv[pu.canonicalToActivePhaseIdx(oilPhaseIdx)];

            well.rates.set(rt::gas, qg);
            well.rates.set(rt::dissolved_gas, qg);

            // Reservoir gas is zero since gas is not an active phase.
            well.rates.set(rt::reservoir_gas, 0.0);
            well.rates.set(rt::well_potential_gas, 0.0);
            well.rates.set(rt::productivity_index_gas, 0.0);
        }

        if (pu.phaseIsActive(gasPhaseIdx)) {
            const int phase_pos = pu.canonicalToActivePhaseIdx(gasPhaseIdx);
            well.rates.set(rt::gas, wv[phase_pos]);
            well.rates.set(rt::gas_frac, (frac_rate_opt == rt::gas_frac) ? frac_rate : 0.0);
            well.rates.set(rt::reservoir_gas, reservoir_rates[phase_pos]);
            well.rates.set(rt::productivity_index_gas, wpi[phase_pos]);
            well.rates.set(rt::well_potential_gas, well_potentials[phase_pos]);
        }

        if (pu.hasSolvent() || pu.hasZFraction()) {
            well.rates.set(rt::solvent, ws.sum_solvent_rates());
        }

        if (pu.hasPolymer()) {
            well.rates.set(rt::polymer, ws.sum_polymer_rates());
        }

        if (pu.hasBrine()) {
            well.rates.set(rt::brine, ws.sum_brine_rates());
        }

        if (pu.hasEnergy()) {
            well.rates.set(rt::energy,  ws.energy_rate);
        }

        if (pu.hasBiofilm() || pu.hasMICP()) {
            well.rates.set(rt::microbial, ws.sum_microbial_rates());
            if (pu.hasMICP()) {
                well.rates.set(rt::oxygen, ws.sum_oxygen_rates());
                well.rates.set(rt::urea, ws.sum_urea_rates());
            }
        }

        if (ws.producer) {
            well.rates.set(rt::alq, ws.alq_state.get());
        }
        else {
            well.rates.set(rt::alq, 0.0);
        }

        {
            // With solvent the gas rate of the well includes the solvent.
            // The solvent rates of the zfraction model are stored differently.
            const Scalar solvent = (pu.hasSolvent() && ws.producer) ? ws.sum_solvent_rates() : Scalar{0.0};
            const auto dv = splitSurfaceRates<Scalar>(
                ws,
                pu.phaseIsActive(waterPhaseIdx) ? pu.canonicalToActivePhaseIdx(waterPhaseIdx) : -1,
                pu.phaseIsActive(oilPhaseIdx) ? pu.canonicalToActivePhaseIdx(oilPhaseIdx) : -1,
                pu.phaseIsActive(gasPhaseIdx) ? pu.canonicalToActivePhaseIdx(gasPhaseIdx) : -1,
                solvent);

            if (!rsConst.enabled) {
                well.rates.set(rt::dissolved_gas, dv.dissolved_gas);
            }
            well.rates.set(rt::vaporized_oil, dv.vaporized_oil);
            well.rates.set(rt::vaporized_water, dv.vaporized_water);
        }

        {
            auto& curr = well.current_control;

            curr.isProducer = ws.producer;
            curr.prod = ws.production_cmode;
            curr.inj  = ws.injection_cmode;

            // A producer whose active control is the one carrying its
            // converted drawdown limit reports drawdown control instead.
            curr.drawdownLimited = ws.producer
                && ws.weldraw_cmode.has_value()
                && (ws.production_cmode == *ws.weldraw_cmode);
        }

        if (const auto& pwinfo = ws.parallel_info.get();
            pwinfo.communication().size() == 1)
        {
            reportConnections(well.connections, well_index, globalCellIdxMap);
        }
        else {
            std::vector<data::Connection> connections;

            reportConnections(connections, well_index, globalCellIdxMap);
            gatherVectorsOnRoot(connections, well.connections, pwinfo.communication());
        }

        const auto nseg = ws.segments.size();
        for (auto seg_ix = 0*nseg; seg_ix < nseg; ++seg_ix) {
            const auto seg_no = ws.segments.segment_number()[seg_ix];
            well.segments[seg_no] = this->reportSegmentResults(well_index, seg_ix, seg_no);
        }
    }

    return res;
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
reportIntervalConnectionOilProduction(const double                                     dt,
                                      const std::function<bool(const std::string&)>&   wasDynamicallyClosed,
                                      const std::function<double(const std::string&)>& wellEffFac,
                                      const std::function<void(int, double)>&          copt) const
{
    const auto& pu = this->phaseUsageInfo_;

    if (! pu.phaseIsActive(oilPhaseIdx)) {
        return;
    }

    const auto np   = static_cast<std::size_t>(this->numPhases());
    const auto opos = pu.canonicalToActivePhaseIdx(oilPhaseIdx);

    for (const auto& xw : this->wells_) {
        if (! xw.producer ||
            ! xw.parallel_info.get().hasLocalCells() ||
            ((xw.status == Well::Status::SHUT) &&
             ! wasDynamicallyClosed(xw.name)))
        {
            // Not a producing well, not connected to this rank, or the well
            // is shut.  In other words, there is nothing to do for this
            // well on this rank.
            continue;
        }

        const auto effective_dt = dt * wellEffFac(xw.name);

        if (! (effective_dt > 0.0)) {
            continue;
        }

        const auto* qo = &xw.perf_data.phase_rates[0*np + opos];

        for (const auto& cell : xw.perf_data.cell_index) {
            // Note sign of *qo to convert from injection to production.
            copt(cell, (- *qo) * effective_dt);
            qo += np;
        }
    }
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
reportConnections(std::vector<data::Connection>& connections,
                  const std::size_t well_index,
                  const int* globalCellIdxMap) const
{
    const auto& ws = this->well(well_index);

    const auto& perf_data = ws.perf_data;
    const auto  num_perf_well = perf_data.size();

    connections.resize(num_perf_well);

    for (auto i = 0*num_perf_well; i < num_perf_well; ++i) {
        // For LGR perforations, write the LGR-local Cartesian identity so
        // that (lgr_grid, index) uniquely identifies the cell.  Going
        // through globalCellIdxMap (= CpGrid::globalCell()) would yield
        // the level-0 ancestor's Cartesian -- shared by all refined
        // siblings under one coarse parent -- which aliases the cell.
        if (perf_data.ecl_index[i] == AUX_PERFORATION_ECL_INDEX) {
            // A perforation of an auxiliary degree of freedom has no grid cell and
            // no schedule connection; give it an index nothing will match, so the
            // per-connection output simply does not report it.
            connections[i].index = std::numeric_limits<std::size_t>::max();
            connections[i].lgr_grid = 0;
            continue;
        }

        connections[i].index = (perf_data.grid_id[i] > 0)
            ? perf_data.global_index[i]
            : globalCellIdxMap[perf_data.cell_index[i]];
        connections[i].lgr_grid = perf_data.grid_id[i];
    }

    this->reportConnectionFactors(well_index, connections);
    this->reportConnectionPressuresAndRates(well_index, connections);

    if (! ws.producer) {
        this->reportConnectionFilterCake(well_index, connections);
        this->reportConnectionFracture(well_index, connections);
    }

    if (! perf_data.connFracStatistics.empty()) {
        this->reportFractureStatistics(perf_data.connFracStatistics,
                                       connections);
    }
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
initWellStateMSWell(const std::vector<Well>& wells_ecl,
                    const WellState* prev_well_state,
                    const bool thermal)
{
    // still using the order in wells
    const auto nw = wells_ecl.size();
    if (nw == 0) {
        return;
    }
    const int np = this->numPhases();

    std::optional<std::string> distributedMSWellLocalErrorMessage;
    std::optional<std::string> connectionWithoutAssociatedSegmentsLocalErrorMessage;
    std::optional<std::string> initializePerforationMismatchLocalErrorMessage;

    // in the init function, the well rates and perforation rates have been initialized or copied from prevState
    // what we do here, is to set the segment rates and perforation rates
    for (std::size_t w = 0; w < nw; ++w) {
        const auto& well_ecl = wells_ecl[w];
        if (this->is_permanently_inactive_well(well_ecl.name()))
            continue;

        auto& ws = this->well(w);

        if (well_ecl.isMultiSegment()) {
            const WellSegments& segment_set = well_ecl.getSegments();
            // assuming the order of the perforations in well_ecl is the same with Wells
            const WellConnections& completion_set = well_ecl.getConnections();
            // number of segment for this single well
            ws.segments = SegmentState<Scalar>{np, segment_set};
            const auto well_nseg = segment_set.size();
            int n_activeperf = 0;
            int n_activeperf_local = 0;

            // we need to know for each segment, how many perforation it has and how many segments using it as outlet_segment
            // that is why I think we should use a well model to initialize the WellState here
            std::vector<std::vector<int>> segment_perforations(well_nseg);
            std::unordered_map<int,int> active_perf_index_local_to_global = {};
            std::unordered_map<int,int> active_to_local = {};
            for (std::size_t perf = 0; perf < completion_set.size(); ++perf) {
                const Connection& connection = completion_set.get(perf);
                if (connection.state() == Connection::State::OPEN) {
                    const int segment_index = segment_set.segmentNumberToIndex(connection.segment());
                    if (segment_index < 0) {
                        if (!connectionWithoutAssociatedSegmentsLocalErrorMessage) {
                            connectionWithoutAssociatedSegmentsLocalErrorMessage = ""; // First well with error: initialize the string
                        }

                        // Append to the existing error message for errors in further wells
                        *connectionWithoutAssociatedSegmentsLocalErrorMessage +=
                            fmt::format("COMPSEGS: Well {} has connection in cell {}, {}, {} "
                            "without associated segment.\n", well_ecl.name(),
                            connection.getI() + 1 , connection.getJ() + 1,
                            connection.getK() + 1 );
                    }
                    else {
                        segment_perforations[segment_index].push_back(n_activeperf);
                    }
                    if (ws.parallel_info.get().globalPerfToLocalPerf(perf) >= 0) {
                        active_perf_index_local_to_global.insert({n_activeperf_local, n_activeperf});
                        active_to_local.insert({n_activeperf, ws.parallel_info.get().globalPerfToLocalPerf(perf)});
                        n_activeperf_local++;
                    }
                    n_activeperf++;
                }
            }
            // Auxiliary perforations follow the schedule ones, in local order.
            for (std::size_t perf = 0; perf < ws.perf_data.size(); ++perf) {
                if (ws.perf_data.ecl_index[perf] != AUX_PERFORATION_ECL_INDEX) {
                    continue;
                }
                const int segment_index = segment_set.segmentNumberToIndex(ws.perf_data.segment[perf]);
                if (segment_index >= 0) {
                    segment_perforations[segment_index].push_back(n_activeperf);
                }
                active_perf_index_local_to_global.insert({n_activeperf_local, n_activeperf});
                active_to_local.insert({n_activeperf, static_cast<int>(perf)});
                n_activeperf_local++;
                n_activeperf++;
            }
            ws.parallel_info.get().setActivePerfToLocalPerfMap(active_to_local);

            // Check if the multi-segment well is distributed across several processes by comparing the local number
            // of active perforations (ws.perf_data.size()) with the total number of active perforations (n_activeperf).
            // If they differ on any rank, the well is considered distributed.

            if (static_cast<int>(ws.perf_data.size()) != n_activeperf) {
                if (!distributedMSWellLocalErrorMessage) {
                    distributedMSWellLocalErrorMessage = ""; // First well with error: initialize the string
                }

                // Append to the existing error message for errors in further wells
                *distributedMSWellLocalErrorMessage += fmt::format(
                    "Distributed multi-segment well {} detected on rank {}.\n"
                    "The number of active perforations on rank {} is {}, but the total number of active perforations is {}.\n\n",
                    well_ecl.name(),
                    ws.parallel_info.get().communication().rank(),
                    ws.parallel_info.get().communication().rank(),
                    ws.perf_data.size(),
                    n_activeperf
                );
            }


            std::vector<std::vector<int>> segment_inlets(well_nseg);
            for (std::size_t seg = 0; seg < well_nseg; ++seg) {
                const Segment& segment = segment_set[seg];
                const int segment_number = segment.segmentNumber();
                const int outlet_segment_number = segment.outletSegment();
                if (outlet_segment_number > 0) {
                    const int segment_index = segment_set.segmentNumberToIndex(segment_number);
                    const int outlet_segment_index = segment_set.segmentNumberToIndex(outlet_segment_number);
                    segment_inlets[outlet_segment_index].push_back(segment_index);
                }
            }

            auto& perf_data = ws.perf_data;
            const auto& pu = this->phaseUsageInfo_;
            // for the seg_rates_, now it becomes a recursive solution procedure.
            if (pu.phaseIsActive(gasPhaseIdx)) {
                auto& perf_rates = perf_data.phase_rates;
                const int gaspos = pu.canonicalToActivePhaseIdx(gasPhaseIdx);
                // scale the phase rates for Gas to avoid too bad initial guess for gas fraction
                // it will probably benefit the standard well too, while it needs to be justified
                // TODO: to see if this strategy can benefit StandardWell too
                // TODO: it might cause big problem for gas rate control or if there is a gas rate limit
                // maybe the best way is to initialize the fractions first then get the rates
                for (std::size_t perf = 0; perf < perf_data.size(); perf++)
                    perf_rates[perf*np + gaspos] *= 100;
            }

            const auto& perf_rates = perf_data.phase_rates;
            const auto& perf_press = perf_data.pressure;
            const auto& perf_temperature = perf_data.temperature;
            // The function calculateSegmentRates as well as the loop filling the segment_pressure work
            // with *global* containers. Now we create global vectors containing the phase_rates and
            // pressures of all processes.
            size_t number_of_global_perfs = 0;

            if (ws.parallel_info.get().communication().size() > 1) {
                number_of_global_perfs = ws.parallel_info.get().communication().sum(perf_data.size());
            } else {
                number_of_global_perfs = perf_data.size();
            }

            std::vector<Scalar> perforation_rates(number_of_global_perfs * np, 0.0);
            std::vector<Scalar> perforation_pressures(number_of_global_perfs, 0.0);
            std::vector<Scalar> perforation_temperature(number_of_global_perfs, 0.0);

            assert(perf_data.size() == perf_press.size());
            assert(perf_data.size() * np == perf_rates.size());
            for (std::size_t perf = 0; perf < perf_data.size(); ++perf) {
                if (auto candidate = active_perf_index_local_to_global.find(static_cast<int>(perf));
                    candidate != active_perf_index_local_to_global.end()) {
                    const int global_active_perf_index = candidate->second;
                    perforation_pressures[global_active_perf_index] = perf_press[perf];
                    perforation_temperature[global_active_perf_index] = perf_temperature[perf];
                    for (int i = 0; i < np; i++) {
                        perforation_rates[global_active_perf_index * np + i] = perf_rates[perf * np + i];
                    }
                } else {
                    if (!initializePerforationMismatchLocalErrorMessage) {
                        initializePerforationMismatchLocalErrorMessage = ""; // First well with error: initialize the string
                    }

                    // Append to the existing error message for errors in further wells
                    *initializePerforationMismatchLocalErrorMessage += fmt::format("Error when initializing MS Well state of well {}, there is no active perforation index for the local index {}.\n", well_ecl.name(), perf);
                }
            }
            if (ws.parallel_info.get().communication().size() > 1) {
                ws.parallel_info.get().communication().sum(perforation_rates.data(), perforation_rates.size());
                ws.parallel_info.get().communication().sum(perforation_pressures.data(), perforation_pressures.size());
                ws.parallel_info.get().communication().sum(perforation_temperature.data(), perforation_temperature.size());
            }

            calculateSegmentRates(ws.parallel_info, segment_inlets, segment_perforations, perforation_rates, np, 0 /* top segment */, ws.segments.rates);

            // for the segment pressure, the segment pressure is the same with the first perforation belongs to the segment
            // if there is no perforation associated with this segment, it uses the pressure from the outlet segment
            // which requires the ordering is successful
            // Not sure what is the best way to handle the initialization, hopefully, the bad initialization can be
            // improved during the solveWellEq process
            {
                // top segment is always the first one, and its pressure is the well bhp
                auto& segment_pressure = ws.segments.pressure;
                auto& segment_temperature = ws.segments.temperature;
                segment_pressure[0] = ws.bhp;
                segment_temperature[0] = ws.temperature;
                for (std::size_t seg = 1; seg < well_nseg; ++seg) {
                    const int outlet_seg = segment_set[seg].outletSegment();
                    const int outlet_seg_index = segment_set.segmentNumberToIndex(outlet_seg);
                    if (!segment_perforations[seg].empty()) {
                        const int first_perf_global_index = segment_perforations[seg][0];
                        segment_pressure[seg] = perforation_pressures[first_perf_global_index];
                        // TODO: temperature initialisation could be more consistent.
                        // Thermal: per-segment temperature; isothermal: the single well temperature.
                        segment_temperature[seg] = thermal
                            ? (ws.producer ? perforation_temperature[first_perf_global_index]
                                           : segment_temperature[outlet_seg_index])
                            : ws.temperature;
                    } else {
                        // using the outlet segment pressure // it needs the ordering is correct
                        segment_pressure[seg] = segment_pressure[outlet_seg_index];
                        segment_temperature[seg] = thermal ? segment_temperature[outlet_seg_index]
                                                           : ws.temperature;
                    }
                }
            }
        }
    }

    {
        // Instead of throwing inside the loop over all wells, collect the findings and throw at the end.
        // Throwing inside of the loop over all wells leads to a deadlock in some cases.

        std::string fullErrorMessage = {};

        if (!this->enableDistributedWells_ && distributedMSWellLocalErrorMessage) {
            *distributedMSWellLocalErrorMessage += "Either adjust the partitioning or set the flag --allow-distributed-wells to true.\n";
            fullErrorMessage += *distributedMSWellLocalErrorMessage;
        }

        if (connectionWithoutAssociatedSegmentsLocalErrorMessage) {
            fullErrorMessage += *connectionWithoutAssociatedSegmentsLocalErrorMessage;
        }

        if (initializePerforationMismatchLocalErrorMessage) {
            fullErrorMessage += *initializePerforationMismatchLocalErrorMessage;
        }

        if (!fullErrorMessage.empty()) {
            throw std::logic_error(fullErrorMessage);
        }
    }

    if (prev_well_state) {
        for (std::size_t w = 0; w < nw; ++w) {
            const Well& well = wells_ecl[w];
            if (well.getStatus() == Well::Status::SHUT)
                continue;

            if (!well.isMultiSegment())
                continue;

            const auto& wname = well.name();
            if (prev_well_state->has(wname)) {
                auto& ws = this->well(w);
                const auto& prev_ws = prev_well_state->well(wname);
                if (prev_ws.status == Well::Status::SHUT || prev_ws.was_shut_before_action_applied) {
                    // Well was shut in previous state, do not use its values.
                    continue;
                }

                // we do not copy the segment information if the number of segments have changed
                // safer way should be to check the relevant Event
                if (ws.segments.size() == prev_ws.segments.size()) {
                    ws.segments = prev_ws.segments;
                }
            }
        }
    }
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
calculateSegmentRatesBeforeSum(const ParallelWellInfo<Scalar>& pw_info,
                               const std::vector<std::vector<int>>& segment_inlets,
                               const std::vector<std::vector<int>>& segment_perforations,
                               const std::vector<Scalar>& perforation_rates,
                               const int np, const int segment,
                               std::vector<Scalar>& segment_rates)
{
    // the rate of the segment equals to the sum of the contribution from the perforations and inlet segment rates.
    // the first segment is always the top segment, its rates should be equal to the well rates.
    assert(segment_inlets.size() == segment_perforations.size());
    const auto well_nseg = segment_inlets.size();
    if (segment == 0) { // beginning the calculation
        segment_rates.resize(np * well_nseg, 0.0);
    }
    // contributions from the perforations belong to this segment
    for (const int& perf : segment_perforations[segment]) {
        auto local_perf = pw_info.activePerfToLocalPerf(perf);
        // If local_perf == -1, then the perforation is not on this process.
        // The perforation of the other processes are added in calculateSegmentRates.
        if (local_perf > -1) {
            for (int p = 0; p < np; ++p) {
                segment_rates[np * segment + p] += perforation_rates[np * local_perf + p];
            }
        }
    }
    for (const int& inlet_seg : segment_inlets[segment]) {
        calculateSegmentRatesBeforeSum(pw_info, segment_inlets, segment_perforations, perforation_rates, np, inlet_seg, segment_rates);
        for (int p = 0; p < np; ++p) {
            segment_rates[np * segment + p] += segment_rates[np * inlet_seg + p];
        }
    }
}
template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
calculateSegmentRates(const ParallelWellInfo<Scalar>& pw_info,
                      const std::vector<std::vector<int>>& segment_inlets,
                      const std::vector<std::vector<int>>& segment_perforations,
                      const std::vector<Scalar>& perforation_rates,
                      const int np, const int segment,
                      std::vector<Scalar>& segment_rates)
{
    calculateSegmentRatesBeforeSum(pw_info, segment_inlets, segment_perforations, perforation_rates, np, segment, segment_rates);
    pw_info.communication().sum(segment_rates.data(), segment_rates.size());
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::stopWell(std::size_t well_index)
{
    auto& ws = this->well(well_index);
    ws.stop();
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::openWell(std::size_t well_index)
{
    auto& ws = this->well(well_index);
    ws.open();
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::shutWell(std::size_t well_index)
{
    auto& ws = this->well(well_index);
    ws.shut();
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::updateStatus(std::size_t well_index, WellStatus status)
{
    auto& ws = this->well(well_index);
    ws.updateStatus(status);
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::communicateGroupRates(const Parallel::Communication& comm)
{
    // Compute the size of the data.
    std::size_t sz = std::accumulate(this->well_rates.begin(), this->well_rates.end(), std::size_t{0},
                     [](const std::size_t acc, const auto& rates)
                     { return acc + rates.second.second.size(); });

    // Make a vector and collect all data into it.
    std::vector<Scalar> data(sz);
    auto pos = data.begin();
    std::ranges::for_each(this->well_rates,
                          [&pos](const auto& input)
                          {
                              const auto& [owner, rates] = input.second;
                              if (owner) {
                                  std::ranges::copy(rates, pos);
                              }
                              pos += rates.size();
                          });

    assert(pos == data.end());

    // Communicate it with a single sum() call.
    comm.sum(data.data(), data.size());

    pos = data.begin();
    std::ranges::for_each(this->well_rates,
                          [&pos](auto& input)
                          {
                              auto& rates = input.second.second;
                              std::copy_n(pos, rates.size(), rates.begin());
                              pos += rates.size();
                          });
    assert(pos == data.end());
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::updateGlobalIsGrup(const Parallel::Communication& comm,  const std::vector<WellStatus>& well_status)
{
    this->global_well_info.value().clear();
    for (std::size_t well_index = 0; well_index < this->size(); well_index++) {
        const auto& ws = this->well(well_index);
        // We cannot use the well status directly from the well state here as well, may
        // be temporarily stopped due to convergence or operability issues
        const auto& this_well_status = well_status[well_index];
        this->global_well_info.value().update_efficiency_scaling_factor(well_index, ws.efficiency_scaling_factor);
        if (ws.producer)
            this->global_well_info.value().update_producer(well_index, this_well_status, ws.production_cmode);
        else
            this->global_well_info.value().update_injector(well_index, this_well_status, ws.injection_cmode);
    }
    this->global_well_info.value().communicate(comm);
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
updateEfficiencyScalingFactor(const std::string& wellName,
                              const Scalar value)
{
    const auto idx = this->index(wellName);
    this->global_well_info.value().update_efficiency_scaling_factor(*idx, value);
    this->well(*idx).efficiency_scaling_factor = value;
}

template<typename Scalar, typename IndexTraits>
data::Segment
WellState<Scalar, IndexTraits>::
reportSegmentResults(const int well_id,
                     const int seg_ix,
                     const int seg_no) const
{
    using PhaseQuant = data::SegmentPhaseQuantity::Item;
    using PhaseDensity = data::SegmentPhaseDensity::Item;

    const auto& segments = this->well(well_id).segments;
    if (segments.empty()) {
        return {};
    }

    auto seg_res = data::Segment{};
    {
        using Value = data::SegmentPressures::Value;

        auto& segpress = seg_res.pressures;
        segpress[Value::Pressure] = segments.pressure[seg_ix];
        segpress[Value::PDrop] = segments.pressure_drop(seg_ix);
        segpress[Value::PDropHydrostatic] = segments.pressure_drop_hydrostatic[seg_ix];
        segpress[Value::PDropFriction] = segments.pressure_drop_friction[seg_ix];
        segpress[Value::PDropAccel] = segments.pressure_drop_accel[seg_ix];
    }

    const int num_phases = this->numPhases();
    const auto* rate = &segments.rates[seg_ix * num_phases];
    const auto* resv = &segments.phase_resv_rates[seg_ix * num_phases];
    const auto* velocity = &segments.phase_velocity[seg_ix * num_phases];
    const auto* holdup = &segments.phase_holdup[seg_ix * num_phases];
    const auto* viscosity = &segments.phase_viscosity[seg_ix * num_phases];
    const auto* density = &segments.phase_density[seg_ix * (num_phases + 2)]; // +2 for mixture densities

    const auto& pu = this->phaseUsageInfo_;

    if (pu.phaseIsActive(waterPhaseIdx))  {
        const auto iw = pu.canonicalToActivePhaseIdx(waterPhaseIdx);

        seg_res.rates.set(data::Rates::opt::wat, rate[iw]);
        seg_res.rates.set(data::Rates::opt::reservoir_water, resv[iw]);
        seg_res.velocity.set(PhaseQuant::Water, velocity[iw]);
        seg_res.holdup.set(PhaseQuant::Water, holdup[iw]);
        seg_res.viscosity.set(PhaseQuant::Water, viscosity[iw]);
        seg_res.density.set(PhaseDensity::Water, density[iw]);
    }

    if (pu.phaseIsActive(oilPhaseIdx))  {
        const auto io = pu.canonicalToActivePhaseIdx(oilPhaseIdx);

        seg_res.rates.set(data::Rates::opt::oil, rate[io]);
        seg_res.rates.set(data::Rates::opt::vaporized_oil, segments.vaporized_oil_rate[seg_ix]);
        seg_res.rates.set(data::Rates::opt::reservoir_oil, resv[io]);
        seg_res.velocity.set(PhaseQuant::Oil, velocity[io]);
        seg_res.holdup.set(PhaseQuant::Oil, holdup[io]);
        seg_res.viscosity.set(PhaseQuant::Oil, viscosity[io]);
        seg_res.density.set(PhaseDensity::Oil, density[io]);
    }

    if (pu.phaseIsActive(gasPhaseIdx))  {
        const auto ig = pu.canonicalToActivePhaseIdx(gasPhaseIdx);

        seg_res.rates.set(data::Rates::opt::gas, rate[ig]);
        seg_res.rates.set(data::Rates::opt::dissolved_gas, segments.dissolved_gas_rate[seg_ix]);
        seg_res.rates.set(data::Rates::opt::reservoir_gas, resv[ig]);
        seg_res.velocity.set(PhaseQuant::Gas, velocity[ig]);
        seg_res.holdup.set(PhaseQuant::Gas, holdup[ig]);
        seg_res.viscosity.set(PhaseQuant::Gas, viscosity[ig]);
        seg_res.density.set(PhaseDensity::Gas, density[ig]);
    }

    seg_res.segNumber = seg_no;

    // Recall: The mixture density *without* exponents is stored at offset
    // 'num_phases' and the mixture density *with* exponents is stored at
    // offset 'num_phases + 1'.
    seg_res.density.set(PhaseDensity::Mixture, density[num_phases]);
    seg_res.density.set(PhaseDensity::MixtureWithExponents, density[num_phases + 1]);

    return seg_res;
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
reportConnectionFactors(const std::size_t well_index,
                        std::vector<data::Connection>& connections) const
{
    const auto& perf_data = this->well(well_index).perf_data;
    const auto num_perf_well = perf_data.size();

    for (auto i = 0*num_perf_well; i < num_perf_well; ++i) {
        auto& connection = connections[i];

        connection.trans_factor = perf_data.connection_transmissibility_factor[i];
        connection.d_factor = perf_data.connection_d_factor[i];
        connection.compact_mult = perf_data.connection_compaction_tmult[i];
    }
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
reportConnectionPressuresAndRates(const std::size_t well_index,
                                  std::vector<data::Connection>& connections) const
{
    using rt = data::Rates::opt;

    const int np = this->numPhases();
    std::vector<rt> phs(np);
    std::vector<rt> pi(np);

    const auto& pu = this->phaseUsageInfo_;

    if (pu.phaseIsActive(waterPhaseIdx)) {
        const int phasepos = pu.canonicalToActivePhaseIdx(waterPhaseIdx);
        phs.at(phasepos) = rt::wat;
        pi .at(phasepos) = rt::productivity_index_water;
    }

    if (pu.phaseIsActive(oilPhaseIdx)) {
        const int phasepos = pu.canonicalToActivePhaseIdx(oilPhaseIdx);
        phs.at(phasepos) = rt::oil;
        pi .at(phasepos) = rt::productivity_index_oil;
    }

    if (pu.phaseIsActive(gasPhaseIdx)) {
        const int phasepos = pu.canonicalToActivePhaseIdx(gasPhaseIdx);
        phs.at(phasepos) = rt::gas;
        pi .at(phasepos) = rt::productivity_index_gas;
    }

    const auto& ws = this->well(well_index);
    const auto& perf_data = ws.perf_data;
    const auto  num_perf_well = perf_data.size();

    for (auto i = 0*num_perf_well; i < num_perf_well; ++i) {
        auto& connection = connections[i];

        {
            const auto* rates = &perf_data.phase_rates[np * i];
            const auto* connPI = &perf_data.prod_index[np * i];

            for (int p = 0; p < np; ++p) {
                connection.rates.set(phs[p], rates [p]);
                connection.rates.set(pi [p], connPI[p]);
            }
        }

        connection.pressure = perf_data.pressure[i];
        connection.reservoir_rate = perf_data.rates[i];

        connection.rates.set(rt::dissolved_gas, perf_data.phase_mixing_rates[i][ws.dissolved_gas]);
        connection.rates.set(rt::vaporized_oil, perf_data.phase_mixing_rates[i][ws.vaporized_oil]);
    }

    if (pu.hasPolymer()) {
        for (auto i = 0*num_perf_well; i < num_perf_well; ++i) {
            connections[i].rates.set(rt::polymer, perf_data.polymer_rates[i]);
        }
    }

    if (pu.hasBrine()) {
        for (auto i = 0*num_perf_well; i < num_perf_well; ++i) {
            connections[i].rates.set(rt::brine, perf_data.brine_rates[i]);
        }
    }

    if (pu.hasSolvent()) {
        for (auto i = 0*num_perf_well; i < num_perf_well; ++i) {
            connections[i].rates.set(rt::solvent, perf_data.solvent_rates[i]);
        }
    }

    if (pu.hasBiofilm() || pu.hasMICP()) {
        for (auto i = 0*num_perf_well; i < num_perf_well; ++i) {
            connections[i].rates.set(rt::microbial, perf_data.microbial_rates[i]);
            if (pu.hasMICP()) {
                connections[i].rates.set(rt::oxygen, perf_data.oxygen_rates[i]);
                connections[i].rates.set(rt::urea, perf_data.urea_rates[i]);
            }
        }
    }

    if (pu.hasCO2orH2Store()) {
        for (auto i = 0*num_perf_well; i < num_perf_well; ++i) {
            connections[i].rates.set(rt::mass_gas, perf_data.gas_mass_rates[i]);
        }
    }

    if (pu.phaseIsActive(waterPhaseIdx) ) {
        for (auto i = 0*num_perf_well; i < num_perf_well; ++i) {
            connections[i].rates.set(rt::mass_wat, perf_data.wat_mass_rates[i]);
        }
    }
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
reportConnectionFilterCake(const std::size_t well_index,
                           std::vector<data::Connection>& connections) const
{
    const auto& perf_data = this->well(well_index).perf_data;
    const auto num_perf_well = perf_data.size();

    const auto& filtrate_data = perf_data.filtrate_data;

    for (auto i = 0*num_perf_well; i < num_perf_well; ++i) {
        auto& filtrate = connections[i].filtrate;

        filtrate.rate = filtrate_data.rates[i];
        filtrate.total = filtrate_data.total[i];
        filtrate.skin_factor = filtrate_data.skin_factor[i];
        filtrate.thickness = filtrate_data.thickness[i];
        filtrate.poro = filtrate_data.poro[i];
        filtrate.perm = filtrate_data.perm[i];
        filtrate.radius = filtrate_data.radius[i];
        filtrate.area_of_flow = filtrate_data.area_of_flow[i];
        filtrate.flow_factor = filtrate_data.flow_factor[i];
        filtrate.fracture_rate = filtrate_data.fracture_rate[i];
    }
}


template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
reportConnectionFracture(const std::size_t well_index,
                         std::vector<data::Connection>& connections) const
{
    const auto& perf_data = this->well(well_index).perf_data;
    const auto num_perf_well = perf_data.size();

    const auto& data = perf_data.fracture_data;
    if (data.area.size() != num_perf_well) {
        // No fracture model has claimed this well, so there is nothing to
        // report and the containers were never sized.
        return;
    }

    for (auto i = 0*num_perf_well; i < num_perf_well; ++i) {
        auto& fracture = connections[i].fracture;

        fracture.area = data.area[i];
        fracture.flux = data.flux[i];
        fracture.height = data.height[i];
        fracture.length = data.length[i];
        fracture.WI = data.WI[i];
        fracture.volume = data.volume[i];
        fracture.filter_volume = data.filter_volume[i];
        fracture.avg_width = data.avg_width[i];
        fracture.avg_filter_width = data.avg_filter_width[i];
        fracture.inj_pressure = data.inj_pressure[i];
        fracture.inj_bhp = data.inj_bhp[i];
        fracture.inj_wellrate = data.inj_wellrate[i];
        fracture.open_area = data.open_area[i];

        connections[i].rates.set(fractureRateOption<IndexTraits>(data.injected_phase),
                                 data.injected_rate[i]);
    }
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
reportFractureStatistics(const std::vector<ConnFracStatistics<Scalar>>& stats,
                         std::vector<data::Connection>& connections) const
{
    using Quantity = typename ConnFracStatistics<Scalar>::Quantity;
    using StatResult = data::ConnectionFracturing;

    auto connIx = 0*connections.size();
    for (auto& connection : connections) {
        for (const auto& [q, result] : {
                std::pair { Quantity::Pressure, &StatResult::press },
                std::pair { Quantity::FlowRate, &StatResult::rate  },
                std::pair { Quantity::Width   , &StatResult::width },
            })
        {
            const auto& stat = stats[connIx].statistics(q);

            if (stat.sampleSize() > 0) {
                auto& x = connection.fract.*result;

                x.avg = stat.mean();
                x.min = stat.min();
                x.max = stat.max();

                if (const auto stdev = stat.stdev(); stdev.has_value()) {
                    x.stdev = *stdev;
                }

                connection.fract.numCells = stat.sampleSize();
            }
        }

        ++connIx;
    }
}

template<typename Scalar, typename IndexTraits>
bool WellState<Scalar, IndexTraits>::
wellIsOwned(std::size_t well_index,
            [[maybe_unused]] const std::string& wellName) const
{
    const auto& well_info = this->parallelWellInfo(well_index);
    assert(well_info.name() == wellName);

    return well_info.isOwner();
}

template<typename Scalar, typename IndexTraits>
bool WellState<Scalar, IndexTraits>::wellIsOwned(const std::string& wellName) const
{
    const auto& well_index = this->index(wellName);
    if (!well_index.has_value()) {
        OPM_THROW(std::logic_error,
                  fmt::format("Could not find well {} in well map", wellName));
    }

    return wellIsOwned(well_index.value(), wellName);
}

template<typename Scalar, typename IndexTraits>
void WellState<Scalar, IndexTraits>::
updateWellsDefaultALQ(const Schedule& schedule,
                      const int report_step,
                      const SummaryState& summary_state)
{
    const auto wells = schedule.wellNames(report_step);
    for (const auto& wname : wells) {
        const auto& well = schedule.getWell(wname, report_step);
        const auto& well_index = this->index(wname);
        if (! well.isProducer() || !well_index) {
            continue;
        }
        const auto alq = well.alq_value(summary_state);
        this->well(wname).alq_state.update_default(alq);
    }
}

template<typename Scalar, typename IndexTraits>
bool WellState<Scalar, IndexTraits>::operator==(const WellState& rhs) const
{
    return this->well_rates == rhs.well_rates &&
           this->wells_ == rhs.wells_ &&
           this->permanently_inactive_well_names_ == rhs.permanently_inactive_well_names_;
}

template<typename Scalar, typename IndexTraits>
const ParallelWellInfo<Scalar>&
WellState<Scalar, IndexTraits>::parallelWellInfo(std::size_t well_index) const
{
    const auto& ws = this->well(well_index);
    return ws.parallel_info;
}


template class WellState<double, BlackOilDefaultFluidSystemIndices>;

#if FLOW_INSTANTIATE_FLOAT
template class WellState<float, BlackOilDefaultFluidSystemIndices>;
#endif

} // namespace Opm
