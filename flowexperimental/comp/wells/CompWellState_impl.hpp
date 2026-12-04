/*
  Copyright 2024, SINTEF Digital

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

#include <algorithm>
#include <span>

namespace Opm {

template <typename FluidSystem>
CompWellState<FluidSystem>::
CompWellState(const CompositionalConfig& comp_config)
    : comp_config_(comp_config)
{
}


template <typename FluidSystem>
void CompWellState<FluidSystem>::
init(const std::vector<Well>& wells_ecl,
     const std::vector<Scalar>& cell_pressures,
     const std::vector<Scalar>& well_temperatures,
     const std::vector<std::vector<Scalar>>& cell_mole_fractions,
     const std::vector<std::vector<CompConnectionData> >& well_connection_data,
     const ScheduleState& schedule_state,
     const SummaryState& summary_state,
     const std::vector<bool>& locally_owned_wells,
     const WellGroupEvents& events,
     const CompWellState* prev_well_state)
{
    this->base_init(wells_ecl, cell_pressures, well_temperatures, cell_mole_fractions,
                    well_connection_data, schedule_state, summary_state,
                    locally_owned_wells);

    if (!prev_well_state) {
        return;
    }

    // As for the black-oil wells, a well keeps its previous control unless
    // the schedule updates the well at this report step.
    constexpr auto event_mask = ScheduleEvents::WELL_STATUS_CHANGE
                              | ScheduleEvents::PRODUCTION_UPDATE
                              | ScheduleEvents::INJECTION_UPDATE;
    for (const auto& well_name : this->wells_.wells()) {
        if (prev_well_state->wells_.has(well_name)) {
            this->wells_[well_name].copyRuntimeStateFrom(prev_well_state->wells_[well_name],
                                                         !events.hasEvent(well_name, event_mask));
        }
    }
}

template <typename FluidSystem>
void CompWellState<FluidSystem>::
base_init(const std::vector<Well>& wells_ecl,
          const std::vector<Scalar>& cell_pressures,
          const std::vector<Scalar>& well_temperatures,
          const std::vector<std::vector<Scalar>>& cell_mole_fractions,
          const std::vector<std::vector<CompConnectionData>>& well_connection_data,
          const ScheduleState& schedule_state,
          const SummaryState& summary_state,
          const std::vector<bool>& locally_owned_wells)
{
    this->wells_.clear();

    const auto num_wells = wells_ecl.size();

    for (auto w = 0*num_wells; w < num_wells; ++w) {
        const Well& well = wells_ecl[w];
        const auto& conn_data = well_connection_data[w];
        if (!locally_owned_wells[w]) {
            continue;
        }
        initSingleWell(well, cell_pressures, well_temperatures[w], cell_mole_fractions,
                       conn_data, schedule_state, summary_state);
    }

}

template <typename FluidSystem>
void CompWellState<FluidSystem>::
initSingleWell(const Well& well,
               const std::vector<Scalar>& cell_pressures,
               const Scalar temperature,
               const std::vector<std::vector<Scalar>>& cell_mole_fractions,
               const std::vector<CompConnectionData>& conn_data,
               const ScheduleState& schedule_state,
               const SummaryState& summary_state)
{
    if (well.isInjector()) {
        initSingleInjector(well, cell_pressures, temperature, cell_mole_fractions, conn_data,
                           schedule_state, summary_state);
    } else {
        initSingleProducer(well, cell_pressures, temperature, cell_mole_fractions, conn_data, summary_state);
    }
    // The targets seed the surface rates of an open well; a stopped well has none.
    if (well.getStatus() == WellStatus::STOP) {
        std::ranges::fill(this->wells_[well.name()].surface_phase_rates, Scalar{0.});
    }

}

template <typename FluidSystem>
void CompWellState<FluidSystem>::
initSingleInjector(const Well& well,
                   const std::vector<Scalar>& /* cell_pressures */,
                   const Scalar temperature,
                   const std::vector<std::vector<Scalar>>& cell_mole_fractions,
                   const std::vector<CompConnectionData>& conn_data,
                   const ScheduleState& schedule_state,
                   const SummaryState& summary_state)
{
    auto& ws = this->wells_.add(well.name(),
                                SingleWellState(well.name(),
                                    this->comp_config_,
                                    temperature,
                                    conn_data,
                                    false) );
    ws.status = well.getStatus();
    if (ws.status != WellStatus::SHUT) {
        ws.update_injector_targets(well, cell_mole_fractions, schedule_state, summary_state);
    }
}

template <typename FluidSystem>
void CompWellState<FluidSystem>::
initSingleProducer(const Well& well,
                   const std::vector<Scalar>& /* cell_pressures */,
                   const Scalar temperature,
                   const std::vector<std::vector<Scalar>>& cell_mole_fractions,
                   const std::vector<CompConnectionData>& conn_data,
                   const SummaryState& summary_state)
{
    auto& ws = this->wells_.add(well.name(),
                                SingleWellState(well.name(),
                                    this->comp_config_,
                                    temperature,
                                    conn_data,
                                    true) );
    ws.status = well.getStatus();
    if (ws.status != WellStatus::SHUT) {
        ws.update_producer_targets(well, cell_mole_fractions, summary_state);
    }
}

template <typename FluidSystem>
const typename CompWellState<FluidSystem>::SingleWellState&
CompWellState<FluidSystem>::
operator[](const std::string& well_name) const
{
    return this->wells_[well_name];
}

template <typename FluidSystem>
typename CompWellState<FluidSystem>::SingleWellState&
CompWellState<FluidSystem>::
operator[](const std::string& well_name)
{
    return this->wells_[well_name];
}

template <typename FluidSystem>
data::Wells
CompWellState<FluidSystem>::
report() const
{
    if (this->wells_.empty()) {
        return {};
    }
    using rt = data::Rates::opt;

    const auto setSurfaceRates = [](data::Rates& rates, std::span<const Scalar> surface_rates)
    {
        if (FluidSystem::phaseIsActive(FluidSystem::waterPhaseIdx)) {
            rates.set(rt::wat, surface_rates[FluidSystem::waterPhaseIdx]);
        }
        if (FluidSystem::phaseIsActive(FluidSystem::oilPhaseIdx)) {
            rates.set(rt::oil, surface_rates[FluidSystem::oilPhaseIdx]);
        }
        if (FluidSystem::phaseIsActive(FluidSystem::gasPhaseIdx)) {
            rates.set(rt::gas, surface_rates[FluidSystem::gasPhaseIdx]);
        }
    };

    data::Wells res;
    for (std::size_t w = 0; w < this->wells_.size(); ++w) {
        const auto& ws = this->wells_[w];
        if (ws.status == Well::Status::SHUT) {
            continue;
        }
        auto& well = res[ws.name];
        well.bhp = ws.bhp;
        well.temperature = ws.temperature;
        well.dynamicStatus = ws.stopped ? Well::Status::STOP : ws.status;
        setSurfaceRates(well.rates, ws.surface_phase_rates);

        auto& curr = well.current_control;
        curr.isProducer = ws.producer;
        curr.prod = ws.production_cmode;
        curr.inj = ws.injection_cmode;

        // The restart file marks a well as open only if a connection flows.
        constexpr auto np = static_cast<std::size_t>(FluidSystem::numPhases);
        const auto& conn_data = ws.connection_data;
        well.connections.resize(conn_data.global_index.size());
        for (std::size_t con = 0; con < well.connections.size(); ++con) {
            auto& connection = well.connections[con];
            connection.index = conn_data.global_index[con];
            connection.pressure = conn_data.pressure[con];
            connection.trans_factor = conn_data.transmissibility_factor[con];
            setSurfaceRates(connection.rates,
                            std::span{conn_data.surface_phase_rates}.subspan(con * np, np));
        }

        using Value = data::SegmentPressures::Value;
        for (std::size_t seg = 0; seg < ws.segment_numbers.size(); ++seg) {
            auto& segment = well.segments[ws.segment_numbers[seg]];
            segment.segNumber = ws.segment_numbers[seg];
            const Scalar hydrostatic = ws.segment_hydrostatic_drops[seg];
            const Scalar friction = ws.segment_friction_drops[seg];
            segment.pressures[Value::Pressure] = ws.segment_pressures[seg];
            segment.pressures[Value::PDrop] = hydrostatic + friction;
            segment.pressures[Value::PDropHydrostatic] = hydrostatic;
            segment.pressures[Value::PDropFriction] = friction;
            segment.pressures[Value::PDropAccel] = 0.;
            setSurfaceRates(segment.rates,
                            std::span{ws.segment_surface_phase_rates}.subspan(seg * np, np));
        }
    }
    return res;
}

} // end of namespace Opm
