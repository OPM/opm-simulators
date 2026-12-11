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

namespace Opm {

template <class Scalar>
CompConnectionData<Scalar>::
CompConnectionData(std::size_t num_connection,
                   std::size_t num_phases,
                   std::size_t num_components)
  : pressure(num_connection)
  , surface_phase_rates(num_connection * num_phases)
  , reservoir_phase_rates(num_connection * num_phases)
  , total_molar_fractions(num_connection * num_components)
  , transmissibility_factor(num_connection)
  , satnum_id(num_connection)
  , cell_index(num_connection)
  , global_index(num_connection)
{
}


template <class Scalar>
CompConnectionData<Scalar>::
CompConnectionData(const std::vector<PerforationData<Scalar>>& connections,
                   const std::size_t num_phases,
                   const CompositionalConfig& comp_config)
  : CompConnectionData(connections.size(), num_phases, comp_config.numComps())
{
    for (std::size_t con = 0; con < connections.size(); ++con) {
        this->transmissibility_factor[con] = connections[con].connection_transmissibility_factor;
        this->satnum_id[con] = connections[con].satnum_id;
        this->cell_index[con] = connections[con].cell_index;
        this->global_index[con] = connections[con].global_index;
    }
}

template <typename FluidSystem>
SingleCompWellState<FluidSystem>::
SingleCompWellState(const std::string& well_name,
                    const CompositionalConfig& comp_config,
                    const Scalar temperature_arg,
                    const std::vector<PerforationData<Scalar>>& connections,
                    bool is_producer)
   : name(well_name)
   , producer(is_producer)
   , temperature(temperature_arg)
   , surface_phase_rates(FluidSystem::numPhases)
   , phase_fractions(FluidSystem::numPhases)
   , reservoir_phase_rates(FluidSystem::numPhases)
   , total_molar_fractions(comp_config.numComps())
   , connection_data(connections, FluidSystem::numPhases, comp_config)
{
}

template <typename FluidSystem>
void SingleCompWellState<FluidSystem>::
update_injector_targets(const Well& well,
                        const std::vector<std::vector<Scalar>>& cell_mole_fractions,
                        const ScheduleState& schedule_state,
                        const SummaryState& st)
{
    const auto& inj_controls = well.injectionControls(st);

    // Report this the way the black-oil model does in WellAssemble.
    if (inj_controls.cmode == Well::InjectorCMode::CMODE_UNDEFINED) {
        OPM_THROW(std::runtime_error,
                  "Well control must be specified for well " + this->name);
    }

    this->bhp = inj_controls.bhp_limit;
    this->injection_cmode = inj_controls.cmode;

    // Seed BHP-controlled injectors with a surface rate; rate-controlled
    // injectors use their schedule target, which may be zero.
    Scalar inj_surf_rate = 10.0 * Opm::unit::cubic(Opm::unit::meter) / Opm::unit::day;
    if (inj_controls.cmode == Well::InjectorCMode::RATE) {
        inj_surf_rate = inj_controls.surface_rate;
    }

    using WellPhases = CompWellPhases<FluidSystem>;
    switch (inj_controls.injector_type) {
        case InjectorType::WATER:
            if constexpr (FluidSystem::waterEnabled) {
                // The wellbore holds water alone. Its hydrocarbon composition is
                // flashed once hydrocarbons enter, and a water injector has no
                // stream to take one from, so it starts with the cell's. A well
                // without open local connections has no well equations, so it can
                // wait for a connection to open.
                if (!this->connection_data.cell_index.empty()) {
                    this->total_molar_fractions
                        = cell_mole_fractions[this->connection_data.cell_index.front()];
                }
                this->wellbore_water_volume_fraction = 1.;
                this->surface_phase_rates[FluidSystem::waterPhaseIdx] = inj_surf_rate;
            } else if (FluidSystem::isGasWat()) {
                // With GASWAT, the water injector injects H2O, a component of
                // the equation of state; its surface phase is the aqueous liquid.
                this->total_molar_fractions = injectionStream(schedule_state, well);
                this->surface_phase_rates[WellPhases::waterPhaseIdx()] = inj_surf_rate;
            } else {
                OPM_THROW(std::runtime_error,
                          "The water injector " + this->name + " needs an active water phase");
            }
            break;
        case InjectorType::GAS:
        case InjectorType::OIL: {
            const auto& inj_composition = injectionStream(schedule_state, well);
            assert(this->total_molar_fractions.size() == inj_composition.size());
            // TODO: this might not be correct when crossing flow is involved
            this->total_molar_fractions = inj_composition;
            const auto injected_phase = inj_controls.injector_type == InjectorType::OIL
                ? FluidSystem::oilPhaseIdx : FluidSystem::gasPhaseIdx;
            this->surface_phase_rates[injected_phase] = inj_surf_rate;
            break;
        }
        default:
            OPM_THROW(std::runtime_error,
                      "Only gas, oil and water injection is supported for well " + this->name);
    }
}

template <typename FluidSystem>
void SingleCompWellState<FluidSystem>::
update_producer_targets(const Well& well,
                        const std::vector<std::vector<Scalar>>& cell_mole_fractions,
                        const SummaryState& st)
{
    const auto& prod_controls = well.productionControls(st);

    // Report this the way the black-oil model does in WellAssemble.
    if (prod_controls.cmode == Well::ProducerCMode::CMODE_UNDEFINED) {
        OPM_THROW(std::runtime_error,
                  "Well control must be specified for well " + this->name);
    }

    // Read the reservoir composition only when an open perforation is
    // available. Initialize schedule targets below even without perforations.
    if (!this->connection_data.cell_index.empty()) {
        this->total_molar_fractions = cell_mole_fractions[this->connection_data.cell_index[0]];
    }

    // With GASWAT, the aqueous liquid is the water, and there is no oil.
    using WellPhases = CompWellPhases<FluidSystem>;

    this->bhp = prod_controls.bhp_limit;
    this->production_cmode = prod_controls.cmode;

    // Seed BHP-controlled producers with nonzero surface rates and rate-controlled
    // producers with their schedule targets. Zero targets use a total-surface-rate
    // control equation, even when the controlled phase has no surface share.
    const Scalar production_rate = -1000.0 * Opm::unit::cubic(Opm::unit::meter) / Opm::unit::day;
    switch (prod_controls.cmode) {
    case Well::ProducerCMode::BHP:
        if (WellPhases::hasOil()) {
            this->surface_phase_rates[FluidSystem::oilPhaseIdx] = production_rate;
        }
        if (WellPhases::hasWater()) {
            this->surface_phase_rates[WellPhases::waterPhaseIdx()] = production_rate;
        }
        if (FluidSystem::phaseIsActive(FluidSystem::gasPhaseIdx)) {
            this->surface_phase_rates[FluidSystem::gasPhaseIdx] = 100. * production_rate;
        }
        break;
    case Well::ProducerCMode::ORAT:
        this->surface_phase_rates[FluidSystem::oilPhaseIdx] = -prod_controls.oil_rate;
        break;
    case Well::ProducerCMode::WRAT:
        if (WellPhases::hasWater()) {
            this->surface_phase_rates[WellPhases::waterPhaseIdx()] = -prod_controls.water_rate;
        }
        break;
    case Well::ProducerCMode::GRAT:
        this->surface_phase_rates[FluidSystem::gasPhaseIdx] = -prod_controls.gas_rate;
        break;
    case Well::ProducerCMode::LRAT:
        this->surface_phase_rates[WellPhases::hasOil()
                                      ? static_cast<unsigned>(FluidSystem::oilPhaseIdx)
                                      : WellPhases::waterPhaseIdx()]
            = -prod_controls.liquid_rate;
        break;
    default:
        break;
    }
}

template <typename FluidSystem>
std::vector<double>
SingleCompWellState<FluidSystem>::
injectionStream(const ScheduleState& schedule_state, const Well& well)
{
    if (well.injectorType() == InjectorType::WATER) {
        if (!FluidSystem::isGasWat()) {
            OPM_THROW(std::logic_error, "The water injector " + well.name()
                      + " injects a water phase of its own, not a stream");
        }
        std::vector<double> water(FluidSystem::numComponents, 0.0);
        for (unsigned comp_idx = 0; comp_idx < water.size(); ++comp_idx) {
            if (FluidSystem::isWaterComponent(comp_idx)) {
                water[comp_idx] = 1.0;
            }
        }
        return water;
    }

    const auto* stream = well.injectorType() == InjectorType::OIL
        ? schedule_state.oil_injection_stream(well.name())
        : schedule_state.gas_injection_stream(well.name());
    if (stream == nullptr) {
        OPM_THROW(std::runtime_error, "Injector " + well.name() + " has no injection stream");
    }
    return *stream;
}

template <typename FluidSystem>
void SingleCompWellState<FluidSystem>::
copyRuntimeStateFrom(const SingleCompWellState& other,
                     const bool keep_control)
{
    // Keep the freshly initialized schedule-derived status and
    // targets from base_init() and carry over the wellbore inventory, which a
    // shut well, or one that switched between producer and injector, lacks.
    // So does a well without open connections: it had no well equations and
    // its composition was never set.
    if (status == WellStatus::SHUT || other.status == WellStatus::SHUT
        || producer != other.producer || other.connection_data.cell_index.empty()) {
        return;
    }
    bhp = other.bhp;
    wellbore_water_volume_fraction = other.wellbore_water_volume_fraction;
    total_molar_fractions = other.total_molar_fractions;
    // the well uses them only for the same connections
    connection_densities = other.connection_densities;
    connection_pressure_diffs = other.connection_pressure_diffs;
    connection_density_cells = other.connection_density_cells;
    connection_density_depths = other.connection_density_depths;
    connection_reference_depth = other.connection_reference_depth;
    // a well that keeps its control also stays stopped; with a new control,
    // it tries to flow again
    if (keep_control) {
        injection_cmode = other.injection_cmode;
        production_cmode = other.production_cmode;
        stopped = other.stopped;
    }
}

template <typename FluidSystem>
typename SingleCompWellState<FluidSystem>::Scalar
SingleCompWellState<FluidSystem>::
get_total_surface_rate() const
{
    return std::accumulate(surface_phase_rates.begin(), surface_phase_rates.end(), Scalar(0));
}


} // namespace Opm
