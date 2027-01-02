/*
  Copyright 2024, 2026, SINTEF Digital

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

#include <fmt/format.h>
#include <fmt/ranges.h>

#include <opm/simulators/wells/WellHelpers.hpp>

#include <opm/common/ErrorMacros.hpp>
#include <opm/common/Exceptions.hpp>
#include <opm/common/OpmLog/OpmLog.hpp>

#include <opm/material/fluidstates/CompositionalFluidState.hpp>

#include <opm/input/eclipse/EclipseState/Tables/StandardCond.hpp>

#include <dune/common/fmatrix.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace Opm {

template <typename TypeTag>
CompWell<TypeTag>::
CompWell(const Well& well,
         int index_of_well,
         const std::vector<CompConnectionData>& well_connection_data,
         const Scalar dwell_fraction_max,
         const Scalar dbhp_max_rel,
         const unsigned pvt_region_idx,
         const unsigned eos_region,
         const bool damp_section_densities,
         const PTFlashMethod flash_method)
  : CompWellInterface<TypeTag>(well, index_of_well, well_connection_data)
  , dwell_fraction_max_(dwell_fraction_max)
  , dbhp_max_rel_(dbhp_max_rel)
  , pvt_region_idx_(pvt_region_idx)
  , eos_region_(eos_region)
  , damp_section_densities_(damp_section_densities)
  , flash_method_(flash_method)
{
}

template <typename TypeTag>
void
CompWell<TypeTag>::
init()
{
    Base::init();
    well_equations_.init(this->number_of_connection_, this->well_cells_);
    connection_pressure_diffs_.assign(this->number_of_connection_, 0.);
}

template <typename TypeTag>
template <typename T>
T
CompWell<TypeTag>::
waterDensity_(const T& pressure, const Scalar temperature) const
{
    // the water PVT only reads pressure, temperature and the PVT region; a
    // fluid state and parameter cache are built to satisfy the fluid system's
    // interface
    FluidState<T> fluid_state;
    fluid_state.setPressure(FluidSystem::waterPhaseIdx, pressure);
    fluid_state.setTemperature(temperature);
    typename FluidSystem::template ParameterCache<T> param_cache {eos_region_};
    param_cache.setPvtRegionIndex(this->pvt_region_idx_);
    return FluidSystem::density(fluid_state, param_cache, FluidSystem::waterPhaseIdx);
}

template <typename TypeTag>
void
CompWell<TypeTag>::
calculateExplicitQuantities(const Simulator& simulator,
                            const SingleWellState& well_state)
{
    updatePrimaryVariables(simulator, well_state);
    {
        // flash calculation in the wellbore to obtain the explicit
        // component masses
        auto fluid_state_scalar =
            this->primary_variables_.template toFluidState<Scalar>(eos_region_);
        const Scalar water_fraction = getValue(this->primary_variables_.getWaterVolumeFraction());

        Scalar water_density = 0.;
        if constexpr (waterEnabled) {
            water_density = waterDensity_(fluid_state_scalar.pressure(FluidSystem::waterPhaseIdx),
                                          fluid_state_scalar.temperature(0));
        }
        WellboreContents<Scalar, num_comp> contents;
        if (water_fraction < 1.) {
            flashFluidState_(fluid_state_scalar);
            contents = wellboreContents(fluid_state_scalar, water_fraction, water_density,
                                        this->wellbore_volume_);
        } else {
            contents = waterOnlyWellboreContents(fluid_state_scalar, water_fraction,
                                                 water_density, this->wellbore_volume_);
        }
        this->prev_component_masses_ = contents.component_masses;
        this->prev_water_mass_ = contents.water_mass;

        // Keep each connection's hydrostatic pressure offset fixed for the
        // time step.
        updateConnectionPressureDiffs_(simulator, contents.density,
                                       fluid_state_scalar.temperature(0),
                                       well_state);
    }
}

template <typename TypeTag>
void
CompWell<TypeTag>::
updateConnectionPressureDiffs_(const Simulator& simulator,
                               const Scalar wellbore_density,
                               const Scalar temperature,
                               const SingleWellState& well_state)
{
    // The connections are ordered from the top of the well. The wellbore between
    // a connection and the one above it carries the flow of that connection and
    // all below it. Those flows, and the pressures they are flashed at, are taken
    // at the start of the time step, with offsets from the density of the single
    // wellbore node.
    const Scalar gravity = simulator.problem().gravity()[2];
    const int num_conn = this->number_of_connection_;
    for (int con_idx = 0; con_idx < num_conn; ++con_idx) {
        this->connection_pressure_diffs_[con_idx] = wellbore_density * gravity
            * (this->connection_depths_[con_idx] - this->reference_depth_);
    }

    updateSecondaryQuantities(simulator);
    const bool allow_crossflow = this->well_ecl_.getAllowCrossFlow()
        || allDrawDownWrongDirection_(simulator);
    constexpr int num_rates = PrimaryVariables::numWellConservationEq;
    std::vector<std::array<Scalar, num_rates>> flow_up(num_conn);
    std::array<Scalar, num_rates> flow_below{};
    std::vector<EvalWell> connection_rates(num_rates);
    for (int con_idx = num_conn - 1; con_idx >= 0; --con_idx) {
        std::ranges::fill(connection_rates, EvalWell{0.0});
        calculateSingleConnectionRate(simulator, con_idx, allow_crossflow, connection_rates);
        for (int i = 0; i < num_rates; ++i) {
            flow_below[i] += getValue(connection_rates[i]);
        }
        flow_up[con_idx] = flow_below;
    }

    // Without flow, the wellbore holds the fluid above it, and at the top that
    // of the wellbore node. Either the density of each section between two
    // connections is damped on its own, so that a deep connection does not lag
    // behind the ones above it, or the offset of each connection is damped
    // towards the new offset of the one above it plus the new density of the
    // section between them. The last densities and offsets count only while the
    // well has the connections they were taken at, in the same cells and at the
    // same depths, and the offsets only for the same reference depth.
    const auto& last_densities = well_state.connection_densities;
    const auto& last_diffs = well_state.connection_pressure_diffs;
    const bool same_connections = well_state.connection_density_cells == this->well_cells_
        && well_state.connection_density_depths == this->connection_depths_;
    assert(!same_connections || (std::ssize(last_densities) == num_conn
                                 && std::ssize(last_diffs) == num_conn));
    const bool damp_sections = same_connections && this->damp_section_densities_;
    const bool damp_offsets = same_connections && !this->damp_section_densities_
        && well_state.connection_reference_depth == this->reference_depth_;
    constexpr Scalar weight = connection_density_weight_;
    this->connection_densities_.resize(num_conn);
    const Scalar bhp = getValue(this->primary_variables_.getBhp());
    Scalar density = wellbore_density;
    Scalar depth_above = this->reference_depth_;
    Scalar diff_above = 0.;
    for (int con_idx = 0; con_idx < num_conn; ++con_idx) {
        const Scalar pressure = bhp + this->connection_pressure_diffs_[con_idx];
        density = streamDensity_(flow_up[con_idx], pressure, temperature).value_or(density);
        const Scalar section_density = damp_sections
            ? weight * density + (1. - weight) * last_densities[con_idx]
            : density;
        const Scalar depth = this->connection_depths_[con_idx];
        diff_above += section_density * gravity * (depth - depth_above);
        if (damp_offsets) {
            diff_above = weight * diff_above + (1. - weight) * last_diffs[con_idx];
        }
        depth_above = depth;
        this->connection_densities_[con_idx] = section_density;
        this->connection_pressure_diffs_[con_idx] = diff_above;
    }
}

template <typename TypeTag>
std::optional<typename CompWell<TypeTag>::Scalar>
CompWell<TypeTag>::
streamDensity_(const std::array<Scalar, PrimaryVariables::numWellConservationEq>& mass_rates,
               const Scalar pressure,
               const Scalar temperature)
{
    // The rates are the net flow of each component past the connection, negative
    // up the wellbore. A component fills the wellbore whichever way it flows, so
    // its magnitude counts.
    Scalar hydrocarbon_mass = 0.;
    Scalar molar_rate = 0.;
    std::array<Scalar, num_comp> molar_rates{};
    for (unsigned comp_idx = 0; comp_idx < num_comp; ++comp_idx) {
        hydrocarbon_mass += std::abs(mass_rates[comp_idx]);
        molar_rates[comp_idx] = std::abs(mass_rates[comp_idx]) / FluidSystem::molarMass(comp_idx);
        molar_rate += molar_rates[comp_idx];
    }
    Scalar water_mass = 0.;
    if constexpr (waterEnabled) {
        water_mass = std::abs(mass_rates[water_comp_idx]);
    }
    if (hydrocarbon_mass + water_mass == 0.) {
        return std::nullopt;
    }

    Scalar volume = 0.;
    if (molar_rate > 0.) {
        // the floor the mole fractions of the wellbore fluid have as well
        constexpr Scalar min_mole_fraction = 1.e-10;
        FluidState<Scalar> fluid_state;
        fluid_state.setEosRegionIndex(eos_region_);
        for (unsigned comp_idx = 0; comp_idx < num_comp; ++comp_idx) {
            const Scalar mole_fraction = molar_rates[comp_idx] / molar_rate;
            fluid_state.setMoleFraction(comp_idx, std::max(mole_fraction, min_mole_fraction));
        }
        fluid_state.setPressure(FluidSystem::oilPhaseIdx, pressure);
        fluid_state.setPressure(FluidSystem::gasPhaseIdx, pressure);
        fluid_state.setTemperature(temperature);
        for (unsigned comp_idx = 0; comp_idx < num_comp; ++comp_idx) {
            fluid_state.setKvalue(comp_idx, fluid_state.wilsonK_(comp_idx));
        }
        fluid_state.setLvalue(-1.);
        flashFluidState_(fluid_state);
        const Scalar so = fluid_state.saturation(FluidSystem::oilPhaseIdx);
        const Scalar sg = fluid_state.saturation(FluidSystem::gasPhaseIdx);
        volume += hydrocarbon_mass / (so * fluid_state.density(FluidSystem::oilPhaseIdx)
                                      + sg * fluid_state.density(FluidSystem::gasPhaseIdx));
    }
    if constexpr (waterEnabled) {
        if (water_mass > 0.) {
            volume += water_mass / waterDensity_(pressure, temperature);
        }
    }
    return (hydrocarbon_mass + water_mass) / volume;
}

template <typename TypeTag>
void
CompWell<TypeTag>::
updatePrimaryVariables(const Simulator& /* simulator */,
                       const SingleWellState& well_state)
{
    this->primary_variables_.update(well_state);
}

template <typename TypeTag>
void
CompWell<TypeTag>::
updateSecondaryQuantities(const Simulator& simulator)
{
    updateWellboreContents();
    updateSurfaceQuantities(simulator);
}


template <typename TypeTag>
void
CompWell<TypeTag>::
updateWellboreContents()
{
    const EvalWell water_fraction = this->primary_variables_.getWaterVolumeFraction();
    const auto water_density = [this](const Scalar temperature) {
        EvalWell density = 0.;
        if constexpr (waterEnabled) {
            density = waterDensity_(this->primary_variables_.getBhp(), temperature);
        }
        return density;
    };

    WellboreContents<EvalWell, num_comp> contents;
    if (getValue(water_fraction) < 1.) {
        auto fluid_state = this->primary_variables_.template toFluidState<EvalWell>(eos_region_);
        flashFluidState_(fluid_state);
        contents = wellboreContents(fluid_state, water_fraction,
                                    water_density(getValue(fluid_state.temperature(0))),
                                    this->wellbore_volume_);
    } else {
        const auto fluid_state =
            this->primary_variables_.template toFluidState<Scalar>(eos_region_);
        contents = waterOnlyWellboreContents(fluid_state, water_fraction,
                                             water_density(fluid_state.temperature(0)),
                                             this->wellbore_volume_);
    }
    this->component_masses_ = contents.component_masses;
    this->water_mass_ = contents.water_mass;
    this->mass_fractions_ = contents.mass_fractions;
    this->water_mass_fraction_ = contents.water_mass_fraction;
    this->fluid_density_ = contents.density;
}

template <typename TypeTag>
void
CompWell<TypeTag>::
updateSurfaceQuantities(const Simulator& simulator)
{
    const auto& tables = simulator.vanguard().eclState().getTableManager();
    const auto& surface_cond = tables.stCond();
    // Surface volumes of water are defined by DENSITY. PVTW holds at reservoir
    // temperature, so its density at surface pressure is a different one.
    Scalar surface_water_density = 0.;
    if constexpr (waterEnabled) {
        surface_water_density = tables.getDensityTable()[this->pvt_region_idx_].water;
    }
    // The surface fluid is the upstream one: the injection stream while an
    // injector injects, and the wellbore fluid while it produces. Otherwise the
    // reservoir fluid a producing injector takes in could not leave the wellbore.
    const bool injecting = this->well_ecl_.isInjector()
        && getValue(this->primary_variables_.getTotalRate()) >= 0.;
    // With GASWAT, water is a component of the equation of state, which the
    // water injector injects as a stream.
    if (injecting && this->isWaterInjector_() && !FluidSystem::isGasWat()) {
        // The stream is water alone, so the hydrocarbon surface split carries
        // no weight and needs no flash.
        if constexpr (waterEnabled) {
            this->surface_conditions_ = SurfaceConditions{};
            this->surface_conditions_.surface_densities_[FluidSystem::waterPhaseIdx]
                = surface_water_density;
            this->surface_conditions_.volume_fractions_[FluidSystem::waterPhaseIdx] = 1.;
        }
    } else if (injecting) { // we look for well stream for injection composition
        const auto& schedule_state = simulator.vanguard().schedule()[simulator.episodeIndex()];
        const auto& inj_composition
            = SingleWellState::injectionStream(schedule_state, this->well_ecl_);
        FluidState<Scalar> fluid_state;
        for (unsigned comp_idx = 0; comp_idx < num_comp; ++comp_idx) {
            fluid_state.setMoleFraction(comp_idx, std::max(inj_composition[comp_idx], 1.e-10));
        }
        // the injection stream carries no water of a water phase of its own
        updateSurfaceCondition_(surface_cond, surface_water_density, fluid_state, Scalar{0.});
    } else { // the composition will be from the wellbore
        // here, it will use the composition from the wellbore and the pressure and temperature from the surface condition
        auto fluid_state = this->primary_variables_.template toFluidState<EvalWell>(eos_region_);
        updateSurfaceCondition_(surface_cond, surface_water_density, fluid_state,
                                this->water_mass_fraction_);
     }
}

template <typename TypeTag>
void
CompWell<TypeTag>::
calculateSingleConnectionRate(const Simulator& simulator,
                              const int con_idx,
                              const bool allow_crossflow,
                              std::vector<EvalWell>& con_rates) const
{
    // The components travel in the oil and gas phases; water is pure and gets
    // its own rate below. The mobility vector holds every phase getMobility() fills.
    constexpr int num_hydrocarbon_phases = FluidSystem::numMisciblePhases;
    const EvalWell connection_pressure = this->primary_variables_.getBhp()
        + this->connection_pressure_diffs_[con_idx];
    const unsigned cell_idx = this->well_cells_[con_idx];
    const auto& int_quantities = simulator.problem().model().cachedIntensiveQuantities(cell_idx, 0);
    assert(int_quantities);
    std::vector<EvalWell> mob(num_phases, 0.);
    getMobility(simulator, con_idx, mob);

    const Scalar tw = this->well_index_[con_idx];

    const auto& fluid_state = int_quantities->fluidState();

    const EvalWell cell_pressure = PrimaryVariables::extendEval(fluid_state.pressure(FluidSystem::oilPhaseIdx));
    const EvalWell drawdown = cell_pressure - connection_pressure;

    if (drawdown > 0.) { // producing connection
        if (!allow_crossflow && this->well_ecl_.isInjector()) {
            return;
        }
        std::vector<EvalWell> cq_v(num_hydrocarbon_phases);
        for (unsigned phase_idx = 0; phase_idx < num_hydrocarbon_phases; ++phase_idx) {
            cq_v[phase_idx] = - mob[phase_idx] * tw * drawdown;
            for (unsigned comp_idx = 0; comp_idx < num_comp; comp_idx++) {
                const EvalWell density = PrimaryVariables::extendEval(fluid_state.density(phase_idx));
                const EvalWell mass_fraction = PrimaryVariables::extendEval(fluid_state.massFraction(phase_idx, comp_idx));
                con_rates[comp_idx] += cq_v[phase_idx] * density * mass_fraction;
            }
        }
        if constexpr (waterEnabled) {
            // the water phase is pure water; its mass rate fills the extra slot
            const EvalWell cq_w = - mob[FluidSystem::waterPhaseIdx] * tw * drawdown;
            const EvalWell density
                = PrimaryVariables::extendEval(fluid_state.density(FluidSystem::waterPhaseIdx));
            con_rates[water_comp_idx] += cq_w * density;
        }
    } else { // injecting connection
        if (!allow_crossflow && this->well_ecl_.isProducer()) {
            return;
        }
        // the injected fluid displaces every mobile phase in the cell
        EvalWell total_mobility = 0.;
        for (unsigned phase_idx = 0; phase_idx < num_phases; ++phase_idx) {
            total_mobility += mob[phase_idx];
        }
        EvalWell cq_v = - total_mobility * tw * drawdown;
        for (unsigned comp_idx = 0; comp_idx < num_comp; comp_idx++) {
            con_rates[comp_idx] = cq_v * fluid_density_ * mass_fractions_[comp_idx];
        }
        if constexpr (waterEnabled) {
            con_rates[water_comp_idx] = cq_v * fluid_density_ * water_mass_fraction_;
        }
    }
}

template <typename TypeTag>
bool
CompWell<TypeTag>::
allDrawDownWrongDirection_(const Simulator& simulator) const
{
    const Scalar bhp = getValue(this->primary_variables_.getBhp());
    const bool producer = this->well_ecl_.isProducer();
    for (int con_idx = 0; con_idx < this->number_of_connection_; ++con_idx) {
        const auto& int_quantities
            = simulator.problem().model().cachedIntensiveQuantities(this->well_cells_[con_idx], 0);
        assert(int_quantities);
        const auto& fluid_state = int_quantities->fluidState();
        const Scalar drawdown = getValue(fluid_state.pressure(FluidSystem::oilPhaseIdx))
            - bhp - this->connection_pressure_diffs_[con_idx];
        if (producer ? drawdown > 0. : drawdown < 0.) {
            return false;
        }
    }
    return true;
}

template <typename TypeTag>
void CompWell<TypeTag>::
getMobility(const Simulator& simulator,
            const int connectin_idx,
            std::vector<EvalWell>& mob) const
{
    const unsigned cell_idx = this->well_cells_[connectin_idx];
    const auto& int_quants = simulator.problem().model().cachedIntensiveQuantities(cell_idx, 0);
    assert(int_quants);
    const auto& material_law_manager = simulator.problem().materialLawManager();

    // either use mobility of the perforation cell or calculate its own
    // based on passing the saturation table index
    const int satid = this->saturation_table_number_[connectin_idx] - 1;
    const int satid_elem = material_law_manager.satnumRegionIdx(cell_idx);

    if (satid == satid_elem) {
        for (unsigned phase_idx = 0; phase_idx < num_phases; ++phase_idx) {
            mob[phase_idx] = PrimaryVariables::extendEval(int_quants->mobility(phase_idx));
        }
    } else {
        // TODO: not sure how to handle this at the moment, throw for now
        OPM_THROW(std::logic_error,
                  "CompWell::getMobility: a connection saturation table differing from the "
                  "cell saturation region is not supported yet");
    }

}

template <typename TypeTag>
void
CompWell<TypeTag>::
assembleWellEq(const Simulator& simulator,
               const SingleWellState& well_state,
               const double dt)
{
    this->well_equations_.clear();

    this->updateSecondaryQuantities(simulator);

    assembleSourceTerm(dt);

    // Without crossflow, a connection flowing against the direction of the
    // well is closed, unless all of them would be, which leaves the well
    // matrix singular.
    const bool allow_crossflow = this->well_ecl_.getAllowCrossFlow()
        || allDrawDownWrongDirection_(simulator);
    // one equation per hydrocarbon component plus one for water when enabled;
    // the water slot in the reservoir rate vector has the same position
    // (conti0EqIdx + numComponents) as the water conservation row here
    std::vector<EvalWell> connection_rates(PrimaryVariables::numWellConservationEq);
    for (int con_idx = 0; con_idx < this->number_of_connection_; ++con_idx) {
        std::ranges::fill(connection_rates, EvalWell{0.0});
        calculateSingleConnectionRate(simulator, con_idx, allow_crossflow, connection_rates);
        auto& con_rates = this->connectionRates_[con_idx];
        for (unsigned comp_idx = 0; comp_idx < PrimaryVariables::numWellConservationEq; ++comp_idx) {
            con_rates[comp_idx] = PrimaryVariables::restrictEval(connection_rates[comp_idx]);
        }

        // C holds derivatives of the reservoir equations, which are per unit of
        // the connected cell's volume when the residual is volumetric
        const Scalar res_eq_scale = getPropValue<TypeTag, Properties::UseVolumetricResidual>()
            ? 1.0 / simulator.model().dofTotalVolume(this->well_cells_[con_idx])
            : 1.0;

        // Add this connection's mass rates and their derivatives to the
        // well equations and Jacobian blocks.
        for (unsigned comp_idx = 0; comp_idx < PrimaryVariables::numWellConservationEq; ++comp_idx) {
            this->well_equations_.residual()[0][comp_idx] += connection_rates[comp_idx].value();
            for (unsigned pvIdx = 0; pvIdx < PrimaryVariables::numWellEq; ++pvIdx) {
                this->well_equations_.C()[0][con_idx][pvIdx][comp_idx] -= connection_rates[comp_idx].derivative(pvIdx + PrimaryVariables::numResEq) * res_eq_scale;
                this->well_equations_.D()[0][0][comp_idx][pvIdx] += connection_rates[comp_idx].derivative(pvIdx + PrimaryVariables::numResEq);
            }

            for (unsigned pvIdx = 0; pvIdx < PrimaryVariables::numResEq; ++pvIdx) {
                this->well_equations_.B()[0][con_idx][comp_idx][pvIdx] += connection_rates[comp_idx].derivative(pvIdx);
            }
        }
    }

    const auto& summary_state = simulator.vanguard().summaryState();
    assembleControlEq(well_state, summary_state);

    if constexpr (waterEnabled) {
        // Every component row scales with the hydrocarbon share of the
        // wellbore. Once the wellbore holds water alone, as a water injector's
        // always does, the rows no longer determine the mole fractions and the
        // well matrix is singular. Keep the mole fractions and balance the
        // hydrocarbons as a whole instead.
        const Scalar water_fraction = getValue(this->primary_variables_.getWaterVolumeFraction());
        if (1. - water_fraction < min_hydrocarbon_fraction_) {
            constexpr int first_mole_fraction = PrimaryVariables::QTotal + 1;
            this->well_equations_.sumAndPinRows(num_comp - 1, first_mole_fraction);
        }
    }

    this->well_equations_.invert();
}

template <typename TypeTag>
bool
CompWell<TypeTag>::
assembleWellEqWithBackoff(const Simulator& simulator,
                          SingleWellState& well_state,
                          const double dt)
{
    // A Newton update can land on a wellbore state the flash fails for, while
    // the reservoir iterates are still far off in particular. That would fail
    // the whole time step, so step back towards the last state that worked,
    // and return to that state if the steps back keep failing.
    constexpr int max_backoffs = 5;
    bool restored = false;
    for (int backoff = 0; ; ++backoff) {
        std::string failure;
        try {
            assembleWellEq(simulator, well_state, dt);
            break;
        } catch (const NumericalProblem& e) {
            failure = e.what();
        } catch (const Dune::FMatrixError& e) {
            // the derivative step of the AD flash reports a singular matrix this way
            failure = e.what();
        }
        if (!this->assembled_primary_variables_ || restored) {
            throw NumericalProblem(fmt::format("Well {}: {}", this->well_ecl_.name(), failure));
        }
        OpmLog::debug(fmt::format("Well {}: stepping back from a wellbore state that cannot "
                                  "be assembled ({})", this->well_ecl_.name(), failure));
        if (backoff < max_backoffs) {
            this->primary_variables_.moveHalfwayTo(*this->assembled_primary_variables_);
        } else {
            this->primary_variables_ = *this->assembled_primary_variables_;
            restored = true;
        }
    }
    // The surface split was just refreshed for these primary variables.
    // Keep the rates used by control switching and output in sync.
    updateWellStateFromPrimaryVariables(well_state);
    this->assembled_primary_variables_ = this->primary_variables_;
    return !restored;
}

template <typename TypeTag>
void
CompWell<TypeTag>::
assembleControlEq(const SingleWellState& well_state,
                  const SummaryState& summary_state)
{
    EvalWell control_eq;
    if (well_state.isStopped()) {
        control_eq = this->primary_variables_.getTotalRate();
    } else if (this->well_ecl_.isProducer()) {
        const auto prod_controls = this->well_ecl_.productionControls(summary_state);
        assembleControlEqProd(well_state, prod_controls, control_eq);
    } else {
        const auto inj_controls = this->well_ecl_.injectionControls(summary_state);
        assembleControlEqInj(well_state, inj_controls, control_eq);
    }

    this->well_equations_.residual()[0][PrimaryVariables::Bhp] = control_eq.value();
    for (unsigned pvIdx = 0; pvIdx < PrimaryVariables::numWellEq; ++pvIdx) {
        this->well_equations_.D()[0][0][PrimaryVariables::Bhp][pvIdx] = control_eq.derivative(pvIdx + PrimaryVariables::numResEq);
    }
}

template <typename TypeTag>
void
CompWell<TypeTag>::
assembleControlEqProd(const SingleWellState& well_state,
                      const Well::ProductionControls& prod_controls,
                      EvalWell& control_eq) const
{
    // TODO: we only need to pass in the current control?
    const auto current = well_state.production_cmode;

    // For a zero producer rate target, constrain the total surface rate to zero.
    // This gives the control row a derivative with respect to total rate even
    // when the controlled phase has no surface share. Wellbore storage may still
    // allow connection flow during the time step.
    if (wellhelpers::rateControlWithZeroProdTarget(prod_controls, current)) {
        control_eq = this->primary_variables_.getTotalRate();
        return;
    }

    const auto& surface_cond = this->surface_conditions_;
    using WellPhases = CompWellPhases<FluidSystem>;

    switch (current) {
    case WellProducerCMode::BHP : {
        const Scalar bhp_limit = prod_controls.bhp_limit;
        control_eq = this->primary_variables_.getBhp() - bhp_limit;
        break;
    }
    case WellProducerCMode::ORAT : {
        const Scalar rate_target = prod_controls.oil_rate;
        const EvalWell& total_rate = this->primary_variables_.getTotalRate();
        const EvalWell oil_rate = total_rate * surface_cond.volume_fractions_[FluidSystem::oilPhaseIdx];
        control_eq = oil_rate + rate_target;
        break;
    }
    case WellProducerCMode::GRAT : {
        const Scalar rate_target = prod_controls.gas_rate;
        const EvalWell& total_rate = this->primary_variables_.getTotalRate();
        const EvalWell gas_rate = total_rate * surface_cond.volume_fractions_[FluidSystem::gasPhaseIdx];
        control_eq = gas_rate + rate_target;
        break;
    }
    case WellProducerCMode::WRAT : {
        if (!WellPhases::hasWater()) {
            OPM_THROW(std::logic_error, "WRAT control requires an active water phase");
        }
        const Scalar rate_target = prod_controls.water_rate;
        const EvalWell& total_rate = this->primary_variables_.getTotalRate();
        const EvalWell water_rate
            = total_rate * surface_cond.volume_fractions_[WellPhases::waterPhaseIdx()];
        control_eq = water_rate + rate_target;
        break;
    }
    case WellProducerCMode::LRAT : {
        const Scalar rate_target = prod_controls.liquid_rate;
        const EvalWell& total_rate = this->primary_variables_.getTotalRate();
        EvalWell liquid_rate = 0.;
        if (WellPhases::hasOil()) {
            liquid_rate += total_rate * surface_cond.volume_fractions_[FluidSystem::oilPhaseIdx];
        }
        if (WellPhases::hasWater()) {
            liquid_rate += total_rate * surface_cond.volume_fractions_[WellPhases::waterPhaseIdx()];
        }
        control_eq = liquid_rate + rate_target;
        break;
    }
    default:
        OPM_THROW(std::logic_error, "only handles BHP, ORAT, GRAT, WRAT and LRAT control for producers for now");
    }
}

template <typename TypeTag>
void
CompWell<TypeTag>::
assembleControlEqInj(const SingleWellState& well_state,
                      const Well::InjectionControls& inj_controls,
                      EvalWell& control_eq) const
{
    // TODO: we only need to pass in the current control?
    const auto current = well_state.injection_cmode;

    switch (current) {
    case WellInjectorCMode::BHP : {
        const Scalar bhp_limit = inj_controls.bhp_limit;
        control_eq = this->primary_variables_.getBhp() - bhp_limit;
        break;
    }
    case WellInjectorCMode::RATE : {
        const Scalar rate_target = inj_controls.surface_rate;
        const EvalWell& injection_rate = this->primary_variables_.getTotalRate();
        control_eq = injection_rate - rate_target;
        break;
    }
    default:
        OPM_THROW(std::logic_error, "only handles BHP and RATE control for injectors for now");
    }
}


template <typename TypeTag>
void
CompWell<TypeTag>::
assembleSourceTerm(const Scalar dt)
{
    // calculating the injection mass rate for each component
    const EvalWell total_surface_rate = this->primary_variables_.getTotalRate();
    const EvalWell density = this->surface_conditions_.density();
    const EvalWell total_mass_rate = total_surface_rate * density;
    std::array<EvalWell, num_comp> component_mass_rates;
    for (unsigned  comp_idx = 0; comp_idx < num_comp; ++comp_idx) {
        component_mass_rates[comp_idx] = total_mass_rate * this->surface_conditions_.massFraction(comp_idx);
    }

    for (unsigned comp_idx = 0; comp_idx < num_comp; ++comp_idx) {
        const EvalWell residual = (this->component_masses_[comp_idx] - this->prev_component_masses_[comp_idx]) / dt - component_mass_rates[comp_idx];
        // let us put it in the well equation
        for (int pvIdx = 0; pvIdx < PrimaryVariables::numWellEq; ++pvIdx) {
            this->well_equations_.D()[0][0][comp_idx][pvIdx] += residual.derivative(pvIdx + PrimaryVariables::numResEq);
        }
        this->well_equations_.residual()[0][comp_idx] += residual.value();
    }

    if constexpr (waterEnabled) {
        // water mass balance of the wellbore, in the row after the components
        const EvalWell water_mass_rate
            = total_mass_rate * this->surface_conditions_.waterMassFraction();
        const EvalWell residual
            = (this->water_mass_ - this->prev_water_mass_) / dt - water_mass_rate;
        for (int pvIdx = 0; pvIdx < PrimaryVariables::numWellEq; ++pvIdx) {
            this->well_equations_.D()[0][0][water_comp_idx][pvIdx]
                += residual.derivative(pvIdx + PrimaryVariables::numResEq);
        }
        this->well_equations_.residual()[0][water_comp_idx] += residual.value();
    }
}

template <typename TypeTag>
bool
CompWell<TypeTag>::
iterateWellEq(const Simulator& simulator,
              const Scalar dt,
              SingleWellState& well_state)
{
    constexpr int max_iter = 200;
    const auto& summary_state = simulator.vanguard().summaryState();
    // A well is only stopped or reopened from a converged reservoir state: here in the
    // first Newton iteration, from the previous time step, and in
    // updateWellStatusAtConvergence(). Close to its limit, the sign of its rate in the
    // other iterations says little about the converged one.
    const bool allow_status_change = simulator.problem().iterationContext().iteration() == 0;

    for (int it = 0; it <= max_iter; ++it) {
        // Check the bhp limit in every iteration, not only after convergence: a well on a rate
        // target it cannot reach within its bhp limit might otherwise never converge.
        updateWellControl(summary_state, well_state, /*check_rate_limits=*/false,
                          allow_status_change);

        if (!assembleWellEqWithBackoff(simulator, well_state, dt)) {
            // Newton steps from the last assembled state keep failing; leave
            // the well to the next reservoir iteration from that state.
            updateConnectionQuantities(simulator, well_state);
            return false;
        }

        // Rates are only compared with their limits once the equations have
        // converged. Before that they come from the initial guess or combine
        // the latest total rate with the previous surface split.
        const bool converged = this->getConvergence();
        if (converged
            && !updateWellControl(summary_state, well_state, /*check_rate_limits=*/true,
                                  allow_status_change)) {
            // The last assembly is at the current well state.
            updateConnectionQuantities(simulator, well_state);
            return true;
        }
        if (!converged && it < max_iter) {
            solveEqAndUpdateWellState(well_state);
        }
    }
    // A control switch in the last iteration leaves the converged equations of the
    // previous control. Assemble the new control, so that the convergence check and
    // the reservoir iteration see its equations instead.
    if (this->getConvergence()) {
        assembleWellEqWithBackoff(simulator, well_state, dt);
    }
    updateConnectionQuantities(simulator, well_state);
    return false;
}

template <typename TypeTag>
void
CompWell<TypeTag>::
solveEqAndUpdateWellState(SingleWellState& well_state)
{
   BVectorWell dx_well(1);

   this->well_equations_.solve(dx_well);

    this->updateWellState(dx_well, well_state);
}

template<typename TypeTag>
void
CompWell<TypeTag>::
apply(BVector& r) const
{
    this->well_equations_.apply(r);
}

template<typename TypeTag>
void
CompWell<TypeTag>::
apply(const BVector& x, BVector& Ax) const
{
    this->well_equations_.apply(x, Ax);
}

template <typename TypeTag>
void
CompWell<TypeTag>::
recoverWellSolutionAndUpdateWellState(const BVector& x,
                                      SingleWellState& well_state)
{
    BVectorWell xw(1);

    this->well_equations_.recoverSolutionWell(x, xw);

    updateWellState(xw, well_state);
}

template <typename TypeTag>
void
CompWell<TypeTag>::
updatePrimaryVariablesNewton(const BVectorWell& dwells)
{
    this->primary_variables_.updateNewton(dwells, this->dwell_fraction_max_, this->dbhp_max_rel_);
}

template <typename TypeTag>
void
CompWell<TypeTag>::
updateWellState(const CompWell::BVectorWell& xw,
                SingleWellState& well_state)
{
    updatePrimaryVariablesNewton(xw);
    if (well_state.isStopped()) {
        this->primary_variables_.setTotalRate(0.);
    }
    updateWellStateFromPrimaryVariables(well_state);
}

template <typename TypeTag>
void
CompWell<TypeTag>::
updateWellStateFromPrimaryVariables(SingleWellState& well_state) const
{
    well_state.bhp = this->primary_variables_.getBhp().value();

    auto& total_molar_fractions = well_state.total_molar_fractions;
    const auto fluid_state = this->primary_variables_.template toFluidState<Scalar>(eos_region_);
    for (unsigned comp_idx = 0; comp_idx < num_comp; ++comp_idx) {
        total_molar_fractions[comp_idx] = fluid_state.moleFraction(comp_idx);
    }
    if constexpr (waterEnabled) {
        well_state.wellbore_water_volume_fraction =
            getValue(this->primary_variables_.getWaterVolumeFraction());
    }

    const Scalar total_rate = this->primary_variables_.getTotalRate().value();
    auto& surface_phase_rates = well_state.surface_phase_rates;
    if (well_state.producer) { // producer
        const auto& surface_cond = this->surface_conditions_;
        for (int p = 0; p < num_phases; ++p) {
            surface_phase_rates[p] = total_rate * getValue(surface_cond.volume_fractions_[p]);
        }
    } else { // injector
        std::fill(surface_phase_rates.begin(), surface_phase_rates.end(), Scalar{0.});
        switch (this->well_ecl_.getInjectionProperties().injectorType) {
        case InjectorType::WATER:
            surface_phase_rates[CompWellPhases<FluidSystem>::waterPhaseIdx()] = total_rate;
            break;
        case InjectorType::OIL:
            surface_phase_rates[FluidSystem::oilPhaseIdx] = total_rate;
            break;
        default:
            surface_phase_rates[FluidSystem::gasPhaseIdx] = total_rate;
        }
    }
}

template <typename TypeTag>
void
CompWell<TypeTag>::
updateConnectionQuantities(const Simulator& simulator,
                           SingleWellState& well_state) const
{
    // A connection stream can differ in composition from the wellbore fluid,
    // e.g. while the wellbore fluid changes, so it is flashed on its own.
    const auto& tables = simulator.vanguard().eclState().getTableManager();
    const auto& surface_cond = tables.stCond();
    auto& conn_data = well_state.connection_data;
    for (int con = 0; con < this->number_of_connection_; ++con) {
        std::array<Scalar, num_comp> mass_rates{};
        for (unsigned comp_idx = 0; comp_idx < num_comp; ++comp_idx) {
            mass_rates[comp_idx] = getValue(this->connectionRates_[con][comp_idx]);
        }
        auto rates = surfacePhaseRates<FluidSystem>(mass_rates, surface_cond.pressure,
                                                    surface_cond.temperature, this->flash_method_);
        if constexpr (waterEnabled) {
            // water takes no part in the flash; DENSITY gives its surface volume
            rates[FluidSystem::waterPhaseIdx]
                = getValue(this->connectionRates_[con][water_comp_idx])
                / tables.getDensityTable()[this->pvt_region_idx_].water;
        }
        std::ranges::copy(rates, conn_data.surface_phase_rates.begin() + con * num_phases);
        // Report the connection pressure used in the flow calculation.
        conn_data.pressure[con] = well_state.bhp + this->connection_pressure_diffs_[con];
    }
    well_state.connection_densities = this->connection_densities_;
    well_state.connection_pressure_diffs = this->connection_pressure_diffs_;
    well_state.connection_density_cells = this->well_cells_;
    well_state.connection_density_depths = this->connection_depths_;
    well_state.connection_reference_depth = this->reference_depth_;
}

template <typename TypeTag>
bool
CompWell<TypeTag>::
isWaterInjector_() const
{
    return this->well_ecl_.isInjector() &&
           this->well_ecl_.getInjectionProperties().injectorType == InjectorType::WATER;
}

template <typename TypeTag>
bool
CompWell<TypeTag>::
getConvergence() const
{
    bool converged = true;
    for (const auto& val : this->well_equations_.residual()[0]) {
        converged = converged && (std::abs(val) < 1.e-8);
    }
    return converged;
}

template <typename TypeTag>
void
CompWell<TypeTag>::
addWellContributions(SparseMatrixAdapter& jacobian) const
{
    this->well_equations_.extract(jacobian);
}

template <typename TypeTag>
bool
CompWell<TypeTag>::
updateWellStatusAtConvergence(const SummaryState& summary_state,
                              SingleWellState& well_state) const
{
    // The well equations converged without a control change, so only a stop or a
    // reopening is left.
    const bool stopped = well_state.stopped;
    updateWellControl(summary_state, well_state, /*check_rate_limits=*/true,
                      /*allow_status_change=*/true);
    return well_state.stopped != stopped;
}

template <typename TypeTag>
bool
CompWell<TypeTag>::
updateWellControl(const SummaryState& summary_state,
                  SingleWellState& well_state,
                  const bool check_rate_limits,
                  const bool allow_status_change) const
{
    // A well stopped by the schedule stays stopped until the schedule opens it.
    if (well_state.status == WellStatus::STOP) {
        return false;
    }
    const bool producer = this->well_ecl_.isProducer();
    const Scalar bhp_limit = producer
        ? this->well_ecl_.productionControls(summary_state).bhp_limit
        : this->well_ecl_.injectionControls(summary_state).bhp_limit;
    if (well_state.stopped) {
        // Once converged, a stopped well's BHP is where it has no net flow.
        // Beyond its limit, the well can flow at the limit and reopens there.
        const bool can_flow = producer ? well_state.bhp > bhp_limit : well_state.bhp < bhp_limit;
        if (!check_rate_limits || !allow_status_change || !can_flow) {
            return false;
        }
        well_state.stopped = false;
        well_state.bhp = bhp_limit;
        if (producer) {
            well_state.production_cmode = WellProducerCMode::BHP;
        } else {
            well_state.injection_cmode = WellInjectorCMode::BHP;
        }
        OpmLog::debug(fmt::format("Well {} can flow again and is reopened", this->name()));
        return true;
    }
    // A well on BHP control whose surface rate has the wrong sign cannot flow at
    // its limit and is stopped. This is checked before the well equations
    // converge, since an injector whose cell is above its limit may not converge.
    const bool bhp_control = producer ? well_state.production_cmode == WellProducerCMode::BHP
                                      : well_state.injection_cmode == WellInjectorCMode::BHP;
    const Scalar total_rate = well_state.get_total_surface_rate();
    if (allow_status_change && bhp_control && (producer ? total_rate > 0. : total_rate < 0.)) {
        well_state.stopped = true;
        OpmLog::debug(fmt::format("Well {} cannot flow at its bhp limit and is stopped",
                                  this->name()));
        return true;
    }
    std::string from;
    if (this->well_ecl_.isInjector()) {
        from = WellInjectorCMode2String(well_state.injection_cmode);
    } else {
        from = WellProducerCMode2String(well_state.production_cmode);
    }
    bool changed = false;
    if (this->well_ecl_.isProducer()) {
        const auto production_controls = this->well_ecl_.productionControls(summary_state);
        const auto current_control = well_state.production_cmode;

        if (production_controls.hasControl(Well::ProducerCMode::BHP) && current_control != WellProducerCMode::BHP) {
            const Scalar current_bhp = well_state.bhp;
            if (current_bhp < bhp_limit) {
                well_state.bhp = bhp_limit;
                well_state.production_cmode = WellProducerCMode::BHP;
                changed = true;
            }
        }

        if (check_rate_limits) {
            using WellPhases = CompWellPhases<FluidSystem>;
            if (!changed && WellPhases::hasOil() && production_controls.hasControl(Well::ProducerCMode::ORAT) && current_control != WellProducerCMode::ORAT) {
                const Scalar current_rate = -well_state.surface_phase_rates[FluidSystem::oilPhaseIdx];
                if (current_rate > production_controls.oil_rate) {
                    well_state.production_cmode = WellProducerCMode::ORAT;
                    changed = true;
                }
            }

            // WELTARG can add a WRAT limit without a water phase
            if (!changed && WellPhases::hasWater() && production_controls.hasControl(Well::ProducerCMode::WRAT) && current_control != WellProducerCMode::WRAT) {
                const Scalar current_rate = -well_state.surface_phase_rates[WellPhases::waterPhaseIdx()];
                if (current_rate > production_controls.water_rate) {
                    well_state.production_cmode = WellProducerCMode::WRAT;
                    changed = true;
                }
            }

            if (!changed && production_controls.hasControl(Well::ProducerCMode::GRAT) && current_control != WellProducerCMode::GRAT) {
                const Scalar current_rate = -well_state.surface_phase_rates[FluidSystem::gasPhaseIdx];
                if (current_rate > production_controls.gas_rate) {
                    well_state.production_cmode = WellProducerCMode::GRAT;
                    changed = true;
                }
            }

            if (!changed && production_controls.hasControl(Well::ProducerCMode::LRAT) && current_control != WellProducerCMode::LRAT) {
                Scalar current_rate = 0.;
                if (WellPhases::hasOil()) {
                    current_rate -= well_state.surface_phase_rates[FluidSystem::oilPhaseIdx];
                }
                if (WellPhases::hasWater()) {
                    current_rate -= well_state.surface_phase_rates[WellPhases::waterPhaseIdx()];
                }
                if (current_rate > production_controls.liquid_rate) {
                    well_state.production_cmode = WellProducerCMode::LRAT;
                    changed = true;
                }
            }
        }
    } else {
        const auto injection_controls = this->well_ecl_.injectionControls(summary_state);
        const auto current_control = well_state.injection_cmode;
        if (injection_controls.hasControl(Well::InjectorCMode::BHP) && current_control != WellInjectorCMode::BHP) {
            const Scalar current_bhp = well_state.bhp;
            OpmLog::debug(fmt::format("Well {} BHP control check: current_bhp={:.6e}, bhp_limit={:.6e}, exceeds_limit={}",
                                      this->well_ecl_.name(), current_bhp, bhp_limit, (current_bhp > bhp_limit)));
            if (current_bhp > bhp_limit) {
                well_state.bhp = bhp_limit;
                well_state.injection_cmode = WellInjectorCMode::BHP;
                changed = true;
            }
        }
        if (check_rate_limits && !changed && injection_controls.hasControl(Well::InjectorCMode::RATE) && current_control != WellInjectorCMode::RATE) {
            const Scalar rate_limit = injection_controls.surface_rate;
            // an injector's surface rates hold its injected phase only
            const Scalar current_rate = std::accumulate(well_state.surface_phase_rates.begin(),
                                                        well_state.surface_phase_rates.end(), 0.0);
            OpmLog::debug(fmt::format("Well {} RATE control check: current_rate={:.6e}, rate_limit={:.6e}, bhp={:.6e}, phase_rates=[{}]",
                                      this->well_ecl_.name(), current_rate, rate_limit, well_state.bhp,
                                      fmt::join(well_state.surface_phase_rates, ", ")));
            if (current_rate > rate_limit) {
                OpmLog::debug(fmt::format("Well {} RATE control TRIGGERED: current_rate={:.6e} > rate_limit={:.6e}",
                                          this->well_ecl_.name(), current_rate, rate_limit));
                well_state.injection_cmode = WellInjectorCMode::RATE;
                changed = true;
            }
        }
    }

    if (changed) {
        std::string to;
        if (this->well_ecl_.isInjector()) {
            to = WellInjectorCMode2String(well_state.injection_cmode);
        } else {
            to = WellProducerCMode2String(well_state.production_cmode);
        }
        OpmLog::info(fmt::format("Well {} changed control from {} to {} \n", this->well_ecl_.name(), from, to));
    }
    return changed;
}

template <typename TypeTag>
template <typename T>
void
CompWell<TypeTag>::
updateSurfaceCondition_(const StandardCond& surface_cond,
                        const Scalar surface_water_density,
                        FluidState<T>& fluid_state,
                        const T& water_mass_fraction)
{
    static_assert(std::is_same_v<T, Scalar> || std::is_same_v<T, EvalWell>, "Unsupported type in CompWell::updateSurfaceCondition_");

    // The stock-tank flash uses the first reservoir EOS region until the
    // surface equation of state is supported.
    flashAtSurfaceConditions(fluid_state, surface_cond.pressure, surface_cond.temperature,
                             this->flash_method_);

    for (unsigned compidx = 0; compidx < num_comp; ++compidx) {
        this->surface_conditions_.mass_fractions_[FluidSystem::oilPhaseIdx][compidx] =
                fluid_state.massFraction(FluidSystem::oilPhaseIdx, compidx);
        this->surface_conditions_.mass_fractions_[FluidSystem::gasPhaseIdx][compidx] =
                fluid_state.massFraction(FluidSystem::gasPhaseIdx, compidx);
    }
    const auto& density_oil = fluid_state.density(FluidSystem::oilPhaseIdx);
    const auto& density_gas = fluid_state.density(FluidSystem::gasPhaseIdx);
    this->surface_conditions_.surface_densities_[FluidSystem::oilPhaseIdx] = density_oil;
    this->surface_conditions_.surface_densities_[FluidSystem::gasPhaseIdx] = density_gas;

    // the hydrocarbon flash splits the hydrocarbon surface volume; with water
    // in the stream, both shares shrink by the water volume fraction
    const auto& so = fluid_state.saturation(FluidSystem::oilPhaseIdx);
    const auto& sg = fluid_state.saturation(FluidSystem::gasPhaseIdx);
    if constexpr (waterEnabled) {
        // per unit mass of stream: the volumes of the water and hydrocarbon parts
        const T hc_density = so * density_oil + sg * density_gas;
        const T water_volume = water_mass_fraction / surface_water_density;
        const T hc_volume = (1. - water_mass_fraction) / hc_density;
        const T water_volume_fraction = water_volume / (water_volume + hc_volume);
        this->surface_conditions_.surface_densities_[FluidSystem::waterPhaseIdx]
            = surface_water_density;
        this->surface_conditions_.volume_fractions_[FluidSystem::waterPhaseIdx]
            = water_volume_fraction;
        this->surface_conditions_.volume_fractions_[FluidSystem::oilPhaseIdx]
            = (1. - water_volume_fraction) * so;
        this->surface_conditions_.volume_fractions_[FluidSystem::gasPhaseIdx]
            = (1. - water_volume_fraction) * sg;
    } else {
        static_cast<void>(surface_water_density);
        static_cast<void>(water_mass_fraction);
        this->surface_conditions_.volume_fractions_[FluidSystem::oilPhaseIdx] = so;
        this->surface_conditions_.volume_fractions_[FluidSystem::gasPhaseIdx] = sg;
    }
}

template <typename TypeTag>
template <typename T>
void
CompWell<TypeTag>::
flashFluidState_(FluidState<T>& fluid_state)
{
    static_assert(std::is_same_v<T, Scalar> || std::is_same_v<T, EvalWell>, "Unsupported type in CompWell::flashFluidState_");

    // The wellbore flash is a free function so it can be unit tested in
    // isolation (see tests/test_compwell_jacobian.cpp).
    flashWellboreFluidState(fluid_state, this->flash_method_);
}

} // end of namespace Opm
