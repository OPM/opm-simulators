/*
  Copyright 2026, SINTEF Digital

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

#ifndef OPM_COMP_WELL_FLASH_HPP
#define OPM_COMP_WELL_FLASH_HPP

#include <opm/material/Constants.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>

#include <algorithm>
#include <array>
#include <type_traits>

namespace Opm {

/// Flash the wellbore fluid at its current (pressure, temperature, overall
/// composition) and fill in the per-phase saturations, compressibility factors
/// and densities for the two-phase (oil/gas) system.
///
/// \tparam FluidSystem  compositional fluid system (oil/gas, two phases)
/// \tparam T            value type of the fluid state: the fluid system's Scalar
///                      for the explicit quantities, or an
///                      Evaluation for the AD path. The dispatch between the
///                      scalar and the AD flash solver is done on this type.
/// \param fluid_state Fluid system state
/// \param flash_method  two-phase flash method; the well passes the one of the
///                      reservoir cells (FlashTwoPhaseMethod)
/// \param flash_tolerance  convergence tolerance handed to the flash solver. The
///                      default reproduces the value used in production; the unit
///                      test tightens it so the finite-difference comparison is
///                      not dominated by flash-convergence noise.
///
/// The flash and the phase properties use the EOS region of the fluid state.
///
/// This is a free-function extraction of the wellbore flash that previously
/// lived inline in CompWell, so it can be unit tested (e.g. by a finite
/// difference check of the AD derivatives) without instantiating a full
/// Simulator.
template <typename FluidSystem, typename T>
void flashWellboreFluidState(CompositionalFluidState<T, FluidSystem>& fluid_state,
                             const PTFlashMethod flash_method,
                             const typename FluidSystem::Scalar flash_tolerance = 1.e-6)
{
    using Scalar = typename FluidSystem::Scalar;

    bool single_phase = false;
    if constexpr (std::is_same_v<T, Scalar>) {
        single_phase = PTFlash<Scalar, FluidSystem>::flash_solve_scalar(
            fluid_state, flash_method, flash_tolerance);
    } else { // Evaluation
        single_phase = PTFlash<Scalar, FluidSystem>::solve(
            fluid_state, flash_method, flash_tolerance);
    }

    constexpr Scalar R = Constants<Scalar>::R;
    typename FluidSystem::template ParameterCache<T> param_cache {fluid_state.eosRegionIndex()};
    param_cache.updatePhase(fluid_state, FluidSystem::oilPhaseIdx);
    const auto Z_L = (param_cache.molarVolume(FluidSystem::oilPhaseIdx) * fluid_state.pressure(FluidSystem::oilPhaseIdx)) /
                     (R * fluid_state.temperature(FluidSystem::oilPhaseIdx));
    param_cache.updatePhase(fluid_state, FluidSystem::gasPhaseIdx);
    const auto Z_V = (param_cache.molarVolume(FluidSystem::gasPhaseIdx) * fluid_state.pressure(FluidSystem::gasPhaseIdx)) /
                     (R * fluid_state.temperature(FluidSystem::gasPhaseIdx));

    auto L = fluid_state.L();
    // A single phase has the overall composition under both labels, so with a
    // single root Z_L and Z_V come out bit for bit equal.
    // With three roots the label selects the root, so the label of the flash is kept:
    // a dense vapour near the CO2 critical point has Z_V below 0.5, and relabelling it
    // would take the liquid root, at more than twice its density.
    if (single_phase && getValue(Z_L) == getValue(Z_V)) {
        // we check whether the phase label is correct
        if (L > 0.9 && Z_L > 0.8) { // marked as liquid phase while compress factor shows it is gas
            L = 0.;
            fluid_state.setLvalue(L);
        } else if (L < 0.1 && Z_V < 0.5) { // marked as gas phase while compress factor shows it is liquid
            L = 1.;
            fluid_state.setLvalue(L);
        }
    }
    // Use the same translated molar volumes for saturations and densities.
    // The phase-label check above uses the unshifted EOS compressibility factors.
    const auto Vm_L = param_cache.correctedMolarVolume(FluidSystem::oilPhaseIdx);
    const auto Vm_V = param_cache.correctedMolarVolume(FluidSystem::gasPhaseIdx);
    T So = max((L * Vm_L / (L * Vm_L + (1 - L) * Vm_V)), 0.0);
    T Sg = max(1 - So, 0.0);
    T sumS = So + Sg;
    So /= sumS;
    Sg /= sumS;

    fluid_state.setSaturation(FluidSystem::oilPhaseIdx, So);
    fluid_state.setSaturation(FluidSystem::gasPhaseIdx, Sg);

    fluid_state.setCompressFactor(FluidSystem::oilPhaseIdx, Z_L);
    fluid_state.setCompressFactor(FluidSystem::gasPhaseIdx, Z_V);

    fluid_state.setDensity(FluidSystem::oilPhaseIdx, FluidSystem::density(fluid_state, param_cache, FluidSystem::oilPhaseIdx));
    fluid_state.setDensity(FluidSystem::gasPhaseIdx, FluidSystem::density(fluid_state, param_cache, FluidSystem::gasPhaseIdx));
}

/// Flash a fluid state, holding an overall composition, at the given surface
/// pressure and temperature, with the first reservoir EOS region.
template <typename FluidSystem, typename T>
void flashAtSurfaceConditions(CompositionalFluidState<T, FluidSystem>& fluid_state,
                              const typename FluidSystem::Scalar pressure,
                              const typename FluidSystem::Scalar temperature,
                              const PTFlashMethod flash_method)
{
    fluid_state.setEosRegionIndex(0);
    fluid_state.setTemperature(temperature);
    fluid_state.setPressure(FluidSystem::oilPhaseIdx, pressure);
    fluid_state.setPressure(FluidSystem::gasPhaseIdx, pressure);

    for (int i = 0; i < FluidSystem::numComponents; ++i) {
        fluid_state.setKvalue(i, fluid_state.wilsonK_(i));
    }

    flashWellboreFluidState(fluid_state, flash_method);
}

/// Volume rate of each phase of a component stream at surface conditions [m^3/s],
/// from flashing the stream's own composition. The rates take the sign of the
/// component mass rates [kg/s]; a stream without flow gives zero rates.
template <typename FluidSystem>
std::array<typename FluidSystem::Scalar, FluidSystem::numPhases>
surfacePhaseRates(const std::array<typename FluidSystem::Scalar, FluidSystem::numComponents>& component_mass_rates,
                  const typename FluidSystem::Scalar pressure,
                  const typename FluidSystem::Scalar temperature,
                  const PTFlashMethod flash_method)
{
    using Scalar = typename FluidSystem::Scalar;
    constexpr int num_comp = FluidSystem::numComponents;

    std::array<Scalar, FluidSystem::numPhases> rates{};

    std::array<Scalar, num_comp> molar_rates{};
    Scalar mass_rate = 0.;
    Scalar molar_rate = 0.;
    for (int comp_idx = 0; comp_idx < num_comp; ++comp_idx) {
        molar_rates[comp_idx] = component_mass_rates[comp_idx] / FluidSystem::molarMass(comp_idx);
        mass_rate += component_mass_rates[comp_idx];
        molar_rate += molar_rates[comp_idx];
    }
    if (molar_rate == 0.) {
        return rates;
    }

    CompositionalFluidState<Scalar, FluidSystem> fluid_state;
    for (int comp_idx = 0; comp_idx < num_comp; ++comp_idx) {
        fluid_state.setMoleFraction(comp_idx, std::max(molar_rates[comp_idx] / molar_rate, Scalar{1.e-10}));
    }
    flashAtSurfaceConditions(fluid_state, pressure, temperature, flash_method);

    const Scalar so = fluid_state.saturation(FluidSystem::oilPhaseIdx);
    const Scalar sg = fluid_state.saturation(FluidSystem::gasPhaseIdx);
    const Scalar density = so * fluid_state.density(FluidSystem::oilPhaseIdx)
                         + sg * fluid_state.density(FluidSystem::gasPhaseIdx);
    rates[FluidSystem::oilPhaseIdx] = mass_rate / density * so;
    rates[FluidSystem::gasPhaseIdx] = mass_rate / density * sg;
    return rates;
}

/// Mass [kg] of each component held in the wellbore control volume, given an
/// already-flashed two-phase fluid state and the wellbore volume.
///
/// mass_c = (y^o_c * rho_o * S_o + y^g_c * rho_g * S_g) * V
///
/// where y^p_c is the mass fraction of component c in phase p. The value type T
/// carries through, so when T is an Evaluation the returned masses carry the AD
/// derivatives with respect to the wellbore primary variables.
template <typename FluidSystem, typename T, typename Scalar>
std::array<T, FluidSystem::numComponents>
wellboreComponentMasses(const CompositionalFluidState<T, FluidSystem>& fluid_state,
                        const Scalar wellbore_volume)
{
    std::array<T, FluidSystem::numComponents> component_masses;

    const auto& so = fluid_state.saturation(FluidSystem::oilPhaseIdx);
    const auto& sg = fluid_state.saturation(FluidSystem::gasPhaseIdx);
    const auto& density_oil = fluid_state.density(FluidSystem::oilPhaseIdx);
    const auto& density_gas = fluid_state.density(FluidSystem::gasPhaseIdx);

    for (unsigned comp_idx = 0; comp_idx < FluidSystem::numComponents; ++comp_idx) {
        const auto oil_mass_fraction = fluid_state.massFraction(FluidSystem::oilPhaseIdx, comp_idx);
        const auto gas_mass_fraction = fluid_state.massFraction(FluidSystem::gasPhaseIdx, comp_idx);
        component_masses[comp_idx] = (oil_mass_fraction * density_oil * so +
                                      gas_mass_fraction * density_gas * sg) * wellbore_volume;
    }

    return component_masses;
}

/// Contents of the wellbore when water, which takes no part in the flash,
/// fills the volume fraction water_volume_fraction and the flashed hydrocarbon
/// system the rest.
template <typename T, int numComponents>
struct WellboreContents
{
    std::array<T, numComponents> component_masses{};
    T water_mass{};
    // mass fractions of the components and of water in the wellbore mixture
    std::array<T, numComponents> mass_fractions{};
    T water_mass_fraction{};
    T density{};
};

/// Masses [kg], mass fractions and density of the wellbore mixture of the
/// flashed hydrocarbon system and water of density water_density. The flashed
/// fluid state may hold plain scalars where the flash derivatives do not
/// matter; the results have the value type of the water fraction. Their
/// derivatives, including those through the flash, are checked against
/// finite differences in tests/test_compwell_jacobian.cpp.
template <typename FluidSystem, typename TFlash, typename T, typename Scalar>
WellboreContents<T, FluidSystem::numComponents>
wellboreContents(const CompositionalFluidState<TFlash, FluidSystem>& hydrocarbons,
                 const T& water_volume_fraction,
                 const T& water_density,
                 const Scalar wellbore_volume)
{
    WellboreContents<T, FluidSystem::numComponents> contents;
    const T hydrocarbon_volume_fraction = 1. - water_volume_fraction;

    const auto masses = wellboreComponentMasses(hydrocarbons, wellbore_volume);
    contents.water_mass = water_volume_fraction * water_density * wellbore_volume;
    T total_mass = contents.water_mass;
    for (int comp_idx = 0; comp_idx < FluidSystem::numComponents; ++comp_idx) {
        contents.component_masses[comp_idx] = masses[comp_idx] * hydrocarbon_volume_fraction;
        total_mass += contents.component_masses[comp_idx];
    }
    for (int comp_idx = 0; comp_idx < FluidSystem::numComponents; ++comp_idx) {
        contents.mass_fractions[comp_idx] = contents.component_masses[comp_idx] / total_mass;
    }
    contents.water_mass_fraction = contents.water_mass / total_mass;

    const auto& so = hydrocarbons.saturation(FluidSystem::oilPhaseIdx);
    const auto& sg = hydrocarbons.saturation(FluidSystem::gasPhaseIdx);
    const auto& density_oil = hydrocarbons.density(FluidSystem::oilPhaseIdx);
    const auto& density_gas = hydrocarbons.density(FluidSystem::gasPhaseIdx);
    contents.density = hydrocarbon_volume_fraction * (density_oil * so + density_gas * sg)
                       + water_volume_fraction * water_density;
    return contents;
}

/// Contents of a wellbore that holds water alone, without a flash of
/// hydrocarbons that are not there. Their masses are zero, and for the
/// derivatives with respect to the water fraction they take the overall
/// composition of fluid_state and the water density.
template <typename FluidSystem, typename T, typename Scalar>
WellboreContents<T, FluidSystem::numComponents>
waterOnlyWellboreContents(const CompositionalFluidState<Scalar, FluidSystem>& fluid_state,
                          const T& water_volume_fraction,
                          const T& water_density,
                          const Scalar wellbore_volume)
{
    constexpr int num_comp = FluidSystem::numComponents;
    Scalar mass_per_mole = 0.;
    for (int comp_idx = 0; comp_idx < num_comp; ++comp_idx) {
        mass_per_mole += fluid_state.moleFraction(comp_idx) * FluidSystem::molarMass(comp_idx);
    }

    // at the water density, the mass fractions are the volume fractions
    WellboreContents<T, num_comp> contents;
    contents.water_mass_fraction = water_volume_fraction;
    contents.water_mass = water_volume_fraction * water_density * wellbore_volume;
    for (int comp_idx = 0; comp_idx < num_comp; ++comp_idx) {
        contents.mass_fractions[comp_idx] = (1. - water_volume_fraction)
            * fluid_state.moleFraction(comp_idx) * FluidSystem::molarMass(comp_idx) / mass_per_mole;
        contents.component_masses[comp_idx]
            = contents.mass_fractions[comp_idx] * water_density * wellbore_volume;
    }
    contents.density = water_density;
    return contents;
}

} // end of namespace Opm

#endif // OPM_COMP_WELL_FLASH_HPP
