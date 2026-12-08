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
/*!
 * \file
 *
 * \brief Finite-difference check of the automatic-differentiation derivatives
 *        that flow through the compositional wellbore flash.
 *
 * The compositional well (flowexperimental/comp/wells) assembles its Jacobian
 * from Evaluation (dense-AD) quantities that depend on the wellbore primary
 * variables (bottom-hole pressure and the overall mole fractions) through a
 * PT flash. A comment in CompWell_impl.hpp flagged the mass-fraction
 * derivatives as suspicious. This test pins those derivatives down: it builds a
 * wellbore fluid state with the pressure and composition as AD variables, runs
 * the extracted flashWellboreFluidState() + wellboreComponentMasses() helpers,
 * and compares the resulting analytical derivatives of
 *   - the per-component masses in the wellbore,
 *   - the per-component mass fractions, and
 *   - the wellbore fluid density,
 * against central finite differences computed by perturbing the scalar primary
 * variables and re-flashing. It does the same for the wellbore contents of
 * wellboreContents(), where water fills a volume fraction of the wellbore that
 * is a primary variable as well, and compares the contents of a wellbore that
 * holds water alone, from waterOnlyWellboreContents() without a flash, with
 * the flashed ones. It also checks the surface phase rates of a connection
 * stream, that the wellbore flash splits a near-critical gas condensate just
 * below its dew point, and that a dense vapour keeps the root the flash found
 * for it.
 */
#include "config.h"

#define BOOST_TEST_MODULE CompWellJacobian
#include <boost/test/unit_test.hpp>

#include <flowexperimental/comp/wells/CompWellFlash.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/C10.hpp>
#include <opm/material/components/SimpleCO2.hpp>
#include <opm/material/Constants.hpp>
#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <string>
#include <type_traits>

namespace {

using Scalar = double;

// Two-phase (oil/gas) three-component PT-flash fluid system. The generic fluid
// system registers its component data at runtime, see
// registerFluidSystemComponents() below.
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 3, /*enableWater=*/false>;

constexpr int numComponents = FluidSystem::numComponents; // 3

// The well flashes with the method of the reservoir cells, by default
// substitution followed by Newton.
constexpr auto flashMethod = Opm::PTFlashMethod::SsiNewton;

// Dimensionless SSHIFT coefficients for CO2, C1 and C10.
constexpr std::array<Scalar, 3> noVolumeShift{0.0, 0.0, 0.0};
constexpr std::array<Scalar, 3> volumeShift{-0.0817, -0.1540, 0.0855};

// Register the fixed CO2/Methane/Decane composition with the generic fluid
// system. The component data is shared static state, so this must run before any
// flash.
void registerFluidSystemComponents(const std::array<Scalar, 3>& sshift = noVolumeShift)
{
    using CO2 = Opm::SimpleCO2<Scalar>;
    using C1  = Opm::C1<Scalar>;
    using C10 = Opm::C10<Scalar>;
    using CompParam = FluidSystem::ComponentParam;

    FluidSystem::init();
    FluidSystem::addComponent(CompParam{CO2::name(), CO2::molarMass(), CO2::criticalTemperature(),
                                        CO2::criticalPressure(), CO2::criticalVolume(), CO2::acentricFactor(),
                                        sshift[0]});
    FluidSystem::addComponent(CompParam{C1::name(), C1::molarMass(), C1::criticalTemperature(),
                                        C1::criticalPressure(), C1::criticalVolume(), C1::acentricFactor(),
                                        sshift[1]});
    FluidSystem::addComponent(CompParam{C10::name(), C10::molarMass(), C10::criticalTemperature(),
                                        C10::criticalPressure(), C10::criticalVolume(), C10::acentricFactor(),
                                        sshift[2]});
}

// A six-component Peng-Robinson gas condensate with binary interaction
// coefficients, the fluid of the SPE5 condensate decks.
using CondensateFluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 6, /*enableWater=*/false>;

void registerCondensateComponents()
{
    using CompParam = CondensateFluidSystem::ComponentParam;

    CondensateFluidSystem::init();
    // name, molar mass [kg/mol], Tc [K], Pc [Pa], Vc [m^3/kmol], acentric factor
    CondensateFluidSystem::addComponent(CompParam{"C1", 16.04e-3, 190.56, 46.043e5, 0.0998, 0.013});
    CondensateFluidSystem::addComponent(CompParam{"C3", 44.10e-3, 369.83, 42.493e5, 0.2005, 0.1524});
    CondensateFluidSystem::addComponent(CompParam{"C6", 86.18e-3, 507.44, 30.123e5, 0.3698, 0.3007});
    CondensateFluidSystem::addComponent(CompParam{"C10", 142.29e-3, 617.67, 20.960e5, 0.6297, 0.4885});
    CondensateFluidSystem::addComponent(CompParam{"C15", 206.00e-3, 705.56, 13.790e5, 1.0423, 0.6500});
    CondensateFluidSystem::addComponent(CompParam{"C20", 282.00e-3, 766.67, 11.170e5, 1.3412, 0.8500});
    // (1,0), (2,0), (2,1), ...: C15 and C20 interact with C1 and C3 only
    CondensateFluidSystem::setInteractionCoefficients({0.0,
                                                       0.0, 0.0,
                                                       0.0, 0.0, 0.0,
                                                       0.05, 0.005, 0.0, 0.0,
                                                       0.05, 0.005, 0.0, 0.0, 0.0});
}

// The wellbore primary variables that the component masses depend on are the
// bottom-hole pressure and the first (numComponents - 1) overall mole
// fractions; the last mole fraction is the dependent 1 - sum. (The total rate
// and the constant temperature do not enter the masses, so they are left out.)
// Derivative slot layout: 0 -> pressure, 1 -> z0, 2 -> z1.
constexpr int numDeriv = numComponents; // pressure + (z0, z1)
constexpr int pIdx = 0;
constexpr int z0Idx = 1;
constexpr int z1Idx = 2;

using Evaluation = Opm::DenseAd::Evaluation<Scalar, numDeriv>;

// Quantities derived from a flashed wellbore fluid state, carrying value type T.
template <typename T>
struct WellboreQuantities
{
    std::array<T, numComponents> component_masses{};
    std::array<T, numComponents> mass_fractions{};
    T fluid_density{};
    T oil_saturation{};
    T gas_saturation{};
};

// Build the wellbore fluid state the same way CompWellPrimaryVariables::toFluidState
// does: overall mole fractions (clamped to >= 1e-10), pressure on both phases,
// constant temperature, Wilson initial K-values and an unset L flag.
template <typename T, typename FS = FluidSystem>
Opm::CompositionalFluidState<T, FS>
makeWellboreFluidState(const T& pressure,
                       const std::array<T, FS::numComponents>& z,
                       const Scalar temperature)
{
    Opm::CompositionalFluidState<T, FS> fs;

    for (int i = 0; i < FS::numComponents; ++i) {
        T zi = z[i];
        if constexpr (std::is_same_v<T, Scalar>) {
            zi = std::max(zi, Scalar(1.e-10));
        } else {
            zi.setValue(std::max(Opm::getValue(z[i]), Scalar(1.e-10)));
        }
        fs.setMoleFraction(i, zi);
    }

    fs.setPressure(FS::oilPhaseIdx, pressure);
    fs.setPressure(FS::gasPhaseIdx, pressure);
    fs.setTemperature(T(temperature));

    for (int i = 0; i < FS::numComponents; ++i) {
        fs.setKvalue(i, fs.wilsonK_(i));
    }
    fs.setLvalue(T(-1.));

    return fs;
}

// Flash the wellbore fluid and assemble the quantities under test.
template <typename T>
WellboreQuantities<T>
computeWellboreQuantities(const T& pressure,
                          const std::array<T, numComponents>& z,
                          const Scalar temperature,
                          const Scalar wellbore_volume,
                          const Scalar flash_tolerance)
{
    auto fs = makeWellboreFluidState<T>(pressure, z, temperature);
    Opm::flashWellboreFluidState(fs, flashMethod, flash_tolerance);

    WellboreQuantities<T> q;
    q.component_masses = Opm::wellboreComponentMasses(fs, wellbore_volume);

    T total_mass = 0.;
    for (int c = 0; c < numComponents; ++c) {
        total_mass += q.component_masses[c];
    }
    for (int c = 0; c < numComponents; ++c) {
        q.mass_fractions[c] = q.component_masses[c] / total_mass;
    }

    const auto& so = fs.saturation(FluidSystem::oilPhaseIdx);
    const auto& sg = fs.saturation(FluidSystem::gasPhaseIdx);
    q.oil_saturation = so;
    q.gas_saturation = sg;
    q.fluid_density = fs.density(FluidSystem::oilPhaseIdx) * so
                    + fs.density(FluidSystem::gasPhaseIdx) * sg;

    return q;
}

// A state inside the two-phase region, away from phase transitions that would
// make the central-difference comparison unreliable.
constexpr Scalar temperature = 300.0;            // K
constexpr Scalar wellbore_volume = 21.6e-3;      // m^3 (matches CompWell)
constexpr Scalar p0 = 10.0e5;                    // Pa
constexpr Scalar z0_0 = 0.5;
constexpr Scalar z1_0 = 0.3;

// Resolve the flash more accurately than the finite-difference perturbations.
constexpr Scalar flash_tolerance = 1.e-8;

// Wellbore quantities at the test state using the registered components.
WellboreQuantities<Scalar> baseWellboreQuantities()
{
    const std::array<Scalar, numComponents> z{z0_0, z1_0, 1.0 - z0_0 - z1_0};
    return computeWellboreQuantities<Scalar>(p0, z, temperature,
                                             wellbore_volume, flash_tolerance);
}

// Compare wellbore AD derivatives with central differences for the current
// component configuration.
void checkWellboreFlashDerivatives()
{

    // --- Analytical (AD) quantities at the base point ---------------------
    Evaluation P  = Evaluation::createVariable(p0, pIdx);
    std::array<Evaluation, numComponents> z;
    z[0] = Evaluation::createVariable(z0_0, z0Idx);
    z[1] = Evaluation::createVariable(z1_0, z1Idx);
    z[2] = 1.0 - z[0] - z[1];

    const auto qad = computeWellboreQuantities<Evaluation>(P, z, temperature,
                                                           wellbore_volume, flash_tolerance);

    // Require both phases so the derivative check exercises phase-volume coupling.
    BOOST_REQUIRE_GT(qad.oil_saturation.value(), 0.0);
    BOOST_REQUIRE_LT(qad.oil_saturation.value(), 1.0);
    BOOST_REQUIRE_GT(qad.gas_saturation.value(), 0.0);
    BOOST_REQUIRE_LT(qad.gas_saturation.value(), 1.0);
    BOOST_TEST_MESSAGE("base-point fluid density = " << qad.fluid_density.value());
    BOOST_REQUIRE_GT(qad.fluid_density.value(), 0.0);
    BOOST_REQUIRE_GT(std::abs(qad.fluid_density.derivative(z0Idx)), 1.0);

    // Characteristic magnitudes, used to build the absolute tolerance floor so
    // that near-zero derivatives are not held to an unreachable relative bound.
    Scalar mass_scale = 0.0;
    for (int c = 0; c < numComponents; ++c) {
        mass_scale = std::max(mass_scale, std::abs(qad.component_masses[c].value()));
    }
    const Scalar rho_scale = std::abs(qad.fluid_density.value());

    // --- Central finite differences ---------------------------------------
    // Relative step per primary variable (pressure is O(1e6), mole fractions O(1)).
    const std::array<Scalar, numDeriv> base_value{p0, z0_0, z1_0};
    const std::array<Scalar, numDeriv> eps{p0 * 1.e-5, 1.e-4, 1.e-4};

    // The AD and central-difference derivatives are observed to agree to ~1e-7
    // (relative) for the significant derivatives, so 1e-3 is a strong guard with
    // a comfortable margin against platform-dependent flash-convergence noise.
    // The absolute floor lets the genuinely-zero derivatives (e.g. the overall
    // mass fractions are pressure-independent) pass without a relative bound.
    const Scalar rel_tol = 1.e-3;
    const Scalar abs_floor = 1.e-3; // times the quantity scale

    auto quantitiesAt = [&](Scalar p, Scalar zz0, Scalar zz1) {
        const std::array<Scalar, numComponents> zs{zz0, zz1, 1.0 - zz0 - zz1};
        return computeWellboreQuantities<Scalar>(p, zs, temperature,
                                                 wellbore_volume, flash_tolerance);
    };

    auto checkDeriv = [&](Scalar ad_deriv, Scalar fd_deriv, Scalar scale,
                          const std::string& what) {
        const Scalar tol = rel_tol * std::abs(ad_deriv) + abs_floor * scale;
        // Diagnostic, silent at the default log level (use --log_level=message).
        BOOST_TEST_MESSAGE(what << ": AD=" << ad_deriv << " FD=" << fd_deriv
                                << " |diff|=" << std::abs(ad_deriv - fd_deriv) << " tol=" << tol);
        BOOST_CHECK_MESSAGE(std::abs(ad_deriv - fd_deriv) <= tol,
            what << ": AD=" << ad_deriv << " FD=" << fd_deriv
                 << " |diff|=" << std::abs(ad_deriv - fd_deriv) << " tol=" << tol);
    };

    for (int s = 0; s < numDeriv; ++s) {
        const Scalar h = eps[s];
        std::array<Scalar, numDeriv> vp = base_value;
        std::array<Scalar, numDeriv> vm = base_value;
        vp[s] += h;
        vm[s] -= h;

        const auto qp = quantitiesAt(vp[pIdx], vp[z0Idx], vp[z1Idx]);
        const auto qm = quantitiesAt(vm[pIdx], vm[z0Idx], vm[z1Idx]);

        for (int c = 0; c < numComponents; ++c) {
            const Scalar fd_mass = (qp.component_masses[c] - qm.component_masses[c]) / (2.0 * h);
            checkDeriv(qad.component_masses[c].derivative(s), fd_mass, mass_scale,
                       "d(mass[" + std::to_string(c) + "])/dx[" + std::to_string(s) + "]");

            const Scalar fd_mf = (qp.mass_fractions[c] - qm.mass_fractions[c]) / (2.0 * h);
            checkDeriv(qad.mass_fractions[c].derivative(s), fd_mf, 1.0,
                       "d(massfrac[" + std::to_string(c) + "])/dx[" + std::to_string(s) + "]");
        }

        const Scalar fd_rho = (qp.fluid_density - qm.fluid_density) / (2.0 * h);
        checkDeriv(qad.fluid_density.derivative(s), fd_rho, rho_scale,
                   "d(fluid_density)/dx[" + std::to_string(s) + "]");
    }
}

// The wellbore contents also depend on the water volume fraction w.
// Derivative slot layout: 0 -> pressure, 1 -> z0, 2 -> z1, 3 -> w.
constexpr int numContentsDeriv = numDeriv + 1;
constexpr int wIdx = numDeriv;
constexpr Scalar w0 = 0.3;

using ContentsEvaluation = Opm::DenseAd::Evaluation<Scalar, numContentsDeriv>;

// A slightly compressible water, standing in for the fluid system's water PVT.
template <typename T>
T waterDensity(const T& pressure)
{
    return 1000.0 * (1.0 + 4.5e-10 * (pressure - 1.0e5));
}

template <typename T>
Opm::WellboreContents<T, numComponents>
wellboreContentsAt(const T& pressure,
                   const std::array<T, numComponents>& z,
                   const T& water_fraction)
{
    auto fs = makeWellboreFluidState<T>(pressure, z, temperature);
    Opm::flashWellboreFluidState(fs, flashMethod, flash_tolerance);
    return Opm::wellboreContents(fs, water_fraction, waterDensity(pressure), wellbore_volume);
}

std::array<ContentsEvaluation, numComponents> compositionVariables()
{
    std::array<ContentsEvaluation, numComponents> z;
    z[0] = ContentsEvaluation::createVariable(z0_0, z0Idx);
    z[1] = ContentsEvaluation::createVariable(z1_0, z1Idx);
    z[2] = 1.0 - z[0] - z[1];
    return z;
}

void checkWellboreContentsDerivatives()
{
    const auto pressure = ContentsEvaluation::createVariable(p0, pIdx);
    const auto water_fraction = ContentsEvaluation::createVariable(w0, wIdx);
    const auto ad = wellboreContentsAt(pressure, compositionVariables(), water_fraction);

    BOOST_REQUIRE_GT(ad.water_mass_fraction.value(), 0.0);
    BOOST_REQUIRE_LT(ad.water_mass_fraction.value(), 1.0);
    // the pressure dependence of the water density must reach the water mass
    BOOST_REQUIRE_GT(ad.water_mass.derivative(pIdx), 0.0);

    Scalar mass_scale = ad.water_mass.value();
    for (const auto& mass : ad.component_masses) {
        mass_scale = std::max(mass_scale, mass.value());
    }
    const Scalar density_scale = ad.density.value();

    const std::array<Scalar, numContentsDeriv> base_value{p0, z0_0, z1_0, w0};
    const std::array<Scalar, numContentsDeriv> eps{p0 * 1.e-5, 1.e-4, 1.e-4, 1.e-4};
    // Scale of each primary variable, so that the absolute floor below is
    // small against the derivatives with respect to pressure as well.
    const std::array<Scalar, numContentsDeriv> variable_scale{p0, 1.0, 1.0, 1.0};

    const auto contentsAt = [](const std::array<Scalar, numContentsDeriv>& v) {
        const std::array<Scalar, numComponents> z{v[z0Idx], v[z1Idx], 1.0 - v[z0Idx] - v[z1Idx]};
        return wellboreContentsAt<Scalar>(v[pIdx], z, v[wIdx]);
    };

    for (int s = 0; s < numContentsDeriv; ++s) {
        auto vp = base_value;
        auto vm = base_value;
        vp[s] += eps[s];
        vm[s] -= eps[s];
        const auto qp = contentsAt(vp);
        const auto qm = contentsAt(vm);

        const auto check = [&](const ContentsEvaluation& quantity, const Scalar plus,
                               const Scalar minus, const Scalar scale, const std::string& what) {
            const Scalar ad_deriv = quantity.derivative(s);
            const Scalar fd_deriv = (plus - minus) / (2.0 * eps[s]);
            const Scalar tol = 1.e-3 * std::abs(ad_deriv) + 1.e-6 * scale / variable_scale[s];
            BOOST_CHECK_MESSAGE(std::abs(ad_deriv - fd_deriv) <= tol,
                what << "/dx[" << s << "]: AD=" << ad_deriv << " FD=" << fd_deriv
                     << " |diff|=" << std::abs(ad_deriv - fd_deriv) << " tol=" << tol);
        };

        for (int c = 0; c < numComponents; ++c) {
            check(ad.component_masses[c], qp.component_masses[c], qm.component_masses[c],
                  mass_scale, "d(mass[" + std::to_string(c) + "])");
            check(ad.mass_fractions[c], qp.mass_fractions[c], qm.mass_fractions[c],
                  1.0, "d(massfrac[" + std::to_string(c) + "])");
        }
        check(ad.water_mass, qp.water_mass, qm.water_mass, mass_scale, "d(water mass)");
        check(ad.water_mass_fraction, qp.water_mass_fraction, qm.water_mass_fraction,
              1.0, "d(water massfrac)");
        check(ad.density, qp.density, qm.density, density_scale, "d(density)");
    }
}

// With water alone in the wellbore, the flashed hydrocarbon quantities are
// multiplied by 1 - w = 0, so the contents without a flash must match the
// flashed ones in all but the derivatives with respect to w. Those take the
// hydrocarbons at the overall composition and the water density; they must
// not vanish, or the well matrix is singular.
void checkWaterOnlyWellboreContents()
{
    const auto pressure = ContentsEvaluation::createVariable(p0, pIdx);
    const auto water_fraction = ContentsEvaluation::createVariable(1.0, wIdx);
    const auto flashed = wellboreContentsAt(pressure, compositionVariables(), water_fraction);

    const std::array<Scalar, numComponents> z{z0_0, z1_0, 1.0 - z0_0 - z1_0};
    const auto fs = makeWellboreFluidState<Scalar>(p0, z, temperature);
    const auto water_density = waterDensity(pressure);
    const auto contents
        = Opm::waterOnlyWellboreContents(fs, water_fraction, water_density, wellbore_volume);

    const auto checkClose = [](const Scalar expected, const Scalar actual,
                               const std::string& what) {
        const Scalar tol = 1.e-12 * std::max(1.0, std::abs(expected));
        BOOST_CHECK_MESSAGE(std::abs(expected - actual) <= tol,
            what << ": expected " << expected << ", got " << actual);
    };
    const auto checkAsFlashed = [&](const ContentsEvaluation& expected,
                                    const ContentsEvaluation& actual,
                                    const std::string& what) {
        checkClose(expected.value(), actual.value(), what);
        for (int s = 0; s < numContentsDeriv; ++s) {
            if (s != wIdx) {
                checkClose(expected.derivative(s), actual.derivative(s),
                           what + "/dx[" + std::to_string(s) + "]");
            }
        }
    };

    Scalar mass_per_mole = 0.0;
    for (int c = 0; c < numComponents; ++c) {
        mass_per_mole += z[c] * FluidSystem::molarMass(c);
    }
    const Scalar water_filled_mass = water_density.value() * wellbore_volume;
    for (int c = 0; c < numComponents; ++c) {
        const std::string name = "[" + std::to_string(c) + "]";
        checkAsFlashed(flashed.component_masses[c], contents.component_masses[c], "mass" + name);
        checkAsFlashed(flashed.mass_fractions[c], contents.mass_fractions[c], "massfrac" + name);

        const Scalar overall_mass_fraction = z[c] * FluidSystem::molarMass(c) / mass_per_mole;
        checkClose(-overall_mass_fraction * water_filled_mass,
                   contents.component_masses[c].derivative(wIdx), "d(mass" + name + ")/dw");
        checkClose(-overall_mass_fraction, contents.mass_fractions[c].derivative(wIdx),
                   "d(massfrac" + name + ")/dw");
    }
    checkAsFlashed(flashed.water_mass, contents.water_mass, "water mass");
    checkAsFlashed(flashed.water_mass_fraction, contents.water_mass_fraction, "water massfrac");
    checkAsFlashed(flashed.density, contents.density, "density");
    checkClose(water_filled_mass, contents.water_mass.derivative(wIdx), "d(water mass)/dw");
    checkClose(1.0, contents.water_mass_fraction.derivative(wIdx), "d(water massfrac)/dw");
    checkClose(0.0, contents.density.derivative(wIdx), "d(density)/dw");
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(WellboreFlashDerivatives)
{
    registerFluidSystemComponents();
    checkWellboreFlashDerivatives();
}

BOOST_AUTO_TEST_CASE(WellboreContentsDerivatives)
{
    registerFluidSystemComponents();
    checkWellboreContentsDerivatives();
}

BOOST_AUTO_TEST_CASE(WaterOnlyWellboreContents)
{
    registerFluidSystemComponents();
    checkWaterOnlyWellboreContents();
}

BOOST_AUTO_TEST_CASE(WellboreFlashDerivativesWithVolumeShift)
{
    // Exercise the derivatives with SSHIFT applied to densities and saturations.
    registerFluidSystemComponents();
    const auto unshifted = baseWellboreQuantities();

    registerFluidSystemComponents(volumeShift);
    const auto shifted = baseWellboreQuantities();

    // Changing only phase densities must not satisfy the saturation check.
    BOOST_TEST_MESSAGE("oil saturation unshifted = " << unshifted.oil_saturation
                       << ", shifted = " << shifted.oil_saturation);
    BOOST_REQUIRE_GT(std::abs(shifted.oil_saturation - unshifted.oil_saturation), 1.e-6);
    BOOST_REQUIRE_GT(std::abs(shifted.gas_saturation - unshifted.gas_saturation), 1.e-6);

    // Require a measurable density change so ignoring SSHIFT cannot pass the
    // derivative check. At this state, the change is about 0.0146 kg/m3;
    // the 0.001 kg/m3 threshold is well below that change.
    BOOST_TEST_MESSAGE("wellbore density unshifted = " << unshifted.fluid_density
                       << ", shifted = " << shifted.fluid_density);
    BOOST_REQUIRE_GT(std::abs(shifted.fluid_density - unshifted.fluid_density), 1.0e-3);

    checkWellboreFlashDerivatives();
}

BOOST_AUTO_TEST_CASE(ConnectionStreamSurfaceRates)
{
    // A connection stream is split into surface phases by flashing its own
    // composition, whatever the wellbore holds.
    registerFluidSystemComponents();

    using MassRates = std::array<Scalar, numComponents>;
    constexpr Scalar surface_pressure = 1.0e5;     // Pa
    constexpr Scalar surface_temperature = 288.15; // K
    constexpr int oil = FluidSystem::oilPhaseIdx;
    constexpr int gas = FluidSystem::gasPhaseIdx;

    const auto surfaceRates = [](const MassRates& mass_rates)
    {
        return Opm::surfacePhaseRates<FluidSystem>(mass_rates, surface_pressure, surface_temperature,
                                                   flashMethod);
    };

    const auto none = surfaceRates(MassRates{});
    BOOST_CHECK_EQUAL(none[oil], 0.0);
    BOOST_CHECK_EQUAL(none[gas], 0.0);

    // CO2 and methane stay vapour at surface conditions, close to the
    // ideal-gas volume at this low pressure.
    {
        const MassRates injected{1.0, 0.5, 0.0}; // kg/s
        const auto rates = surfaceRates(injected);
        const Scalar moles = injected[0] / FluidSystem::molarMass(0)
                           + injected[1] / FluidSystem::molarMass(1);
        const Scalar ideal_volume = moles * Opm::Constants<Scalar>::R * surface_temperature / surface_pressure;
        BOOST_CHECK_SMALL(rates[oil], 1.e-10);
        BOOST_CHECK_CLOSE(rates[gas], ideal_volume, 1.0); // percent
    }

    // Pure CO2 at surface conditions has a single root, at a compressibility
    // factor close to one, but the flash labels it liquid. The wellbore flash
    // relabels a single phase with a single root by its compressibility
    // factor, so the stream comes out as gas.
    {
        const MassRates injected{1.0, 0.0, 0.0}; // kg/s
        const auto rates = surfaceRates(injected);
        const Scalar ideal_volume = injected[0] / FluidSystem::molarMass(0)
                                  * Opm::Constants<Scalar>::R * surface_temperature / surface_pressure;
        BOOST_CHECK_SMALL(rates[oil], 1.e-10);
        BOOST_CHECK_CLOSE(rates[gas], ideal_volume, 1.0); // percent
    }

    // A produced two-phase stream: the phase volumes carry the mass of each
    // component, with the sign of production.
    {
        const MassRates produced{-0.2, -0.3, -1.5}; // kg/s
        const auto rates = surfaceRates(produced);
        BOOST_REQUIRE_LT(rates[oil], 0.0);
        BOOST_REQUIRE_LT(rates[gas], 0.0);

        Opm::CompositionalFluidState<Scalar, FluidSystem> fs;
        Scalar moles = 0.;
        for (int c = 0; c < numComponents; ++c) {
            moles += produced[c] / FluidSystem::molarMass(c);
        }
        for (int c = 0; c < numComponents; ++c) {
            fs.setMoleFraction(c, produced[c] / FluidSystem::molarMass(c) / moles);
        }
        Opm::flashAtSurfaceConditions(fs, surface_pressure, surface_temperature, flashMethod);

        for (int c = 0; c < numComponents; ++c) {
            const Scalar mass = rates[oil] * fs.density(oil) * fs.massFraction(oil, c)
                              + rates[gas] * fs.density(gas) * fs.massFraction(gas, c);
            BOOST_CHECK_CLOSE(mass, produced[c], 1.e-6); // percent
        }
    }
}

BOOST_AUTO_TEST_CASE(NearCriticalCondensateSplits)
{
    // The condensate gas just below its dew point (about 334 bar): the
    // incipient liquid is close to the gas, and successive substitution alone
    // gains so little per step that it reaches its iteration limit. The
    // wellbore flash finds the split, as the flash of the cells does.
    registerCondensateComponents();
    using FS = CondensateFluidSystem;
    constexpr Scalar pressure = 330.0e5;             // Pa
    constexpr Scalar condensate_temperature = 366.45; // K
    const std::array<Scalar, FS::numComponents> z{0.88, 0.05, 0.03, 0.025, 0.01, 0.005};
    constexpr int oil = FS::oilPhaseIdx;
    constexpr int gas = FS::gasPhaseIdx;

    const auto check = [&](auto fs, const std::string& path) {
        try {
            Opm::flashWellboreFluidState(fs, flashMethod);
        }
        catch (const std::exception& e) {
            BOOST_ERROR(path << ": " << e.what());
            return;
        }
        BOOST_TEST_MESSAGE(path << ": L = " << Opm::getValue(fs.L()));
        BOOST_CHECK_GT(Opm::getValue(fs.L()), 0.0);
        BOOST_CHECK_LT(Opm::getValue(fs.L()), 1.0);

        // the two phases are in equilibrium: each component has the same
        // fugacity in both
        using Value = typename decltype(fs)::ValueType;
        FS::ParameterCache<Value> param_cache{fs.eosRegionIndex()};
        param_cache.updatePhase(fs, oil);
        param_cache.updatePhase(fs, gas);
        for (int c = 0; c < FS::numComponents; ++c) {
            const Scalar f_oil = Opm::getValue(fs.moleFraction(oil, c)
                                               * FS::fugacityCoefficient(fs, param_cache, oil, c));
            const Scalar f_gas = Opm::getValue(fs.moleFraction(gas, c)
                                               * FS::fugacityCoefficient(fs, param_cache, gas, c));
            BOOST_CHECK_CLOSE(f_oil, f_gas, 1.e-3); // percent
        }
    };

    check(makeWellboreFluidState<Scalar, FS>(pressure, z, condensate_temperature), "scalar flash");

    std::array<Evaluation, FS::numComponents> z_eval;
    for (int c = 0; c < FS::numComponents; ++c) {
        z_eval[c] = Evaluation(z[c]);
    }
    check(makeWellboreFluidState<Evaluation, FS>(Evaluation::createVariable(pressure, pIdx), z_eval,
                                                 condensate_temperature),
          "flash with derivatives");
}

BOOST_AUTO_TEST_CASE(DenseVapourKeepsItsRoot)
{
    // Near-pure CO2 just below its saturation pressure: the cubic has three
    // roots, the flash finds a stable vapour, and the compressibility factor of
    // that vapour is below 0.5. The wellbore keeps the vapour on its own root
    // instead of relabelling it liquid, which would take the liquid root at
    // about 2.7 times the density.
    registerFluidSystemComponents();
    constexpr Scalar pressure = 63.0e5;    // Pa
    constexpr Scalar near_critical = 297.65; // K
    const std::array<Scalar, numComponents> z{0.999, 0.001, 0.0};
    constexpr int oil = FluidSystem::oilPhaseIdx;
    constexpr int gas = FluidSystem::gasPhaseIdx;

    auto flashed = makeWellboreFluidState<Scalar>(pressure, z, near_critical);
    const bool single_phase = Opm::PTFlash<Scalar, FluidSystem>::flash_solve_scalar(
        flashed, Opm::PTFlashMethod::SsiNewton, 1.e-6);
    BOOST_REQUIRE(single_phase);
    BOOST_REQUIRE_EQUAL(flashed.L(), 0.0);

    FluidSystem::ParameterCache<Scalar> param_cache{/*eosRegionIdx=*/0};
    param_cache.updatePhase(flashed, oil);
    param_cache.updatePhase(flashed, gas);
    const Scalar RT = Opm::Constants<Scalar>::R * near_critical;
    const Scalar Z_L = param_cache.molarVolume(oil) * pressure / RT;
    const Scalar Z_V = param_cache.molarVolume(gas) * pressure / RT;
    const Scalar vapour_density = FluidSystem::density(flashed, param_cache, gas);
    const Scalar liquid_root_density = FluidSystem::density(flashed, param_cache, oil);
    BOOST_TEST_MESSAGE("Z_L = " << Z_L << ", Z_V = " << Z_V << ", vapour density = " << vapour_density
                       << ", liquid-root density = " << liquid_root_density);
    BOOST_REQUIRE_LT(Z_V, 0.5);
    BOOST_REQUIRE_LT(Z_L, Z_V);
    BOOST_REQUIRE_GT(liquid_root_density, 2. * vapour_density);

    const auto check = [&](const auto& fs, const std::string& path) {
        BOOST_TEST_MESSAGE(path << ": L = " << Opm::getValue(fs.L()));
        BOOST_CHECK_EQUAL(Opm::getValue(fs.L()), 0.0);
        BOOST_CHECK_EQUAL(Opm::getValue(fs.saturation(gas)), 1.0);
        const Scalar density = Opm::getValue(fs.density(oil) * fs.saturation(oil)
                                             + fs.density(gas) * fs.saturation(gas));
        BOOST_CHECK_CLOSE(density, vapour_density, 1.e-8); // percent
    };

    auto scalar_state = makeWellboreFluidState<Scalar>(pressure, z, near_critical);
    Opm::flashWellboreFluidState(scalar_state, flashMethod);
    check(scalar_state, "scalar flash");

    std::array<Evaluation, numComponents> z_eval;
    for (int c = 0; c < numComponents; ++c) {
        z_eval[c] = Evaluation(z[c]);
    }
    z_eval[0] = Evaluation::createVariable(z[0], z0Idx);
    z_eval[1] = Evaluation::createVariable(z[1], z1Idx);
    z_eval[2] = 1.0 - z_eval[0] - z_eval[1];
    auto eval_state = makeWellboreFluidState<Evaluation>(
        Evaluation::createVariable(pressure, pIdx), z_eval, near_critical);
    Opm::flashWellboreFluidState(eval_state, flashMethod);
    check(eval_state, "flash with derivatives");
}
