#include <config.h>

#include "TestTypeTag.hpp"

#include <opm/models/blackoil/blackoildiffusionmodule.hh>
#include <opm/models/blackoil/blackoildispersionmodule.hh>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>

#define BOOST_TEST_MODULE BlackOilDiffusion
#include <boost/test/unit_test.hpp>

namespace Opm::Properties {

template<class TypeTag>
struct EnableDisgasInWater<TypeTag, TTag::TestTypeTag>
{ static constexpr bool value = true; };

template<class TypeTag>
struct EnableVapwat<TypeTag, TTag::TestTypeTag>
{ static constexpr bool value = true; };

} // namespace Opm::Properties

namespace {

using TypeTag = Opm::Properties::TTag::TestTypeTag;
using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
using IntensiveQuantities = Opm::GetPropType<TypeTag, Opm::Properties::IntensiveQuantities>;
using Evaluation = Opm::GetPropType<TypeTag, Opm::Properties::Evaluation>;
using RateVector = Opm::GetPropType<TypeTag, Opm::Properties::RateVector>;
using Diffusion = Opm::BlackOilDiffusionModule<TypeTag, true>;
using Dispersion = Opm::BlackOilDispersionModule<TypeTag, true>;

constexpr double rhoOil = 800.0;
constexpr double rhoWater = 1000.0;
constexpr double rhoGas = 2.0;
constexpr double rhoOil2 = 850.0;
constexpr double rhoGas2 = 1.6;

struct Face
{
    IntensiveQuantities inside, outside;
    Diffusion::ExtensiveQuantities::EvaluationArray coefficients{};
    Dispersion::ExtensiveQuantities::ScalarArray velocity{};

    explicit Face(unsigned phase)
    {
        FluidSystem::initBegin(2);
        FluidSystem::setReferenceDensities(rhoOil, rhoWater, rhoGas, 0);
        FluidSystem::setReferenceDensities(rhoOil2, rhoWater, rhoGas2, 1);
        FluidSystem::initEnd();
        for (auto* cell : {&inside, &outside}) {
            auto& fs = cell->fluidState();
            fs.setPvtRegionIndex(0);
            for (unsigned p = 0; p < FluidSystem::numPhases; ++p) {
                fs.setSaturation(p, p == phase ? 1.0 : 0.0);
                fs.setInvB(p, 1.0);
            }
        }
        coefficients[phase].fill(1e-5);
        velocity[phase] = 1e-5;
    }
};

} // namespace

BOOST_AUTO_TEST_CASE(DissolvedGasInWater)
{
    Face face(FluidSystem::waterPhaseIdx);
    FluidSystem::setEnableDissolvedGasInWater(true);
    face.inside.fluidState().setRsw(Evaluation::createVariable(20.0, 0));

    // DIFFAWAT selects mass fractions. Match the diffusive and dispersive coefficients.
    const auto deck = Opm::Parser{}.parseString(
        "RUNSPEC\nWATER\nGAS\nDIMENS\n 1 1 1 /\nTABDIMS\n /\nGRID\nDX\n 1 /\nDY\n 1 /\nDZ\n 1 /\n"
        "TOPS\n 0 /\nPORO\n 0.2 /\nPROPS\nDIFFAWAT\n 0.864 0.864 /\nEND\n");
    Diffusion::initFromState(Opm::EclipseState{deck});
    RateVector diffusion(0.0), dispersion(0.0);
    Diffusion::addDiffusiveFlux(diffusion, face.inside, face.outside, 0.2, face.coefficients);
    Dispersion::addDispersiveFlux(dispersion, face.inside, face.outside, 0.2, face.velocity);

    const double ratio = rhoWater / rhoGas;
    const double waterFlux = -0.2 * 1e-5 * 20.0 / (ratio + 10.0);
    const double derivative = -0.2 * 1e-5 * ratio / ((ratio + 10.0) * (ratio + 10.0));
    for (const auto& flux : {diffusion, dispersion}) {
        const auto& water = flux[FluidSystem::waterCompIdx];
        const auto& gas = flux[FluidSystem::gasCompIdx];
        BOOST_CHECK_CLOSE(water.value(), waterFlux, 1e-9);
        BOOST_CHECK_CLOSE(gas.value() * rhoGas, -waterFlux * rhoWater, 1e-9);
        BOOST_CHECK_CLOSE(water.derivative(0), derivative, 1e-9);
        BOOST_CHECK_CLOSE(gas.derivative(0), -ratio * derivative, 1e-9);
    }
}

BOOST_AUTO_TEST_CASE(DissolvedGasInOil)
{
    Face face(FluidSystem::oilPhaseIdx);
    FluidSystem::setEnableDissolvedGas(true);
    face.outside.fluidState().setRs(40.0);
    // Gas is present but carries no vaporized liquid. Only the oil phase contributes.
    for (auto* cell : {&face.inside, &face.outside}) {
        cell->fluidState().setSaturation(FluidSystem::oilPhaseIdx, 0.5);
        cell->fluidState().setSaturation(FluidSystem::gasPhaseIdx, 0.5);
    }
    face.coefficients[FluidSystem::gasPhaseIdx].fill(1e-5);
    face.coefficients[FluidSystem::oilPhaseIdx][FluidSystem::gasCompIdx] = 2e-5;
    Diffusion::initFromState(Opm::EclipseState{});
    RateVector diffusion(0.0), dispersion(0.0);
    Diffusion::addDiffusiveFlux(diffusion, face.inside, face.outside, 0.2, face.coefficients);
    Dispersion::addDispersiveFlux(dispersion, face.inside, face.outside, 0.2, face.velocity);

    // Default diffusion uses mole fractions, while dispersion always uses mass fractions.
    const double gasMolarDensity = rhoGas / FluidSystem::molarMass(FluidSystem::gasCompIdx, 0);
    const double oilMolarDensity = rhoOil / FluidSystem::molarMass(FluidSystem::oilCompIdx, 0);
    const double oilDiff = 0.5 * 0.2 * 1e-5 * 40.0 / (oilMolarDensity / gasMolarDensity + 20.0);
    const double oilDisp = 0.2 * 1e-5 * 40.0 / (rhoOil / rhoGas + 20.0);
    BOOST_CHECK_CLOSE(diffusion[FluidSystem::oilCompIdx].value(), oilDiff, 1e-9);
    BOOST_CHECK_CLOSE(diffusion[FluidSystem::gasCompIdx].value() * gasMolarDensity,
                      -2.0 * oilDiff * oilMolarDensity, 1e-9);
    BOOST_CHECK_CLOSE(dispersion[FluidSystem::oilCompIdx].value(), oilDisp, 1e-9);
    BOOST_CHECK_CLOSE(dispersion[FluidSystem::gasCompIdx].value() * rhoGas,
                      -oilDisp * rhoOil, 1e-9);
}

BOOST_AUTO_TEST_CASE(FluxAcrossPvtRegions)
{
    Face face(FluidSystem::oilPhaseIdx);
    FluidSystem::setEnableDissolvedGas(true);
    Diffusion::initFromState(Opm::EclipseState{});
    // The inside has the higher gas fraction even though its Rs is lower.
    face.inside.fluidState().setRs(50.0);
    face.outside.fluidState().setPvtRegionIndex(1);
    face.outside.fluidState().setRs(60.0);

    // TPFA assembles each cell separately, with that cell on the inside of the face.
    RateVector diffIn(0.0), diffEx(0.0), dispIn(0.0), dispEx(0.0);
    Diffusion::addDiffusiveFlux(diffIn, face.inside, face.outside, 0.2, face.coefficients);
    Diffusion::addDiffusiveFlux(diffEx, face.outside, face.inside, 0.2, face.coefficients);
    Dispersion::addDispersiveFlux(dispIn, face.inside, face.outside, 0.2, face.velocity);
    Dispersion::addDispersiveFlux(dispEx, face.outside, face.inside, 0.2, face.velocity);

    constexpr auto oil = FluidSystem::oilCompIdx;
    constexpr auto gas = FluidSystem::gasCompIdx;
    for (const auto comp : {oil, gas}) {
        BOOST_CHECK_CLOSE(diffIn[comp].value(), -diffEx[comp].value(), 1e-9);
        BOOST_CHECK_CLOSE(dispIn[comp].value(), -dispEx[comp].value(), 1e-9);
    }

    // Equal coefficients balance moles for diffusion and mass for dispersion.
    const double oilMoles = rhoOil / FluidSystem::molarMass(oil, 0)
                          + rhoOil2 / FluidSystem::molarMass(oil, 1);
    const double gasMoles = rhoGas / FluidSystem::molarMass(gas, 0)
                          + rhoGas2 / FluidSystem::molarMass(gas, 1);
    BOOST_CHECK_GT(diffIn[gas].value(), 0.0);
    BOOST_CHECK_GT(dispIn[gas].value(), 0.0);
    BOOST_CHECK_CLOSE(diffIn[oil].value() * oilMoles, -diffIn[gas].value() * gasMoles, 1e-9);
    BOOST_CHECK_CLOSE(dispIn[oil].value() * (rhoOil + rhoOil2),
                      -dispIn[gas].value() * (rhoGas + rhoGas2), 1e-9);
}

BOOST_AUTO_TEST_CASE(VaporizedLiquid)
{
    Diffusion::initFromState(Opm::EclipseState{});
    for (const auto liquid : {FluidSystem::oilCompIdx, FluidSystem::waterCompIdx}) {
        Face face(FluidSystem::gasPhaseIdx);
        if (liquid == FluidSystem::oilCompIdx) {
            FluidSystem::setEnableVaporizedOil(true);
            face.inside.fluidState().setRv(0.01);
        }
        else {
            FluidSystem::setEnableVaporizedWater(true);
            face.inside.fluidState().setRvw(0.01);
        }
        RateVector flux(0.0);
        Diffusion::addDiffusiveFlux(flux, face.inside, face.outside, 0.2, face.coefficients);

        // The gas is now the solvent, so the reference density ratio is reversed.
        const double rho = liquid == FluidSystem::oilCompIdx ? rhoOil : rhoWater;
        const double gasMolarDensity = rhoGas / FluidSystem::molarMass(FluidSystem::gasCompIdx, 0);
        const double liquidMolarDensity = rho / FluidSystem::molarMass(liquid, 0);
        const double gasFlux = -0.2 * 1e-5 * 0.01 / (gasMolarDensity / liquidMolarDensity + 0.005);
        BOOST_CHECK_CLOSE(flux[FluidSystem::gasCompIdx].value(), gasFlux, 1e-9);
        BOOST_CHECK_CLOSE(flux[liquid].value() * liquidMolarDensity,
                          -gasFlux * gasMolarDensity, 1e-9);
    }
}

BOOST_AUTO_TEST_CASE(EqualFractionsAcrossPvtRegions)
{
    constexpr auto oil = FluidSystem::oilPhaseIdx;
    constexpr auto gas = FluidSystem::gasCompIdx;
    Face face(oil);
    FluidSystem::setEnableDissolvedGas(true);
    Diffusion::initFromState(Opm::EclipseState{});
    auto& in = face.inside.fluidState();
    auto& ex = face.outside.fluidState();
    ex.setPvtRegionIndex(1);

    // Rs / (rho_o / rho_g) is 0.1 in both cells.
    in.setRs(Evaluation::createVariable(40.0, 0));
    ex.setRs(53.125);
    BOOST_CHECK_CLOSE(in.massFraction(oil, gas).value(), ex.massFraction(oil, gas).value(), 1e-9);
    BOOST_CHECK_CLOSE(in.moleFraction(oil, gas).value(), ex.moleFraction(oil, gas).value(), 1e-9);

    RateVector diff(0.0), disp(0.0);
    Diffusion::addDiffusiveFlux(diff, face.inside, face.outside, 0.2, face.coefficients);
    Dispersion::addDispersiveFlux(disp, face.inside, face.outside, 0.2, face.velocity);
    for (const auto comp : {FluidSystem::oilCompIdx, gas}) {
        BOOST_CHECK_SMALL(diff[comp].value(), 1e-15);
        BOOST_CHECK_SMALL(disp[comp].value(), 1e-15);
    }

    // At equilibrium the flux vanishes, but its derivative with respect to Rs does not.
    constexpr auto oilComp = FluidSystem::oilCompIdx;
    const double massRatio = rhoOil / rhoGas;
    const double moleRatio = massRatio * FluidSystem::molarMass(gas, 0)
                           / FluidSystem::molarMass(oilComp, 0);
    BOOST_CHECK_CLOSE(diff[oilComp].derivative(0), -0.2e-5 / (moleRatio + 40.0), 1e-9);
    BOOST_CHECK_CLOSE(disp[oilComp].derivative(0), -0.2e-5 / (massRatio + 40.0), 1e-9);
}
