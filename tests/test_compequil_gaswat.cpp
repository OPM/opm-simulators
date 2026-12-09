/*
  Copyright 2026 NORCE Research AS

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
 * \brief Equilibration of gas-brine systems with the GASWAT option: the
 *        gas-water contact of EQUIL item 3, the aqueous zone below it in the
 *        liquid phase of the equation of state, and the connate brine of the
 *        gas above it.
 */
#include "config.h"

#define BOOST_TEST_MODULE CompositionalEquilGasWat
#include <boost/test/unit_test.hpp>

#include <opm/simulators/flow/equil/InitStateEquilComp.hpp>

#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/constraintsolvers/SaturationPressure.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Python/Python.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>

#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <dune/common/parallel/mpihelper.hh>

#include <array>
#include <cstddef>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

namespace {

using Scalar = double;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 3, false>;
using InitialStateComputer = Opm::EQUIL::Comp::InitialStateComputer<FluidSystem>;
using SatP = Opm::SaturationPressure<Scalar, FluidSystem>;
using CompVec = std::array<Scalar, 3>;

constexpr Scalar barsa = 1.0e5;
constexpr Scalar gravity = 9.80665;
constexpr Scalar temperature = 333.15;
constexpr unsigned aqueousIdx = FluidSystem::oilPhaseIdx;
constexpr unsigned gasIdx = FluidSystem::gasPhaseIdx;
enum Component : unsigned { C1, CO2, H2O };

// The gas-water contact lies on the face between cells 9 and 10.
constexpr Scalar contact = 2050.0;
constexpr std::size_t lastGasCell = 9;
constexpr std::size_t firstAqueousCell = 10;

// The connate water saturation of WSF.
constexpr Scalar connateSw = 0.2;

// The brine at the contact.
constexpr CompVec contactBrine {0.001, 0.010, 0.989};

// A 1x1x20 vertical column from 2000 m to 2100 m in 5 m cells, of methane,
// carbon dioxide and water with the GASWAT option.
std::string deckString(const std::string& equil,
                       const std::string& composition =
                           "COMPVD\n"
                           " 2050  0.001 0.010 0.989  1  0 /\n")
{
    return
        "RUNSPEC\n"
        "METRIC\n"
        "GASWAT\n"
        "TABDIMS\n/\n"
        "EQLDIMS\n/\n"
        "DIMENS\n1 1 20 /\n"
        "COMPS\n3 /\n"
        "START\n  1 'JAN' 2026  /\n"
        "GRID\n"
        "DX\n20*5 /\n"
        "DY\n20*100 /\n"
        "DZ\n20*5 /\n"
        "TOPS\n1*2000.0 /\n"
        "PORO\n20*0.3 /\n"
        "PERMX\n20*2000 /\n"
        "PERMY\n20*2000 /\n"
        "PERMZ\n20*2000 /\n"
        "PROPS\n"
        "CNAMES\nC1 CO2 H2O /\n"
        "TCRIT\n190.56 304.13 647.1 /\n"
        "PCRIT\n45.99 73.77 220.64 /\n"
        "VCRIT\n0.0986 0.0940 0.0559 /\n"
        "MW\n16.043 44.010 18.015 /\n"
        "ACF\n0.0115 0.2236 0.3449 /\n"
        "BIC\n0.1\n0.4850 0.1896 /\n"
        "SALINITY\n1.0 /\n"
        "ROCK\n68.9476 0 /\n"
        "WSF\n 0.2 0.0\n 1.0 1.0 /\n"
        "GSF\n 0.0 0.0 0.0\n 0.8 1.0 0.0 /\n"
        "RTEMP\n60\n/\n"
        "STCOND\n15.0 1.0 /\n"
        + composition +
        "SOLUTION\n"
        + equil +
        "END\n";
}

struct Fixture
{
    explicit Fixture(const std::string& deck_string)
        : deck(Opm::Parser{}.parseString(deck_string))
        , eclState(deck)
        , schedule(deck, eclState, std::make_shared<Opm::Python>())
    {
        FluidSystem::initFromState(eclState, schedule);
        for (std::size_t c = 0; c < depths.size(); ++c) {
            depths[c] = 2002.5 + 5.0 * static_cast<Scalar>(c);
        }
    }

    /// The initial state, with the connate water \p connate of every cell.
    InitialStateComputer compute(const Scalar connate = connateSw) const
    {
        const std::vector<Scalar> connateWater(depths.size(), connate);
        const std::vector<Scalar> maxWater(depths.size(), 1.0);
        return InitialStateComputer(eclState, {}, {depths.begin(), depths.end()},
                                    std::vector<int>(depths.size(), 0), {},
                                    Opm::Parallel::Communication{}, gravity, 100,
                                    connateWater, maxWater);
    }

    Opm::Deck deck;
    Opm::EclipseState eclState;
    Opm::Schedule schedule;
    std::array<Scalar, 20> depths{};
};

// The density of a phase of composition \p composition at pressure \p pressure.
Scalar density(const unsigned phaseIdx, const CompVec& composition, const Scalar pressure)
{
    Opm::CompositionalFluidState<Scalar, FluidSystem> fs;
    fs.setTemperature(temperature);
    fs.setPressure(aqueousIdx, pressure);
    fs.setPressure(gasIdx, pressure);
    for (unsigned c = 0; c < 3; ++c) {
        fs.setMoleFraction(phaseIdx, c, composition[c]);
    }
    FluidSystem::ParameterCache<Scalar> paramCache(/*eosRegionIdx=*/0);
    paramCache.updatePhase(fs, phaseIdx);
    return FluidSystem::density(fs, paramCache, phaseIdx);
}

// The saturation of the aqueous phase that the flash of the total
// composition \p z of a cell at pressure \p pressure gives.
Scalar flashedAqueousSaturation(const CompVec& z, const Scalar pressure)
{
    Opm::CompositionalFluidState<Scalar, FluidSystem> fs;
    fs.setTemperature(temperature);
    fs.setPressure(aqueousIdx, pressure);
    fs.setPressure(gasIdx, pressure);
    for (unsigned c = 0; c < 3; ++c) {
        fs.setMoleFraction(c, z[c]);
    }
    for (unsigned c = 0; c < 3; ++c) {
        fs.setKvalue(c, fs.wilsonK_(c));
    }
    fs.setLvalue(-1.0);
    using Flash = Opm::PTFlash<Scalar, FluidSystem>;
    BOOST_REQUIRE(!Flash::flash_solve_scalar(fs, Opm::PTFlashMethod::SsiNewton, 1.e-12));

    FluidSystem::ParameterCache<Scalar> paramCache(/*eosRegionIdx=*/0);
    paramCache.updatePhase(fs, aqueousIdx);
    paramCache.updatePhase(fs, gasIdx);
    const Scalar L = fs.L();
    const Scalar aqueousVolume = L * paramCache.correctedMolarVolume(aqueousIdx);
    const Scalar gasVolume = (1 - L) * paramCache.correctedMolarVolume(gasIdx);
    return aqueousVolume / (aqueousVolume + gasVolume);
}

CompVec totalComposition(const InitialStateComputer::FluidState& fs)
{
    return {fs.moleFraction(C1), fs.moleFraction(CO2), fs.moleFraction(H2O)};
}

} // namespace

BOOST_AUTO_TEST_CASE(Type3ContactAtTheBubblePointOfTheBrine)
{
    // The brine at the contact is given, and the pressure there is reset to
    // its bubble point; the gas above the contact is its incipient vapour.
    const Fixture fix(deckString("EQUIL\n 2050 100 2050 0 0 0 1* 1* 0 3 /\n"));
    const auto states = fix.compute().fluidStates();
    BOOST_REQUIRE_EQUAL(states.size(), std::size_t{20});

    Scalar psat{};
    CompVec vapour{};
    BOOST_REQUIRE(SatP::bubblePressure(contactBrine, temperature, 0, psat, vapour));

    // The aqueous and the gas columns meet at the contact on the bubble point,
    // each following the density of its own phase there.
    const Scalar pGas = states[lastGasCell].pressure(gasIdx);
    const Scalar pAqueous = states[firstAqueousCell].pressure(aqueousIdx);
    BOOST_CHECK_CLOSE((psat - pGas) / (gravity * 2.5), density(gasIdx, vapour, psat), 0.5);
    BOOST_CHECK_CLOSE((pAqueous - psat) / (gravity * 2.5),
                      density(aqueousIdx, contactBrine, psat), 0.5);

    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("cell " << c)
        {
            const auto& fs = states[c];
            if (c >= firstAqueousCell) {
                // Below the contact the cell holds the brine alone.
                BOOST_CHECK_EQUAL(fs.saturation(aqueousIdx), 1.0);
                BOOST_CHECK_EQUAL(fs.saturation(gasIdx), 0.0);
                const auto z = totalComposition(fs);
                for (unsigned comp = 0; comp < 3; ++comp) {
                    BOOST_CHECK_CLOSE(z[comp], contactBrine[comp], 1.e-8);
                }
            }
            else {
                // Above it the gas holds the connate brine, which the flash
                // splits off again.
                BOOST_CHECK_EQUAL(fs.saturation(aqueousIdx), connateSw);
                BOOST_CHECK_EQUAL(fs.saturation(gasIdx), 1.0 - connateSw);
                const auto z = totalComposition(fs);
                BOOST_CHECK_GT(z[H2O], vapour[H2O]);
                BOOST_CHECK_LT(z[H2O], contactBrine[H2O]);
                BOOST_CHECK_CLOSE(flashedAqueousSaturation(z, fs.pressure(gasIdx)),
                                  connateSw, 2.0);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(Type3KeepingTheDatumPressure)
{
    // With EQUIL item 11 = 1 the datum pressure at the contact is kept.
    const Fixture fix(deckString("EQUIL\n 2050 200 2050 0 0 0 1* 1* 0 3 1 /\n"));
    const auto states = fix.compute().fluidStates();
    BOOST_CHECK_LT(states[lastGasCell].pressure(gasIdx), 200.0 * barsa);
    BOOST_CHECK_GT(states[firstAqueousCell].pressure(aqueousIdx), 200.0 * barsa);
    BOOST_CHECK_LT(states[firstAqueousCell].pressure(aqueousIdx) - 200.0 * barsa,
                   0.01 * 200.0 * barsa);
}

BOOST_AUTO_TEST_CASE(Type3WithoutConnateWater)
{
    // Without connate water the gas above the contact is the incipient vapour.
    const Fixture fix(deckString("EQUIL\n 2050 100 2050 0 0 0 1* 1* 0 3 /\n"));
    const auto states = fix.compute(/*connate=*/0.0).fluidStates();

    Scalar psat{};
    CompVec vapour{};
    BOOST_REQUIRE(SatP::bubblePressure(contactBrine, temperature, 0, psat, vapour));
    for (std::size_t c = 0; c <= lastGasCell; ++c) {
        BOOST_TEST_CONTEXT("cell " << c)
        {
            BOOST_CHECK_EQUAL(states[c].saturation(gasIdx), 1.0);
            const auto z = totalComposition(states[c]);
            for (unsigned comp = 0; comp < 3; ++comp) {
                BOOST_CHECK_CLOSE(z[comp], vapour[comp], 1.e-6);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(Type1GasAboveBrine)
{
    // COMPVD gives gas above the contact and brine below it. The datum on the
    // contact anchors the aqueous column, and the gas column follows from the
    // contact. With EQUIL item 10 = 1 the rows give the total composition,
    // interpolated across the gap between the last gas and the first brine
    // row, so the columns follow the densities of the rows away from the
    // contact.
    const Fixture fix(deckString("EQUIL\n 2050 100 2050 0 0 0 1* 1* 0 1 /\n",
                                 "COMPVD\n"
                                 " 2000  0.80  0.19  0.010  0  0\n"
                                 " 2049  0.80  0.19  0.010  0  0\n"
                                 " 2051  0.001 0.010 0.989  1  0\n"
                                 " 2100  0.001 0.010 0.989  1  0 /\n"));
    const auto states = fix.compute().fluidStates();

    const CompVec gas {0.80, 0.19, 0.010};
    BOOST_CHECK_LT(states[lastGasCell].pressure(gasIdx), 100.0 * barsa);
    BOOST_CHECK_GT(states[firstAqueousCell].pressure(aqueousIdx), 100.0 * barsa);
    for (const auto& [above, phaseIdx, composition] :
             {std::tuple{std::size_t{3}, gasIdx, gas},
              std::tuple{std::size_t{15}, aqueousIdx, contactBrine}}) {
        BOOST_TEST_CONTEXT("cells " << above << " and " << above + 1)
        {
            const Scalar pAbove = states[above].pressure(phaseIdx);
            const Scalar pBelow = states[above + 1].pressure(phaseIdx);
            BOOST_CHECK_CLOSE((pBelow - pAbove) / (gravity * 5.0),
                              density(phaseIdx, composition, 0.5 * (pAbove + pBelow)), 0.5);
        }
    }

    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("cell " << c)
        {
            const auto z = totalComposition(states[c]);
            if (c >= firstAqueousCell) {
                BOOST_CHECK_EQUAL(states[c].saturation(aqueousIdx), 1.0);
                for (unsigned comp = 0; comp < 3; ++comp) {
                    BOOST_CHECK_CLOSE(z[comp], contactBrine[comp], 1.e-8);
                }
            }
            else {
                // The connate brine is that of the first liquid row.
                BOOST_CHECK_EQUAL(states[c].saturation(aqueousIdx), connateSw);
                BOOST_CHECK_GT(z[H2O], gas[H2O]);
                BOOST_CHECK_LT(z[H2O], contactBrine[H2O]);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(GasWaterContactComesFromItem3)
{
    // EQUIL items 5 and 6, the gas-oil contact and its capillary pressure,
    // are ignored with GASWAT: the gas zone ends at the contact of item 3.
    const Fixture fix(deckString("EQUIL\n 2050 100 2050 0 2020 5 1* 1* 0 3 /\n"));
    const auto states = fix.compute().fluidStates();
    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("cell " << c)
        {
            BOOST_CHECK_EQUAL(states[c].saturation(aqueousIdx),
                              (c >= firstAqueousCell) ? 1.0 : connateSw);
        }
    }
}

BOOST_AUTO_TEST_CASE(CapillaryPressureAtTheContactIsAnError)
{
    const Fixture fix(deckString("EQUIL\n 2050 100 2050 0.1 0 0 1* 1* 0 3 /\n"));
    BOOST_CHECK_EXCEPTION(fix.compute(), std::runtime_error,
                          [](const std::runtime_error& error) {
                              const std::string message = error.what();
                              return message.find("gas-water contact") != std::string::npos
                                  && message.find("EQUIL item 4") != std::string::npos;
                          });
}

BOOST_AUTO_TEST_CASE(VapourCompositionAtTheContactIsNotSupported)
{
    const Fixture fix(deckString("EQUIL\n 2050 100 2050 0 0 0 1* 1* 0 2 /\n"));
    BOOST_CHECK_EXCEPTION(fix.compute(), std::runtime_error,
                          [](const std::runtime_error& error) {
                              const std::string message = error.what();
                              return message.find("type 2") != std::string::npos;
                          });
}

BOOST_AUTO_TEST_CASE(ReportShowsTheAqueousPhaseAsWater)
{
    const Fixture fix(deckString("EQUIL\n 2050 100 2050 0 0 0 1* 1* 0 3 /\n"));
    const auto computer = fix.compute();
    using ReportRegion = InitialStateComputer::ReportRegion;
    const auto rows = computer.compositionVersusDepth(
        {ReportRegion{2000.0, 2100.0, connateSw, 1.0, 0}});
    BOOST_REQUIRE_EQUAL(rows.size(), std::size_t{1});
    BOOST_REQUIRE(!rows[0].empty());

    for (const auto& row : rows[0]) {
        BOOST_TEST_CONTEXT("depth " << row.depth)
        {
            // The aqueous phase is shown in the water columns, not as oil.
            BOOST_CHECK_EQUAL(row.poil, 0.0);
            BOOST_CHECK_EQUAL(row.deno, 0.0);
            BOOST_CHECK_EQUAL(row.soil, 0.0);
            BOOST_CHECK_GT(row.pwat, 0.0);
            BOOST_CHECK_GT(row.denw, row.deng);
            BOOST_CHECK_CLOSE(row.swat, (row.depth < contact) ? connateSw : 1.0, 1.e-10);
            BOOST_CHECK_CLOSE(row.swat + row.sgas, 1.0, 1.e-10);
            for (unsigned comp = 0; comp < 3; ++comp) {
                BOOST_CHECK_CLOSE(row.oil[comp], contactBrine[comp], 1.e-8);
            }
            // Above the contact, the total holds the connate brine.
            if (row.depth < contact) {
                BOOST_CHECK_GT(row.total[H2O], row.gas[H2O]);
                BOOST_CHECK_LT(row.total[H2O], contactBrine[H2O]);
            }
        }
    }
}

namespace {

struct MpiFixture
{
    MpiFixture()
    {
        int argc = boost::unit_test::framework::master_test_suite().argc;
        char** argv = boost::unit_test::framework::master_test_suite().argv;
        Dune::MPIHelper::instance(argc, argv);
    }
};

} // namespace

BOOST_GLOBAL_FIXTURE(MpiFixture);
