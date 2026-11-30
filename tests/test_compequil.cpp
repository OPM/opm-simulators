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

#include "config.h"

#define BOOST_TEST_MODULE CompositionalEquil
#include <boost/test/unit_test.hpp>

#include <opm/simulators/flow/equil/InitStateEquilComp.hpp>

#include <opm/common/OpmLog/OpmLog.hpp>
#include <opm/common/OpmLog/StreamLog.hpp>

#include <opm/material/common/MathToolbox.hpp>

#include <opm/material/constraintsolvers/PTFlash.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/constraintsolvers/SaturationPressure.hpp>
#include <opm/material/fluidmatrixinteractions/EclMaterialLawManager.hpp>
#include <opm/material/fluidmatrixinteractions/MaterialTraits.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/EclipseState/Grid/FieldPropsManager.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Python/Python.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>

#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <dune/common/parallel/mpihelper.hh>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iterator>
#include <memory>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

namespace {

using Scalar = double;
using FluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 3, false>;
// The water zone is only reachable when the water phase is compiled in.
using WaterFluidSystem = Opm::GenericOilGasWaterFluidSystem<Scalar, 3, true>;
using InitialStateComputer = Opm::EQUIL::Comp::InitialStateComputer<FluidSystem>;
using SatP = Opm::SaturationPressure<Scalar, FluidSystem>;
using CompVec = std::array<Scalar, 3>;

constexpr Scalar barsa = 1.0e5;
constexpr Scalar gravity = 9.80665;

// The records of the single reservoir EOS region of deckString().
const std::string eosRecords =
    "EOS\nPR /\n"
    "BIC\n0\n0\n0\n/\n"
    "ACF\n0.22394\n0.01142\n0.4884\n/\n"
    "PCRIT\n73.773\n45.992\n21.03\n/\n"
    "TCRIT\n304.128\n190.564\n617.7\n/\n"
    "MW\n44.00\n16.04\n142.28\n/\n"
    "VCRIT\n0.09412\n0.09863\n0.60980\n/\n";

// Two reservoir EOS regions: the first repeats eosRecords, the second uses SRK
// and a higher critical temperature of decane.
const std::string twoEosRegions =
    "EOS\nPR /\nSRK /\n"
    "BIC\n0 0 0 /\n0 0 0 /\n"
    "ACF\n0.22394 0.01142 0.4884 /\n0.22394 0.01142 0.4884 /\n"
    "PCRIT\n73.773 45.992 21.03 /\n73.773 45.992 21.03 /\n"
    "TCRIT\n304.128 190.564 617.7 /\n304.128 190.564 640.0 /\n"
    "MW\n44.00 16.04 142.28 /\n44.00 16.04 142.28 /\n"
    "VCRIT\n0.09412 0.09863 0.60980 /\n0.09412 0.09863 0.60980 /\n";

// The second EOS region of twoEosRegions on its own.
const std::string secondEosRegion =
    "EOS\nSRK /\n"
    "BIC\n0 0 0 /\n"
    "ACF\n0.22394 0.01142 0.4884 /\n"
    "PCRIT\n73.773 45.992 21.03 /\n"
    "TCRIT\n304.128 190.564 640.0 /\n"
    "MW\n44.00 16.04 142.28 /\n"
    "VCRIT\n0.09412 0.09863 0.60980 /\n";

// A 1x1x20 vertical column from 2000 m to 2100 m in 5 m cells, filled with a
// CO2/methane/decane mixture that grades from methane-rich at the top to
// decane-rich at the bottom. This is the geometry used by the numeric
// expectations below.
std::string deckString(const std::string& equil,
                       const std::string& runspecExtra = "EQLDIMS\n/\n",
                       const std::string& regions = "",
                       const std::string& zmfvd =
                           "ZMFVD\n"
                           " 2000   0 0.7 0.3\n"
                           " 2100   0 0.3 0.7  /\n",
                       const std::string& rtemp = "RTEMP\n100\n/\n",
                       const std::string& phases = "OIL\nGAS\n",
                       const std::string& propsExtra = "")
{
    return
        "RUNSPEC\n"
        "METRIC\n"
        "TABDIMS\n/\n"
        + phases +
        "DIMENS\n1 1 20 /\n"
        "COMPS\n3 /\n"
        "START\n  1 'JAN' 2016  /\n"
        + runspecExtra +
        "GRID\n"
        "DX\n20*5 /\n"
        "DY\n20*100 /\n"
        "DZ\n20*5 /\n"
        "BOX\n1 1 1 1 1 1 /\n"
        "TOPS\n1*2000.0 /\n"
        "ENDBOX\n"
        "PORO\n20*0.3 /\n"
        "PERMX\n20*2000 /\n"
        "PERMY\n20*2000 /\n"
        "PERMZ\n20*2000 /\n"
        "PROPS\n"
        "CNAMES\nCO2\nMETHANE\nDECANE\n/\n"
        "ROCK\n68.9476 0 /\n"
        + zmfvd
        + rtemp
        + eosRecords +
        "STCOND\n15.0 1.0 /\n"
        + propsExtra
        + regions +
        "SOLUTION\n"
        + equil +
        "END\n";
}

template <class FS>
struct BasicEquilFixture
{
    using Computer = Opm::EQUIL::Comp::InitialStateComputer<FS>;

    explicit BasicEquilFixture(const std::string& deck_string)
        : deck(Opm::Parser{}.parseString(deck_string))
        , eclState(deck)
        , schedule(deck, eclState, std::make_shared<Opm::Python>())
    {
        FS::initFromState(eclState, schedule);
        for (std::size_t c = 0; c < depths.size(); ++c) {
            depths[c] = 2002.5 + 5.0 * static_cast<Scalar>(c);
        }
    }

    /// \param connateWater, maxWater  Per-cell water saturation endpoints, as
    ///        the simulator reads them from the scaled saturation functions.
    /// \param pvtnum  Zero-based PVT region of each cell, empty for one region.
    /// \param eosnum  Zero-based EOS region of each cell, empty for one region.
    /// \param swatinit, scaleSwatinit  Per-cell SWATINIT water and the
    ///        capillary pressure scaling that holds it.
    /// \param waterOilPc  Water-oil capillary pressure of each cell.
    Computer compute(const std::vector<int>& eqlnum,
                     const std::vector<Scalar>& connateWater = {},
                     const std::vector<Scalar>& maxWater = {},
                     const std::vector<int>& pvtnum = {},
                     const std::vector<int>& eosnum = {},
                     const std::vector<Scalar>& swatinit = {},
                     typename Computer::SwatinitScaling scaleSwatinit = {},
                     const int numSamplePoints = 100,
                     typename Computer::WaterOilCapillaryPressure waterOilPc = {}) const
    {
        return Computer(eclState,
                        eosnum,
                        {depths.begin(), depths.end()},
                        eqlnum,
                        pvtnum,
                        Opm::Parallel::Communication{},
                        gravity,
                        numSamplePoints,
                        connateWater,
                        maxWater,
                        swatinit,
                        std::move(scaleSwatinit),
                        std::move(waterOilPc));
    }

    Opm::Deck deck;
    Opm::EclipseState eclState;
    Opm::Schedule schedule;
    std::array<Scalar, 20> depths{};
};

using EquilFixture = BasicEquilFixture<FluidSystem>;
using WaterEquilFixture = BasicEquilFixture<WaterFluidSystem>;

struct WarningCapture
{
    WarningCapture()
    {
        Opm::OpmLog::addBackend("COMPEQUIL_WATER_PVT_TEST",
            std::make_shared<Opm::StreamLog>(messages, Opm::Log::MessageType::Warning));
    }

    ~WarningCapture()
    {
        Opm::OpmLog::removeBackend("COMPEQUIL_WATER_PVT_TEST");
    }

    std::ostringstream messages;
};

/// A deck from deckString() with other EOS records for \p numEosRegions regions.
std::string withEosRecords(std::string deck,
                           const std::string& records,
                           const std::size_t numEosRegions)
{
    const std::array replacements{
        std::pair{eosRecords, records},
        std::pair{std::string{"TABDIMS\n/\n"},
                  "TABDIMS\n8* " + std::to_string(numEosRegions) + " /\n"},
    };
    for (const auto& [from, to] : replacements) {
        const auto pos = deck.find(from);
        BOOST_REQUIRE(pos != std::string::npos);
        deck.replace(pos, from.size(), to);
    }
    return deck;
}

// The mixture composition the ZMFVD table prescribes at a depth.
CompVec tableComposition(const Scalar depth)
{
    const Scalar t = (depth - 2000.0) / 100.0;
    return {0.0, 0.7 - 0.4 * t, 0.3 + 0.4 * t};
}

// The density a pressure difference between two neighbouring cells implies
// through the hydrostatic relation dp = rho g dz.
Scalar impliedDensity(const Scalar pAbove, const Scalar pBelow)
{
    return (pBelow - pAbove) / (gravity * 5.0);
}

// The connate water saturation of the saturation function below, i.e. the
// water the hydrocarbon column retains above the water-oil contact.
constexpr Scalar connateSw = 0.01;

// The three-phase counterpart of deckString().
std::string waterDeckString(const std::string& equil,
                            const std::string& composition =
                                "ZMFVD\n"
                                " 2000   0 0.7 0.3\n"
                                " 2100   0 0.3 0.7  /\n")
{
    return deckString(equil, "EQLDIMS\n/\n", "", composition,
                      "RTEMP\n100\n/\n",
                      "OIL\nGAS\nWATER\n",
                      "SWFN\n 0.01 0.0 0.0\n 1.00 1.0 0.0 /\n"
                      "SGFN\n 0.00 0.0 0.0\n 0.99 1.0 0.0 /\n"
                      "SOF3\n 0.00 0.0 0.0\n 0.99 1.0 1.0 /\n");
}

// A deck from deckString() declaring two PVT regions, both with its rock.
std::string withTwoPvtRegions(std::string deck)
{
    for (const auto& [from, to] : {std::pair{std::string{"TABDIMS\n/\n"},
                                             std::string{"TABDIMS\n1* 2 /\n"}},
                                   std::pair{std::string{"ROCK\n68.9476 0 /\n"},
                                             std::string{"ROCK\n68.9476 0 /\n68.9476 0 /\n"}}}) {
        const auto pos = deck.find(from);
        BOOST_REQUIRE(pos != std::string::npos);
        deck.replace(pos, from.size(), to);
    }
    return deck;
}

// A water zone at the base of each block of ten cells.
constexpr auto twoBlockEquil = "EQUIL\n"
                               " 2010 150 2035 0 2000 0 /\n"
                               " 2060 155 2085 0 2050 0 /\n";

// The fresh water of PVT region 1 and the brine of PVT region 2.
constexpr auto freshWaterAndBrine = "PVTW\n"
                                    " 75.0 1.03 4.0E-5 0.3 0.0 /\n"
                                    " 75.0 1.01 2.5E-5 0.9 0.0 /\n"
                                    "DENSITY\n"
                                    " 800.0 1000.0 1.0 /\n"
                                    " 800.0 1150.0 1.0 /\n";

// Two equilibration regions and two PVT regions over the column. The arguments
// give the EQLNUM and PVTNUM records, the two EQUIL records, and the PVTW and
// DENSITY of the two PVT regions.
std::string twoWaterRegionsDeck(const std::string& eqlnum, const std::string& pvtnum,
                                const std::string& equil = twoBlockEquil,
                                const std::string& water = freshWaterAndBrine)
{
    return withTwoPvtRegions(deckString(equil,
                           "EQLDIMS\n2 /\n",
                           "REGIONS\n"
                           "EQLNUM\n" + eqlnum + " /\n"
                           "PVTNUM\n" + pvtnum + " /\n",
                           "ZMFVD\n"
                           " 2000   0 0.7 0.3\n"
                           " 2100   0 0.3 0.7  /\n"
                           " 2000   0 0.7 0.3\n"
                           " 2100   0 0.3 0.7  /\n",
                           "RTEMP\n100\n/\n",
                           "OIL\nGAS\nWATER\n",
                           "SWFN\n 0.01 0.0 0.0\n 1.00 1.0 0.0 /\n"
                           "SGFN\n 0.00 0.0 0.0\n 0.99 1.0 0.0 /\n"
                           "SOF3\n 0.00 0.0 0.0\n 0.99 1.0 1.0 /\n"
                           + water));
}

// The water density of a PVT region above at a pressure in bar.
Scalar waterDensity(const Scalar surfaceDensity, const Scalar bw, const Scalar cw,
                    const Scalar pressure)
{
    const Scalar x = cw * (pressure - 75.0);
    return surfaceDensity * (1.0 + x + 0.5 * x * x) / bw;
}

// The depths of the cells whose bubble or dew point exceeds their pressure, so
// that the flash splits them. The pressures here lie well above any lower dew
// point.
template <class FS>
std::vector<Scalar> supersaturatedDepths(const BasicEquilFixture<FS>& fix,
                                         const typename BasicEquilFixture<FS>::Computer& computer)
{
    using Saturation = Opm::SaturationPressure<Scalar, FS>;
    constexpr unsigned eosRegionIdx = 0;
    std::vector<Scalar> depths;
    for (std::size_t c = 0; c < computer.fluidStates().size(); ++c) {
        const auto& fs = computer.fluidStates()[c];
        const CompVec z{fs.moleFraction(0), fs.moleFraction(1), fs.moleFraction(2)};
        const Scalar pressure = computer.referencePressures()[c];
        Scalar saturation{};
        CompVec incipient{};
        if ((Saturation::bubblePressure(z, fs.temperature(0), eosRegionIdx, saturation, incipient)
             && (saturation > pressure))
            || (Saturation::dewPressure(z, fs.temperature(0), eosRegionIdx, saturation, incipient)
                && (saturation > pressure))) {
            depths.push_back(fix.depths[c]);
        }
    }
    return depths;
}

// Flash the cells marked for the two-phase check at their initial state, as
// the model's first flash does with its default settings, and report those
// that split.
template <class FS>
void reportFlashedCells(const BasicEquilFixture<FS>& fix,
                        const typename BasicEquilFixture<FS>::Computer& computer)
{
    const auto liquidFraction = [&computer](const std::size_t c) {
        const auto& initial = computer.fluidStates()[c];
        Opm::CompositionalFluidState<Scalar, FS> fs;
        fs.setTemperature(initial.temperature(0));
        fs.setPressure(FS::oilPhaseIdx, computer.referencePressures()[c]);
        fs.setPressure(FS::gasPhaseIdx, computer.referencePressures()[c]);
        // The model raises every component to at least 1e-8 before its flash.
        CompVec z{};
        Scalar sum = 0.0;
        for (int comp = 0; comp < 3; ++comp) {
            z[comp] = std::max(initial.moleFraction(comp), Scalar{1.0e-8});
            sum += z[comp];
        }
        for (int comp = 0; comp < 3; ++comp) {
            fs.setMoleFraction(comp, z[comp] / sum);
            fs.setKvalue(comp, fs.wilsonK_(comp, /*eosRegionIdx=*/0));
        }
        fs.setLvalue(-1.0);
        Opm::PTFlash<Scalar, FS>::flash_solve_scalar(fs, Opm::PTFlashMethod::SsiNewton,
                                                     1.0e-8, /*eosRegionIdx=*/0);
        return fs.L();
    };
    const std::vector<Scalar> depths(fix.depths.begin(), fix.depths.end());
    Opm::EQUIL::Comp::reportTwoPhaseCells(computer.twoPhaseCheckRegions(),
                                          depths,
                                          liquidFraction,
                                          fix.eclState.getInitConfig().getEquil().size(),
                                          Opm::Parallel::Communication{});
}

// The least and most share of the smaller phase, in percent, that a two-phase
// warning gives as "holding <least>% to <most>% of the hydrocarbon moles".
std::pair<Scalar, Scalar> reportedShares(const std::string& messages)
{
    constexpr std::string_view holding = "holding ";
    constexpr std::string_view to = "% to ";
    constexpr std::string_view moles = "% of the hydrocarbon moles";
    const auto start = messages.find(holding);
    BOOST_REQUIRE(start != std::string::npos);
    const char* const first = messages.c_str() + start + holding.size();
    char* stop = nullptr;
    const Scalar least = std::strtod(first, &stop);
    BOOST_REQUIRE(stop != first);
    BOOST_REQUIRE(std::string_view(stop).starts_with(to));
    const char* const second = stop + to.size();
    const Scalar most = std::strtod(second, &stop);
    BOOST_REQUIRE(stop != second);
    BOOST_CHECK(std::string_view(stop).starts_with(moles));
    return {least, most};
}

// The connate water of the saturation functions below.
constexpr Scalar swatinitConnateSw = 0.1;

// A three-phase deck with the SWATINIT values \p swatinit, or without SWATINIT
// when that is empty. Its water-oil capillary pressure falls from 2 bar at the
// connate water to zero at full water saturation, or is zero throughout
// without \p capillaryPressure. \p ppcwmax is an optional PPCWMAX keyword.
std::string swatinitDeckString(const std::string& equil,
                               const std::string& swatinit,
                               const bool capillaryPressure = true,
                               const std::string& ppcwmax = "")
{
    return deckString(equil, "EQLDIMS\n/\n", "",
                      "ZMFVD\n"
                      " 2000   0 0.7 0.3\n"
                      " 2100   0 0.3 0.7  /\n",
                      "RTEMP\n100\n/\n",
                      "OIL\nGAS\nWATER\n",
                      (capillaryPressure ? "SWFN\n 0.1 0.0 2.0\n 0.5 0.2 0.5\n 1.0 1.0 0.0 /\n"
                                         : "SWFN\n 0.1 0.0 0.0\n 0.5 0.2 0.0\n 1.0 1.0 0.0 /\n")
                      + std::string{"SGFN\n 0.0 0.0 0.0\n 0.9 1.0 0.0 /\n"
                                    "SOF3\n 0.0 0.0 0.0\n 0.9 1.0 1.0 /\n"}
                      + ppcwmax
                      + (swatinit.empty() ? std::string{} : "SWATINIT\n" + swatinit + " /\n"));
}

using MaterialTraits = Opm::ThreePhaseMaterialTraits<Scalar,
                                                     WaterFluidSystem::waterPhaseIdx,
                                                     WaterFluidSystem::oilPhaseIdx,
                                                     WaterFluidSystem::gasPhaseIdx,
                                                     /*enableHysteresis=*/true,
                                                     /*enableEndPointScaling=*/true>;
using MaterialLawManager = Opm::EclMaterialLaw::Manager<MaterialTraits>;

// Sets up the saturation functions of the cells as the simulator does.
void initMaterialLaw(MaterialLawManager& manager,
                     const Opm::EclipseState& eclState,
                     const std::size_t numCells)
{
    manager.initFromState(eclState);
    manager.initParamsForElements(
        eclState, numCells,
        [](const Opm::FieldPropsManager& fieldProps,
           const std::string& keyword,
           const bool needsTranslation)
        {
            auto values = fieldProps.get_int(keyword);
            for (auto& value : values) {
                value -= static_cast<int>(needsTranslation);
            }
            return values;
        },
        [](const unsigned cell) { return cell; });
}

// The capillary pressure scaling the simulator hands to the equilibration.
WaterEquilFixture::Computer::SwatinitScaling swatinitScaling(MaterialLawManager& manager)
{
    return Opm::EQUIL::Comp::swatinitScaling<WaterFluidSystem>(manager);
}

// The water-oil capillary pressure of a cell at water saturation \p sw.
Scalar waterOilPc(const MaterialLawManager& manager, const unsigned cell, const Scalar sw)
{
    WaterEquilFixture::Computer::FluidState fs;
    fs.setSaturation(WaterFluidSystem::waterPhaseIdx, sw);
    fs.setSaturation(WaterFluidSystem::oilPhaseIdx, 1.0 - sw);
    fs.setSaturation(WaterFluidSystem::gasPhaseIdx, 0.0);
    std::array<Scalar, WaterFluidSystem::numPhases> pc{};
    MaterialLawManager::MaterialLaw::capillaryPressures(pc, manager.materialLawParams(cell), fs);
    return pc[WaterFluidSystem::oilPhaseIdx] - pc[WaterFluidSystem::waterPhaseIdx];
}

// Checks that the water of a cell above the contact is where its capillary
// pressure curve meets the hydrocarbon pressure less the water pressure, or the
// connate water where the curve stays below that difference.
void checkWaterOnCurve(const MaterialLawManager& manager,
                       const unsigned cell,
                       const WaterEquilFixture::Computer::FluidState& fs)
{
    const Scalar sw = fs.saturation(WaterFluidSystem::waterPhaseIdx);
    const Scalar pcow = fs.pressure(WaterFluidSystem::oilPhaseIdx)
                      - fs.pressure(WaterFluidSystem::waterPhaseIdx);
    const Scalar connate = manager.oilWaterScaledEpsInfoDrainage(cell).Swl;
    if (waterOilPc(manager, cell, connate) <= pcow) {
        BOOST_CHECK_CLOSE(sw, connate, 1e-10);
    }
    else {
        BOOST_CHECK_GT(sw, connate);
        BOOST_CHECK_CLOSE(waterOilPc(manager, cell, sw), pcow, 1e-6);
    }
}

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(Type1LiquidRootPressureIntegration)
{
    // Type 1 takes ZMFVD as the total composition. Since the datum lies below
    // the gas-oil contact, the initializer uses the liquid EOS root to integrate
    // pressure from the datum and marks oil as the nominal phase. The downstream
    // flash may still split the mixture into oil and gas.
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2000 0 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();
    BOOST_REQUIRE_EQUAL(states.size(), std::size_t{20});

    for (std::size_t c = 0; c < states.size(); ++c) {
        const auto& fs = states[c];
        BOOST_CHECK_CLOSE(fs.saturation(FluidSystem::oilPhaseIdx), 1.0, 1e-10);
        BOOST_CHECK_SMALL(fs.saturation(FluidSystem::gasPhaseIdx), 1e-10);
        BOOST_CHECK_CLOSE(fs.temperature(FluidSystem::oilPhaseIdx), 373.15, 1e-10);

        // The total composition is the ZMFVD interpolant at the cell centre.
        const CompVec z = tableComposition(fix.depths[c]);
        for (int comp = 0; comp < 3; ++comp) {
            BOOST_CHECK_SMALL(std::abs(Opm::getValue(fs.moleFraction(comp)) - z[comp]),
                              1e-10);
        }
    }

    // The pressure increases with depth at a liquid-like gradient.
    for (std::size_t c = 0; c + 1 < states.size(); ++c) {
        const Scalar rho =
            impliedDensity(Opm::getValue(states[c].pressure(FluidSystem::oilPhaseIdx)),
                           Opm::getValue(states[c + 1].pressure(FluidSystem::oilPhaseIdx)));
        BOOST_CHECK_GT(rho, 400.0);
        BOOST_CHECK_LT(rho, 800.0);
    }

    // The expected pressures are 149.666 barsa in the top cell and
    // 154.694 barsa in the bottom one.
    BOOST_CHECK_SMALL(std::abs(Opm::getValue(states.front().pressure(FluidSystem::oilPhaseIdx))
                               - 149.666 * barsa), 0.05 * barsa);
    BOOST_CHECK_SMALL(std::abs(Opm::getValue(states.back().pressure(FluidSystem::oilPhaseIdx))
                               - 154.694 * barsa), 0.05 * barsa);
}

BOOST_AUTO_TEST_CASE(Type1VapourRootPressureIntegration)
{
    // The contact is below the whole column, so type 1 must use the vapour
    // root. At 10 bar and 100 C this mixture has distinct gas and liquid roots
    // with densities around 40 and 494 kg/m^3, respectively. The pressure
    // gradient therefore detects an incorrect choice of EOS root.
    const EquilFixture fix(deckString("EQUIL\n 2012.5 10 2300 0 2200 0 /\n",
                                      "EQLDIMS\n/\n", "",
                                      "ZMFVD\n 2000 0 0.5 0.5 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();
    BOOST_REQUIRE_EQUAL(states.size(), std::size_t{20});

    // The datum coincides with the third cell centre.
    BOOST_CHECK_CLOSE(states[2].pressure(FluidSystem::gasPhaseIdx), 10.0 * barsa, 1e-10);

    const CompVec z{0.0, 0.5, 0.5};
    for (const auto& fs : states) {
        BOOST_CHECK_CLOSE(fs.temperature(FluidSystem::gasPhaseIdx), 373.15, 1e-10);
        for (int comp = 0; comp < 3; ++comp) {
            BOOST_CHECK_SMALL(fs.moleFraction(comp) - z[comp], 1e-10);
        }
    }

    for (std::size_t c = 0; c + 1 < states.size(); ++c) {
        const Scalar rho = impliedDensity(states[c].pressure(FluidSystem::gasPhaseIdx),
                                         states[c + 1].pressure(FluidSystem::gasPhaseIdx));
        BOOST_CHECK_GT(rho, 30.0);
        BOOST_CHECK_LT(rho, 60.0);
    }
}

BOOST_AUTO_TEST_CASE(GasCapAboveContact)
{
    // EQUIL item 10 is 3: ZMFVD is the liquid composition and the gas-oil
    // contact at 2050 m lies inside the column.  The contact pressure is the
    // saturation pressure of the contact liquid (item 11 is defaulted and the
    // datum pressure is more than one atmosphere away), and the gas above the
    // contact holds the equilibrium vapour of that liquid.
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2050 0 3* 3 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();

    // Independently compute the saturation point of the contact liquid and
    // check the expected value of 160.5601 barsa.
    const CompVec liquid = tableComposition(2050.0);
    Scalar psat = 0.0;
    CompVec vapor{};
    BOOST_REQUIRE(SatP::bubblePressure(liquid, 373.15, /*eosRegionIdx=*/0, psat, vapor));
    BOOST_CHECK_SMALL(std::abs(psat - 160.5601 * barsa), 0.05 * barsa);

    for (std::size_t c = 0; c < states.size(); ++c) {
        const auto& fs = states[c];
        const bool inGas = fix.depths[c] < 2050.0;
        BOOST_CHECK_CLOSE(fs.saturation(inGas ? FluidSystem::gasPhaseIdx
                                              : FluidSystem::oilPhaseIdx), 1.0, 1e-10);

        // Every gas cell carries the contact vapour; the liquid cells follow
        // the table.
        const CompVec z = inGas ? vapor : tableComposition(fix.depths[c]);
        for (int comp = 0; comp < 3; ++comp) {
            BOOST_CHECK_SMALL(std::abs(Opm::getValue(fs.moleFraction(comp)) - z[comp]),
                              1e-6);
        }
    }
    // The vapour is far richer in the light component than the table value at
    // the contact depth.
    BOOST_CHECK_GT(vapor[1], 0.9);

    // The pressure passes through the saturation pressure at the contact,
    // with a gas-like gradient above it and a liquid-like one below.
    const Scalar pAbove = Opm::getValue(states[9].pressure(FluidSystem::gasPhaseIdx));
    const Scalar pBelow = Opm::getValue(states[10].pressure(FluidSystem::oilPhaseIdx));
    BOOST_CHECK_LT(pAbove, psat);
    BOOST_CHECK_GT(pBelow, psat);

    for (std::size_t c = 0; c + 1 < states.size(); ++c) {
        const Scalar rho =
            impliedDensity(Opm::getValue(states[c].pressure(FluidSystem::oilPhaseIdx)),
                           Opm::getValue(states[c + 1].pressure(FluidSystem::oilPhaseIdx)));
        if (c + 1 <= 9) {         // both cells in the gas cap
            BOOST_CHECK_GT(rho, 30.0);
            BOOST_CHECK_LT(rho, 300.0);
        }
        else if (c >= 10) {       // both cells in the liquid leg
            BOOST_CHECK_GT(rho, 350.0);
            BOOST_CHECK_LT(rho, 900.0);
        }
    }
}

BOOST_AUTO_TEST_CASE(GasCapKeepingDatumPressure)
{
    // As GasCapAboveContact, but EQUIL item 11 is 1: the reference depth is
    // reset from 2010 m to the contact while the numeric 150 bar input pressure
    // is retained there. This intentionally need not be an equilibrium
    // saturation pressure.
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2050 0 3* 3 1 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();

    const Scalar pContact = 150.0 * barsa;
    BOOST_CHECK_LT(Opm::getValue(states[9].pressure(FluidSystem::gasPhaseIdx)), pContact);
    BOOST_CHECK_GT(Opm::getValue(states[10].pressure(FluidSystem::oilPhaseIdx)), pContact);

    // Still a gas cap over a liquid leg.
    BOOST_CHECK_CLOSE(states[0].saturation(FluidSystem::gasPhaseIdx), 1.0, 1e-10);
    BOOST_CHECK_CLOSE(states[19].saturation(FluidSystem::oilPhaseIdx), 1.0, 1e-10);
}

BOOST_AUTO_TEST_CASE(CompositionTableIsInheritedAcrossRegions)
{
    // A region without its own composition record reuses the nearest preceding
    // record, following TableContainer semantics.
    const EquilFixture fix(deckString(
        "EQUIL\n 2010 150 2300 0 2000 0 /\n 2010 150 2300 0 2000 0 /\n",
        "EQLDIMS\n2 /\n", "REGIONS\nEQLNUM\n10*1 10*2 /\n",
        "ZMFVD\n"
        " 2000   0 0.7 0.3\n"
        " 2100   0 0.3 0.7  /\n"
        "/\n"));

    std::vector<int> eqlnum(20, 0);
    std::fill(eqlnum.begin() + 10, eqlnum.end(), 1);
    const auto states = fix.compute(eqlnum).fluidStates();
    BOOST_REQUIRE_EQUAL(states.size(), std::size_t{20});

    // Both regions equilibrate off the same table, so the column is the one a
    // single region would have produced.
    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            const CompVec z = tableComposition(fix.depths[c]);
            for (int comp = 0; comp < 3; ++comp) {
                BOOST_CHECK_SMALL(states[c].moleFraction(comp) - z[comp], Scalar{1.0e-10});
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(BothCompositionKeywordsUseEachRegionsOwnRecord)
{
    // A deck may give ZMFVD for one region and COMPVD for another as long as
    // every region states which one it reads.
    const EquilFixture fix(deckString(
        "EQUIL\n 2010 150 2300 0 2000 0 /\n 2010 150 2300 0 2000 0 /\n",
        "EQLDIMS\n2 /\n", "REGIONS\nEQLNUM\n10*1 10*2 /\n",
        "ZMFVD\n 2000 0 0.7 0.3\n 2100 0 0.3 0.7 /\n/\n"
        "COMPVD\n/\n"
        " 2000 0 0.5 0.5 1 150.0\n"
        " 2100 0 0.5 0.5 1 150.0 /\n"));

    std::vector<int> eqlnum(20, 0);
    std::fill(eqlnum.begin() + 10, eqlnum.end(), 1);
    const auto states = fix.compute(eqlnum).fluidStates();
    BOOST_REQUIRE_EQUAL(states.size(), std::size_t{20});

    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            const CompVec z = (c < 10) ? tableComposition(fix.depths[c])
                                       : CompVec{0.0, 0.5, 0.5};
            for (int comp = 0; comp < 3; ++comp) {
                BOOST_CHECK_SMALL(states[c].moleFraction(comp) - z[comp], Scalar{1.0e-10});
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(BothCompositionKeywordsNeedARecordForEveryRegion)
{
    // Neither keyword can be inherited once a deck uses both: there is no rule
    // saying which one a region that states nothing would follow.
    const EquilFixture fix(deckString(
        "EQUIL\n 2010 150 2300 0 2000 0 /\n"
        " 2010 150 2300 0 2000 0 /\n"
        " 2010 150 2300 0 2000 0 /\n",
        "EQLDIMS\n3 /\n", "REGIONS\nEQLNUM\n7*1 7*2 6*3 /\n",
        "ZMFVD\n 2000 0 0.7 0.3\n 2100 0 0.3 0.7 /\n/\n/\n"
        "COMPVD\n/\n"
        " 2000 0 0.5 0.5 1 150.0\n"
        " 2100 0 0.5 0.5 1 150.0 /\n/\n"));

    std::vector<int> eqlnum(20, 0);
    std::fill(eqlnum.begin() + 7, eqlnum.begin() + 14, 1);
    std::fill(eqlnum.begin() + 14, eqlnum.end(), 2);
    BOOST_CHECK_EXCEPTION(fix.compute(eqlnum), std::runtime_error,
                          [](const std::runtime_error& error) {
                              const std::string message = error.what();
                              return message.find("Region 3") != std::string::npos
                                  && message.find("record of its own") != std::string::npos;
                          });
}

BOOST_AUTO_TEST_CASE(CompvdTwoZoneContactOutsideTheCells)
{
    // The contact can lie below every cell with the datum beyond it. The
    // column carrying the datum is then integrated to the contact before the
    // other one starts, so the interval between the contact and the cells
    // keeps the EOS root of its own zone. All rows hold one mixture, whose two
    // roots differ by an order of magnitude in density at 10 bar.
    const auto bottomCellPressure = [](const std::string& goc) {
        const EquilFixture fix(deckString(
            "EQUIL\n 2150 10 2400 0 " + goc + " 0 /\n", "EQLDIMS\n/\n", "",
            "COMPVD\n"
            " 2000   0 0.5 0.5  0  10.0\n"
            " 2100   0 0.5 0.5  0  10.0\n"
            " 2140   0 0.5 0.5  1  10.0\n"
            " 2200   0 0.5 0.5  1  10.0 /\n"));
        const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();
        // Every cell lies above either contact, so the whole column is gas.
        BOOST_REQUIRE_EQUAL(states.size(), std::size_t{20});
        return states.back().pressure(FluidSystem::gasPhaseIdx);
    };

    // Moving the contact down turns part of the path from the datum from the
    // liquid root into the gas root, which is lighter, so the cells gain
    // pressure. Pinning the contact onto the cells would make the two runs
    // identical instead.
    const Scalar shallowContact = bottomCellPressure("2100");
    const Scalar deepContact = bottomCellPressure("2140");
    BOOST_CHECK_GT(deepContact - shallowContact, 1.0 * barsa);
}

BOOST_AUTO_TEST_CASE(NonzeroContactCapillaryPressureIsAnError)
{
    for (const int initType : std::array{1, 3}) {
        for (const int capillaryPressure : std::array{-10, 10}) {
            BOOST_TEST_CONTEXT("Type " << initType << ", PC_GOC " << capillaryPressure) {
                const EquilFixture fix(deckString(
                    "EQUIL\n 2010 150 2300 0 2050 " + std::to_string(capillaryPressure)
                    + " 3* " + std::to_string(initType) + " /\n"));
                BOOST_CHECK_EXCEPTION(fix.compute(std::vector<int>(20, 0)),
                                      std::runtime_error,
                                      [](const std::runtime_error& error) {
                                          const std::string message = error.what();
                                          return message.find("EQUIL item 6") != std::string::npos
                                              && message.find("region 1") != std::string::npos;
                                      });
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(CompositionalEquilAccuracy)
{
    for (const int initType : std::array{1, 3}) {
        for (const int accuracy : std::array{-20, -1, 0, 1, 20}) {
            BOOST_TEST_CONTEXT("Type " << initType << ", accuracy " << accuracy) {
                const EquilFixture fix(deckString(
                    "EQUIL\n 2010 150 2300 0 2050 0 2* " + std::to_string(accuracy)
                    + " " + std::to_string(initType) + " /\n"));
                if (accuracy == 0) {
                    BOOST_CHECK_NO_THROW(fix.compute(std::vector<int>(20, 0)));
                }
                else {
                    BOOST_CHECK_EXCEPTION(fix.compute(std::vector<int>(20, 0)),
                                          std::runtime_error,
                                          [](const std::runtime_error& error) {
                                              const std::string message = error.what();
                                              return message.find("EQUIL item 9") != std::string::npos
                                                  && message.find("region 1") != std::string::npos;
                                          });
                }
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(TwoIndependentRegions)
{
    // Two equilibration regions splitting the column in half, each with its
    // own datum pressure.  The regions must be integrated independently: the
    // 50 bar difference between the records shows up as a pressure jump at
    // the region boundary that a single hydrostatic column could never have.
    const EquilFixture fix(deckString(
        "EQUIL\n"
        " 2010 150 2300 0 2000 0 /\n"
        " 2060 200 2300 0 2050 0 /\n",
        "EQLDIMS\n2 /\n"
        "REGDIMS\n2 1 0 0 /\n",
        "REGIONS\n"
        "EQLNUM\n10*1 10*2 /\n",
        "ZMFVD\n"
        " 2000   0 0.7 0.3\n"
        " 2100   0 0.3 0.7  /\n"
        " 2000   0 0.7 0.3\n"
        " 2100   0 0.3 0.7  /\n"));

    std::vector<int> eqlnum(20, 0);
    std::fill(eqlnum.begin() + 10, eqlnum.end(), 1);
    const auto states = fix.compute(eqlnum).fluidStates();

    // Both regions hold single-phase liquid rising in pressure with depth.
    for (std::size_t c = 0; c + 1 < states.size(); ++c) {
        if (c == 9) {
            continue;
        }
        BOOST_CHECK_LT(Opm::getValue(states[c].pressure(FluidSystem::oilPhaseIdx)),
                       Opm::getValue(states[c + 1].pressure(FluidSystem::oilPhaseIdx)));
    }
    const Scalar jump = Opm::getValue(states[10].pressure(FluidSystem::oilPhaseIdx))
                      - Opm::getValue(states[9].pressure(FluidSystem::oilPhaseIdx));
    BOOST_CHECK_GT(jump, 40.0 * barsa);
}

BOOST_AUTO_TEST_CASE(InvalidEqlnumFailsOnAllRanks)
{
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2000 0 /\n"));
    std::vector<int> eqlnum(20, 0);
    const Opm::Parallel::Communication comm;
    if (comm.rank() == 0) {
        eqlnum.back() = 1;
    }

    BOOST_CHECK_THROW(fix.compute(eqlnum), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(MismatchedEqlnumSizeFailsOnAllRanks)
{
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2000 0 /\n"));
    const Opm::Parallel::Communication comm;
    for (const std::size_t size : std::array<std::size_t, 3>{0, 19, 21}) {
        BOOST_TEST_CONTEXT("EQLNUM size " << size) {
            std::vector<int> eqlnum(fix.depths.size(), 0);
            // Only rank 0 has inconsistent input, but every rank must throw
            // before entering the region setup collectives or indexing cells.
            if (comm.rank() == 0) {
                eqlnum.resize(size);
            }
            BOOST_CHECK_EXCEPTION(fix.compute(eqlnum), std::runtime_error,
                                  [&](const std::runtime_error& error) {
                                      const std::string expected = "EQLNUM contains "
                                          + std::to_string(size) + " entries for 20 cell depths";
                                      return comm.rank() != 0
                                          || std::string(error.what()).find(expected)
                                              != std::string::npos;
                                  });
        }
    }
}

BOOST_AUTO_TEST_CASE(EachRegionTakesTheEquationOfStateOfItsCells)
{
    // Two equilibration regions, each in its own EOS region. Each must
    // equilibrate exactly as in a deck holding its EOS region alone.
    const auto deck = [](const std::string& eosnum) {
        return deckString("EQUIL\n"
                          " 2010 150 2300 0 2000 0 /\n"
                          " 2060 200 2300 0 2050 0 /\n",
                          "EQLDIMS\n2 /\n"
                          "REGDIMS\n2 1 0 0 /\n",
                          "REGIONS\n"
                          "EQLNUM\n10*1 10*2 /\n" + eosnum,
                          "ZMFVD\n"
                          " 2000   0 0.7 0.3\n"
                          " 2100   0 0.3 0.7  /\n"
                          " 2000   0 0.7 0.3\n"
                          " 2100   0 0.3 0.7  /\n");
    };
    std::vector<int> regions(20, 0);
    std::fill(regions.begin() + 10, regions.end(), 1);

    // The fluid system is static, so each fixture computes before the next one
    // initializes it.
    const auto pressures = [&regions](const EquilFixture& fix, const std::vector<int>& eosnum) {
        const auto states = fix.compute(regions, {}, {}, {}, eosnum).fluidStates();
        std::vector<Scalar> result;
        std::ranges::transform(states, std::back_inserter(result), [](const auto& fs) {
            return Opm::getValue(fs.pressure(FluidSystem::oilPhaseIdx));
        });
        return result;
    };
    const auto both = pressures(
        EquilFixture(withEosRecords(deck("EOSNUM\n10*1 10*2 /\n"), twoEosRegions, 2)), regions);
    const auto first = pressures(EquilFixture(deck("")), {});
    const auto second = pressures(EquilFixture(withEosRecords(deck(""), secondEosRegion, 1)), {});

    for (std::size_t c = 0; c < both.size(); ++c) {
        BOOST_TEST_CONTEXT("cell " << c) {
            BOOST_CHECK_CLOSE(both[c], c < 10 ? first[c] : second[c], 1e-10);
        }
    }
    // The second EOS region changes the column it holds.
    BOOST_CHECK_GT(std::abs(second.back() - first.back()), 0.01 * barsa);
}

BOOST_AUTO_TEST_CASE(RegionAcrossEosRegionsIsRejected)
{
    const EquilFixture fix(withEosRecords(
        deckString("EQUIL\n 2010 150 2300 0 2000 0 /\n", "EQLDIMS\n/\n",
                   "REGIONS\nEOSNUM\n10*1 10*2 /\n"),
        twoEosRegions, 2));
    std::vector<int> eosnum(20, 0);
    std::fill(eosnum.begin() + 10, eosnum.end(), 1);

    BOOST_CHECK_EXCEPTION(fix.compute(std::vector<int>(20, 0), {}, {}, {}, eosnum),
                          std::runtime_error,
                          [](const std::runtime_error& error) {
                              return std::string_view{error.what()}.find(
                                  "Equilibration region 1 holds cells of EOS regions 1 and 2")
                                  != std::string_view::npos;
                          });
}

BOOST_AUTO_TEST_CASE(InvalidEosnumFailsOnAllRanks)
{
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2000 0 /\n"));
    std::vector<int> eosnum(20, 0);
    const Opm::Parallel::Communication comm;
    if (comm.rank() == 0) {
        eosnum.back() = 1;
    }

    BOOST_CHECK_THROW(fix.compute(std::vector<int>(20, 0), {}, {}, {}, eosnum), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(ConstantTemperatureFromRtempvd)
{
    // A depth-independent reservoir temperature is a single-row RTEMPVD
    // table, which is as valid a way to state it as RTEMP. The column should
    // reproduce the RTEMP case in Type1LiquidRootPressureIntegration.
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2000 0 /\n",
                                      "EQLDIMS\n/\n", "",
                                      "ZMFVD\n"
                                      " 2000   0 0.7 0.3\n"
                                      " 2100   0 0.3 0.7  /\n",
                                      "RTEMPVD\n 2000 100 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();
    BOOST_REQUIRE_EQUAL(states.size(), std::size_t{20});

    for (const auto& fs : states) {
        BOOST_CHECK_CLOSE(fs.temperature(FluidSystem::oilPhaseIdx), 373.15, 1e-10);
    }
    BOOST_CHECK_SMALL(std::abs(Opm::getValue(states.front().pressure(FluidSystem::oilPhaseIdx))
                               - 149.666 * barsa), 0.05 * barsa);
    BOOST_CHECK_SMALL(std::abs(Opm::getValue(states.back().pressure(FluidSystem::oilPhaseIdx))
                               - 154.694 * barsa), 0.05 * barsa);
}

BOOST_AUTO_TEST_CASE(GradedTemperatureFromRtempvd)
{
    // A two-row RTEMPVD table is interpolated at the cell centre, so the
    // column carries the geothermal gradient the table states.
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2000 0 /\n",
                                      "EQLDIMS\n/\n", "",
                                      "ZMFVD\n"
                                      " 2000   0 0.7 0.3\n"
                                      " 2100   0 0.3 0.7  /\n",
                                      "RTEMPVD\n 2000 100\n 2100 120 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();
    BOOST_REQUIRE_EQUAL(states.size(), std::size_t{20});

    for (std::size_t c = 0; c < states.size(); ++c) {
        const Scalar expected = 373.15 + 0.2 * (fix.depths[c] - 2000.0);
        BOOST_CHECK_CLOSE(states[c].temperature(FluidSystem::oilPhaseIdx), expected, 1e-10);
    }
}

BOOST_AUTO_TEST_CASE(DepthTablesUseConstantEndpoints)
{
    // Extending the tables with constant endpoint values must leave both the
    // cell states and the hydrostatic pressure integration unchanged. The
    // datum and the outer cells lie outside the original table ranges.
    for (const auto* keyword : std::array{"RTEMPVD", "TEMPVD"}) {
        BOOST_TEST_CONTEXT(keyword) {
            const EquilFixture narrow(deckString(
                "EQUIL\n 2010 150 2300 0 2000 0 /\n", "EQLDIMS\n/\n", "",
                "ZMFVD\n 2040 0 0.7 0.3\n 2060 0 0.3 0.7 /\n",
                std::string(keyword) + "\n 2040 100\n 2060 120 /\n"));
            const auto states = narrow.compute(std::vector<int>(20, 0)).fluidStates();

            const EquilFixture padded(deckString(
                "EQUIL\n 2010 150 2300 0 2000 0 /\n", "EQLDIMS\n/\n", "",
                "ZMFVD\n 2000 0 0.7 0.3\n 2040 0 0.7 0.3\n"
                " 2060 0 0.3 0.7\n 2100 0 0.3 0.7 /\n",
                std::string(keyword) + "\n 2000 100\n 2040 100\n"
                                       " 2060 120\n 2100 120 /\n"));
            const auto expected = padded.compute(std::vector<int>(20, 0)).fluidStates();

            for (std::size_t c = 0; c < states.size(); ++c) {
                const Scalar t = std::clamp((narrow.depths[c] - 2040.0) / 20.0, 0.0, 1.0);
                const CompVec z{0.0, 0.7 - 0.4 * t, 0.3 + 0.4 * t};
                for (int comp = 0; comp < 3; ++comp) {
                    BOOST_CHECK_SMALL(states[c].moleFraction(comp) - z[comp], 1e-10);
                }
                BOOST_CHECK_CLOSE(states[c].temperature(FluidSystem::oilPhaseIdx),
                                  373.15 + 20.0 * t, 1e-10);
                BOOST_CHECK_CLOSE(states[c].pressure(FluidSystem::oilPhaseIdx),
                                  expected[c].pressure(FluidSystem::oilPhaseIdx), 1e-10);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(GasOilContactOutsideDepthTables)
{
    // The bubble point and equilibrium vapour must use the endpoint liquid
    // composition and temperature when the contact is outside the tables.
    for (const Scalar contact : std::array{2025.0, 2075.0}) {
        BOOST_TEST_CONTEXT("Contact depth " << contact) {
            EquilFixture fix(deckString(
                "EQUIL\n 2010 150 2300 0 " + std::to_string(contact) + " 0 3* 3 /\n",
                "EQLDIMS\n/\n", "",
                "ZMFVD\n 2040 0 0.7 0.3\n 2060 0 0.3 0.7 /\n",
                "RTEMPVD\n 2040 100\n 2060 120 /\n"));
            const bool aboveTable = contact < 2040.0;
            const std::size_t contactCell = aboveTable ? 4 : 15;
            fix.depths[contactCell] = contact;
            const CompVec liquid = aboveTable ? CompVec{0.0, 0.7, 0.3}
                                             : CompVec{0.0, 0.3, 0.7};
            const Scalar temperature = aboveTable ? 373.15 : 393.15;
            Scalar psat{};
            CompVec vapor{};
            BOOST_REQUIRE(SatP::bubblePressure(liquid, temperature, /*eosRegionIdx=*/0,
                                               psat, vapor));

            const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();
            BOOST_CHECK_CLOSE(states[contactCell].pressure(FluidSystem::oilPhaseIdx),
                              psat, 1e-8);
            BOOST_CHECK_CLOSE(states[contactCell].temperature(FluidSystem::oilPhaseIdx),
                              temperature, 1e-10);
            for (int comp = 0; comp < 3; ++comp) {
                BOOST_CHECK_SMALL(states[contactCell].moleFraction(comp) - liquid[comp], 1e-10);
                BOOST_CHECK_SMALL(states.front().moleFraction(comp) - vapor[comp], 1e-8);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(MissingZmfvdIsAnError)
{
    // Compositional equilibration requires composition-versus-depth input.
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2000 0 /\n",
                                      "EQLDIMS\n/\n", "", ""));
    BOOST_CHECK_THROW(fix.compute(std::vector<int>(20, 0)),
                      std::runtime_error);
}

BOOST_AUTO_TEST_CASE(CompvdSinglePhaseMatchesZmfvd)
{
    // The COMPVD liquid flag selects the same EOS root that this ZMFVD case
    // obtains from the datum and contact depths. Its saturation-pressure column
    // is unused, so the initialized states must agree exactly.
    const std::string equil = "EQUIL\n 2010 150 2300 0 2000 0 /\n";
    const EquilFixture zmfvd(deckString(equil));
    const EquilFixture compvd(deckString(equil, "EQLDIMS\n/\n", "",
                                         "COMPVD\n"
                                         " 2000   0 0.7 0.3  1  150.0\n"
                                         " 2100   0 0.3 0.7  1  150.0 /\n"));

    const auto expected = zmfvd.compute(std::vector<int>(20, 0)).fluidStates();
    const auto states = compvd.compute(std::vector<int>(20, 0)).fluidStates();
    BOOST_REQUIRE_EQUAL(states.size(), expected.size());

    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            BOOST_CHECK_CLOSE(states[c].pressure(FluidSystem::oilPhaseIdx),
                              expected[c].pressure(FluidSystem::oilPhaseIdx), 1e-10);
            BOOST_CHECK_CLOSE(states[c].temperature(FluidSystem::oilPhaseIdx),
                              expected[c].temperature(FluidSystem::oilPhaseIdx), 1e-10);
            for (int comp = 0; comp < 3; ++comp) {
                BOOST_CHECK_SMALL(states[c].moleFraction(comp)
                                  - expected[c].moleFraction(comp), 1e-12);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(CompvdStatedPhaseSelectsEosRoot)
{
    // The contact lies above the whole column, which on its own selects the
    // liquid root. COMPVD names the phase its composition belongs to, and that
    // naming decides instead. At 10 bar and 100 C the two roots of this mixture
    // differ by an order of magnitude in density, so the hydrostatic gradient
    // identifies which one was used.
    const auto columnDensity = [](const std::string& phaseFlag) {
        const EquilFixture fix(deckString("EQUIL\n 2012.5 10 2300 0 2000 0 /\n",
                                          "EQLDIMS\n/\n", "",
                                          "COMPVD\n 2000 0 0.5 0.5 " + phaseFlag + " 10.0 /\n"));
        const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();
        return impliedDensity(states[9].pressure(FluidSystem::oilPhaseIdx),
                              states[10].pressure(FluidSystem::oilPhaseIdx));
    };

    const Scalar vapour = columnDensity("0");
    BOOST_CHECK_GT(vapour, 30.0);
    BOOST_CHECK_LT(vapour, 60.0);

    const Scalar liquid = columnDensity("1");
    BOOST_CHECK_GT(liquid, 400.0);
    BOOST_CHECK_LT(liquid, 800.0);
}

BOOST_AUTO_TEST_CASE(CompvdTwoZoneGasOverLiquid)
{
    // COMPVD naming both phases describes a gas zone over a liquid one meeting
    // at the gas-oil contact. No cell lies between the last vapour row and the
    // first liquid row, so each zone takes the composition of its own rows.
    // Here the liquid column is anchored at the datum and the gas column at the
    // contact, making pressure continuous while the gradient changes there.
    const EquilFixture fix(deckString(
        "EQUIL\n 2062.5 200 2300 0 2050 0 /\n", "EQLDIMS\n/\n", "",
        "COMPVD\n"
        " 2000   0 0.95 0.05  0  150.0\n"
        " 2049   0 0.95 0.05  0  150.0\n"
        " 2051   0 0.60 0.40  1  150.0\n"
        " 2100   0 0.40 0.60  1  150.0 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();
    BOOST_REQUIRE_EQUAL(states.size(), std::size_t{20});

    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            const Scalar depth = fix.depths[c];
            const bool inGas = depth < 2050.0;
            BOOST_CHECK_CLOSE(states[c].saturation(inGas ? FluidSystem::gasPhaseIdx
                                                         : FluidSystem::oilPhaseIdx),
                              1.0, 1e-10);

            // The gas zone takes the vapour rows, which are constant here; the
            // liquid zone interpolates its own rows.
            const Scalar t = (depth - 2051.0) / (2100.0 - 2051.0);
            const CompVec z = inGas ? CompVec{0.0, 0.95, 0.05}
                                    : CompVec{0.0, 0.60 - 0.20 * t, 0.40 + 0.20 * t};
            for (int comp = 0; comp < 3; ++comp) {
                BOOST_CHECK_SMALL(states[c].moleFraction(comp) - z[comp], 1e-10);
            }
        }
    }

    // The datum is the centre of cell 12, so its pressure must come back exactly.
    BOOST_CHECK_CLOSE(states[12].pressure(FluidSystem::oilPhaseIdx), 200.0 * barsa, 1e-8);

    // Pressure rises monotonically through the contact, and the gas zone is far
    // lighter than the liquid one below it.
    for (std::size_t c = 0; c + 1 < states.size(); ++c) {
        BOOST_CHECK_LT(states[c].pressure(FluidSystem::oilPhaseIdx),
                       states[c + 1].pressure(FluidSystem::oilPhaseIdx));
    }
    const Scalar rhoGas = impliedDensity(states[2].pressure(FluidSystem::gasPhaseIdx),
                                         states[3].pressure(FluidSystem::gasPhaseIdx));
    const Scalar rhoLiquid = impliedDensity(states[15].pressure(FluidSystem::oilPhaseIdx),
                                            states[16].pressure(FluidSystem::oilPhaseIdx));
    BOOST_CHECK_LT(rhoGas, 0.5 * rhoLiquid);
}

BOOST_AUTO_TEST_CASE(CompvdTwoZoneDatumInGasZone)
{
    // The datum lies in the gas cap, so the gas column is the one anchored at it
    // and the liquid column picks its pressure up at the contact. Each zone is
    // integrated with the root its own COMPVD rows name, so the liquid zone keeps
    // a liquid gradient even though the datum sits above it.
    const EquilFixture fix(deckString(
        "EQUIL\n 2012.5 150 2300 0 2050 0 /\n", "EQLDIMS\n/\n", "",
        "COMPVD\n"
        " 2000   0 0.95 0.05  0  150.0\n"
        " 2049   0 0.95 0.05  0  150.0\n"
        " 2051   0 0.60 0.40  1  150.0\n"
        " 2100   0 0.40 0.60  1  150.0 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();

    // The datum is the centre of cell 2, in the gas zone.
    BOOST_CHECK_CLOSE(states[2].pressure(FluidSystem::gasPhaseIdx), 150.0 * barsa, 1e-8);

    // Each zone keeps its own gradient: the liquid one stays liquid-like even
    // though the datum is above it.
    const Scalar rhoGas = impliedDensity(states[2].pressure(FluidSystem::gasPhaseIdx),
                                         states[3].pressure(FluidSystem::gasPhaseIdx));
    const Scalar rhoLiquid = impliedDensity(states[15].pressure(FluidSystem::oilPhaseIdx),
                                            states[16].pressure(FluidSystem::oilPhaseIdx));
    BOOST_CHECK_GT(rhoLiquid, 350.0);
    BOOST_CHECK_LT(rhoGas, 0.5 * rhoLiquid);
}

BOOST_AUTO_TEST_CASE(CompvdTwoZoneClampsCompositionOutsideRows)
{
    // The rows cover 2020 m to 2080 m only. Cells outside that band take the
    // endpoint composition rather than a continued slope, as the ZMFVD tables
    // do. Cells inside it interpolate the rows, also across the gap from the
    // last vapour row at 2040 m to the first liquid row at 2051 m.
    const EquilFixture fix(deckString(
        "EQUIL\n 2062.5 200 2300 0 2050 0 /\n", "EQLDIMS\n/\n", "",
        "COMPVD\n"
        " 2020   0 0.99 0.01  0  150.0\n"
        " 2040   0 0.90 0.10  0  150.0\n"
        " 2051   0 0.60 0.40  1  150.0\n"
        " 2080   0 0.40 0.60  1  150.0 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();

    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c << " at " << fix.depths[c] << " m") {
            if (fix.depths[c] < 2040.0) {
                const Scalar t = std::clamp((fix.depths[c] - 2020.0) / 20.0, 0.0, 1.0);
                BOOST_CHECK_SMALL(states[c].moleFraction(1) - (0.99 - 0.09 * t), 1e-10);
                BOOST_CHECK_SMALL(states[c].moleFraction(2) - (0.01 + 0.09 * t), 1e-10);
            }
            else if (fix.depths[c] > 2080.0) {
                BOOST_CHECK_SMALL(states[c].moleFraction(1) - 0.40, 1e-10);
                BOOST_CHECK_SMALL(states[c].moleFraction(2) - 0.60, 1e-10);
            }
            else {
                const Scalar methane = (fix.depths[c] < 2051.0)
                    ? 0.90 - 0.30 * (fix.depths[c] - 2040.0) / 11.0
                    : 0.60 - 0.20 * (fix.depths[c] - 2051.0) / 29.0;
                BOOST_CHECK_SMALL(states[c].moleFraction(1) - methane, 1e-10);
                BOOST_CHECK_SMALL(states[c].moleFraction(2) - (1.0 - methane), 1e-10);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(CompvdTwoZoneInterpolatesAcrossTheRowGap)
{
    // With EQUIL item 10 = 1 the rows give the total composition also between
    // the last vapour row (2030 m) and the first liquid row (2070 m). The
    // downstream flash may split cells in this gap. The contact at 2050 m
    // selects the EOS root and nominal phase on either side of it.
    const auto states = [](const std::string& datum,
                           const std::string& vaporFlag,
                           const std::string& liquidFlag) {
        const EquilFixture fix(deckString(
            "EQUIL\n " + datum + " 200 2300 0 2050 0 /\n", "EQLDIMS\n/\n", "",
            "COMPVD\n"
            " 2000   0 0.95 0.05  " + vaporFlag + "  150.0\n"
            " 2030   0 0.95 0.05  " + vaporFlag + "  150.0\n"
            " 2070   0 0.60 0.40  " + liquidFlag + "  150.0\n"
            " 2100   0 0.40 0.60  " + liquidFlag + "  150.0 /\n"));
        return fix.compute(std::vector<int>(20, 0)).fluidStates();
    };
    const auto depth = [](const std::size_t c) { return 2002.5 + 5.0 * static_cast<Scalar>(c); };

    const auto twoZone = states("2072.5", "0", "1");
    BOOST_REQUIRE_EQUAL(twoZone.size(), std::size_t{20});
    for (std::size_t c = 0; c < twoZone.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c << " at " << depth(c) << " m") {
            const Scalar d = depth(c);
            const Scalar methane = (d < 2070.0)
                ? 0.95 - 0.35 * std::clamp((d - 2030.0) / 40.0, 0.0, 1.0)
                : 0.60 - 0.20 * (d - 2070.0) / 30.0;
            BOOST_CHECK_SMALL(twoZone[c].moleFraction(1) - methane, 1e-10);
            BOOST_CHECK_SMALL(twoZone[c].moleFraction(2) - (1.0 - methane), 1e-10);
            BOOST_CHECK_CLOSE(twoZone[c].saturation(d < 2050.0 ? FluidSystem::gasPhaseIdx
                                                               : FluidSystem::oilPhaseIdx),
                              1.0, 1e-10);
        }
    }

    // The zone holding the datum therefore matches a region whose rows all
    // name its phase.
    for (const auto& [datum, flag, phaseIdx] :
         {std::tuple{"2072.5", "1", FluidSystem::oilPhaseIdx},
          std::tuple{"2012.5", "0", FluidSystem::gasPhaseIdx}}) {
        BOOST_TEST_CONTEXT("Datum at " << datum << " m") {
            const auto zones = states(datum, "0", "1");
            const auto onePhase = states(datum, flag, flag);
            for (std::size_t c = 0; c < zones.size(); ++c) {
                if ((depth(c) < 2050.0) == (phaseIdx == FluidSystem::gasPhaseIdx)) {
                    BOOST_CHECK_CLOSE(zones[c].pressure(phaseIdx),
                                      onePhase[c].pressure(phaseIdx), 1e-10);
                }
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(CompvdTwoZoneContactOutsideRowGap)
{
    // With EQUIL item 10 = 1 the COMPVD rows give the composition versus depth,
    // so a gas-oil contact outside the gap between the last vapour row (2049 m)
    // and the first liquid row (2051 m) moves to the nearest edge of the gap.
    const auto states = [](const std::string& goc) {
        const EquilFixture fix(deckString(
            "EQUIL\n 2072.5 200 2300 0 " + goc + " 0 /\n", "EQLDIMS\n/\n", "",
            "COMPVD\n"
            " 2000   0 0.95 0.05  0  150.0\n"
            " 2049   0 0.95 0.05  0  150.0\n"
            " 2051   0 0.60 0.40  1  150.0\n"
            " 2100   0 0.40 0.60  1  150.0 /\n"));
        return fix.compute(std::vector<int>(20, 0)).fluidStates();
    };

    // The cell at 2057.5 m lies above a contact at 2060 m but below the first
    // liquid row, and the one at 2042.5 m below a contact at 2030 m but above
    // the last vapour row.
    for (const auto& [goc, edge, cell, phaseIdx] :
         {std::tuple{"2060", "2051", std::size_t{11}, FluidSystem::oilPhaseIdx},
          std::tuple{"2030", "2049", std::size_t{8}, FluidSystem::gasPhaseIdx}}) {
        BOOST_TEST_CONTEXT("Contact at " << goc << " m") {
            const auto moved = states(goc);
            BOOST_CHECK_CLOSE(moved[cell].saturation(phaseIdx), 1.0, 1e-10);

            const auto expected = states(edge);
            BOOST_REQUIRE_EQUAL(moved.size(), expected.size());
            for (std::size_t c = 0; c < moved.size(); ++c) {
                BOOST_TEST_CONTEXT("Cell " << c) {
                    for (const auto p : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                        BOOST_CHECK_EQUAL(moved[c].pressure(p), expected[c].pressure(p));
                        BOOST_CHECK_EQUAL(moved[c].saturation(p), expected[c].saturation(p));
                    }
                    for (int comp = 0; comp < 3; ++comp) {
                        BOOST_CHECK_EQUAL(moved[c].moleFraction(comp),
                                          expected[c].moleFraction(comp));
                    }
                }
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(CompvdTwoZoneKeepsTheLastVapourRowGas)
{
    // A cell on the gas-oil contact belongs to the liquid zone, but with EQUIL
    // item 10 = 1 the last vapour row keeps its label. The cell at 2032.5 m sits
    // on that row, both when the contact lies on it and when it moves there
    // from above.
    for (const std::string goc : {"2032.5", "2020"}) {
        BOOST_TEST_CONTEXT("Contact at " << goc << " m") {
            const EquilFixture fix(deckString(
                "EQUIL\n 2072.5 200 2300 0 " + goc + " 0 /\n", "EQLDIMS\n/\n", "",
                "COMPVD\n"
                " 2000   0 0.95 0.05  0  150.0\n"
                " 2032.5 0 0.95 0.05  0  150.0\n"
                " 2051   0 0.60 0.40  1  150.0\n"
                " 2100   0 0.40 0.60  1  150.0 /\n"));
            const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();
            BOOST_REQUIRE_EQUAL(fix.depths[6], 2032.5);
            BOOST_CHECK_CLOSE(states[6].saturation(FluidSystem::gasPhaseIdx), 1.0, 1e-10);
            BOOST_CHECK_SMALL(states[6].moleFraction(1) - 0.95, 1e-10);

            // The cells below that row belong to the liquid zone, with the
            // composition interpolated towards the first liquid row.
            BOOST_CHECK_CLOSE(states[7].saturation(FluidSystem::oilPhaseIdx), 1.0, 1e-10);
            BOOST_CHECK_SMALL(states[7].moleFraction(1)
                              - (0.95 - 0.35 * (2037.5 - 2032.5) / (2051.0 - 2032.5)), 1e-10);
        }
    }
}

BOOST_AUTO_TEST_CASE(CompvdTwoZoneKeepsTheFirstLiquidRowLiquid)
{
    // The exception covers the last vapour row only. The cell at 2052.5 m sits
    // on the first liquid row, both when the contact lies on that row and when
    // it moves there from below, and stays in the liquid zone.
    for (const std::string goc : {"2052.5", "2060"}) {
        BOOST_TEST_CONTEXT("Contact at " << goc << " m") {
            const EquilFixture fix(deckString(
                "EQUIL\n 2072.5 200 2300 0 " + goc + " 0 /\n", "EQLDIMS\n/\n", "",
                "COMPVD\n"
                " 2000   0 0.95 0.05  0  150.0\n"
                " 2049   0 0.95 0.05  0  150.0\n"
                " 2052.5 0 0.60 0.40  1  150.0\n"
                " 2100   0 0.40 0.60  1  150.0 /\n"));
            const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();
            BOOST_REQUIRE_EQUAL(fix.depths[10], 2052.5);
            BOOST_CHECK_CLOSE(states[10].saturation(FluidSystem::oilPhaseIdx), 1.0, 1e-10);
            BOOST_CHECK_SMALL(states[10].moleFraction(1) - 0.60, 1e-10);

            // The cell above that row belongs to the gas zone.
            BOOST_CHECK_CLOSE(states[9].saturation(FluidSystem::gasPhaseIdx), 1.0, 1e-10);
            BOOST_CHECK_SMALL(states[9].moleFraction(1) - 0.95, 1e-10);
        }
    }
}

BOOST_AUTO_TEST_CASE(CompvdTwoZoneRejectsRowsAgainstContact)
{
    // Type 3 takes the gas-oil contact as its reference depth, so the rows may
    // not put the phase change elsewhere. No item 10 accepts a vapour row below
    // a liquid one.
    const std::string gapAbove = "COMPVD\n"
                                 " 2000   0 0.95 0.05  0  150.0\n"
                                 " 2049   0 0.95 0.05  0  150.0\n"
                                 " 2051   0 0.60 0.40  1  150.0\n"
                                 " 2100   0 0.40 0.60  1  150.0 /\n";
    const std::string interleaved = "COMPVD\n"
                                    " 2000   0 0.95 0.05  0  150.0\n"
                                    " 2040   0 0.60 0.40  1  150.0\n"
                                    " 2060   0 0.95 0.05  0  150.0\n"
                                    " 2100   0 0.40 0.60  1  150.0 /\n";
    for (const auto& [equil, compvd, reason] :
         {std::tuple {"EQUIL\n 2060 200 2300 0 2060 0 3* 3 /\n",
                      gapAbove,
                      "so the rows must agree with it"},
          std::tuple {"EQUIL\n 2072.5 200 2300 0 2050 0 /\n",
                      interleaved,
                      "must lie above the liquid rows"}}) {
        BOOST_TEST_CONTEXT(equil << compvd) {
            const EquilFixture fix(deckString(equil, "EQLDIMS\n/\n", "", compvd));
            BOOST_CHECK_EXCEPTION(fix.compute(std::vector<int>(20, 0)),
                                  std::runtime_error,
                                  [reason](const std::runtime_error& e) {
                                      return std::string_view {e.what()}.find(reason)
                                          != std::string_view::npos;
                                  });
        }
    }
}

BOOST_AUTO_TEST_CASE(WaterZoneBelowContact)
{
    // The water-oil contact at 2050 m lies inside the column. Above it the
    // hydrocarbon leaves room for the connate water of the saturation function;
    // below it the pore space holds water alone, following its own hydrostatic
    // column rather than the lighter hydrocarbon gradient.
    const WaterEquilFixture fix(waterDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0),
                                    std::vector<Scalar>(20, connateSw),
                                    std::vector<Scalar>(20, 1.0)).fluidStates();
    BOOST_REQUIRE_EQUAL(states.size(), std::size_t{20});

    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            const auto& fs = states[c];
            if (fix.depths[c] > 2050.0) {
                BOOST_CHECK_CLOSE(fs.saturation(WaterFluidSystem::waterPhaseIdx), 1.0, 1e-10);
                BOOST_CHECK_SMALL(fs.saturation(WaterFluidSystem::oilPhaseIdx), 1e-10);
            }
            else {
                BOOST_CHECK_CLOSE(fs.saturation(WaterFluidSystem::waterPhaseIdx),
                                  connateSw, 1e-10);
                BOOST_CHECK_CLOSE(fs.saturation(WaterFluidSystem::oilPhaseIdx),
                                  1.0 - connateSw, 1e-10);
            }
        }
    }

    // The water column is the heavier of the two.
    const Scalar rhoHc = impliedDensity(states[2].pressure(WaterFluidSystem::oilPhaseIdx),
                                        states[3].pressure(WaterFluidSystem::oilPhaseIdx));
    const Scalar rhoWater = impliedDensity(states[15].pressure(WaterFluidSystem::waterPhaseIdx),
                                           states[16].pressure(WaterFluidSystem::waterPhaseIdx));
    BOOST_CHECK_GT(rhoWater, rhoHc);
}

BOOST_AUTO_TEST_CASE(GasZoneMeetingTheWaterAnchorsIt)
{
    // The vapour rows reach 2060 m, so the gas-oil contact at 2000 m moves down
    // to 2060 m, below the water-oil contact at 2052.5 m. The gas zone then
    // meets the water, which takes its pressure from the gas at the contact
    // rather than from a liquid column extended above its own zone.
    const WaterEquilFixture fix(waterDeckString(
        "EQUIL\n 2010 150 2052.5 0 2000 0 /\n",
        "COMPVD\n"
        " 2000   0 0.95 0.05  0  150.0\n"
        " 2060   0 0.95 0.05  0  150.0\n"
        " 2070   0 0.60 0.40  1  150.0\n"
        " 2100   0 0.40 0.60  1  150.0 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0),
                                    std::vector<Scalar>(20, connateSw),
                                    std::vector<Scalar>(20, 1.0)).fluidStates();

    // Cell 10 is centred on the water-oil contact, where the zero capillary
    // pressure leaves the water and the gas at one pressure.
    BOOST_REQUIRE_EQUAL(fix.depths[10], 2052.5);
    BOOST_CHECK_CLOSE(states[10].pressure(WaterFluidSystem::waterPhaseIdx),
                      states[10].pressure(WaterFluidSystem::gasPhaseIdx), 1e-8);
    BOOST_CHECK_CLOSE(states[10].saturation(WaterFluidSystem::gasPhaseIdx),
                      1.0 - connateSw, 1e-10);
    BOOST_CHECK_CLOSE(states[11].saturation(WaterFluidSystem::waterPhaseIdx), 1.0, 1e-10);
}

BOOST_AUTO_TEST_CASE(EachWaterColumnTakesThePvtRegionOfItsCells)
{
    // The lower block holds brine: its water column is steeper than the fresh
    // water column of the upper block, and than its own column would be in the
    // first PVT region.
    std::vector<int> regions(20, 0);
    std::fill(regions.begin() + 10, regions.end(), 1);
    const std::vector<Scalar> connate(20, connateSw);
    const std::vector<Scalar> maxWater(20, 1.0);
    const WaterEquilFixture fix(twoWaterRegionsDeck("10*1 10*2", "10*1 10*2"));
    const auto states = fix.compute(regions, connate, maxWater, regions).fluidStates();
    const auto first = fix.compute(regions, connate, maxWater).fluidStates();

    const auto pressure = [](const auto& fs) {
        return Opm::getValue(fs.pressure(WaterFluidSystem::waterPhaseIdx));
    };
    // Cells 8 and 9 lie below the upper contact at 2035 m, 18 and 19 below the
    // lower one at 2085 m.
    const Scalar fresh = impliedDensity(pressure(states[8]), pressure(states[9]));
    const Scalar brine = impliedDensity(pressure(states[18]), pressure(states[19]));
    const Scalar pFresh = 0.5 * (pressure(states[8]) + pressure(states[9])) / barsa;
    const Scalar pBrine = 0.5 * (pressure(states[18]) + pressure(states[19])) / barsa;
    BOOST_CHECK_CLOSE(fresh, waterDensity(1000.0, 1.03, 4.0e-5, pFresh), 0.01);
    BOOST_CHECK_CLOSE(brine, waterDensity(1150.0, 1.01, 2.5e-5, pBrine), 0.01);
    BOOST_CHECK_CLOSE(impliedDensity(pressure(first[18]), pressure(first[19])),
                      waterDensity(1000.0, 1.03, 4.0e-5, pBrine), 0.01);
}

BOOST_AUTO_TEST_CASE(OneEquilibrationRegionHoldsTheWaterOfEachPvtRegion)
{
    // One equilibration region over both PVT regions, with its contact at 2035 m
    // among the fresh-water cells. The hydrocarbon and the fresh water are as
    // without the second PVT region, and the brine column starts from the same
    // contact.
    const std::vector<int> eqlnum(20, 0);
    std::vector<int> pvtnum(20, 0);
    std::fill(pvtnum.begin() + 10, pvtnum.end(), 1);
    const std::vector<Scalar> connate(20, connateSw);
    const std::vector<Scalar> maxWater(20, 1.0);
    const WaterEquilFixture fix(twoWaterRegionsDeck("20*1", "10*1 10*2"));
    const auto states = fix.compute(eqlnum, connate, maxWater, pvtnum).fluidStates();
    const auto first = fix.compute(eqlnum, connate, maxWater).fluidStates();

    const auto pressure = [](const auto& fs, const unsigned phaseIdx) {
        return Opm::getValue(fs.pressure(phaseIdx));
    };
    constexpr auto water = WaterFluidSystem::waterPhaseIdx;
    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            BOOST_CHECK_EQUAL(pressure(states[c], WaterFluidSystem::oilPhaseIdx),
                              pressure(first[c], WaterFluidSystem::oilPhaseIdx));
            if (c < 10) {
                BOOST_CHECK_EQUAL(pressure(states[c], water), pressure(first[c], water));
            }
        }
    }

    // Cells 18 and 19 hold brine. Cell 10 lies 17.5 m below the contact, where
    // the brine exceeds the fresh water by the weight of the denser column.
    const Scalar pBrine = 0.5 * (pressure(states[18], water) + pressure(states[19], water));
    BOOST_CHECK_CLOSE(impliedDensity(pressure(states[18], water), pressure(states[19], water)),
                      waterDensity(1150.0, 1.01, 2.5e-5, pBrine / barsa), 0.01);
    const Scalar pCell10 = 0.5 * (pressure(states[10], water) + pressure(first[10], water));
    BOOST_CHECK_CLOSE(pressure(states[10], water) - pressure(first[10], water),
                      (waterDensity(1150.0, 1.01, 2.5e-5, pCell10 / barsa)
                       - waterDensity(1000.0, 1.03, 4.0e-5, pCell10 / barsa))
                          * gravity * (fix.depths[10] - 2035.0),
                      0.1);
}

BOOST_AUTO_TEST_CASE(MixedWaterPvtRegionsWarnAboutPossibleCrossflow)
{
    // Give cells of the two PVT regions the same depth, as can occur across a
    // reservoir/aquifer NNC. Separate columns give the brine higher pressure.
    WaterEquilFixture fix(twoWaterRegionsDeck("20*1", "10*1 10*2"));
    fix.depths[10] = fix.depths[9];
    std::vector<int> pvtnum(20, 0);
    std::fill(pvtnum.begin() + 10, pvtnum.end(), 1);
    const std::vector<int> eqlnum(20, 0);

    {
        WarningCapture warnings;
        const auto states = fix.compute(eqlnum, {}, {}, pvtnum).fluidStates();
        const auto pressure = [](const auto& fs) {
            return Opm::getValue(fs.pressure(WaterFluidSystem::waterPhaseIdx));
        };
        BOOST_CHECK_EQUAL(fix.depths[9], fix.depths[10]);
        BOOST_CHECK_GT((pressure(states[10]) - pressure(states[9])) / barsa, 0.1);
        BOOST_CHECK(warnings.messages.str().find(
            "Equilibration region 1 has water-zone cells in PVT regions 1, 2")
            != std::string::npos);
        BOOST_CHECK(warnings.messages.str().find("numerical-aquifer NNCs")
                    != std::string::npos);
    }

    // A second PVT region confined above the water contact contributes no
    // water-zone cells and needs no crossflow warning.
    pvtnum.assign(20, 0);
    pvtnum[0] = 1;
    WarningCapture warnings;
    fix.compute(eqlnum, {}, {}, pvtnum);
    BOOST_CHECK(warnings.messages.str().find("water-zone cells") == std::string::npos);
}

BOOST_AUTO_TEST_CASE(DatumInDifferentWatersIsRejected)
{
    // A datum below the contact gives the pressure of both the fresh water and
    // the brine, which cannot both reach the contact at one pressure.
    const WaterEquilFixture fix(twoWaterRegionsDeck("20*1", "10*1 10*2",
                                                    "EQUIL\n"
                                                    " 2045 150 2035 0 2000 0 /\n"
                                                    " 2060 155 2085 0 2050 0 /\n"));
    std::vector<int> pvtnum(20, 0);
    std::fill(pvtnum.begin() + 10, pvtnum.end(), 1);
    BOOST_CHECK_EXCEPTION(fix.compute(std::vector<int>(20, 0),
                                      std::vector<Scalar>(20, connateSw),
                                      std::vector<Scalar>(20, 1.0), pvtnum),
                          std::runtime_error,
                          [](const std::runtime_error& error) {
                              return std::string_view{error.what()}.find(
                                  "the water of its PVT regions 1 and 2 reaches the contact")
                                  != std::string_view::npos;
                          });
}

BOOST_AUTO_TEST_CASE(DatumInWaterIgnoresPvtRegionAboveContact)
{
    // Only PVT region 2 has cells below the contact. The datum in that water
    // column anchors the hydrocarbon, while the connate water of PVT region 1
    // follows from the contact, not from the datum.
    const WaterEquilFixture fix(twoWaterRegionsDeck("20*1", "7*1 13*2",
                                                    "EQUIL\n"
                                                    " 2045 150 2035 0 2000 0 /\n"
                                                    " 2060 155 2085 0 2050 0 /\n"));
    const std::vector<int> eqlnum(20, 0);
    std::vector<int> pvtnum(20, 1);
    std::fill(pvtnum.begin(), pvtnum.begin() + 7, 0);
    const auto allBrine = fix.compute(eqlnum, {}, {}, std::vector<int>(20, 1)).fluidStates();

    WarningCapture warnings;
    const auto states = fix.compute(eqlnum, {}, {}, pvtnum).fluidStates();
    BOOST_CHECK(warnings.messages.str().find("water-zone cells") == std::string::npos);

    const auto pressure = [](const auto& fs, const unsigned phaseIdx) {
        return Opm::getValue(fs.pressure(phaseIdx));
    };
    constexpr auto water = WaterFluidSystem::waterPhaseIdx;
    constexpr auto oil = WaterFluidSystem::oilPhaseIdx;
    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            BOOST_CHECK_EQUAL(pressure(states[c], oil), pressure(allBrine[c], oil));
            if (c >= 7) {
                BOOST_CHECK_EQUAL(pressure(states[c], water), pressure(allBrine[c], water));
            }
        }
    }

    // Both connate-water columns meet at the contact. Fresh water therefore
    // has the higher pressure just above it because its gradient is shallower.
    const Scalar fresh = pressure(states[6], water);
    const Scalar brine = pressure(allBrine[6], water);
    const Scalar pMid = 0.5 * (fresh + brine) / barsa;
    const Scalar expected = (waterDensity(1150.0, 1.01, 2.5e-5, pMid)
                             - waterDensity(1000.0, 1.03, 4.0e-5, pMid))
                            * gravity * (2035.0 - fix.depths[6]);
    BOOST_CHECK_CLOSE(fresh - brine, expected, 0.1);
}

BOOST_AUTO_TEST_CASE(DatumInTheSameWaterIsAccepted)
{
    // PVT regions that share their water, as when they differ in the rock only,
    // equilibrate as one and need no crossflow warning for either datum.
    constexpr auto sameWater = "PVTW\n"
                               " 75.0 1.03 4.0E-5 0.3 0.0 /\n"
                               " 75.0 1.03 4.0E-5 0.3 0.0 /\n"
                               "DENSITY\n"
                               " 800.0 1000.0 1.0 /\n"
                               " 800.0 1000.0 1.0 /\n";
    const WaterEquilFixture fix(twoWaterRegionsDeck("20*1", "10*1 10*2",
                                                    "EQUIL\n"
                                                    " 2045 150 2035 0 2000 0 /\n"
                                                    " 2060 155 2085 0 2050 0 /\n",
                                                    sameWater));
    const std::vector<int> eqlnum(20, 0);
    std::vector<int> pvtnum(20, 0);
    std::fill(pvtnum.begin() + 10, pvtnum.end(), 1);
    const std::vector<Scalar> connate(20, connateSw);
    const std::vector<Scalar> maxWater(20, 1.0);

    WarningCapture warnings;
    const auto states = fix.compute(eqlnum, connate, maxWater, pvtnum).fluidStates();
    const auto single = fix.compute(eqlnum, connate, maxWater).fluidStates();
    for (std::size_t c = 0; c < states.size(); ++c) {
        for (const auto phaseIdx : {WaterFluidSystem::oilPhaseIdx,
                                    WaterFluidSystem::waterPhaseIdx}) {
            BOOST_CHECK_EQUAL(Opm::getValue(states[c].pressure(phaseIdx)),
                              Opm::getValue(single[c].pressure(phaseIdx)));
        }
    }
    BOOST_CHECK(warnings.messages.str().find("water-zone cells") == std::string::npos);

    const WaterEquilFixture above(twoWaterRegionsDeck("20*1", "10*1 10*2",
                                                      "EQUIL\n"
                                                      " 2010 150 2035 0 2000 0 /\n"
                                                      " 2060 155 2085 0 2050 0 /\n",
                                                      sameWater));
    above.compute(eqlnum, connate, maxWater, pvtnum);
    BOOST_CHECK(warnings.messages.str().find("water-zone cells") == std::string::npos);
}

BOOST_AUTO_TEST_CASE(PvtRegionsMayVaryWithoutWater)
{
    // Without water the PVT regions take no part in the equilibration.
    const EquilFixture fix(withTwoPvtRegions(deckString(
        "EQUIL\n 2010 150 2300 0 2000 0 /\n", "EQLDIMS\n/\n",
        "REGIONS\nPVTNUM\n10*1 10*2 /\n")));
    std::vector<int> pvtnum(20, 0);
    std::fill(pvtnum.begin() + 10, pvtnum.end(), 1);
    const auto states = fix.compute(std::vector<int>(20, 0), {}, {}, pvtnum).fluidStates();
    const auto single = fix.compute(std::vector<int>(20, 0)).fluidStates();
    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_CHECK_EQUAL(Opm::getValue(states[c].pressure(FluidSystem::oilPhaseIdx)),
                          Opm::getValue(single[c].pressure(FluidSystem::oilPhaseIdx)));
    }
}

BOOST_AUTO_TEST_CASE(InvalidPvtnumIsRejected)
{
    const WaterEquilFixture fix(twoWaterRegionsDeck("10*1 10*2", "10*1 10*2"));
    std::vector<int> regions(20, 0);
    std::fill(regions.begin() + 10, regions.end(), 1);
    auto pvtnum = regions;
    pvtnum.back() = 2;
    BOOST_CHECK_THROW(fix.compute(regions, std::vector<Scalar>(20, connateSw),
                                  std::vector<Scalar>(20, 1.0), pvtnum),
                      std::runtime_error);
}

BOOST_AUTO_TEST_CASE(CoincidentContactsKeepTheGasRoot)
{
    // Contacts that coincide leave no liquid: every hydrocarbon cell sits above
    // the gas-oil contact. The datum states the water pressure, so the
    // hydrocarbon is anchored on the contact itself, and the root has to follow
    // the gas just above it rather than the water below.
    const auto hydrocarbonDensity = [](const std::string& composition) {
        const WaterEquilFixture fix(waterDeckString(
            "EQUIL\n 2060 10 2050 0 2050 0 /\n", composition));
        const auto states = fix.compute(std::vector<int>(20, 0),
                                        std::vector<Scalar>(20, connateSw),
                                        std::vector<Scalar>(20, 1.0)).fluidStates();
        BOOST_REQUIRE_EQUAL(states.size(), std::size_t{20});
        return impliedDensity(states[4].pressure(WaterFluidSystem::oilPhaseIdx),
                              states[5].pressure(WaterFluidSystem::oilPhaseIdx));
    };

    // The root COMPVD states outright is the one the inferred root has to match.
    const Scalar stated = hydrocarbonDensity("COMPVD\n 2000 0 0.5 0.5 0 10.0 /\n");
    const Scalar inferred = hydrocarbonDensity("ZMFVD\n 2000 0 0.5 0.5 /\n");
    BOOST_CHECK_LT(stated, 60.0);
    BOOST_CHECK_CLOSE(inferred, stated, 1e-8);
}

BOOST_AUTO_TEST_CASE(DatumOnCoincidentContactsKeepsTheGasRoot)
{
    // The datum may sit exactly on the contacts rather than below them. That
    // depth is no more part of the hydrocarbon than one in the water, so the
    // root still has to follow the gas above it.
    const auto hydrocarbonDensity = [](const std::string& composition) {
        const WaterEquilFixture fix(waterDeckString(
            "EQUIL\n 2050 10 2050 0 2050 0 /\n", composition));
        const auto states = fix.compute(std::vector<int>(20, 0),
                                        std::vector<Scalar>(20, connateSw),
                                        std::vector<Scalar>(20, 1.0)).fluidStates();
        BOOST_REQUIRE_EQUAL(states.size(), std::size_t{20});
        return impliedDensity(states[4].pressure(WaterFluidSystem::oilPhaseIdx),
                              states[5].pressure(WaterFluidSystem::oilPhaseIdx));
    };

    const Scalar stated = hydrocarbonDensity("COMPVD\n 2000 0 0.5 0.5 0 10.0 /\n");
    const Scalar inferred = hydrocarbonDensity("ZMFVD\n 2000 0 0.5 0.5 /\n");
    BOOST_CHECK_LT(stated, 60.0);
    BOOST_CHECK_CLOSE(inferred, stated, 1e-8);
}

BOOST_AUTO_TEST_CASE(CoincidentContactsNeedNoPhaseLabelling)
{
    // Below coinciding contacts there is only water, so a composition that does
    // not vary across the gas-oil contact needs no warning. With the contact
    // above the water the hydrocarbon spans it, and the warning remains.
    const auto warnsAboutLabelling = [](const std::string& equil) {
        const WaterEquilFixture fix(waterDeckString(equil, "COMPVD\n 2000 0 0.5 0.5 0 10.0 /\n"));
        WarningCapture warnings;
        const auto states = fix.compute(std::vector<int>(20, 0),
                                        std::vector<Scalar>(20, connateSw),
                                        std::vector<Scalar>(20, 1.0)).fluidStates();
        BOOST_REQUIRE_EQUAL(states.size(), std::size_t{20});
        return warnings.messages.str().find("phase labeling") != std::string::npos;
    };

    BOOST_CHECK(!warnsAboutLabelling("EQUIL\n 2060 10 2050 0 2050 0 /\n"));
    BOOST_CHECK(warnsAboutLabelling("EQUIL\n 2060 10 2050 0 2030 0 /\n"));
}

BOOST_AUTO_TEST_CASE(WaterEndpointsAreReadPerCell)
{
    // The endpoints come from the scaled saturation functions, so they may
    // differ from cell to cell. Each cell has to take its own, not the value
    // of some other cell.
    std::vector<Scalar> connate(20), maximum(20);
    for (std::size_t c = 0; c < connate.size(); ++c) {
        connate[c] = 0.01 + 0.002 * static_cast<Scalar>(c);
        maximum[c] = 1.00 - 0.003 * static_cast<Scalar>(c);
    }

    const WaterEquilFixture fix(waterDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0), connate, maximum).fluidStates();
    BOOST_REQUIRE_EQUAL(states.size(), connate.size());

    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            const bool belowContact = fix.depths[c] > 2050.0;
            BOOST_CHECK_CLOSE(states[c].saturation(WaterFluidSystem::waterPhaseIdx),
                              belowContact ? maximum[c] : connate[c], 1e-10);
        }
    }
}

BOOST_AUTO_TEST_CASE(WaterEndpointsMustCoverEveryCell)
{
    // A non-empty endpoint vector is read for every cell, so one of the wrong
    // length would be indexed past its end.
    const WaterEquilFixture fix(waterDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n"));
    const std::vector<int> eqlnum(20, 0);
    const std::vector<Scalar> full(20, connateSw);
    const std::vector<Scalar> tooShort(19, connateSw);

    BOOST_CHECK_NO_THROW(fix.compute(eqlnum, full, std::vector<Scalar>(20, 1.0)));

    // The endpoints share a validation block with EQLNUM, so the message has
    // to name the input that is actually wrong.
    const auto namesTheEndpoint = [](const std::string& endpoint) {
        return [endpoint](const std::runtime_error& error) {
            const std::string message = error.what();
            return (message.find(endpoint) != std::string::npos)
                && (message.find("EQLNUM") == std::string::npos);
        };
    };
    BOOST_CHECK_EXCEPTION(fix.compute(eqlnum, tooShort, std::vector<Scalar>(20, 1.0)),
                          std::runtime_error, namesTheEndpoint("connate water"));
    BOOST_CHECK_EXCEPTION(fix.compute(eqlnum, full, std::vector<Scalar>(19, 1.0)),
                          std::runtime_error, namesTheEndpoint("maximum water"));
}

BOOST_AUTO_TEST_CASE(DatumBelowWaterOilContact)
{
    // A datum below the water-oil contact states the pressure of the water, not
    // of the hydrocarbon. The water column is anchored at the datum and hands
    // the hydrocarbon its pressure at the contact, so the datum pressure must
    // appear in the water phase of the cell containing the datum (cell 12,
    // whose centre is at 2062.5 m).
    const WaterEquilFixture fix(waterDeckString("EQUIL\n 2062.5 200 2050 0 2000 0 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0),
                                    std::vector<Scalar>(20, connateSw),
                                    std::vector<Scalar>(20, 1.0)).fluidStates();

    BOOST_CHECK_CLOSE(states[12].pressure(WaterFluidSystem::waterPhaseIdx),
                      200.0 * barsa, 1e-8);

    // The hydrocarbon above the contact is lighter, so its pressure has fallen
    // below the datum value, and it keeps only the connate water.
    BOOST_CHECK_LT(states[0].pressure(WaterFluidSystem::oilPhaseIdx), 200.0 * barsa);
    BOOST_CHECK_CLOSE(states[0].saturation(WaterFluidSystem::waterPhaseIdx),
                      connateSw, 1e-10);
}

BOOST_AUTO_TEST_CASE(WaterOilCapillaryPressureIsPreserved)
{
    // Retain both pressure columns even in the water zone. A separate reference
    // pressure gives the pressure the flash starts from. Exercise both
    // directions of anchoring the columns at the contact.
    for (const Scalar datum : std::array{2010.0, 2062.5}) {
        BOOST_TEST_CONTEXT("Datum depth " << datum) {
            const WaterEquilFixture fix(waterDeckString(
                "EQUIL\n " + std::to_string(datum) + " 150 2052.5 10 2000 0 /\n"));
            const auto initial = fix.compute(std::vector<int>(20, 0),
                                              std::vector<Scalar>(20, connateSw),
                                              std::vector<Scalar>(20, 0.8));
            const auto& states = initial.fluidStates();
            const auto& referencePressures = initial.referencePressures();
            BOOST_REQUIRE_EQUAL(referencePressures.size(), states.size());

            const auto& contact = states[10];
            BOOST_CHECK_CLOSE(contact.pressure(WaterFluidSystem::oilPhaseIdx)
                                  - contact.pressure(WaterFluidSystem::waterPhaseIdx),
                              10.0 * barsa, 1e-6);

            // The hydrocarbon keeps its own, lighter gradient below the contact.
            const Scalar rhoHc = impliedDensity(states[15].pressure(WaterFluidSystem::oilPhaseIdx),
                                                states[16].pressure(WaterFluidSystem::oilPhaseIdx));
            const Scalar rhoWater = impliedDensity(states[15].pressure(WaterFluidSystem::waterPhaseIdx),
                                                   states[16].pressure(WaterFluidSystem::waterPhaseIdx));
            BOOST_CHECK_GT(rhoWater, rhoHc);
            for (std::size_t c = 0; c < states.size(); ++c) {
                const auto phase = fix.depths[c] > 2052.5 ? WaterFluidSystem::waterPhaseIdx
                                                         : WaterFluidSystem::oilPhaseIdx;
                BOOST_CHECK_EQUAL(referencePressures[c], states[c].pressure(phase));
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(WaterContactBelowCells)
{
    // With the datum at the last cell centre, querying a deeper contact used to
    // evaluate a zero-length interval. Adding a cell at that contact must not
    // change the pressures of the original cells, for any integration path.
    const std::array decks{
        waterDeckString("EQUIL\n 2097.5 150 2200 0 2000 0 /\n"),
        waterDeckString("EQUIL\n 2097.5 150 2200 0 2097.5 0 3* 3 /\n"),
        waterDeckString("EQUIL\n 2097.5 150 2200 0 2050 0 /\n",
                        "COMPVD\n 2000 0 1 0 0 100\n"
                        " 2050 0 0.3 0.7 1 100\n"
                        " 2100 0 0.3 0.7 1 100 /\n")};
    for (std::size_t path = 0; path < decks.size(); ++path) {
        BOOST_TEST_CONTEXT("Integration path " << path) {
            WaterEquilFixture fix(decks[path]);
            const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();
            fix.depths.back() = 2200.0;
            const auto expected = fix.compute(std::vector<int>(20, 0)).fluidStates();

            for (std::size_t c = 0; c + 1 < states.size(); ++c) {
                for (unsigned phase = 0; phase < WaterFluidSystem::numPhases; ++phase) {
                    BOOST_TEST_CONTEXT("Cell " << c << ", phase " << phase) {
                        BOOST_CHECK(std::isfinite(states[c].pressure(phase)));
                        BOOST_CHECK_CLOSE(states[c].pressure(phase),
                                          expected[c].pressure(phase), 1e-8);
                    }
                }
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(WaterContactAboveCells)
{
    // The water-anchored path must also integrate all the way to an off-grid
    // contact before handing its pressure to the hydrocarbon column.
    WaterEquilFixture fix(waterDeckString("EQUIL\n 2002.5 150 1900 0 1800 0 /\n"));
    const auto states = fix.compute(std::vector<int>(20, 0)).fluidStates();
    fix.depths.front() = 1900.0;
    const auto expected = fix.compute(std::vector<int>(20, 0)).fluidStates();

    for (std::size_t c = 1; c < states.size(); ++c) {
        for (unsigned phase = 0; phase < WaterFluidSystem::numPhases; ++phase) {
            BOOST_TEST_CONTEXT("Cell " << c << ", phase " << phase) {
                BOOST_CHECK(std::isfinite(states[c].pressure(phase)));
                BOOST_CHECK_CLOSE(states[c].pressure(phase),
                                  expected[c].pressure(phase), 1e-8);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(Type1WarnsAboutTwoPhaseCells)
{
    // Type 1 integrates this column with the liquid root. At 200 bar the six
    // methane-rich cells at the top lie below their bubble point, so the flash
    // splits them. At 245 bar only the top cell does, and at 300 bar none.
    for (const auto& [pressure, numSplit, report] :
         {std::tuple{"200", std::size_t{6}, "cells between 2002.50 m and 2027.50 m split"},
          std::tuple{"245", std::size_t{1}, "cells at 2002.50 m split"},
          std::tuple{"300", std::size_t{0}, "split into gas and liquid"}}) {
        BOOST_TEST_CONTEXT("Datum pressure " << pressure << " bar") {
            const EquilFixture fix(deckString("EQUIL\n 2050 " + std::string{pressure}
                                              + " 2300 0 2000 0 /\n"));
            WarningCapture warnings;
            const auto computer = fix.compute(std::vector<int>(20, 0));
            reportFlashedCells(fix, computer);
            BOOST_REQUIRE_EQUAL(supersaturatedDepths(fix, computer).size(), numSplit);
            BOOST_CHECK_EQUAL(warnings.messages.str().find(report) != std::string::npos,
                              numSplit > 0);
        }
    }
}

BOOST_AUTO_TEST_CASE(SwatinitWaterIsHeldByTheScaledCapillaryPressure)
{
    // Above the water-oil contact at 2050 m each cell takes its SWATINIT water,
    // and its capillary pressure curve is scaled to hold that water at the
    // pressure difference between the hydrocarbon and the water. Below the
    // contact the water pressure exceeds the hydrocarbon pressure, so the water
    // fills the pore space and the curve keeps its input scale.
    const WaterEquilFixture fix(swatinitDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n",
                                                   "20*0.3"));
    MaterialLawManager manager;
    initMaterialLaw(manager, fix.eclState, fix.depths.size());
    const Scalar inputMaxPcow = manager.oilWaterScaledEpsInfoDrainage(0).maxPcow;
    BOOST_REQUIRE_CLOSE(inputMaxPcow, 2.0 * barsa, 1e-10);

    const auto states = fix.compute(std::vector<int>(20, 0),
                                    std::vector<Scalar>(20, swatinitConnateSw),
                                    std::vector<Scalar>(20, 1.0),
                                    /*pvtnum=*/{},
                                    /*eosnum=*/{},
                                    std::vector<Scalar>(20, 0.3),
                                    swatinitScaling(manager)).fluidStates();

    for (unsigned c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            const auto& fs = states[c];
            if (fix.depths[c] > 2050.0) {
                BOOST_CHECK_CLOSE(fs.saturation(WaterFluidSystem::waterPhaseIdx), 1.0, 1e-10);
                BOOST_CHECK_EQUAL(manager.oilWaterScaledEpsInfoDrainage(c).maxPcow,
                                  inputMaxPcow);
            }
            else {
                BOOST_CHECK_CLOSE(fs.saturation(WaterFluidSystem::waterPhaseIdx), 0.3, 1e-10);
                BOOST_CHECK_CLOSE(fs.saturation(WaterFluidSystem::oilPhaseIdx), 0.7, 1e-10);
                BOOST_CHECK_CLOSE(waterOilPc(manager, c, 0.3),
                                  fs.pressure(WaterFluidSystem::oilPhaseIdx)
                                      - fs.pressure(WaterFluidSystem::waterPhaseIdx),
                                  1e-8);
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(CompvdTwoZoneWarnsAboutSplitGapCells)
{
    // At 300 bar the vapour and liquid rows are single-phase, but the blends
    // between them above the contact at 2050 m are not. The deeper three of
    // those gas-zone cells lie below their bubble point rather than a dew point.
    // The upper two of them split mostly into vapour and the lower two mostly
    // into liquid; the warning gives the share of the smaller phase.
    const EquilFixture fix(deckString(
        "EQUIL\n 2072.5 300 2300 0 2050 0 /\n", "EQLDIMS\n/\n", "",
        "COMPVD\n"
        " 2000   0 0.95 0.05  0  150.0\n"
        " 2030   0 0.95 0.05  0  150.0\n"
        " 2070   0 0.60 0.40  1  150.0\n"
        " 2100   0 0.40 0.60  1  150.0 /\n"));
    WarningCapture warnings;
    const auto computer = fix.compute(std::vector<int>(20, 0));
    reportFlashedCells(fix, computer);
    const auto split = supersaturatedDepths(fix, computer);
    BOOST_REQUIRE_EQUAL(split.size(), std::size_t{4});
    BOOST_CHECK_EQUAL(split.front(), 2032.5);
    BOOST_CHECK_EQUAL(split.back(), 2047.5);
    const auto messages = warnings.messages.str();
    BOOST_CHECK(messages.find("cells between 2032.50 m and 2047.50 m split into gas and liquid "
                              "at their initial pressure, with the smaller phase holding ")
                != std::string::npos);
    // The shares follow the flash numerics, so they are checked to 1% rather
    // than to their last printed digit.
    const auto [least, most] = reportedShares(messages);
    BOOST_CHECK_CLOSE(least, 7.72, 1.0);
    BOOST_CHECK_CLOSE(most, 38.9, 1.0);
}

BOOST_AUTO_TEST_CASE(TwoPhaseWarningEndsAtTheWaterContact)
{
    // At 50 bar every cell lies below its bubble point, but below the
    // water-oil contact at 2050 m the pore space holds water.
    const WaterEquilFixture fix(waterDeckString("EQUIL\n 2010 50 2050 0 2000 0 /\n"));
    WarningCapture warnings;
    const auto computer = fix.compute(std::vector<int>(20, 0));
    std::vector<int> checked(20, -1);
    std::fill_n(checked.begin(), 10, 0);
    BOOST_CHECK_EQUAL_COLLECTIONS(computer.twoPhaseCheckRegions().begin(),
                                  computer.twoPhaseCheckRegions().end(),
                                  checked.begin(), checked.end());
    reportFlashedCells(fix, computer);
    BOOST_REQUIRE_EQUAL(supersaturatedDepths(fix, computer).size(), std::size_t{20});
    BOOST_CHECK(warnings.messages.str().find("cells between 2002.50 m and 2047.50 m split "
                                             "into gas and liquid") != std::string::npos);
}

BOOST_AUTO_TEST_CASE(Type3GasCapIsNotReportedAsTwoPhase)
{
    // Type 3 fills the gas cap with the vapour in equilibrium with the contact
    // liquid. The pressure falls above the contact, taking that vapour just
    // below its dew point, so every such gas cap splits slightly. Only type 1
    // is reported.
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2050 0 3* 3 /\n"));
    WarningCapture warnings;
    const auto computer = fix.compute(std::vector<int>(20, 0));
    BOOST_CHECK(std::ranges::all_of(computer.twoPhaseCheckRegions(),
                                    [](const int region) { return region < 0; }));
    reportFlashedCells(fix, computer);
    BOOST_REQUIRE(!supersaturatedDepths(fix, computer).empty());
    BOOST_CHECK(warnings.messages.str().find("split into gas and liquid") == std::string::npos);
}

BOOST_AUTO_TEST_CASE(SaturatedType1GasCapIsNotReportedAsTwoPhase)
{
    // Type 1 with the gas cap type 3 builds: the vapour rows hold the vapour in
    // equilibrium with the contact liquid, and the datum at the contact holds
    // the bubble point of that liquid. The pressure falls above the contact, so
    // every gas cell condenses a liquid mole fraction of about 1e-4, too little
    // to report.
    const CompVec liquid{0.0, 0.5, 0.5};
    Scalar psat{};
    CompVec vapour{};
    // A fixture sets up the fluid system that the bubble point needs.
    const EquilFixture init(deckString("EQUIL\n 2050 150 2300 0 2050 0 /\n"));
    BOOST_REQUIRE(SatP::bubblePressure(liquid, 373.15, /*eosRegionIdx=*/0, psat, vapour));

    const std::string vapourRow = std::to_string(vapour[0]) + " " + std::to_string(vapour[1])
                                  + " " + std::to_string(vapour[2]) + "  0  150.0\n";
    const EquilFixture fix(deckString(
        "EQUIL\n 2050 " + std::to_string(psat / barsa) + " 2300 0 2050 0 /\n",
        "EQLDIMS\n/\n", "",
        "COMPVD\n"
        " 2000   " + vapourRow +
        " 2049.5 " + vapourRow +
        " 2050.5 0 0.5 0.5  1  150.0\n"
        " 2100   0 0.3 0.7  1  150.0 /\n"));
    WarningCapture warnings;
    const auto computer = fix.compute(std::vector<int>(20, 0));
    reportFlashedCells(fix, computer);
    const auto split = supersaturatedDepths(fix, computer);
    BOOST_REQUIRE_EQUAL(split.size(), std::size_t{10});
    BOOST_CHECK_EQUAL(split.back(), 2047.5);
    BOOST_CHECK(warnings.messages.str().find("split into gas and liquid") == std::string::npos);
}

BOOST_AUTO_TEST_CASE(SwatinitBelowTheConnateWaterKeepsTheConnateWater)
{
    // No cell holds less than its connate water, so SWATINIT below it raises
    // the water to the connate saturation. The scaled curve then reaches the
    // pressure difference between the hydrocarbon and the water there, but
    // never exceeds the input maximum of 2 bar.
    const Scalar maxPc = 2.0 * barsa;
    const WaterEquilFixture fix(swatinitDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n",
                                                   "20*0.05"));
    MaterialLawManager manager;
    initMaterialLaw(manager, fix.eclState, fix.depths.size());

    const auto states = fix.compute(std::vector<int>(20, 0),
                                    std::vector<Scalar>(20, swatinitConnateSw),
                                    std::vector<Scalar>(20, 1.0),
                                    /*pvtnum=*/{},
                                    /*eosnum=*/{},
                                    std::vector<Scalar>(20, 0.05),
                                    swatinitScaling(manager)).fluidStates();

    std::array<int, 2> numCells{}; // Cells below and above the input maximum.
    for (unsigned c = 0; fix.depths[c] < 2050.0; ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            const auto& fs = states[c];
            const Scalar pcow = fs.pressure(WaterFluidSystem::oilPhaseIdx)
                              - fs.pressure(WaterFluidSystem::waterPhaseIdx);
            ++numCells[pcow > maxPc];
            BOOST_CHECK_CLOSE(fs.saturation(WaterFluidSystem::waterPhaseIdx),
                              swatinitConnateSw, 1e-10);
            BOOST_CHECK_CLOSE(waterOilPc(manager, c, swatinitConnateSw),
                              std::min(pcow, maxPc), 1e-8);
        }
    }
    BOOST_CHECK_GT(numCells[0], 0);
    BOOST_CHECK_GT(numCells[1], 0);
}

BOOST_AUTO_TEST_CASE(SwatinitNeedsCapillaryPressure)
{
    // Without capillary pressure no curve can hold the SWATINIT water, so each
    // cell reads its water off the flat curve: the saturation end point on its
    // side of the contact.
    const WaterEquilFixture fix(swatinitDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n",
                                                   "20*0.3", /*capillaryPressure=*/false));
    MaterialLawManager manager;
    initMaterialLaw(manager, fix.eclState, fix.depths.size());

    const auto states = fix.compute(std::vector<int>(20, 0),
                                    std::vector<Scalar>(20, swatinitConnateSw),
                                    std::vector<Scalar>(20, 1.0),
                                    /*pvtnum=*/{},
                                    /*eosnum=*/{},
                                    std::vector<Scalar>(20, 0.3),
                                    swatinitScaling(manager)).fluidStates();

    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            BOOST_CHECK_CLOSE(states[c].saturation(WaterFluidSystem::waterPhaseIdx),
                              (fix.depths[c] > 2050.0) ? 1.0 : swatinitConnateSw, 1e-10);
        }
    }
}

BOOST_AUTO_TEST_CASE(SwatinitAtTheMaximumWaterIsReadOffTheCurve)
{
    // The curve has no capillary pressure at full water saturation, so no
    // scaling holds it above the contact. The curve keeps its input scale and
    // gives each cell its water, close to full saturation next to the contact.
    const WaterEquilFixture fix(swatinitDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n",
                                                   "20*1.0"));
    MaterialLawManager manager;
    initMaterialLaw(manager, fix.eclState, fix.depths.size());

    const auto states = fix.compute(std::vector<int>(20, 0),
                                    std::vector<Scalar>(20, swatinitConnateSw),
                                    std::vector<Scalar>(20, 1.0),
                                    /*pvtnum=*/{},
                                    /*eosnum=*/{},
                                    std::vector<Scalar>(20, 1.0),
                                    swatinitScaling(manager)).fluidStates();

    for (unsigned c = 0; fix.depths[c] < 2050.0; ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            BOOST_CHECK_CLOSE(manager.oilWaterScaledEpsInfoDrainage(c).maxPcow,
                              2.0 * barsa, 1e-10);
            checkWaterOnCurve(manager, c, states[c]);
        }
    }
    BOOST_CHECK_GT(states[9].saturation(WaterFluidSystem::waterPhaseIdx), 0.5);
}

BOOST_AUTO_TEST_CASE(WaterFilledCellsStartTheFlashFromTheWaterColumn)
{
    // The model takes the water pressure as the flash pressure less the
    // water-oil capillary pressure. Where the water fills its maximum
    // saturation, the flash therefore starts from the water column plus the
    // capillary pressure there, the 0.5 bar this curve keeps at full water
    // saturation. That includes the cells above the contact where the
    // hydrocarbon pressure exceeds the water pressure by less than this.
    // Elsewhere the flash starts from the hydrocarbon column, and the fluid
    // states keep both columns.
    const Scalar pcAtFullWater = 0.5 * barsa;
    const WaterEquilFixture fix(deckString("EQUIL\n 2010 150 2050 0 2000 0 /\n",
                                           "EQLDIMS\n/\n", "",
                                           "ZMFVD\n 2000 0 0.7 0.3\n 2100 0 0.3 0.7 /\n",
                                           "RTEMP\n100\n/\n",
                                           "OIL\nGAS\nWATER\n",
                                           "SWFN\n 0.1 0.0 2.0\n 0.5 0.2 1.0\n 1.0 1.0 0.5 /\n"
                                           "SGFN\n 0.0 0.0 0.0\n 0.9 1.0 0.0 /\n"
                                           "SOF3\n 0.0 0.0 0.0\n 0.9 1.0 1.0 /\n"));
    MaterialLawManager manager;
    initMaterialLaw(manager, fix.eclState, fix.depths.size());
    const auto waterOilPc =
        Opm::EQUIL::Comp::waterOilCapillaryPressure<WaterFluidSystem>(manager);
    BOOST_CHECK_CLOSE(waterOilPc(0, 1.0), pcAtFullWater, 1e-10);
    BOOST_CHECK_CLOSE(waterOilPc(0, 0.5), 1.0 * barsa, 1e-10);

    const auto computer = fix.compute(std::vector<int>(20, 0),
                                      std::vector<Scalar>(20, swatinitConnateSw),
                                      std::vector<Scalar>(20, 1.0),
                                      /*pvtnum=*/{},
                                      /*eosnum=*/{},
                                      /*swatinit=*/{},
                                      /*scaleSwatinit=*/{},
                                      /*numSamplePoints=*/100,
                                      waterOilPc);
    const auto& states = computer.fluidStates();
    const auto& flashPressures = computer.referencePressures();
    int numFilledAboveContact = 0;
    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            const auto& fs = states[c];
            const Scalar sw = fs.saturation(WaterFluidSystem::waterPhaseIdx);
            if (fix.depths[c] > 2050.0) {
                BOOST_CHECK_CLOSE(sw, 1.0, 1e-10);
            }
            if (sw > 1.0 - 1.0e-6) {
                BOOST_CHECK_CLOSE(flashPressures[c],
                                  fs.pressure(WaterFluidSystem::waterPhaseIdx) + pcAtFullWater,
                                  1e-10);
                numFilledAboveContact += (fix.depths[c] < 2050.0);
            }
            else {
                BOOST_CHECK_EQUAL(flashPressures[c], fs.pressure(WaterFluidSystem::oilPhaseIdx));
            }
        }
    }
    BOOST_CHECK_GT(numFilledAboveContact, 0);
}

BOOST_AUTO_TEST_CASE(WithoutSwatinitTheWaterIsReadOffTheCurve)
{
    // Without SWATINIT a cell above the contact takes the water at which its
    // capillary pressure curve meets the hydrocarbon pressure less the water
    // pressure, or its connate water where the curve stays below that
    // difference. In the transition zone the model's water pressure, the
    // flash pressure less the capillary pressure, is then the water column.
    const WaterEquilFixture fix(swatinitDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n",
                                                   /*swatinit=*/""));
    MaterialLawManager manager;
    initMaterialLaw(manager, fix.eclState, fix.depths.size());

    const auto computer =
        fix.compute(std::vector<int>(20, 0),
                    std::vector<Scalar>(20, swatinitConnateSw),
                    std::vector<Scalar>(20, 1.0),
                    /*pvtnum=*/{},
                    /*eosnum=*/{},
                    /*swatinit=*/{},
                    /*scaleSwatinit=*/{},
                    /*numSamplePoints=*/100,
                    Opm::EQUIL::Comp::waterOilCapillaryPressure<WaterFluidSystem>(manager));
    const auto& states = computer.fluidStates();
    const auto& flashPressures = computer.referencePressures();
    std::array<int, 2> numCells{}; // At the connate water and in the transition zone.
    for (unsigned c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            const auto& fs = states[c];
            const Scalar sw = fs.saturation(WaterFluidSystem::waterPhaseIdx);
            if (fix.depths[c] > 2050.0) {
                BOOST_CHECK_CLOSE(sw, 1.0, 1e-10);
            }
            else {
                checkWaterOnCurve(manager, c, fs);
                BOOST_CHECK_EQUAL(flashPressures[c], fs.pressure(WaterFluidSystem::oilPhaseIdx));
                const bool inTransition = sw > swatinitConnateSw;
                ++numCells[inTransition];
                if (inTransition) {
                    BOOST_CHECK_CLOSE(flashPressures[c] - waterOilPc(manager, c, sw),
                                      fs.pressure(WaterFluidSystem::waterPhaseIdx), 1e-8);
                }
            }
        }
    }
    BOOST_CHECK_GT(numCells[0], 0);
    BOOST_CHECK_GT(numCells[1], 0);
}

BOOST_AUTO_TEST_CASE(ConstantCapillaryPressureKeepsASharpContact)
{
    // A curve without capillary pressure has no transition zone: the cells
    // take their connate water above the contact and their maximum water
    // below it.
    const WaterEquilFixture fix(swatinitDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n",
                                                   /*swatinit=*/"",
                                                   /*capillaryPressure=*/false));
    MaterialLawManager manager;
    initMaterialLaw(manager, fix.eclState, fix.depths.size());

    const auto states =
        fix.compute(std::vector<int>(20, 0),
                    std::vector<Scalar>(20, swatinitConnateSw),
                    std::vector<Scalar>(20, 1.0),
                    /*pvtnum=*/{},
                    /*eosnum=*/{},
                    /*swatinit=*/{},
                    /*scaleSwatinit=*/{},
                    /*numSamplePoints=*/100,
                    Opm::EQUIL::Comp::waterOilCapillaryPressure<WaterFluidSystem>(manager))
        .fluidStates();
    for (std::size_t c = 0; c < states.size(); ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            BOOST_CHECK_CLOSE(states[c].saturation(WaterFluidSystem::waterPhaseIdx),
                              (fix.depths[c] > 2050.0) ? 1.0 : swatinitConnateSw, 1e-10);
        }
    }
}

BOOST_AUTO_TEST_CASE(PpcwmaxCapsTheScaledCapillaryPressure)
{
    // The input curve holds the SWATINIT water of 0.3 at 1.25 bar, so holding
    // it at the hydrocarbon pressure less the water pressure scales the curve
    // to a maximum of 1.6 times that difference. PPCWMAX caps the maximum at
    // 2.5 bar, above the 2 bar input maximum as the keyword requires, and the
    // capped cells take the water their capped curve gives.
    const Scalar ppcwmax = 2.5 * barsa;
    const WaterEquilFixture fix(swatinitDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n",
                                                   "20*0.3", /*capillaryPressure=*/true,
                                                   "PPCWMAX\n 2.5 NO /\n"));
    MaterialLawManager manager;
    initMaterialLaw(manager, fix.eclState, fix.depths.size());

    const auto states = fix.compute(std::vector<int>(20, 0),
                                    std::vector<Scalar>(20, swatinitConnateSw),
                                    std::vector<Scalar>(20, 1.0),
                                    /*pvtnum=*/{},
                                    /*eosnum=*/{},
                                    std::vector<Scalar>(20, 0.3),
                                    swatinitScaling(manager)).fluidStates();

    std::array<int, 2> numCells{}; // Uncapped and capped cells.
    for (unsigned c = 0; fix.depths[c] < 2050.0; ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            const auto& fs = states[c];
            const Scalar pcow = fs.pressure(WaterFluidSystem::oilPhaseIdx)
                              - fs.pressure(WaterFluidSystem::waterPhaseIdx);
            const auto& eps = manager.oilWaterScaledEpsInfoDrainage(c);
            const bool capped = 1.6 * pcow > ppcwmax;
            ++numCells[capped];
            BOOST_CHECK_CLOSE(eps.Swl, swatinitConnateSw, 1e-10);
            if (capped) {
                BOOST_CHECK_CLOSE(eps.maxPcow, ppcwmax, 1e-10);
                BOOST_CHECK_LT(fs.saturation(WaterFluidSystem::waterPhaseIdx), 0.3);
                checkWaterOnCurve(manager, c, fs);
            }
            else {
                BOOST_CHECK_CLOSE(eps.maxPcow, 1.6 * pcow, 1e-8);
                BOOST_CHECK_CLOSE(fs.saturation(WaterFluidSystem::waterPhaseIdx), 0.3, 1e-10);
            }
        }
    }
    BOOST_CHECK_GT(numCells[0], 0);
    BOOST_CHECK_GT(numCells[1], 0);
}

BOOST_AUTO_TEST_CASE(PpcwmaxCanRaiseTheConnateWaterInstead)
{
    // As above, but the capped cells take the SWATINIT water as their connate
    // water instead. Their curve keeps the input maximum of 2 bar, so they hold
    // that water where the hydrocarbon pressure less the water pressure reaches
    // the maximum, and read more water off the curve below it.
    const Scalar maxPc = 2.0 * barsa;
    const Scalar ppcwmax = 2.5 * barsa;
    const WaterEquilFixture fix(swatinitDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n",
                                                   "20*0.3", /*capillaryPressure=*/true,
                                                   "PPCWMAX\n 2.5 YES /\n"));
    MaterialLawManager manager;
    initMaterialLaw(manager, fix.eclState, fix.depths.size());

    const auto states = fix.compute(std::vector<int>(20, 0),
                                    std::vector<Scalar>(20, swatinitConnateSw),
                                    std::vector<Scalar>(20, 1.0),
                                    /*pvtnum=*/{},
                                    /*eosnum=*/{},
                                    std::vector<Scalar>(20, 0.3),
                                    swatinitScaling(manager)).fluidStates();

    // Uncapped cells, and capped cells below and above the input maximum.
    std::array<int, 3> numCells{};
    for (unsigned c = 0; fix.depths[c] < 2050.0; ++c) {
        BOOST_TEST_CONTEXT("Cell " << c) {
            const auto& fs = states[c];
            const Scalar pcow = fs.pressure(WaterFluidSystem::oilPhaseIdx)
                              - fs.pressure(WaterFluidSystem::waterPhaseIdx);
            const auto& eps = manager.oilWaterScaledEpsInfoDrainage(c);
            const bool capped = 1.6 * pcow > ppcwmax;
            ++numCells[capped ? 1 + (pcow > maxPc) : 0];
            if (capped) {
                BOOST_CHECK_CLOSE(eps.Swl, 0.3, 1e-10);
                BOOST_CHECK_CLOSE(eps.maxPcow, maxPc, 1e-10);
                checkWaterOnCurve(manager, c, fs);
            }
            else {
                BOOST_CHECK_CLOSE(eps.Swl, swatinitConnateSw, 1e-10);
                BOOST_CHECK_CLOSE(eps.maxPcow, 1.6 * pcow, 1e-8);
                BOOST_CHECK_CLOSE(fs.saturation(WaterFluidSystem::waterPhaseIdx), 0.3, 1e-10);
            }
        }
    }
    BOOST_CHECK_GT(numCells[0], 0);
    BOOST_CHECK_GT(numCells[1], 0);
    BOOST_CHECK_GT(numCells[2], 0);
}

BOOST_AUTO_TEST_CASE(SwatinitMustCoverEveryCellAndComeWithItsScaling)
{
    const WaterEquilFixture fix(swatinitDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n",
                                                   "20*0.3"));
    MaterialLawManager manager;
    initMaterialLaw(manager, fix.eclState, fix.depths.size());
    const std::vector<int> eqlnum(20, 0);
    const std::vector<Scalar> connate(20, swatinitConnateSw);
    const std::vector<Scalar> maximum(20, 1.0);

    const auto mentions = [](const std::string& text) {
        return [text](const std::runtime_error& error) {
            return std::string{error.what()}.find(text) != std::string::npos;
        };
    };
    BOOST_CHECK_EXCEPTION(fix.compute(eqlnum, connate, maximum, /*pvtnum=*/{}, /*eosnum=*/{},
                                      std::vector<Scalar>(19, 0.3), swatinitScaling(manager)),
                          std::runtime_error, mentions("SWATINIT water"));
    BOOST_CHECK_EXCEPTION(fix.compute(eqlnum, connate, maximum, /*pvtnum=*/{}, /*eosnum=*/{},
                                      std::vector<Scalar>(20, 0.3)),
                          std::runtime_error, mentions("capillary pressure scaling"));
}

namespace {

using ReportRow = Opm::EQUIL::Comp::CompositionVersusDepthRow<Scalar, 3>;
using ReportColumn = Scalar ReportRow::*;

constexpr std::size_t numReportDepths = 50;

// How closely a report column interpolated between rows meets a pressure of
// the cells. The report integrates its columns over its own depths, which
// moves them by up to 1.5e-4 bar from the cells' with the default sample
// points.
constexpr Scalar reportPressureTolerance = 2.0e-4 * barsa;

// The composition versus depth report rows of a single region spanning the
// column, with the given water end-points.
template <class Computer>
std::vector<ReportRow> solvdRows(const Computer& computer,
                                 const Scalar swl = 0.0,
                                 const Scalar swu = 1.0)
{
    using ReportRegion = typename Computer::ReportRegion;
    const std::vector<ReportRegion> regions{ReportRegion{2000.0, 2100.0, swl, swu, 0}};
    auto rows = computer.compositionVersusDepth(regions);
    BOOST_REQUIRE_EQUAL(rows.size(), std::size_t{1});
    BOOST_REQUIRE_EQUAL(rows.front().size(), numReportDepths);
    return std::move(rows.front());
}

// The depth of report row i of a column from 2000 m to 2100 m.
Scalar reportDepth(const std::size_t i)
{
    return 2000.0 + 100.0 * static_cast<Scalar>(i) / (numReportDepths - 1);
}

// A column of the rows interpolated linearly to a depth between two rows.
Scalar atDepth(const std::vector<ReportRow>& rows,
               const ReportColumn column,
               const Scalar depth)
{
    const auto above = std::ranges::find_if(rows, [depth](const auto& row) {
        return row.depth > depth;
    }) - 1;
    const auto& upper = *above;
    const auto& lower = *(above + 1);
    const Scalar t = (depth - upper.depth) / (lower.depth - upper.depth);
    return (1.0 - t) * upper.*column + t * lower.*column;
}

// Check that the pressure of a column rises with depth as its density
// implies, over every ten rows from row first up to row last. The density is
// that of the column only where the column sets the pressure.
void checkHydrostatic(const std::vector<ReportRow>& rows,
                      const ReportColumn pressure,
                      const ReportColumn density,
                      const std::size_t first = 0,
                      const std::size_t last = numReportDepths - 1)
{
    for (std::size_t i = first; i + 10 <= last; i += 10) {
        Scalar meanDensity = 0.0;
        for (std::size_t j = i; j < i + 10; ++j) {
            meanDensity += 0.5 * (rows[j].*density + rows[j + 1].*density) / 10.0;
        }
        const Scalar implied = (rows[i + 10].*pressure - rows[i].*pressure)
                             / (gravity * (rows[i + 10].depth - rows[i].depth));
        BOOST_TEST_CONTEXT("Rows " << i << " to " << i + 10) {
            BOOST_CHECK_CLOSE(implied, meanDensity, 0.01);
        }
    }
}

// The numbers on each line of a printed report that holds numbers only, in
// order: the rows of the main table followed by those of the oil, gas and
// total compositions.
std::vector<std::vector<Scalar>> printedRows(const std::string& report)
{
    std::vector<std::vector<Scalar>> rows;
    std::istringstream lines(report);
    std::string line;
    while (std::getline(lines, line)) {
        std::istringstream fields(line);
        std::vector<Scalar> row;
        Scalar value{};
        while (fields >> value) {
            row.push_back(value);
        }
        // Headings, units and rules do not consist of numbers alone.
        if (!row.empty() && fields.eof()) {
            rows.push_back(std::move(row));
        }
    }
    return rows;
}

// A printed value is the value rounded to the given number of decimals.
void checkPrinted(const Scalar printed, const Scalar value, const int decimals)
{
    BOOST_CHECK_LE(std::abs(printed - value), 0.5 * std::pow(10.0, -decimals) + 1.0e-9);
}

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(SolvdReportOfType1Column)
{
    // A single liquid column with the total composition of ZMFVD: the oil and
    // gas columns coincide, and all three compositions are the total
    // composition. Type 1 reports no bubble point, and ZMFVD states no
    // saturation pressure.
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2000 0 /\n"));
    const auto computer = fix.compute(std::vector<int>(20, 0));
    const auto rows = solvdRows(computer);

    for (std::size_t i = 0; i < numReportDepths; ++i) {
        BOOST_TEST_CONTEXT("Row " << i) {
            const auto& row = rows[i];
            BOOST_CHECK_CLOSE(row.depth, reportDepth(i), 1.0e-12);
            BOOST_CHECK_EQUAL(row.poil, row.pgas);
            BOOST_CHECK_EQUAL(row.deno, row.deng);
            BOOST_CHECK_EQUAL(row.pwat, 0.0);
            BOOST_CHECK_EQUAL(row.denw, 0.0);
            BOOST_CHECK_EQUAL(row.soil, 1.0);
            BOOST_CHECK_EQUAL(row.swat, 0.0);
            BOOST_CHECK_EQUAL(row.sgas, 0.0);
            BOOST_CHECK_EQUAL(row.psat, 0.0);
            BOOST_CHECK_EQUAL(row.statedPsat, 0.0);
            const CompVec z = tableComposition(reportDepth(i));
            for (int comp = 0; comp < 3; ++comp) {
                BOOST_CHECK_SMALL(row.oil[comp] - z[comp], 1.0e-12);
                BOOST_CHECK_EQUAL(row.gas[comp], row.oil[comp]);
                BOOST_CHECK_EQUAL(row.total[comp], row.oil[comp]);
            }
        }
    }

    // The report extends the column the cells hold, from the top to the bottom
    // of the region.
    for (std::size_t c = 0; c < fix.depths.size(); ++c) {
        BOOST_CHECK_SMALL(atDepth(rows, &ReportRow::poil, fix.depths[c])
                          - computer.referencePressures()[c], reportPressureTolerance);
    }

    // Its pressure gradient follows its density.
    checkHydrostatic(rows, &ReportRow::poil, &ReportRow::deno);
}

BOOST_AUTO_TEST_CASE(SolvdReportOfType3GasCap)
{
    // The gas cap over the contact at 2050 m holds the vapour in equilibrium
    // with the contact liquid. Above the contact the report gives that liquid
    // and its bubble point; below it, the liquid of each depth with its own
    // bubble point and incipient vapour. The oil and gas columns meet at the
    // contact, so the lighter gas lies above the oil pressure over it and
    // below it under it. Past the contact each column carries the composition
    // reported for its phase: the oil column the contact liquid, and the gas
    // column the incipient vapour.
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2050 0 3* 3 /\n"));
    const auto computer = fix.compute(std::vector<int>(20, 0));
    const auto rows = solvdRows(computer);

    constexpr unsigned eosRegionIdx = 0;
    const CompVec contactLiquid = tableComposition(2050.0);
    Scalar contactPsat{};
    CompVec contactVapour{};
    BOOST_REQUIRE(SatP::bubblePressure(contactLiquid, 373.15, eosRegionIdx,
                                       contactPsat, contactVapour));

    for (std::size_t i = 0; i < numReportDepths; ++i) {
        BOOST_TEST_CONTEXT("Row " << i) {
            const auto& row = rows[i];
            const Scalar depth = reportDepth(i);
            BOOST_CHECK_GT(row.deno, row.deng);
            if (depth < 2050.0) {
                BOOST_CHECK_EQUAL(row.sgas, 1.0);
                BOOST_CHECK_LT(row.poil, row.pgas);
                BOOST_CHECK_CLOSE(row.psat, contactPsat, 1.0e-8);
                for (int comp = 0; comp < 3; ++comp) {
                    BOOST_CHECK_SMALL(row.oil[comp] - contactLiquid[comp], 1.0e-12);
                    BOOST_CHECK_SMALL(row.gas[comp] - contactVapour[comp], 1.0e-12);
                    BOOST_CHECK_EQUAL(row.total[comp], row.gas[comp]);
                }
            }
            else {
                BOOST_CHECK_EQUAL(row.soil, 1.0);
                BOOST_CHECK_GT(row.poil, row.pgas);
                BOOST_CHECK_LT(row.psat, contactPsat);
                const CompVec liquid = tableComposition(depth);
                Scalar psat{};
                CompVec vapour{};
                BOOST_REQUIRE(SatP::bubblePressure(liquid, 373.15, eosRegionIdx, psat, vapour));
                BOOST_CHECK_CLOSE(row.psat, psat, 1.0e-8);
                for (int comp = 0; comp < 3; ++comp) {
                    BOOST_CHECK_SMALL(row.oil[comp] - liquid[comp], 1.0e-12);
                    BOOST_CHECK_SMALL(row.gas[comp] - vapour[comp], 1.0e-12);
                    BOOST_CHECK_EQUAL(row.total[comp], row.oil[comp]);
                }
            }
        }
    }
    BOOST_CHECK_SMALL(atDepth(rows, &ReportRow::poil, 2050.0) - contactPsat,
                      reportPressureTolerance);
    BOOST_CHECK_SMALL(atDepth(rows, &ReportRow::pgas, 2050.0) - contactPsat,
                      reportPressureTolerance);
    // Rows 0 to 24 lie in the gas zone, 25 to 49 in the oil zone.
    checkHydrostatic(rows, &ReportRow::pgas, &ReportRow::deng, 0, 24);
    checkHydrostatic(rows, &ReportRow::poil, &ReportRow::deno, 25, 49);

    // Above the contact the oil density is that of the contact liquid at the
    // gas pressure, not that of the much lighter gas-zone mixture.
    BOOST_CHECK_CLOSE(rows.front().deno, atDepth(rows, &ReportRow::deno, 2049.0), 0.1);
}

BOOST_AUTO_TEST_CASE(SolvdReportOfType3GasCapWithTemperatureGradient)
{
    // The reservoir warms with depth, with the contact at the 100 C of the
    // isothermal case. Above the contact the reported contact liquid takes
    // the bubble point of each depth's temperature, as the liquid below it
    // does.
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2050 0 3* 3 /\n",
                                      "EQLDIMS\n/\n", "",
                                      "ZMFVD\n"
                                      " 2000   0 0.7 0.3\n"
                                      " 2100   0 0.3 0.7  /\n",
                                      "RTEMPVD\n 2000 90\n 2100 110 /\n"));
    const auto computer = fix.compute(std::vector<int>(20, 0));
    const auto rows = solvdRows(computer);

    constexpr unsigned eosRegionIdx = 0;
    const CompVec contactLiquid = tableComposition(2050.0);
    for (std::size_t i = 0; i < numReportDepths; ++i) {
        BOOST_TEST_CONTEXT("Row " << i) {
            const Scalar depth = reportDepth(i);
            const CompVec liquid = (depth < 2050.0) ? contactLiquid : tableComposition(depth);
            const Scalar temperature = 363.15 + 0.2 * (depth - 2000.0);
            Scalar psat{};
            CompVec vapour{};
            BOOST_REQUIRE(SatP::bubblePressure(liquid, temperature, eosRegionIdx, psat, vapour));
            BOOST_CHECK_CLOSE(rows[i].psat, psat, 1.0e-8);
        }
    }
    BOOST_CHECK_GT(std::abs(rows.front().psat - atDepth(rows, &ReportRow::psat, 2049.0)),
                   0.1 * barsa);
}

BOOST_AUTO_TEST_CASE(SolvdReportOfWaterZone)
{
    // Water fills the pore space below the water-oil contact at 2050 m and
    // leaves the connate water above it. The water column meets the oil
    // column at the contact and is the heavier of the two.
    const WaterEquilFixture fix(waterDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n"));
    const auto computer = fix.compute(std::vector<int>(20, 0),
                                      std::vector<Scalar>(20, connateSw),
                                      std::vector<Scalar>(20, 1.0));
    const auto rows = solvdRows(computer, connateSw, 1.0);

    for (std::size_t i = 0; i < numReportDepths; ++i) {
        BOOST_TEST_CONTEXT("Row " << i) {
            const auto& row = rows[i];
            BOOST_CHECK_GT(row.denw, row.deno);
            if (reportDepth(i) > 2050.0) {
                BOOST_CHECK_EQUAL(row.swat, 1.0);
                BOOST_CHECK_EQUAL(row.soil, 0.0);
                BOOST_CHECK_GT(row.pwat, row.poil);
            }
            else {
                BOOST_CHECK_EQUAL(row.swat, connateSw);
                BOOST_CHECK_EQUAL(row.soil, 1.0 - connateSw);
                BOOST_CHECK_LT(row.pwat, row.poil);
            }
            BOOST_CHECK_EQUAL(row.sgas, 0.0);
        }
    }
    BOOST_CHECK_SMALL(atDepth(rows, &ReportRow::pwat, 2050.0)
                      - atDepth(rows, &ReportRow::poil, 2050.0), reportPressureTolerance);
    checkHydrostatic(rows, &ReportRow::pwat, &ReportRow::denw, 25, 49);

    // Without a gas cap the rows below the contact give no total composition,
    // while the oil and gas columns keep theirs.
    for (std::size_t i = 25; i < numReportDepths; ++i) {
        const auto& row = rows[i];
        for (int comp = 0; comp < 3; ++comp) {
            BOOST_CHECK_EQUAL(row.total[comp], 0.0);
        }
        BOOST_CHECK_CLOSE(row.oil[0] + row.oil[1] + row.oil[2], 1.0, 1.0e-10);
        BOOST_CHECK_CLOSE(row.gas[0] + row.gas[1] + row.gas[2], 1.0, 1.0e-10);
    }

    // The water density is taken at the oil pressure above the contact and at
    // the water pressure below it, so it changes with either at the same rate.
    const auto compressibility = [&rows](const std::size_t from, const std::size_t to,
                                         const ReportColumn pressure) {
        return (rows[to].denw - rows[from].denw)
             / (rows[to].*pressure - rows[from].*pressure);
    };
    BOOST_CHECK_CLOSE(compressibility(0, 24, &ReportRow::poil),
                      compressibility(25, 49, &ReportRow::pwat), 0.1);
}

BOOST_AUTO_TEST_CASE(SolvdReportReadsTheWaterOffTheRepresentativeCurve)
{
    // With a capillary pressure curve the report reads the water of each row
    // off the curve of the cell that represents the region, at the oil
    // pressure less the water pressure, as the cells take theirs. A constant
    // curve leaves the report a sharp contact.
    using ReportRegion = WaterEquilFixture::Computer::ReportRegion;
    const unsigned representative = 19;
    const auto reportOf = [](const bool capillaryPressure) {
        const WaterEquilFixture fix(swatinitDeckString("EQUIL\n 2010 150 2050 0 2000 0 /\n",
                                                       /*swatinit=*/"", capillaryPressure));
        auto manager = std::make_unique<MaterialLawManager>();
        initMaterialLaw(*manager, fix.eclState, fix.depths.size());
        const auto computer =
            fix.compute(std::vector<int>(20, 0),
                        std::vector<Scalar>(20, swatinitConnateSw),
                        std::vector<Scalar>(20, 1.0),
                        /*pvtnum=*/{},
                        /*eosnum=*/{},
                        /*swatinit=*/{},
                        /*scaleSwatinit=*/{},
                        /*numSamplePoints=*/100,
                        Opm::EQUIL::Comp::waterOilCapillaryPressure<WaterFluidSystem>(*manager));
        ReportRegion region{2000.0, 2100.0, swatinitConnateSw, 1.0, 0};
        region.swat = computer.reportWater(0, region, representative);
        auto rows = computer.compositionVersusDepth({region}).front();
        return std::tuple{std::move(manager), std::move(region), std::move(rows)};
    };

    const auto [manager, region, rows] = reportOf(/*capillaryPressure=*/true);
    BOOST_REQUIRE_EQUAL(region.swat.size(), numReportDepths);
    int numInTransition = 0;
    for (std::size_t i = 0; i < numReportDepths; ++i) {
        BOOST_TEST_CONTEXT("Row " << i) {
            const auto& row = rows[i];
            BOOST_CHECK_EQUAL(row.swat, region.swat[i]);
            BOOST_CHECK_SMALL(row.swat + row.soil + row.sgas - 1.0, 1.0e-12);
            const Scalar pcow = row.poil - row.pwat;
            if (reportDepth(i) > 2050.0) {
                BOOST_CHECK_EQUAL(row.swat, 1.0);
            }
            else if (row.swat > swatinitConnateSw) {
                ++numInTransition;
                BOOST_CHECK_CLOSE(waterOilPc(*manager, representative, row.swat), pcow, 1e-6);
            }
            else {
                BOOST_CHECK_GE(pcow, waterOilPc(*manager, representative, swatinitConnateSw));
            }
        }
    }
    BOOST_CHECK_GT(numInTransition, 0);

    const auto [constantManager, constantRegion, constantRows] =
        reportOf(/*capillaryPressure=*/false);
    BOOST_CHECK(constantRegion.swat.empty());
    for (std::size_t i = 0; i < numReportDepths; ++i) {
        BOOST_CHECK_EQUAL(constantRows[i].swat,
                          (reportDepth(i) > 2050.0) ? 1.0 : swatinitConnateSw);
    }
}

BOOST_AUTO_TEST_CASE(SolvdReportGivesTheWaterZoneCompositionUnderAGasCap)
{
    // A gas cap above 2020 m and water below 2050 m: only a datum in the oil
    // zone between them gives the rows below the water the total composition.
    for (const auto& [datum, expected] : {std::pair{2030.0, true},
                                          std::pair{2010.0, false},
                                          std::pair{2070.0, false}}) {
        BOOST_TEST_CONTEXT("Datum at " << datum << " m") {
            const WaterEquilFixture fix(waterDeckString(
                "EQUIL\n " + std::to_string(datum) + " 150 2050 0 2020 0 /\n"));
            const auto computer = fix.compute(std::vector<int>(20, 0),
                                              std::vector<Scalar>(20, connateSw),
                                              std::vector<Scalar>(20, 1.0));
            const auto rows = solvdRows(computer, connateSw, 1.0);
            for (std::size_t i = 25; i < numReportDepths; ++i) {
                BOOST_REQUIRE_EQUAL(rows[i].swat, 1.0);
                const CompVec z = tableComposition(reportDepth(i));
                for (int comp = 0; comp < 3; ++comp) {
                    BOOST_CHECK_SMALL(rows[i].total[comp] - (expected ? z[comp] : 0.0),
                                      1.0e-12);
                }
            }
        }
    }
}

BOOST_AUTO_TEST_CASE(SolvdReportGivesTheCompvdSaturationPressure)
{
    // The last COMPVD column, interpolated between the rows.
    const EquilFixture fix(deckString("EQUIL\n 2010 150 2300 0 2000 0 /\n",
                                      "EQLDIMS\n/\n", "",
                                      "COMPVD\n"
                                      " 2000 0 0.7 0.3  1  140.0\n"
                                      " 2100 0 0.3 0.7  1  160.0 /\n"));
    const auto computer = fix.compute(std::vector<int>(20, 0));
    const auto rows = solvdRows(computer);
    for (std::size_t i = 0; i < numReportDepths; ++i) {
        BOOST_CHECK_CLOSE(rows[i].statedPsat,
                          (140.0 + 0.2 * (reportDepth(i) - 2000.0)) * barsa, 1.0e-10);
    }
}

BOOST_AUTO_TEST_CASE(SolvdReportFollowsTheCellsWithFewSamplePoints)
{
    // A gas zone over a liquid one, equilibrated with few sample points from a
    // datum in the liquid. Each reported column starts where the
    // equilibration anchored it, so its steps do not cross the composition
    // change at the contact where the cells' own column does not either.
    const CompVec liquid{0.0, 0.5, 0.5};
    Scalar psat{};
    CompVec vapour{};
    // A fixture sets up the fluid system that the bubble point needs.
    const EquilFixture init(deckString("EQUIL\n 2050 150 2300 0 2050 0 /\n"));
    BOOST_REQUIRE(SatP::bubblePressure(liquid, 373.15, /*eosRegionIdx=*/0, psat, vapour));

    const std::string vapourRow = std::to_string(vapour[0]) + " " + std::to_string(vapour[1])
                                  + " " + std::to_string(vapour[2]) + "  0  150.0\n";
    const EquilFixture fix(deckString(
        "EQUIL\n 2075 " + std::to_string(psat / barsa + 2.0) + " 2300 0 2050 0 /\n",
        "EQLDIMS\n/\n", "",
        "COMPVD\n"
        " 2000   " + vapourRow +
        " 2049.5 " + vapourRow +
        " 2050.5 0 0.5 0.5  1  150.0\n"
        " 2100   0 0.5 0.5  1  150.0 /\n"));
    const auto computer = fix.compute(std::vector<int>(20, 0), {}, {}, {}, {}, {}, {},
                                      /*numSamplePoints=*/10);
    const auto rows = solvdRows(computer);
    for (std::size_t c = 0; c < fix.depths.size(); ++c) {
        const auto column = (fix.depths[c] < 2050.0) ? &ReportRow::pgas : &ReportRow::poil;
        BOOST_TEST_CONTEXT("Cell at " << fix.depths[c] << " m") {
            // Ten sample points over its own depths move a column by up to
            // 0.0015 bar, against 0.077 bar for one that crosses the contact.
            BOOST_CHECK_SMALL(atDepth(rows, column, fix.depths[c])
                              - computer.referencePressures()[c], 0.002 * barsa);
        }
    }
}

BOOST_AUTO_TEST_CASE(SolvdReportPrintsTheRows)
{
    // The printed report names the region, its saturation table, the units
    // and the components, and gives every row in the deck's units at the
    // precision of its column: the main table, then the oil, gas and total
    // compositions.
    const WaterEquilFixture fix(waterDeckString("EQUIL\n 2030 150 2050 0 2020 0 /\n"));
    const auto computer = fix.compute(std::vector<int>(20, 0),
                                      std::vector<Scalar>(20, connateSw),
                                      std::vector<Scalar>(20, 1.0));
    const auto rows = solvdRows(computer, connateSw, 1.0);
    std::array<std::string_view, 3> names{};
    for (unsigned c = 0; c < names.size(); ++c) {
        names[c] = WaterFluidSystem::componentName(c);
    }
    const auto report = Opm::EQUIL::Comp::formatCompositionVersusDepth(
        2, 3, rows, names, fix.eclState.getDeckUnitSystem());

    BOOST_CHECK(report.find("equilibration region 2 (saturation table 3)") != std::string::npos);
    for (const auto unit : {"BARSA", "KG/M3"}) {
        BOOST_CHECK(report.find(unit) != std::string::npos);
    }
    for (const auto name : names) {
        BOOST_CHECK(report.find(name) != std::string::npos);
    }

    const auto printed = printedRows(report);
    BOOST_REQUIRE_EQUAL(printed.size(), 4 * numReportDepths);
    for (std::size_t i = 0; i < numReportDepths; ++i) {
        BOOST_TEST_CONTEXT("Row " << i) {
            const auto& row = rows[i];
            const auto& main = printed[i];
            BOOST_REQUIRE_EQUAL(main.size(), std::size_t{12});
            checkPrinted(main[0], row.depth, 2);
            checkPrinted(main[1], row.poil / barsa, 3);
            checkPrinted(main[2], row.pwat / barsa, 3);
            checkPrinted(main[3], row.pgas / barsa, 3);
            checkPrinted(main[4], row.deno, 3);
            checkPrinted(main[5], row.denw, 3);
            checkPrinted(main[6], row.deng, 3);
            checkPrinted(main[7], row.soil, 4);
            checkPrinted(main[8], row.swat, 4);
            checkPrinted(main[9], row.sgas, 4);
            checkPrinted(main[10], row.psat / barsa, 2);
            checkPrinted(main[11], row.statedPsat / barsa, 2);
            for (const auto& [t, fractions] : {std::pair{1, &ReportRow::oil},
                                               std::pair{2, &ReportRow::gas},
                                               std::pair{3, &ReportRow::total}}) {
                const auto& composition = printed[t * numReportDepths + i];
                BOOST_REQUIRE_EQUAL(composition.size(), std::size_t{4});
                checkPrinted(composition[0], row.depth, 2);
                for (int comp = 0; comp < 3; ++comp) {
                    checkPrinted(composition[comp + 1], (row.*fractions)[comp], 5);
                }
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

} // Anonymous namespace

BOOST_GLOBAL_FIXTURE(MpiFixture);
