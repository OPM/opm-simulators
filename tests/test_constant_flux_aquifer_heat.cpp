// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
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

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/
/*!
 * \file
 * \brief Test of the heat that a constant flux aquifer (AQUFLUX) carries.
 */

#define BOOST_TEST_MODULE ConstantFluxAquiferHeat
#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/models/blackoil/blackoilenergymodules.hh>
#include <opm/models/blackoil/blackoillocalresidualtpfa.hh>
#include <opm/models/blackoil/blackoilonephaseindices.hh>
#include <opm/models/discretization/common/tpfalinearizer.hh>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>

#include <boost/test/unit_test.hpp>

#include <cmath>
#include <memory>
#include <tuple>

namespace Opm::Properties {

namespace TTag {
    //! Water and heat, with the linearizer that flow uses.
    struct TestConstantFluxAquiferHeatTypeTag {
        using InheritsFrom = std::tuple<TestTypeTag>;
    };
}

template<class TypeTag>
struct EnergyModuleType<TypeTag, TTag::TestConstantFluxAquiferHeatTypeTag>
{ static constexpr EnergyModules value = EnergyModules::FullyImplicitThermal; };

template<class TypeTag>
struct Linearizer<TypeTag, TTag::TestConstantFluxAquiferHeatTypeTag>
{ using type = TpfaLinearizer<TypeTag>; };

template<class TypeTag>
struct LocalResidual<TypeTag, TTag::TestConstantFluxAquiferHeatTypeTag>
{ using type = BlackOilLocalResidualTPFA<TypeTag>; };

template<class TypeTag>
struct Indices<TypeTag, TTag::TestConstantFluxAquiferHeatTypeTag>
{
private:
    using FluidSystem = GetPropType<TTag::TestTypeTag, Properties::FluidSystem>;

public:
    using type = BlackOilOnePhaseIndices<getPropValue<TypeTag, Properties::EnableSolvent>(),
                                         getPropValue<TypeTag, Properties::EnableExtbo>(),
                                         getPropValue<TypeTag, Properties::EnablePolymer>(),
                                         /*numEnergyVars=*/1,
                                         getPropValue<TypeTag, Properties::EnableFoam>(),
                                         getPropValue<TypeTag, Properties::EnableBrine>(),
                                         /*PVOffset=*/0,
                                         FluidSystem::waterCompIdx,
                                         getPropValue<TypeTag, Properties::EnableBioeffects>()>;
};

} // namespace Opm::Properties

using TypeTag = Opm::Properties::TTag::TestConstantFluxAquiferHeatTypeTag;
using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

using Evaluation = Opm::GetPropType<TypeTag, Opm::Properties::Evaluation>;
using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
using Indices = Opm::GetPropType<TypeTag, Opm::Properties::Indices>;
using RateVector = Opm::GetPropType<TypeTag, Opm::Properties::RateVector>;
using Simulator = Opm::GetPropType<TypeTag, Opm::Properties::Simulator>;

constexpr int waterEq = Indices::conti0EqIdx;
constexpr int energyEq = Indices::contiEnergyEqIdx;
constexpr int pressure = Indices::pressureSwitchIdx;
constexpr int temperature = Indices::temperatureIdx;

constexpr double celsius(const double degrees) { return degrees + Opm::unit::degCelsiusOffset; }

std::unique_ptr<Simulator> startFirstStep(const char* deck)
{
    auto simulator = Opm::initSimulator<TypeTag>(deck);
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(Opm::unit::day);
    simulator->model().invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);
    return simulator;
}

//! Enthalpy per mass of water at the pressure of a cell.
double enthalpy(Simulator& simulator, const unsigned cell, const double cellTemperature)
{
    auto fs = simulator.model().intensiveQuantities(cell, /*timeIdx=*/0).fluidState();
    fs.setTemperature(cellTemperature);
    return Opm::getValue(FluidSystem::enthalpy(fs, FluidSystem::waterPhaseIdx, /*regionIdx=*/0));
}

//! Compares the derivatives of a heat rate with central differences.
template <class HeatRate>
void checkDerivatives(Simulator& simulator, const unsigned cell, const HeatRate& heatRate)
{
    auto& model = simulator.model();
    const Evaluation heat = heatRate();
    for (const int var : {pressure, temperature}) {
        auto& unknown = model.solution(/*timeIdx=*/0)[cell][var];
        const auto original = unknown;
        const double step = 1e-4 * original;
        const auto at = [&](const double value) {
            unknown = value;
            model.invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);
            return Opm::getValue(heatRate());
        };
        const double expected = (at(original + step) - at(original - step)) / (2.0 * step);
        at(original);

        BOOST_TEST_CONTEXT((var == pressure ? "pressure" : "temperature")) {
            const double rounding = 1e-11 * std::abs(heat.value()) / step;
            BOOST_CHECK_SMALL(heat.derivative(var) - expected, 1e-6 * std::abs(expected) + rounding);
        }
    }
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(HeatOfConstantFluxAquifers)
{
    const auto simulator = startFirstStep("CONSTANT_FLUX_AQUIFER_HEAT.DATA");
    auto& aquiferModel = simulator->problem().mutableAquiferModel();

    for (const unsigned cell : {0U, 1U, 2U}) {
        const auto source = [&] {
            RateVector rates(0.0);
            aquiferModel.addToSource(rates, cell, /*timeIdx=*/0);
            return rates;
        };
        const auto heat = [&] { return Evaluation(source()[energyEq]); };

        BOOST_TEST_CONTEXT("cell " << cell + 1) {
            // Positive into the cell.
            const double massRate = source()[waterEq].value()
                * FluidSystem::referenceDensity(FluidSystem::waterPhaseIdx, /*regionIdx=*/0);
            BOOST_CHECK_EQUAL(massRate > 0.0, cell < 2);

            const double cellTemperature = simulator->model().solution(/*timeIdx=*/0)[cell][temperature];
            const double waterTemperature = (cell == 0) ? celsius(80.0) : cellTemperature;
            BOOST_CHECK_CLOSE(heat().value(), massRate * enthalpy(*simulator, cell, waterTemperature), 1e-8);

            checkDerivatives(*simulator, cell, heat);
        }
    }
}
