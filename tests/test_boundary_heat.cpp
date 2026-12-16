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
 * \brief Test of the heat through boundary faces of type RATE and THERMAL.
 */

#define BOOST_TEST_MODULE BoundaryHeat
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
    struct TestBoundaryHeatTypeTag {
        using InheritsFrom = std::tuple<TestTypeTag>;
    };
}

template<class TypeTag>
struct EnergyModuleType<TypeTag, TTag::TestBoundaryHeatTypeTag>
{ static constexpr EnergyModules value = EnergyModules::FullyImplicitThermal; };

template<class TypeTag>
struct Linearizer<TypeTag, TTag::TestBoundaryHeatTypeTag>
{ using type = TpfaLinearizer<TypeTag>; };

template<class TypeTag>
struct LocalResidual<TypeTag, TTag::TestBoundaryHeatTypeTag>
{ using type = BlackOilLocalResidualTPFA<TypeTag>; };

template<class TypeTag>
struct Indices<TypeTag, TTag::TestBoundaryHeatTypeTag>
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

using TypeTag = Opm::Properties::TTag::TestBoundaryHeatTypeTag;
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

BOOST_AUTO_TEST_CASE(HeatOfBoundaryFaces)
{
    using LocalResidual = Opm::GetPropType<TypeTag, Opm::Properties::LocalResidual>;
    constexpr double scaling = Opm::getPropValue<TypeTag, Opm::Properties::BlackOilEnergyScalingFactor>();

    const auto simulator = startFirstStep("BOUNDARY_HEAT.DATA");
    auto& model = simulator->model();
    model.linearizer().linearizeDomain();
    model.linearizer().updateBoundaryConditionData();

    unsigned checked = 0;
    for (const auto& face : model.linearizer().getBoundaryInfo()) {
        if (face.bcdata.type == Opm::BCType::NONE) {
            continue;
        }
        ++checked;

        const unsigned cell = face.cell;
        const auto flux = [&] {
            RateVector result;
            LocalResidual::computeBoundaryFlux(result, simulator->problem(), face.bcdata,
                                               model.intensiveQuantities(cell, /*timeIdx=*/0), cell);
            return result;
        };
        const auto heat = [&] { return Evaluation(flux()[energyEq] / scaling); };

        BOOST_TEST_CONTEXT("cell " << cell + 1) {
            // Fluxes are positive out of the domain.
            const double massRate = flux()[waterEq].value()
                * FluidSystem::referenceDensity(FluidSystem::waterPhaseIdx, /*regionIdx=*/0);
            const double cellTemperature = model.solution(/*timeIdx=*/0)[cell][temperature];

            if (cell < 2) {
                // The initial temperature of cell 2 is the one of its boundary.
                BOOST_CHECK_LT(massRate, 0.0);
                const double entering = (cell == 0) ? celsius(80.0) : cellTemperature;
                BOOST_CHECK_CLOSE(heat().value(), massRate * enthalpy(*simulator, cell, entering), 1e-8);
            }
            else if (cell == 2) {
                BOOST_CHECK_GT(massRate, 0.0);
                BOOST_CHECK_CLOSE(heat().value(), massRate * enthalpy(*simulator, cell, cellTemperature), 1e-8);
            }
            else {
                // Heat conduction only. It enters the cell, and there is none if the
                // cell has the temperature of the boundary.
                BOOST_CHECK_EQUAL(massRate, 0.0);
                const double cold = heat().value();
                BOOST_CHECK_LT(cold, 0.0);

                auto& unknown = model.solution(/*timeIdx=*/0)[cell][temperature];
                unknown = celsius(80.0);
                model.invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);
                BOOST_CHECK_SMALL(heat().value(), 1e-10 * std::abs(cold));

                unknown = cellTemperature;
                model.invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);
            }

            checkDerivatives(*simulator, cell, heat);
        }
    }
    BOOST_CHECK_EQUAL(checked, 4U);
}
