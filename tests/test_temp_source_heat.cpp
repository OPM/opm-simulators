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
 * \brief Test of the heat that aquifers and SOURCE records carry in runs with
 *        the sequential temperature equation (TEMP).
 */

#define BOOST_TEST_MODULE TempSourceHeat
#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/models/blackoil/blackoilenergymodules.hh>
#include <opm/models/blackoil/blackoillocalresidualtpfa.hh>
#include <opm/models/discretization/common/tpfalinearizer.hh>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/flow/TemperatureModel.hpp>

#include <boost/test/unit_test.hpp>

#include <iterator>
#include <tuple>

namespace {

//! The temperature equation of a run, one cell at a time.
template <class TypeTag>
class TestTemperatureModel : public Opm::TemperatureModel<TypeTag>
{
public:
    using Opm::TemperatureModel<TypeTag>::TemperatureModel;

    void setTemperature(const unsigned cell, const double temperature)
    {
        this->temperature_[cell] = temperature;
        this->intQuants_[cell].updateTemperature_(this->simulator_.problem(), cell, /*timeIdx=*/0);
        this->intQuants_[cell].updateEnergyQuantities_(this->simulator_.problem(), cell, /*timeIdx=*/0);
    }

    double residual(const unsigned cell)
    {
        this->assembleEquations();
        return this->energyVector_[cell][0];
    }

    double derivative(const unsigned cell)
    {
        this->assembleEquations();
        return (*this->diagMatAddress_[cell])[0][0];
    }

    //! Enthalpy per mass of a phase at the pressure of a cell.
    double enthalpy(const unsigned cell, const unsigned phaseIdx, const double temperature) const
    {
        using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
        auto fs = this->intQuants_[cell].fluidStateTemp();
        fs.setTemperature(temperature);
        return Opm::getValue(FluidSystem::enthalpy(fs, phaseIdx, fs.pvtRegionIndex()));
    }
};

} // anonymous namespace

namespace Opm::Properties {

namespace TTag {
    //! Black oil with TEMP, with the linearizer that flow uses.
    struct TestTempSourceHeatTypeTag {
        using InheritsFrom = std::tuple<TestTypeTag>;
    };
}

template<class TypeTag>
struct EnergyModuleType<TypeTag, TTag::TestTempSourceHeatTypeTag>
{ static constexpr EnergyModules value = EnergyModules::SequentialImplicitThermal; };

template<class TypeTag>
struct Linearizer<TypeTag, TTag::TestTempSourceHeatTypeTag>
{ using type = TpfaLinearizer<TypeTag>; };

template<class TypeTag>
struct LocalResidual<TypeTag, TTag::TestTempSourceHeatTypeTag>
{ using type = BlackOilLocalResidualTPFA<TypeTag>; };

template<class TypeTag>
struct TemperatureModel<TypeTag, TTag::TestTempSourceHeatTypeTag>
{ using type = TestTemperatureModel<TypeTag>; };

} // namespace Opm::Properties

using TypeTag = Opm::Properties::TTag::TestTempSourceHeatTypeTag;
using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
using RateVector = Opm::GetPropType<TypeTag, Opm::Properties::RateVector>;
using Simulator = Opm::GetPropType<TypeTag, Opm::Properties::Simulator>;

constexpr unsigned water = FluidSystem::waterPhaseIdx;
constexpr unsigned oil = FluidSystem::oilPhaseIdx;
constexpr unsigned gas = FluidSystem::gasPhaseIdx;

constexpr double celsius(const double degrees) { return degrees + Opm::unit::degCelsiusOffset; }
constexpr double perDay(const double value) { return value / Opm::unit::day; }

//! Mass of water that the aquifers bring into a cell per second.
double aquiferMassRate(Simulator& simulator, const unsigned cell)
{
    RateVector rates(0.0);
    simulator.problem().aquiferModel().addToSource(rates, cell, /*timeIdx=*/0);
    const auto waterEq = FluidSystem::canonicalToActiveCompIdx(FluidSystem::waterCompIdx);
    return Opm::getValue(rates[waterEq]) * simulator.model().dofTotalVolume(cell)
        * FluidSystem::referenceDensity(water, /*regionIdx=*/0);
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(HeatOfAquifersAndSources)
{
    auto simulator = Opm::initSimulator<TypeTag>("TEMP_SOURCE_HEAT.DATA");
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(Opm::unit::day);
    simulator->problem().beginEpisode();
    simulator->problem().beginTimeStep();
    // Stores the rates of the aquifers, as the last Newton iteration of flow does.
    simulator->model().linearizer().linearizeDomain();

    auto& model = simulator->problem().temperatureModel();

    // Heat that enters a cell.  The cells have no neighbours and the state is the
    // one at the start of the time step, so nothing else is in the equation.
    const double hot = celsius(80.0);
    const auto own = [&model](const unsigned cell) { return model.temperature(cell); };
    const auto aquifer = [&](const unsigned cell, const double temperature) {
        return aquiferMassRate(*simulator, cell) * model.enthalpy(cell, water, temperature);
    };
    const double expected[] = {
        aquifer(0, hot),     // Fetkovich, in, 80 C
        aquifer(1, own(1)),  // Fetkovich, in, no temperature
        aquifer(2, own(2)),  // Fetkovich, out
        aquifer(3, hot),     // Carter-Tracy, in, 80 C
        aquifer(4, hot),     // Constant flux, in, 80 C
        aquifer(5, own(5)),  // Constant flux, out
        perDay(50e3) * model.enthalpy(6, water, hot),
        perDay(-40e3) * model.enthalpy(7, oil, own(7)), // the temperature of the record is not used
        perDay(1e3) * model.enthalpy(8, gas, hot) + perDay(2e9),
    };
    BOOST_REQUIRE_EQUAL(simulator->model().numTotalDof(), std::size(expected));

    for (unsigned cell = 0; cell < std::size(expected); ++cell) {
        BOOST_TEST_CONTEXT("cell " << cell + 1) {
            BOOST_CHECK_EQUAL(expected[cell] > 0.0, cell != 2 && cell != 5 && cell != 7);

            constexpr double scaling = Opm::getPropValue<TypeTag, Opm::Properties::BlackOilEnergyScalingFactor>();
            BOOST_CHECK_CLOSE(model.residual(cell), -expected[cell] * scaling, 1e-8);

            const double temperature = own(cell);
            const double step = 0.01;
            const double derivative = model.derivative(cell);
            model.setTemperature(cell, temperature + step);
            const double above = model.residual(cell);
            model.setTemperature(cell, temperature - step);
            const double below = model.residual(cell);
            model.setTemperature(cell, temperature);
            BOOST_CHECK_CLOSE(derivative, (above - below) / (2.0 * step), 1e-4);
        }
    }
}
