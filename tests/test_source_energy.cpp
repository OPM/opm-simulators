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
 * \brief Finite-difference check of the derivatives of the SOURCE terms in a
 *        run with heat.
 */

#define BOOST_TEST_MODULE SourceEnergy
#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/models/blackoil/blackoilenergymodules.hh>
#include <opm/models/blackoil/blackoillocalresidualtpfa.hh>
#include <opm/models/blackoil/blackoilonephaseindices.hh>
#include <opm/models/discretization/common/tpfalinearizer.hh>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>

#include <boost/test/unit_test.hpp>

#include <array>
#include <cmath>
#include <tuple>

namespace Opm::Properties {

namespace TTag {
    //! Water and heat, with the linearizer that flow uses.
    struct TestSourceEnergyTypeTag {
        using InheritsFrom = std::tuple<TestTypeTag>;
    };
}

template<class TypeTag>
struct EnergyModuleType<TypeTag, TTag::TestSourceEnergyTypeTag>
{ static constexpr EnergyModules value = EnergyModules::FullyImplicitThermal; };

template<class TypeTag>
struct Linearizer<TypeTag, TTag::TestSourceEnergyTypeTag>
{ using type = TpfaLinearizer<TypeTag>; };

template<class TypeTag>
struct LocalResidual<TypeTag, TTag::TestSourceEnergyTypeTag>
{ using type = BlackOilLocalResidualTPFA<TypeTag>; };

template<class TypeTag>
struct Indices<TypeTag, TTag::TestSourceEnergyTypeTag>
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

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

BOOST_AUTO_TEST_CASE(DerivativesOfTheHeatRate)
{
    using TypeTag = Opm::Properties::TTag::TestSourceEnergyTypeTag;
    using Indices = Opm::GetPropType<TypeTag, Opm::Properties::Indices>;
    using LocalResidual = Opm::GetPropType<TypeTag, Opm::Properties::LocalResidual>;
    using RateVector = Opm::GetPropType<TypeTag, Opm::Properties::RateVector>;

    constexpr int energyEq = Indices::contiEnergyEqIdx;
    constexpr int pressure = Indices::pressureSwitchIdx;
    constexpr int temperature = Indices::temperatureIdx;

    const auto simulator = Opm::initSimulator<TypeTag>("SOURCE_ENERGY.DATA");
    auto& model = simulator->model();
    model.applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(Opm::unit::day);
    model.invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);

    const auto source = [&simulator, &model](const unsigned cell)
    {
        RateVector rate;
        LocalResidual::computeSource(rate, simulator->problem(),
                                     model.intensiveQuantities(cell, /*timeIdx=*/0),
                                     cell, /*timeIdx=*/0);
        return rate;
    };

    // The heat rate depends on the pressure and the temperature of the cell if the
    // fluid leaves, also if the deck gives a temperature. For fluid that enters it
    // depends on the pressure only if the deck gives the temperature, and on neither
    // of them if the deck gives the heat rate.
    const std::array<std::array<bool, 2>, 3> coupled {{ {true, true}, {true, false}, {false, false} }};

    for (unsigned cell = 0; cell < coupled.size(); ++cell) {
        const auto heat = source(cell)[energyEq];
        BOOST_CHECK_EQUAL(heat.value() > 0.0, cell > 0);

        for (const int var : {pressure, temperature}) {
            auto& unknown = model.solution(/*timeIdx=*/0)[cell][var];
            const auto original = unknown;
            const double step = 1e-4 * original;

            unknown = original + step;
            model.invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);
            const double up = source(cell)[energyEq].value();

            unknown = original - step;
            model.invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);
            const double down = source(cell)[energyEq].value();

            unknown = original;
            model.invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);

            BOOST_TEST_CONTEXT("cell " << cell + 1 << ", "
                               << (var == pressure ? "pressure" : "temperature"))
            {
                const double expected = (up - down) / (2.0 * step);
                const double rounding = 1e-11 * std::abs(heat.value()) / step;
                BOOST_CHECK_SMALL(heat.derivative(var) - expected,
                                  1e-6 * std::abs(expected) + rounding);
                BOOST_CHECK_EQUAL(std::abs(expected) > 100.0 * rounding,
                                  coupled[cell][var == temperature]);
            }
        }
    }
}
