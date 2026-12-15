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
 * \brief Finite-difference check of the coupling of the reservoir equations to
 *        the unknowns of a standard well (the matrix C), for water and heat.
 */

#define BOOST_TEST_MODULE StandardWellEnergy
#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/models/blackoil/blackoilenergymodules.hh>
#include <opm/models/blackoil/blackoilonephaseindices.hh>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>
#include <opm/simulators/wells/StandardWell.hpp>

#include <boost/test/unit_test.hpp>

#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace Opm::Properties {

namespace TTag {
    struct TestStandardWellEnergyTypeTag {
        using InheritsFrom = std::tuple<TestTypeTag>;
    };
}

template<class TypeTag>
struct EnergyModuleType<TypeTag, TTag::TestStandardWellEnergyTypeTag>
{ static constexpr EnergyModules value = EnergyModules::FullyImplicitThermal; };

template<class TypeTag>
struct Indices<TypeTag, TTag::TestStandardWellEnergyTypeTag>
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

namespace {

struct WellEnergyFixture
{
    using TypeTag = Opm::Properties::TTag::TestStandardWellEnergyTypeTag;
    using Indices = Opm::GetPropType<TypeTag, Opm::Properties::Indices>;
    using Simulator = Opm::GetPropType<TypeTag, Opm::Properties::Simulator>;
    using StandardWell = Opm::StandardWell<TypeTag>;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;

    static constexpr int waterEq = Indices::conti0EqIdx;
    static constexpr int energyEq = Indices::contiEnergyEqIdx;
    static constexpr double dt = Opm::unit::day;

    WellEnergyFixture()
        : simulator(Opm::initSimulator<TypeTag>("WELL_ENERGY_COUPLING.DATA"))
    {
        simulator->model().applyInitialSolution();
        simulator->setEpisodeIndex(-1);
        simulator->setEpisodeLength(0.0);
        simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
        simulator->setTimeStepSize(dt);
        simulator->problem().resetIterationForNewTimestep();
        simulator->model().invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);
        wellModel().beginReportStep(/*reportStepIdx=*/0);
        wellModel().beginTimeStep();
    }

    WellModel& wellModel() { return simulator->problem().wellModel(); }

    StandardWell& well(const std::string& name)
    {
        for (auto& candidate : wellModel().wellContainer()) {
            if (candidate->name() == name) {
                return dynamic_cast<StandardWell&>(*candidate);
            }
        }
        throw std::invalid_argument("No well " + name);
    }

    //! Assembles the equations of the well for the given bottom hole pressure.
    void assemble(Opm::WellInterface<TypeTag>& w, const double bhp)
    {
        wellModel().wellState().well(w.name()).bhp = bhp;
        auto logger_guard = wellModel().groupStateHelper().pushLogger();
        w.updatePrimaryVariables(wellModel().groupStateHelper());
        w.assembleWellEqWithoutIteration(*simulator, wellModel().groupStateHelper(), dt,
                                         wellModel().wellState(),
                                         /*solving_with_zero_rate=*/false);
    }

    //! The rate of a connection into its cell, as it enters a reservoir equation.
    static double sourceTerm(const StandardWell& w, const std::size_t perf, const int eq)
    {
        // The reservoir scales the energy source term, see BlackOilLocalResidualTPFA::computeSource().
        constexpr double energy_scaling =
            Opm::getPropValue<TypeTag, Opm::Properties::BlackOilEnergyScalingFactor>();
        return w.connectionRates()[perf][eq].value() * (eq == energyEq ? energy_scaling : 1.0);
    }

    //! Compares C with central differences of the source terms in the bottom hole
    //! pressure. The source terms are linear in it, as long as no connection
    //! changes its flow direction.
    void checkCouplingMatrix(const std::string& name, const double bhp,
                             const std::vector<bool>& injecting)
    {
        constexpr double step = 0.1 * Opm::unit::barsa;

        auto& w = well(name);
        assemble(w, bhp);
        BOOST_REQUIRE_EQUAL(w.connectionRates().size(), injecting.size());
        const auto C = w.linSys().getC();

        for (std::size_t perf = 0; perf < injecting.size(); ++perf) {
            assemble(w, bhp);
            BOOST_REQUIRE_EQUAL(sourceTerm(w, perf, waterEq) > 0.0, injecting[perf]);

            for (const int eq : {waterEq, energyEq}) {
                assemble(w, bhp + step);
                const double source_up = sourceTerm(w, perf, eq);
                assemble(w, bhp - step);
                const double source_down = sourceTerm(w, perf, eq);

                BOOST_TEST_CONTEXT(name << ", connection " << perf
                                   << (eq == waterEq ? ", water" : ", heat"))
                {
                    BOOST_CHECK_GT(source_up, source_down);
                    // A source term enters the residual with a minus sign.
                    BOOST_CHECK_CLOSE(C[0][perf][StandardWell::Bhp][eq],
                                      -(source_up - source_down) / (2.0 * step), 1e-6);
                }
            }
        }
    }

    std::unique_ptr<Simulator> simulator;
};

} // anonymous namespace

BOOST_FIXTURE_TEST_SUITE(CouplingMatrix, WellEnergyFixture)

BOOST_AUTO_TEST_CASE(Producer)
{
    checkCouplingMatrix("PROD", 90.0 * Opm::unit::barsa, {false, false});
}

//! \brief The upper layer has a lower pressure than the well, so water flows
//!        from the lower layer through the well into the upper one.
BOOST_AUTO_TEST_CASE(ProducerWithCrossFlow)
{
    checkCouplingMatrix("PROD", 110.0 * Opm::unit::barsa, {true, false});
}

BOOST_AUTO_TEST_CASE(Injector)
{
    checkCouplingMatrix("INJ", 130.0 * Opm::unit::barsa, {true, true});
}

BOOST_AUTO_TEST_SUITE_END()
