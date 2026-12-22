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
 *        the unknowns of a standard well (the matrix C), for mass and heat.
 */

#define BOOST_TEST_MODULE StandardWellEnergy
#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/models/blackoil/blackoilenergymodules.hh>
#include <opm/models/blackoil/blackoillocalresidualtpfa.hh>
#include <opm/models/blackoil/blackoilonephaseindices.hh>
#include <opm/models/discretization/common/tpfalinearizer.hh>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>
#include <opm/simulators/wells/StandardWell.hpp>

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace Opm::Properties {

namespace TTag {
    //! Oil, gas, water and heat, with the linearizer that flow uses.
    struct TestStandardWellEnergyTypeTag {
        using InheritsFrom = std::tuple<TestTypeTag>;
    };

    //! Water and heat.
    struct TestStandardWellEnergyWaterTypeTag {
        using InheritsFrom = std::tuple<TestStandardWellEnergyTypeTag>;
    };
}

template<class TypeTag>
struct EnergyModuleType<TypeTag, TTag::TestStandardWellEnergyTypeTag>
{ static constexpr EnergyModules value = EnergyModules::FullyImplicitThermal; };

template<class TypeTag>
struct Linearizer<TypeTag, TTag::TestStandardWellEnergyTypeTag>
{ using type = TpfaLinearizer<TypeTag>; };

template<class TypeTag>
struct LocalResidual<TypeTag, TTag::TestStandardWellEnergyTypeTag>
{ using type = BlackOilLocalResidualTPFA<TypeTag>; };

template<class TypeTag>
struct Indices<TypeTag, TTag::TestStandardWellEnergyWaterTypeTag>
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

template<class TypeTag>
class WellCoupling
{
    using Indices = Opm::GetPropType<TypeTag, Opm::Properties::Indices>;
    using LocalResidual = Opm::GetPropType<TypeTag, Opm::Properties::LocalResidual>;
    using RateVector = Opm::GetPropType<TypeTag, Opm::Properties::RateVector>;
    using Simulator = Opm::GetPropType<TypeTag, Opm::Properties::Simulator>;
    using StandardWell = Opm::StandardWell<TypeTag>;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;

    static constexpr int numEq = Indices::numEq;
    static constexpr int energyEq = Indices::contiEnergyEqIdx;
    static constexpr double dt = Opm::unit::day;

public:
    explicit WellCoupling(const char* deck)
        : simulator_(Opm::initSimulator<TypeTag>(deck))
    {
        simulator_->model().applyInitialSolution();
        simulator_->setEpisodeIndex(-1);
        simulator_->setEpisodeLength(0.0);
        simulator_->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
        simulator_->setTimeStepSize(dt);
        simulator_->problem().resetIterationForNewTimestep();
        simulator_->model().invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);
        wellModel().beginReportStep(/*reportStepIdx=*/0);
        wellModel().beginTimeStep();
    }

    //! Compares C with central differences of the source terms of the reservoir,
    //! for all well unknowns, connections and equations.
    //!
    //! \param[in] name Name of the well.
    //! \param[in] bhp Bottom hole pressure.
    //! \param[in] rates Surface rates of the active phases.
    //! \param[in] fractions The fractions among the well unknowns.
    //! \param[in] injecting Whether water, oil or gas flows from the well into
    //!   the cell, for each connection.
    void check(const std::string& name,
               const double bhp,
               const std::vector<double>& rates,
               const std::vector<double>& fractions,
               const std::vector<bool>& injecting)
    {
        auto& w = well(name);
        wellModel().wellState().well(name).surface_rates = rates;

        std::vector<double> unknowns(StandardWell::Bhp + 1);
        unknowns[StandardWell::WQTotal] = wellRate(w);
        std::ranges::copy(fractions, unknowns.begin() + StandardWell::WQTotal + 1);
        unknowns[StandardWell::Bhp] = bhp;

        const auto source = sources(w, unknowns);
        BOOST_REQUIRE_EQUAL(source.size(), injecting.size());
        for (std::size_t perf = 0; perf < injecting.size(); ++perf) {
            BOOST_REQUIRE_EQUAL(source[perf][energyEq] > 0.0, injecting[perf]);
        }
        const auto C = w.linSys().getC();

        for (std::size_t var = 0; var < unknowns.size(); ++var) {
            const double step = 1e-4 * std::abs(unknowns[var]);
            auto up = unknowns, down = unknowns;
            up[var] += step;
            down[var] -= step;
            const auto source_up = sources(w, up);
            const auto source_down = sources(w, down);

            for (std::size_t perf = 0; perf < injecting.size(); ++perf) {
                for (int eq = 0; eq < numEq; ++eq) {
                    BOOST_TEST_CONTEXT(name << ", well unknown " << var << ", connection " << perf
                                       << ", equation " << eq << (eq == energyEq ? " (heat)" : ""))
                    {
                        // A source term enters the residual with a minus sign.
                        const double expected = -(source_up[perf][eq] - source_down[perf][eq]) / (2.0 * step);
                        const double rounding = 1e-11 * std::abs(source[perf][eq]) / step;
                        BOOST_CHECK_SMALL(C[0][perf][var][eq] - expected,
                                          1e-6 * std::abs(expected) + rounding);

                        if (eq == energyEq) {
                            // The heat rate depends on the pressure in the well. It depends on
                            // the fractions if the well fluid enters the cell.
                            const bool is_fraction = var != StandardWell::WQTotal && var != StandardWell::Bhp;
                            const bool coupled = var == StandardWell::Bhp || (is_fraction && injecting[perf]);
                            BOOST_CHECK_EQUAL(std::abs(expected) > 100.0 * rounding, coupled);
                        }
                    }
                }
            }
        }
    }

private:
    WellModel& wellModel() { return simulator_->problem().wellModel(); }

    StandardWell& well(const std::string& name)
    {
        for (auto& candidate : wellModel().wellContainer()) {
            if (candidate->name() == name) {
                return dynamic_cast<StandardWell&>(*candidate);
            }
        }
        throw std::invalid_argument("No well " + name);
    }

    //! The unknown WQTotal that the well takes from the rates of the well state.
    double wellRate(StandardWell& w)
    {
        auto logger_guard = wellModel().groupStateHelper().pushLogger();
        w.updatePrimaryVariables(wellModel().groupStateHelper());
        return w.getPrimaryVars()[StandardWell::WQTotal];
    }

    //! Assembles the wells for the given unknowns of one well, and returns the
    //! source terms that the reservoir gets in the cells of its connections.
    std::vector<std::vector<double>>
    sources(StandardWell& w, const std::vector<double>& unknowns)
    {
        // The well takes its unknowns from the well state.
        auto& ws = wellModel().wellState().well(w.name());
        const double scale = unknowns[StandardWell::WQTotal] / wellRate(w);
        for (auto& rate : ws.surface_rates) {
            rate *= scale;
        }
        ws.primaryvar = unknowns;
        ws.bhp = unknowns[StandardWell::Bhp];

        wellModel().assembleWellEqAtRestoredState(dt);

        const auto actual = w.getPrimaryVars();
        BOOST_REQUIRE_EQUAL(actual.size(), unknowns.size());
        for (std::size_t var = 0; var < unknowns.size(); ++var) {
            BOOST_REQUIRE_CLOSE(actual[var], unknowns[var], 1e-10);
        }

        std::vector<std::vector<double>> result;
        for (const int cell : w.cells()) {
            RateVector source;
            LocalResidual::computeSource(source, simulator_->problem(),
                                         simulator_->model().intensiveQuantities(cell, /*timeIdx=*/0),
                                         cell, /*timeIdx=*/0);
            auto& values = result.emplace_back(numEq);
            for (int eq = 0; eq < numEq; ++eq) {
                values[eq] = source[eq].value() * simulator_->model().dofTotalVolume(cell);
            }
        }
        return result;
    }

    std::unique_ptr<Simulator> simulator_;
};

constexpr double bar = Opm::unit::barsa;
constexpr double rate = 1e-3; // m3/s

using WaterWell = WellCoupling<Opm::Properties::TTag::TestStandardWellEnergyWaterTypeTag>;
using ThreePhaseWell = WellCoupling<Opm::Properties::TTag::TestStandardWellEnergyTypeTag>;

} // anonymous namespace

BOOST_AUTO_TEST_SUITE(Water)

BOOST_AUTO_TEST_CASE(Producer)
{
    WaterWell{"WELL_ENERGY_COUPLING.DATA"}.check("PROD", 90.0 * bar, {-rate}, {}, {false, false});
}

//! \brief The upper layer has a lower pressure than the well, so the fluid flows
//!        from the lower layer through the well into the upper one.
BOOST_AUTO_TEST_CASE(ProducerWithCrossFlow)
{
    WaterWell{"WELL_ENERGY_COUPLING.DATA"}.check("PROD", 110.0 * bar, {-rate}, {}, {true, false});
}

BOOST_AUTO_TEST_CASE(Injector)
{
    WaterWell{"WELL_ENERGY_COUPLING.DATA"}.check("INJ", 130.0 * bar, {rate}, {}, {true, true});
}

//! \brief The pressure is above the fracture pressure, so the injectivity grows
//!        with the pressure in the well (WINJMULT).
BOOST_AUTO_TEST_CASE(InjectorAboveFracturePressure)
{
    WaterWell{"WELL_INJMULT.DATA"}.check("INJ1", 130.0 * bar, {rate}, {}, {true, true});
    WaterWell{"WELL_INJMULT.DATA"}.check("INJ2", 130.0 * bar, {rate}, {}, {true, true});
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(LiveOilWetGasWater)

BOOST_AUTO_TEST_CASE(Producer)
{
    ThreePhaseWell{"WELL_ENERGY_COUPLING_3P.DATA"}
        .check("PROD", 90.0 * bar, {-rate, -rate, -50.0 * rate}, {0.3, 0.2}, {false, false});
}

BOOST_AUTO_TEST_CASE(ProducerWithCrossFlow)
{
    ThreePhaseWell{"WELL_ENERGY_COUPLING_3P.DATA"}
        .check("PROD", 110.0 * bar, {-rate, -rate, -50.0 * rate}, {0.3, 0.2}, {true, false});
}

BOOST_AUTO_TEST_CASE(GasInjector)
{
    ThreePhaseWell{"WELL_ENERGY_COUPLING_3P.DATA"}
        .check("INJ", 130.0 * bar, {0.0, 0.0, 50.0 * rate}, {0.01, 0.98}, {true, true});
}

BOOST_AUTO_TEST_SUITE_END()
