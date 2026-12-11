/*
  Copyright 2017 SINTEF Digital, Mathematics and Cybernetics.
  Copyright 2017 Statoil ASA.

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


#include <config.h>

#define BOOST_TEST_MODULE WellModelTest

#include <opm/common/utility/platform_dependent/disable_warnings.h>
#include <boost/test/unit_test.hpp>
#include <opm/common/utility/platform_dependent/reenable_warnings.h>

#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/EclipseState/Tables/TableManager.hpp>

#include <opm/input/eclipse/Python/Python.hpp>

#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/SummaryState.hpp>
#include <opm/input/eclipse/Schedule/UDQ/UDQConfig.hpp>
#include <opm/input/eclipse/Schedule/UDQ/UDQParams.hpp>
#include <opm/input/eclipse/Schedule/Well/WellConnections.hpp>

#include <opm/grid/GridManager.hpp>

#include <opm/input/eclipse/Units/Units.hpp>
#include <opm/common/utility/TimeService.hpp>

#include <opm/material/fluidmatrixinteractions/EclMaterialLawManager.hpp>
#include <opm/grid/GridHelpers.hpp>
#include <opm/simulators/flow/FlowMain.hpp>
#include <opm/simulators/flow/NonlinearSystemBlackOilReservoir.hpp>
#include <opm/simulators/flow/FlowProblemBlackoil.hpp>

#include <opm/models/utils/start.hh>

#include <opm/simulators/wells/StandardWell.hpp>
#include <opm/simulators/wells/MultisegmentWell.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>

#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>

#if HAVE_DUNE_FEM
#include <dune/fem/misc/mpimanager.hh>
#else
#include <dune/common/parallel/mpihelper.hh>
#endif

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace Opm::Properties {

namespace TTag {

struct WellModelTestTypeTag
{ using InheritsFrom = std::tuple<FlowProblem>; };

}

// Disable convective mixing
template<class TypeTag>
struct EnableConvectiveMixing<TypeTag, TTag::WellModelTestTypeTag>
{ static constexpr bool value = false; };

// Disable diffusion
template<class TypeTag>
struct EnableDiffusion<TypeTag, TTag::WellModelTestTypeTag>
{ static constexpr bool value = false; };

}

using StandardWell = Opm::StandardWell<Opm::Properties::TTag::WellModelTestTypeTag>;

struct SetupTest {

    using Grid = UnstructuredGrid;

    SetupTest()
    {
        const auto deck = Opm::Parser{}.parseFile("TESTWELLMODEL.DATA");
        this->ecl_state = std::make_unique<const Opm::EclipseState>(deck);

        const Opm::TableManager table(deck);
        const Opm::Runspec runspec(deck);

        this->schedule = std::make_unique<const Opm::Schedule>
            (deck, *this->ecl_state, std::make_shared<Opm::Python>());

        this->summaryState = std::make_unique<Opm::SummaryState>
            (schedule->getStartTime(),
             this->ecl_state->runspec().udqParams().undefinedValue());

        current_timestep = 0;
    };

    std::unique_ptr<const Opm::EclipseState> ecl_state;
    std::shared_ptr<Opm::Python> python;
    std::unique_ptr<const Opm::Schedule> schedule;
    std::unique_ptr<Opm::SummaryState> summaryState;
    std::vector<std::vector<Opm::PerforationData<double>>> well_perf_data;
    int current_timestep;
};

struct GlobalFixture {
    GlobalFixture()
    {
        int argcDummy = 1;
        const char *tmp[] = {"test_wellmodel", nullptr};
        char **argvDummy = const_cast<char**>(tmp);

        // MPI setup.
#if HAVE_DUNE_FEM
        Dune::Fem::MPIManager::initialize(argcDummy, argvDummy);
#else
        Dune::MPIHelper::instance(argcDummy, argvDummy);
#endif
        Opm::FlowGenericVanguard::setCommunication(std::make_unique<Opm::Parallel::Communication>());

        Opm::FlowMain<Opm::Properties::TTag::WellModelTestTypeTag>::setupParameters_(argcDummy, argvDummy, Dune::MPIHelper::getCommunication());
    }
};

BOOST_GLOBAL_FIXTURE(GlobalFixture);

BOOST_AUTO_TEST_CASE(TestStandardWellInput) {
    const SetupTest setup_test;
    const auto& wells_ecl = setup_test.schedule->getWells(setup_test.current_timestep);
    BOOST_CHECK_EQUAL( wells_ecl.size(), 2);
    const Opm::Well& well = wells_ecl[1];
    const Opm::BlackoilModelParameters<double> param;

    // For the conversion between the surface volume rate and resrevoir voidage rate
    typedef Opm::BlackOilFluidSystem<double> FluidSystem;
    using RateConverterType = Opm::RateConverter::
        SurfaceToReservoirVoidage<FluidSystem, std::vector<int> >;
    // Compute reservoir volumes for RESV controls.
    std::unique_ptr<RateConverterType> rateConverter;
    // Compute reservoir volumes for RESV controls.
    rateConverter.reset(new RateConverterType (std::vector<int>(10, 0)));

    Opm::PerforationData<double> dummy;
    std::vector<Opm::PerforationData<double>> pdata(well.getConnections().size(), dummy);
    for (auto c = 0*pdata.size(); c < pdata.size(); ++c) {
        pdata[c].ecl_index = c;
    }

    Opm::ParallelWellInfo<double> pinfo{well.name()};

    BOOST_CHECK_THROW( StandardWell( well, pinfo, -1, param, *rateConverter, 0, 3, 3, 0, pdata), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(WeldrawRateLimit) {
    const SetupTest setup_test;
    const auto& st = *setup_test.summaryState;
    using PMode = Opm::Well::ProducerCMode;

    // PROD1 at report step 0 has item 3 defaulted, so the limit applies to
    // the liquid rate; at report step 1 it selects the gas rate.
    const auto liq_well = setup_test.schedule->getWell("PROD1", 0);
    const auto gas_well = setup_test.schedule->getWell("PROD1", 1);

    BOOST_CHECK(liq_well.getWELDRAW().active());
    BOOST_CHECK(gas_well.getWELDRAW().active());

    // Without a rate in the well state the controls are left alone.
    {
        auto controls = liq_well.productionControls(st);
        StandardWell::applyWeldrawRateLimit(liq_well, std::nullopt, controls);
        BOOST_CHECK(! controls.hasControl(PMode::LRAT));
    }

    // The well is on GRAT from WCONPROD and has no liquid rate target, so a
    // liquid drawdown limit introduces one.
    {
        auto controls = liq_well.productionControls(st);
        BOOST_CHECK(! controls.hasControl(PMode::LRAT));

        StandardWell::applyWeldrawRateLimit(liq_well, 1234.0, controls);

        BOOST_CHECK(controls.hasControl(PMode::LRAT));
        BOOST_CHECK_CLOSE(controls.liquid_rate, 1234.0, 1.0e-10);
    }

    // A target of the well's own which is tighter than the limit stands.
    {
        auto controls = liq_well.productionControls(st);
        controls.liquid_rate = 100.0;
        controls.addControl(PMode::LRAT);

        StandardWell::applyWeldrawRateLimit(liq_well, 1234.0, controls);

        BOOST_CHECK_CLOSE(controls.liquid_rate, 100.0, 1.0e-10);
    }

    // A target of the well's own which is looser than the limit gives way.
    {
        auto controls = liq_well.productionControls(st);
        controls.liquid_rate = 5000.0;
        controls.addControl(PMode::LRAT);

        StandardWell::applyWeldrawRateLimit(liq_well, 1234.0, controls);

        BOOST_CHECK_CLOSE(controls.liquid_rate, 1234.0, 1.0e-10);
    }

    // With a gas target phase the limit acts on the gas rate instead, and
    // the same ordering against the well's own target applies.  WCONPROD
    // already puts this well on a gas rate target.
    {
        auto controls = gas_well.productionControls(st);
        BOOST_CHECK(controls.hasControl(PMode::GRAT));

        const auto own_target = controls.gas_rate;

        auto tighter = controls;
        StandardWell::applyWeldrawRateLimit(gas_well, 0.5 * own_target, tighter);
        BOOST_CHECK_CLOSE(tighter.gas_rate, 0.5 * own_target, 1.0e-10);
        BOOST_CHECK(! tighter.hasControl(PMode::LRAT));

        auto looser = controls;
        StandardWell::applyWeldrawRateLimit(gas_well, 2.0 * own_target, looser);
        BOOST_CHECK_CLOSE(looser.gas_rate, own_target, 1.0e-10);
    }
}

BOOST_AUTO_TEST_CASE(TestBehavoir) {
    const SetupTest setup_test;
    const auto& wells_ecl = setup_test.schedule->getWells(setup_test.current_timestep);
    const int current_timestep = setup_test.current_timestep;
    std::vector<std::unique_ptr<const StandardWell> >  wells;

    {
        const int nw = wells_ecl.size();
        const Opm::BlackoilModelParameters<double> param;

        for (int w = 0; w < nw; ++w) {
            // For the conversion between the surface volume rate and resrevoir voidage rate
            using FluidSystem = Opm::BlackOilFluidSystem<double>;
            using RateConverterType = Opm::RateConverter::
                SurfaceToReservoirVoidage<FluidSystem, std::vector<int> >;
            // Compute reservoir volumes for RESV controls.
            // TODO: not sure why for this class the initlizer list does not work
            // otherwise we should make a meaningful const PhaseUsage here.
            std::unique_ptr<RateConverterType> rateConverter;
            // Compute reservoir volumes for RESV controls.
            rateConverter.reset(new RateConverterType (std::vector<int>(10, 0)));
            Opm::PerforationData<double> dummy;
            std::vector<Opm::PerforationData<double>> pdata(wells_ecl[w].getConnections().size(), dummy);
            for (auto c = 0*pdata.size(); c < pdata.size(); ++c) {
                pdata[c].ecl_index = c;
            }

            Opm::ParallelWellInfo<double> pinfo{wells_ecl[w].name()};
            wells.emplace_back(new StandardWell(wells_ecl[w], pinfo, current_timestep, param, *rateConverter, 0, 3, 3, w, pdata) );
        }
    }

    // first well, it is a production well from the deck
    {
        const auto& well = wells[0];
        BOOST_CHECK_EQUAL(well->name(), "PROD1");
        BOOST_CHECK(well->isProducer());
        BOOST_CHECK(StandardWell::Indices::numEq == 3);
        BOOST_CHECK(well->numStaticWellEq== 4);
    }

    // second well, it is the injection well from the deck
    {
        const auto& well = wells[1];
        BOOST_CHECK_EQUAL(well->name(), "INJE1");
        BOOST_CHECK(well->isInjector());
        BOOST_CHECK(StandardWell::Indices::numEq == 3);
        BOOST_CHECK(well->numStaticWellEq== 4);
    }
}

// A well that can not operate is stopped in the iterations, and a stopped well can have crossflow.
// When the iterations have converged, such a well is shut if WELSPECS says that it is to be shut,
// and the iterations must continue without its crossflow.
//
// In SHUT_STOPPED_WELLS.DATA, all producers are on a BHP target above the pressure of all layers,
// so they can not operate. The layers have no vertical communication and alternate between 200
// and 250 bar, so a stopped well with connections in several layers has crossflow:
//   STD    standard well, to be shut (WELSPECS item 9 SHUT)
//   MSW    multisegment well, to be shut
//   STOPXF to be stopped (item 9 STOP) with crossflow allowed (item 10 YES)
//   NOXF   to be shut, but only connected to one layer, so it has no crossflow
//   REV    to be shut, but revived in the iterations before the convergence check
BOOST_AUTO_TEST_CASE(ShutStoppedWellsWithCrossflow)
{
    using TypeTag = Opm::Properties::TTag::TestTypeTag;
    using RateVector = Opm::GetPropType<TypeTag, Opm::Properties::RateVector>;

    auto simulator = Opm::initSimulator<TypeTag>("SHUT_STOPPED_WELLS.DATA", "test_wellmodel");
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/86400.0);
    simulator->setTimeStepSize(86400.0);
    simulator->problem().resetIterationForNewTimestep();

    auto& well_model = simulator->problem().wellModel();
    well_model.beginReportStep(0);
    well_model.beginTimeStep();

    const auto well = [&well_model](const std::string& name) -> Opm::WellInterface<TypeTag>& {
        for (const auto& w : well_model) {
            if (w->name() == name) {
                return *w;
            }
        }
        throw std::invalid_argument("No well " + name);
    };
    // total absolute connection rate, in surface volume per second
    const auto connection_flow = [&well_model](const std::string& name) {
        double flow = 0.0;
        for (const auto rate : well_model.wellState().well(name).perf_data.phase_rates) {
            flow += std::abs(rate);
        }
        return flow;
    };
    // flow both into and out of the well
    const auto crossflow = [&well_model](const std::string& name) {
        double inflow = 0.0;
        double outflow = 0.0;
        for (const auto rate : well_model.wellState().well(name).perf_data.phase_rates) {
            (rate > 0.0 ? inflow : outflow) += std::abs(rate);
        }
        return std::min(inflow, outflow);
    };
    const auto check_isolated = [&](const std::string& name) {
        BOOST_TEST_CONTEXT("well " << name) {
            const auto& w = well(name);
            BOOST_CHECK(w.wellIsShut());
            const auto& ws = well_model.wellState().well(name);
            for (const auto rate : ws.surface_rates) {
                BOOST_CHECK_EQUAL(rate, 0.0);
            }
            for (const auto rate : ws.reservoir_rates) {
                BOOST_CHECK_EQUAL(rate, 0.0);
            }
            for (const auto rate : ws.segments.rates) {
                BOOST_CHECK_EQUAL(rate, 0.0);
            }
            BOOST_CHECK_EQUAL(ws.energy_rate, 0.0);
            BOOST_CHECK_EQUAL(connection_flow(name), 0.0);
            for (const auto& rates : w.connectionRates()) {
                for (std::size_t eq = 0; eq < rates.size(); ++eq) {
                    BOOST_CHECK_EQUAL(Opm::getValue(rates[eq]), 0.0);
                }
            }
            // the source terms of the cells, which are only connected to this well
            for (const int cell : w.cells()) {
                RateVector rate(0.0);
                well_model.computeTotalRatesForDof(rate, cell);
                for (std::size_t eq = 0; eq < rate.size(); ++eq) {
                    BOOST_CHECK_EQUAL(Opm::getValue(rate[eq]), 0.0);
                }
            }
        }
    };

    BOOST_REQUIRE(dynamic_cast<Opm::MultisegmentWell<TypeTag>*>(&well("MSW")) != nullptr);

    // first iteration: the wells are stopped, and all but NOXF have crossflow
    well_model.beginIteration();
    for (const auto* name : {"STD", "MSW", "STOPXF", "NOXF", "REV"}) {
        BOOST_TEST_CONTEXT("well " << name) {
            BOOST_CHECK(well(name).wellIsStopped());
        }
    }
    for (const auto* name : {"STD", "MSW", "STOPXF", "REV"}) {
        BOOST_TEST_CONTEXT("well " << name) {
            BOOST_CHECK_GT(crossflow(name), 1.0e-4);
        }
    }
    BOOST_CHECK_EQUAL(crossflow("NOXF"), 0.0);

    // REV is revived before the iterations converge
    well("REV").openWell();

    // The iterations have converged: STD and MSW are shut, so the iterations must continue.
    BOOST_CHECK(well_model.shutStoppedWellsWithCrossflow());
    BOOST_CHECK(well("STD").wellIsShut());
    BOOST_CHECK(well("MSW").wellIsShut());
    BOOST_CHECK(well("STOPXF").wellIsStopped());
    BOOST_CHECK(well("NOXF").wellIsStopped());
    BOOST_CHECK(!well("REV").wellIsStopped() && !well("REV").wellIsShut());
    // no more wells to shut, so the iterations can converge
    BOOST_CHECK(!well_model.shutStoppedWellsWithCrossflow());

    // next iteration: the shut wells stay out of the equations
    simulator->problem().markTimestepInitialized();
    simulator->problem().advanceIteration();
    well_model.beginIteration();
    check_isolated("STD");
    check_isolated("MSW");
    BOOST_CHECK(well("STOPXF").wellIsStopped());
    BOOST_CHECK_GT(crossflow("STOPXF"), 1.0e-4);

    // REV can not operate and is stopped again, so it is shut at the next convergence check
    BOOST_CHECK(well("REV").wellIsStopped());
    BOOST_CHECK(well_model.shutStoppedWellsWithCrossflow());
    simulator->problem().advanceIteration();
    well_model.beginIteration();
    check_isolated("REV");
}
