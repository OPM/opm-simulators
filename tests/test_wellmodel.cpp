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
#include <opm/simulators/wells/BlackoilWellModel.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>

#if HAVE_DUNE_FEM
#include <dune/fem/misc/mpimanager.hh>
#else
#include <dune/common/parallel/mpihelper.hh>
#endif

#include <memory>
#include <stdexcept>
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

BOOST_AUTO_TEST_CASE(FreePhaseVolumes)
{
    using FluidSystem = StandardWell::FluidSystem;
    using Values = StandardWell::PhaseValues<double>;
    constexpr auto water = FluidSystem::waterPhaseIdx;
    constexpr auto oil = FluidSystem::oilPhaseIdx;
    constexpr auto gas = FluidSystem::gasPhaseIdx;

    Values inv_b{};
    inv_b[water] = 0.95;
    inv_b[oil] = 0.8;
    inv_b[gas] = 0.01;

    const auto surface = [](const double w, const double o, const double g)
    {
        Values q{};
        q[water] = w;
        q[oil] = o;
        q[gas] = g;
        return q;
    };

    // the free phases and what they carry of the other components add up to the surface volumes
    const auto check_balance = [&inv_b](const Values& q, const Values& volumes,
                                        const double rs, const double rv,
                                        const double rsw, const double rvw)
    {
        const double free_water = volumes[water] * inv_b[water];
        const double free_oil = volumes[oil] * inv_b[oil];
        const double free_gas = volumes[gas] * inv_b[gas];
        BOOST_CHECK_CLOSE(free_water + rvw * free_gas, q[water], 1.0e-10);
        BOOST_CHECK_CLOSE(free_oil + rv * free_gas, q[oil], 1.0e-10);
        BOOST_CHECK_CLOSE(free_gas + rs * free_oil + rsw * free_water, q[gas], 1.0e-10);
    };

    // gas dissolved in water only: the dissolved gas is not free gas
    {
        const auto q = surface(1.0, 0.0, 10.0);
        const auto volumes = StandardWell::freePhaseVolumes(q, inv_b, 0.0, 0.0, 2.0, 0.0);
        BOOST_CHECK_CLOSE(volumes[gas], 8.0 / 0.01, 1.0e-10);
        BOOST_CHECK_CLOSE(volumes[water], 1.0 / 0.95, 1.0e-10);
        BOOST_CHECK_EQUAL(volumes[oil], 0.0);
        check_balance(q, volumes, 0.0, 0.0, 2.0, 0.0);
    }

    // water vaporized in gas only: the vaporized water is not free water
    {
        const auto q = surface(1.0, 0.0, 100.0);
        const auto volumes = StandardWell::freePhaseVolumes(q, inv_b, 0.0, 0.0, 0.0, 0.004);
        BOOST_CHECK_CLOSE(volumes[gas], 100.0 / 0.01, 1.0e-10);
        BOOST_CHECK_CLOSE(volumes[water], 0.6 / 0.95, 1.0e-10);
        BOOST_CHECK_EQUAL(volumes[oil], 0.0);
        check_balance(q, volumes, 0.0, 0.0, 0.0, 0.004);
    }

    // both gas-water transfers
    {
        const auto q = surface(1.0, 0.0, 100.0);
        const auto volumes = StandardWell::freePhaseVolumes(q, inv_b, 0.0, 0.0, 2.0, 0.004);
        BOOST_CHECK_CLOSE(volumes[gas], 98.0 / 0.992 / 0.01, 1.0e-10);
        check_balance(q, volumes, 0.0, 0.0, 2.0, 0.004);
    }

    // water vaporized in gas with an oil phase: the gas-oil split sets the free gas
    {
        const auto q = surface(1.0, 5.0, 100.0);
        const auto volumes = StandardWell::freePhaseVolumes(q, inv_b, 10.0, 0.001, 0.0, 0.004);
        const double free_gas = 50.0 / 0.99;
        BOOST_CHECK_CLOSE(volumes[gas], free_gas / 0.01, 1.0e-10);
        BOOST_CHECK_CLOSE(volumes[oil], (5.0 - 0.001 * free_gas) / 0.8, 1.0e-10);
        BOOST_CHECK_CLOSE(volumes[water], (1.0 - 0.004 * free_gas) / 0.95, 1.0e-10);
        check_balance(q, volumes, 10.0, 0.001, 0.0, 0.004);
    }
}

BOOST_AUTO_TEST_CASE(WellboreAccumulation)
{
    using Eval = Opm::DenseAd::Evaluation<double, 2>;
    StandardWell::WellboreStorage storage;
    storage.initial_ratio = 0.02;
    storage.initial_fractions[0] = 1.0;

    // At fixed gas composition, doubling the pressure halves the gas volume ratio.
    const auto pressure = Eval::createVariable(2.0, 0);
    const auto fraction = Eval::createVariable(1.0, 1);
    const auto ratio = storage.initial_ratio / pressure;
    const auto rate = storage.accumulation(0, fraction, Opm::getValue(ratio), 3.0, 10.0);
    const double expected = storage.volume * (1.0 / 0.01 - 1.0 / 0.02) * 3.0 / 10.0;
    BOOST_CHECK_CLOSE(rate.value(), expected, 1.0e-10);
    BOOST_CHECK_EQUAL(rate.derivative(0), 0.0);
    BOOST_CHECK_CLOSE(rate.derivative(1), storage.volume / 0.01 * 3.0 / 10.0, 1.0e-10);

    // STOP and zero rate targets freeze the volume ratio, but allow composition changes.
    const auto stopped = storage.accumulation(0, fraction, std::nullopt, 3.0, 10.0);
    BOOST_CHECK_EQUAL(stopped.value(), 0.0);
    BOOST_CHECK_EQUAL(stopped.derivative(0), 0.0);
    BOOST_CHECK_CLOSE(stopped.derivative(1), storage.volume / 0.02 * 3.0 / 10.0, 1.0e-10);
}
