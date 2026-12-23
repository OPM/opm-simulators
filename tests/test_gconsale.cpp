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
 * \brief Tests for the gas injection and production of a group with a sales target (GCONSALE)
 *
 * Group G in GCONSALE.DATA has a gas injection rate limit of 3000 sm3/day, a
 * reinjection fraction of 0.5, a sales target of 500 sm3/day and a highest
 * sales rate of 600 sm3/day. The tests
 * set the gas the group has (its reinjection rates) and the rates of its wells
 * by hand.
 */

#define BOOST_TEST_MODULE GConSale
#include "SimulatorFixture.hpp"
#include "ToleranceAndUnitFixture.hpp"

#include <opm/input/eclipse/Schedule/Group/Group.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/utils/DeferredLogger.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>
#include <opm/simulators/wells/BlackoilWellModelConstraints.hpp>
#include <opm/simulators/wells/GroupState.hpp>
#include <opm/simulators/wells/WellState.hpp>

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace Opm::Properties::TTag {
    struct TestGConSaleTypeTag {
        using InheritsFrom = std::tuple<TestTypeTag>;
    };
}

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

struct GConSaleFixture : ToleranceAndUnitFixture
{
    using TypeTag = Opm::Properties::TTag::TestGConSaleTypeTag;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;
    using Constraints = Opm::BlackoilWellModelConstraints<double, IndexTraits>;

    GConSaleFixture()
    {
        simulator_ = Opm::initSimulator<TypeTag>("GCONSALE.DATA");
        simulator_->model().applyInitialSolution();
        simulator_->setEpisodeIndex(-1);
        simulator_->setEpisodeLength(0.0);
        simulator_->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
        simulator_->setTimeStepSize(Opm::unit::day);
        simulator_->problem().resetIterationForNewTimestep();
        wellModel().beginReportStep(report_step_);

        const auto& pu = wellModel().phaseUsage();
        num_phases_ = pu.numActivePhases();
        gas_pos_ = pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx);
    }

    WellModel& wellModel() { return simulator_->problem().wellModel(); }
    auto& groupState() { return wellModel().groupState(); }
    auto& wellState() { return wellModel().wellState(); }
    const Opm::Group& group() const
    {
        return simulator_->vanguard().schedule().getGroup("G", report_step_);
    }

    //! The gas group G has, in sm3/day: its reinjection rate of gas
    void setAvailableGas(const double metric)
    {
        std::vector<double> rein(num_phases_, 0.0);
        rein[gas_pos_] = si_rate(metric);
        groupState().update_injection_rein_rates("G", rein);
    }

    //! Gas rates of the producer and the injector, in sm3/day
    void setWellRates(const double production, const double injection)
    {
        auto& ws = wellState();
        auto& prod = ws.well("PROD");
        std::ranges::fill(prod.surface_rates, 0.0);
        prod.surface_rates[gas_pos_] = si_rate(-production);
        auto& inj = ws.well("GINJ");
        std::ranges::fill(inj.surface_rates, 0.0);
        inj.surface_rates[gas_pos_] = si_rate(injection);
        inj.injection_cmode = Opm::WellInjectorCMode::GRUP;
    }

    //! Gas rate of the injector, in sm3/day
    double injectionRate()
    {
        return metric_rate(wellState().well("GINJ").surface_rates[gas_pos_]);
    }

    //! Check the constraints of G, as at the end of a Newton iteration, and
    //! return its gas injection mode afterwards.
    Opm::Group::InjectionCMode checkConstraints(const Opm::Group::InjectionCMode mode)
    {
        groupState().injection_control("G", Opm::Phase::GAS, mode);
        std::map<std::string, std::array<std::vector<Opm::Group::InjectionCMode>, 3>> switched_inj;
        std::map<std::string, std::vector<Opm::Group::ProductionCMode>> switched_prod;
        std::map<std::string, std::pair<std::string, std::string>> closed_offending_wells;
        Opm::DeferredLogger deferred_logger;
        Constraints{wellModel()}.updateGroupIndividualControl(
            group(), report_step_, /*max_number_of_group_switch=*/10,
            /*update_group_switching_log=*/true, switched_inj, switched_prod,
            closed_offending_wells, groupState(), wellState(), deferred_logger);
        return groupState().injection_control("G", Opm::Phase::GAS);
    }

    //! Check the sales limit, as with the converged rates of a time step
    //! \return Whether the target of G changed
    bool applySalesLimit() { return wellModel().applyGasSalesLimits(report_step_); }

private:
    std::unique_ptr<Opm::Simulator<TypeTag>> simulator_;
    int report_step_{0};
    int num_phases_{0};
    int gas_pos_{0};
};

} // anonymous namespace

BOOST_FIXTURE_TEST_SUITE(GConSaleTests, GConSaleFixture)

//! The SALE target is the gas the group has minus its sales target, and not
//! below zero.
BOOST_AUTO_TEST_CASE(SalesInjectionTarget)
{
    const auto& gsh = wellModel().groupStateHelper();

    setAvailableGas(2500.0);
    checkRate(metric_rate(gsh.getSalesInjectionTarget(group())), 2000.0);

    setAvailableGas(300.0);
    checkRate(metric_rate(gsh.getSalesInjectionTarget(group())), 0.0);
}

//! A group in SALE that injects its sales surplus (2500 - 500) stays in SALE,
//! although that is above its REIN limit (0.5 * 2500).
BOOST_AUTO_TEST_CASE(StaysInSaleAboveReinjectionFraction)
{
    setAvailableGas(2500.0);
    setWellRates(/*production=*/2500.0, /*injection=*/2000.0);

    BOOST_CHECK(checkConstraints(Opm::Group::InjectionCMode::SALE)
                == Opm::Group::InjectionCMode::SALE);
}

//! A group in RATE mode that injects more than its sales surplus switches to
//! SALE, and its injector is scaled down to the surplus.
BOOST_AUTO_TEST_CASE(SwitchesFromRateToSale)
{
    setAvailableGas(2500.0);
    setWellRates(/*production=*/2500.0, /*injection=*/2500.0);

    BOOST_CHECK(checkConstraints(Opm::Group::InjectionCMode::RATE)
                == Opm::Group::InjectionCMode::SALE);
    checkRate(injectionRate(), 2000.0);
}

//! A group in RATE mode that injects exactly its sales surplus stays in RATE.
BOOST_AUTO_TEST_CASE(StaysAtRateAtSurplus)
{
    setAvailableGas(2500.0);
    setWellRates(/*production=*/2500.0, /*injection=*/2000.0);

    BOOST_CHECK(checkConstraints(Opm::Group::InjectionCMode::RATE)
                == Opm::Group::InjectionCMode::RATE);
}

//! A group that sells more than allowed gets a gas target that gives its sales
//! target, and a lower one if it then injects less. The expected gas target is
//! the sales target, 500 sm3/day, plus the injected gas.
BOOST_AUTO_TEST_CASE(LimitsProductionToSales)
{
    groupState().production_control("G", Opm::Group::ProductionCMode::ORAT);
    setWellRates(/*production=*/2500.0, /*injection=*/1000.0);
    BOOST_CHECK(applySalesLimit());
    BOOST_CHECK(groupState().production_control("G") == Opm::Group::ProductionCMode::GRAT);
    checkRate(metric_rate(groupState().grat_sales_target("G")), 1500.0);

    setWellRates(/*production=*/1500.0, /*injection=*/1000.0);
    BOOST_CHECK(!applySalesLimit());

    setWellRates(/*production=*/1500.0, /*injection=*/400.0);
    BOOST_CHECK(applySalesLimit());
    checkRate(metric_rate(groupState().grat_sales_target("G")), 900.0);
}

//! The limit does not change again if the wells do not follow it. The time step
//! could not end otherwise.
BOOST_AUTO_TEST_CASE(KeepsTheLimitThatNoWellFollows)
{
    groupState().production_control("G", Opm::Group::ProductionCMode::NONE);
    setWellRates(/*production=*/2500.0, /*injection=*/1000.0);
    BOOST_CHECK(applySalesLimit());
    BOOST_CHECK(!applySalesLimit());
    checkRate(metric_rate(groupState().grat_sales_target("G")), 1500.0);
}

//! A group that sells less than the highest sales rate keeps its control.
BOOST_AUTO_TEST_CASE(KeepsTheControlBelowTheSalesLimit)
{
    groupState().production_control("G", Opm::Group::ProductionCMode::ORAT);
    setWellRates(/*production=*/2500.0, /*injection=*/1950.0);
    BOOST_CHECK(!applySalesLimit());
    BOOST_CHECK(groupState().production_control("G") == Opm::Group::ProductionCMode::ORAT);
}

BOOST_AUTO_TEST_SUITE_END()
