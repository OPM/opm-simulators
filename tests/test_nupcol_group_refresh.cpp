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

#define BOOST_TEST_MODULE NupcolGroupRefresh

#include "SimulatorFixture.hpp"
#include "ToleranceAndUnitFixture.hpp"

#include <opm/input/eclipse/Schedule/Group/Group.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>
#include <opm/simulators/wells/GroupState.hpp>
#include <opm/simulators/wells/WellState.hpp>

#include <boost/test/unit_test.hpp>

#include <array>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace Opm::Properties::TTag {
    struct TestNupcolGroupRefreshTypeTag {
        using InheritsFrom = std::tuple<TestTypeTag>;
    };
}

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

using CMode = Opm::Group::InjectionCMode;

//! Rates in metric units, by canonical phase
struct Rates
{
    double oil{0.0};
    double water{0.0};
    double gas{0.0};
};

struct NupcolGroupRefreshFixture : ToleranceAndUnitFixture
{
    using TypeTag = Opm::Properties::TTag::TestNupcolGroupRefreshTypeTag;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;

    NupcolGroupRefreshFixture()
    {
        simulator_ = Opm::initSimulator<TypeTag>("NUPCOL_GROUP_REFRESH.DATA");
        simulator_->model().applyInitialSolution();
        simulator_->setEpisodeIndex(-1);
        simulator_->setEpisodeLength(0.0);
        simulator_->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
        simulator_->setTimeStepSize(Opm::unit::day);
        simulator_->problem().resetIterationForNewTimestep();
        wellModel().beginReportStep(report_step_);

        const auto& pu = wellModel().phaseUsage();
        oil_pos_ = pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx);
        water_pos_ = pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx);
        gas_pos_ = pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx);

        setProduction("P1", {.oil = 1000.0, .water = 500.0, .gas = 100000.0});
        setProduction("P2", {.oil = 1000.0, .water = 500.0, .gas = 100000.0});
    }

    WellModel& wellModel() { return simulator_->problem().wellModel(); }

    //! Production of a well, the same numbers at surface and reservoir
    //! conditions, unless the reservoir rates are given
    void setProduction(const std::string& well, const Rates& surface)
    {
        setProduction(well, surface, surface);
    }

    void setProduction(const std::string& well, const Rates& surface, const Rates& reservoir)
    {
        auto& ws = wellModel().wellState().well(well);
        set(ws.surface_rates, surface);
        set(ws.reservoir_rates, reservoir);
    }

    //! The injection modes of the three injecting groups
    void setModes(const CMode water_vrep_group, const CMode gas_rein_group, const CMode sales_group)
    {
        auto& gs = wellModel().groupState();
        gs.injection_control("WINJG", Opm::Phase::WATER, water_vrep_group);
        gs.injection_control("GINJG", Opm::Phase::GAS, gas_rein_group);
        gs.injection_control("SALEG", Opm::Phase::GAS, sales_group);
    }

    //! Freeze the NUPCOL well state at the present rates, and leave the
    //! NUPCOL iterations.
    void passNupcol()
    {
        updateGroupData();
        const int nupcol = simulator_->vanguard().schedule()[report_step_].nupcol();
        for (int i = 0; i < nupcol; ++i) {
            simulator_->problem().advanceIteration();
        }
    }

    void updateGroupData()
    {
        auto guard = wellModel().groupStateHelper().pushLogger();
        wellModel().updateAndCommunicateGroupData(report_step_, /*update_wellgrouptarget=*/false);
    }

    //! Whether the NUPCOL well state now has the rates of the present one
    bool nupcolStateRefreshed()
    {
        const auto& nupcol_state = wellModel().nupcolWellState();
        const auto& state = wellModel().wellState();
        for (const auto* well : {"P1", "P2"}) {
            if (nupcol_state.well(well).surface_rates != state.well(well).surface_rates ||
                nupcol_state.well(well).reservoir_rates != state.well(well).reservoir_rates)
            {
                return false;
            }
        }
        return true;
    }

private:
    void set(std::vector<double>& rates, const Rates& metric) const
    {
        rates.assign(rates.size(), 0.0);
        rates[oil_pos_] = si_rate(-metric.oil);
        rates[water_pos_] = si_rate(-metric.water);
        rates[gas_pos_] = si_rate(-metric.gas);
    }

    std::unique_ptr<Opm::Simulator<TypeTag>> simulator_;
    int report_step_{0};
    int oil_pos_{0};
    int water_pos_{0};
    int gas_pos_{0};
};

} // anonymous namespace

BOOST_FIXTURE_TEST_SUITE(NupcolGroupRefreshTests, NupcolGroupRefreshFixture)

//! The VREP target of WINJG follows the voidage of PRODG; WINJG itself
//! produces nothing.
BOOST_AUTO_TEST_CASE(VoidageGroupProductionChanges)
{
    setModes(/*water_vrep_group=*/CMode::VREP,
             /*gas_rein_group=*/CMode::RATE,
             /*sales_group=*/CMode::RATE);
    passNupcol();

    setProduction("P1", {.oil = 1000.0, .water = 1500.0, .gas = 100000.0});
    updateGroupData();
    BOOST_CHECK(nupcolStateRefreshed());
}

//! The REIN target of GINJG follows the gas production of PRODG.
BOOST_AUTO_TEST_CASE(ReinjectionGroupGasChanges)
{
    setModes(/*water_vrep_group=*/CMode::RATE,
             /*gas_rein_group=*/CMode::REIN,
             /*sales_group=*/CMode::RATE);
    passNupcol();

    setProduction("P1", {.oil = 1000.0, .water = 500.0, .gas = 90000.0});
    updateGroupData();
    BOOST_CHECK(nupcolStateRefreshed());
}

//! A fall in the gas production is not hidden by an equal rise in water.
BOOST_AUTO_TEST_CASE(ReinjectionGroupGasOffsetByWater)
{
    setModes(/*water_vrep_group=*/CMode::RATE,
             /*gas_rein_group=*/CMode::REIN,
             /*sales_group=*/CMode::RATE);
    passNupcol();

    setProduction("P1", {.oil = 1000.0, .water = 10500.0, .gas = 90000.0});
    updateGroupData();
    BOOST_CHECK(nupcolStateRefreshed());
}

//! The gas REIN target does not follow the water production.  The water
//! rise is above the tolerance for the sum over all phases.
BOOST_AUTO_TEST_CASE(ReinjectionGroupWaterChanges)
{
    setModes(/*water_vrep_group=*/CMode::RATE,
             /*gas_rein_group=*/CMode::REIN,
             /*sales_group=*/CMode::RATE);
    passNupcol();

    setProduction("P1", {.oil = 1000.0, .water = 1500.0, .gas = 100000.0});
    updateGroupData();
    BOOST_CHECK(!nupcolStateRefreshed());
}

//! A sales group in VREP needs its own gas production to switch back to
//! SALE, also when its voidage is unchanged.
BOOST_AUTO_TEST_CASE(SalesGroupInVrepGasChanges)
{
    setModes(/*water_vrep_group=*/CMode::RATE,
             /*gas_rein_group=*/CMode::RATE,
             /*sales_group=*/CMode::VREP);
    passNupcol();

    setProduction("P2", /*surface=*/{.oil = 1000.0, .water = 500.0, .gas = 80000.0},
                  /*reservoir=*/{.oil = 1000.0, .water = 20500.0, .gas = 80000.0});
    updateGroupData();
    BOOST_CHECK(nupcolStateRefreshed());
}

BOOST_AUTO_TEST_SUITE_END()
