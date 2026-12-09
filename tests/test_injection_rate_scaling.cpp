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
 * \brief Test of GroupStateHelper::updateWellRatesFromGroupTargetScale(),
 *        which scales the well rates after a group switches control.
 *
 * Group hierarchy used in the test (INJECTION_RATE_SCALING.DATA):
 * \code
 *                FIELD
 *                  |
 *                PLAT
 *              /      \
 *          MANI        SUB (own gas control, none for water)
 *        /  |  \       /  \
 *    PROD WINJ GINJ  SWINJ SGINJ
 * \endcode
 */

#define BOOST_TEST_MODULE InjectionRateScaling
#include "SimulatorFixture.hpp"
#include "ToleranceAndUnitFixture.hpp"

#include <opm/input/eclipse/Schedule/Group/Group.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>
#include <opm/simulators/wells/GroupState.hpp>
#include <opm/simulators/wells/WellState.hpp>

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace Opm::Properties::TTag {
    struct TestInjectionRateScalingTypeTag {
        using InheritsFrom = std::tuple<TestTypeTag>;
    };
}

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

//! \brief Sets up the wells of INJECTION_RATE_SCALING.DATA under group control,
//!        with known surface and reservoir rates.
struct RateScalingFixture : ToleranceAndUnitFixture
{
    using TypeTag = Opm::Properties::TTag::TestInjectionRateScalingTypeTag;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;

    //! Rates in SM3/day (surface) and RM3/day (reservoir), positive for
    //! injection, negative for production.
    struct Rates
    {
        double surface;
        double reservoir;
    };

    RateScalingFixture()
    {
        simulator_ = Opm::initSimulator<TypeTag>("INJECTION_RATE_SCALING.DATA");
        simulator_->model().applyInitialSolution();
        simulator_->setEpisodeIndex(-1);
        simulator_->setEpisodeLength(0.0);
        simulator_->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
        simulator_->setTimeStepSize(Opm::unit::day);
        simulator_->problem().resetIterationForNewTimestep();
        wellModel().beginReportStep(report_step_idx_);

        const auto& pu = wellModel().phaseUsage();
        water_pos_ = pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx);
        oil_pos_ = pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx);
        gas_pos_ = pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx);

        setInjector_("WINJ", water_pos_);
        setInjector_("SWINJ", water_pos_);
        setInjector_("GINJ", gas_pos_);
        setInjector_("SGINJ", gas_pos_);
        setProducer_("PROD");

        auto& gs = wellModel().groupState();
        for (const auto phase : {Opm::Phase::WATER, Opm::Phase::OIL, Opm::Phase::GAS}) {
            gs.injection_control("PLAT", phase, Opm::Group::InjectionCMode::RATE);
            gs.injection_control("MANI", phase, Opm::Group::InjectionCMode::FLD);
            gs.injection_control("SUB", phase, Opm::Group::InjectionCMode::FLD);
        }
        // SUB keeps its own gas control; its water follows PLAT.
        gs.injection_control("SUB", Opm::Phase::GAS, Opm::Group::InjectionCMode::RATE);
        gs.production_control("PLAT", Opm::Group::ProductionCMode::ORAT);
        gs.production_control("MANI", Opm::Group::ProductionCMode::FLD);
        gs.production_control("SUB", Opm::Group::ProductionCMode::FLD);
    }

    WellModel& wellModel() { return simulator_->problem().wellModel(); }

    const Opm::Group& plat() const
    {
        return simulator_->vanguard().schedule().getGroup("PLAT", report_step_idx_);
    }

    //! Scales the wells below PLAT, as after a switch of PLAT's control.
    void scalePlat(const double factor,
                   const bool is_injector,
                   const std::optional<Opm::Phase> phase = std::nullopt)
    {
        wellModel().groupStateHelper().updateWellRatesFromGroupTargetScale(
            factor, plat(), is_injector, wellModel().wellState(), phase);
    }

    //! The surface and reservoir rate of a well in its own phase, after scaling,
    //! divided by the rates set up.
    Rates ratio(const std::string& name)
    {
        const auto& ws = wellModel().wellState().well(name);
        const int pos = phase_pos_.at(name);
        const Rates& initial = initial_.at(name);
        return {metric_rate(ws.surface_rates[pos]) / initial.surface,
                metric_rate(ws.reservoir_rates[pos]) / initial.reservoir};
    }

    static void checkRatio(const Rates& actual, double surface, double reservoir)
    {
        checkClose(actual.surface, surface);
        checkClose(actual.reservoir, reservoir);
    }

    int water_pos_{0};
    int oil_pos_{0};
    int gas_pos_{0};

private:
    std::unique_ptr<Opm::Simulator<TypeTag>> simulator_;
    int report_step_idx_{0};
    std::map<std::string, int> phase_pos_;
    std::map<std::string, Rates> initial_;

    void setRates_(const std::string& name, const int pos, const Rates& rates)
    {
        auto& well = wellModel().wellState().well(name);
        std::ranges::fill(well.surface_rates, 0.0);
        std::ranges::fill(well.reservoir_rates, 0.0);
        well.surface_rates[pos] = si_rate(rates.surface);
        well.reservoir_rates[pos] = si_rate(rates.reservoir);
        phase_pos_[name] = pos;
        initial_[name] = rates;
    }

    // The rates set by setInjector_() and setProducer_() are arbitrary: the
    // tests check ratios. The surface and the reservoir rate differ, so that
    // a mix-up of the two shows as a wrong ratio.
    void setInjector_(const std::string& name, const int pos)
    {
        setRates_(name, pos, {.surface = 1000.0, .reservoir = 1100.0});
        wellModel().wellState().well(name).injection_cmode = Opm::Well::InjectorCMode::GRUP;
    }

    void setProducer_(const std::string& name)
    {
        setRates_(name, oil_pos_, {.surface = -500.0, .reservoir = -600.0});
        wellModel().wellState().well(name).production_cmode = Opm::Well::ProducerCMode::GRUP;
    }
};

} // anonymous namespace

BOOST_FIXTURE_TEST_SUITE(InjectionRateScalingTests, RateScalingFixture)

//! \brief A water switch at PLAT scales the water injectors only, also the one
//!        below SUB, whose water follows PLAT.  Surface and reservoir rates are
//!        both scaled.
BOOST_AUTO_TEST_CASE(WaterScalesWaterInjectorsOnly)
{
    scalePlat(0.5, /*is_injector=*/true, Opm::Phase::WATER);

    checkRatio(ratio("WINJ"), 0.5, 0.5);
    checkRatio(ratio("SWINJ"), 0.5, 0.5);
    checkRatio(ratio("GINJ"), 1.0, 1.0);
    checkRatio(ratio("SGINJ"), 1.0, 1.0);
    checkRatio(ratio("PROD"), 1.0, 1.0);
}

//! \brief A gas switch at PLAT scales the gas injector of MANI, and stops at
//!        SUB, which has its own gas control.
BOOST_AUTO_TEST_CASE(GasStopsAtSubgroupWithOwnGasControl)
{
    scalePlat(0.5, /*is_injector=*/true, Opm::Phase::GAS);

    checkRatio(ratio("GINJ"), 0.5, 0.5);
    checkRatio(ratio("SGINJ"), 1.0, 1.0);
    checkRatio(ratio("WINJ"), 1.0, 1.0);
    checkRatio(ratio("SWINJ"), 1.0, 1.0);
    checkRatio(ratio("PROD"), 1.0, 1.0);
}

//! \brief Without a phase, the injectors of all phases are scaled, and SUB
//!        stops the recursion because it has its own control in one phase.
BOOST_AUTO_TEST_CASE(NoPhaseScalesAllInjectorPhases)
{
    scalePlat(0.5, /*is_injector=*/true);

    checkRatio(ratio("WINJ"), 0.5, 0.5);
    checkRatio(ratio("GINJ"), 0.5, 0.5);
    checkRatio(ratio("SWINJ"), 1.0, 1.0);
    checkRatio(ratio("SGINJ"), 1.0, 1.0);
    checkRatio(ratio("PROD"), 1.0, 1.0);
}

//! \brief A production switch scales the surface rates of the producers only;
//!        their reservoir rates are left alone.
BOOST_AUTO_TEST_CASE(ProductionScalesProducerSurfaceRates)
{
    scalePlat(0.5, /*is_injector=*/false);

    checkRatio(ratio("PROD"), 0.5, 1.0);
    checkRatio(ratio("WINJ"), 1.0, 1.0);
    checkRatio(ratio("GINJ"), 1.0, 1.0);
    checkRatio(ratio("SWINJ"), 1.0, 1.0);
    checkRatio(ratio("SGINJ"), 1.0, 1.0);
}

//! \brief A well that is not under group control is not scaled.
BOOST_AUTO_TEST_CASE(IndividuallyControlledInjectorIsNotScaled)
{
    wellModel().wellState().well("WINJ").injection_cmode = Opm::Well::InjectorCMode::RATE;

    scalePlat(0.5, /*is_injector=*/true, Opm::Phase::WATER);

    checkRatio(ratio("WINJ"), 1.0, 1.0);
    checkRatio(ratio("SWINJ"), 0.5, 0.5);
}

BOOST_AUTO_TEST_SUITE_END()
