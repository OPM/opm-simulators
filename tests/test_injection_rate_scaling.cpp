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
 *        which scales the well rates after a group switches control, and of
 *        the scaling factor that a group control switch gives it.
 *
 * Group hierarchy used in the test (INJECTION_RATE_SCALING.DATA):
 * \code
 *                         FIELD
 *          /          |            |            |             \
 *        PLAT        VGRP         RGRP         TGRP           IGRP
 *       /    \    (water VREP)  (water RESV)  (water RATE,   (gas REIN)
 *     MANI   SUB                               gas RESV)     /    \
 *                                                          IMANI  ISUB
 *
 *   MANI: PROD  WINJ  GINJ           SUB:  SWINJ SGINJ
 *   VGRP: VPROD VWINJ VWINJ2 VGINJ   RGRP: RWINJ RWINJ2 RGINJ
 *   TGRP: TWINJ TWINJ2 TGINJ
 *   IMANI: IPROD IGINJ IGINJ2        ISUB: ISGINJ
 * \endcode
 *
 * PLAT has RATE limits for water and gas. SUB has its own gas control, and
 * none for water. ISUB has a group efficiency factor of 0.5, and no control
 * of its own. SGRP (water RATE) below FIELD has the subgroups SMANI (well
 * SMWINJ) and SAT, a satellite group injecting 500 of water (GSATINJE).
 */

#define BOOST_TEST_MODULE InjectionRateScaling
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
#include <cstddef>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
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
    using Scalar = Opm::GetPropType<TypeTag, Opm::Properties::Scalar>;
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

        // Start every well at zero rates, so that a well a test does not
        // set up adds nothing to the group sums.
        auto& well_state = wellModel().wellState();
        for (std::size_t i = 0; i < well_state.size(); ++i) {
            std::ranges::fill(well_state.well(i).surface_rates, 0.0);
            std::ranges::fill(well_state.well(i).reservoir_rates, 0.0);
        }

        setInjector("WINJ", water_pos_);
        setInjector("SWINJ", water_pos_);
        setInjector("GINJ", gas_pos_);
        setInjector("SGINJ", gas_pos_);
        setProducer("PROD");

        auto& gs = wellModel().groupState();
        for (const auto phase : {Opm::Phase::WATER, Opm::Phase::OIL, Opm::Phase::GAS}) {
            gs.injection_control("PLAT", phase, Opm::Group::InjectionCMode::RATE);
            gs.injection_control("MANI", phase, Opm::Group::InjectionCMode::FLD);
            gs.injection_control("SUB", phase, Opm::Group::InjectionCMode::FLD);
            gs.injection_control("IMANI", phase, Opm::Group::InjectionCMode::FLD);
            gs.injection_control("ISUB", phase, Opm::Group::InjectionCMode::FLD);
        }
        // SUB keeps its own gas control; its water follows PLAT.
        gs.injection_control("SUB", Opm::Phase::GAS, Opm::Group::InjectionCMode::RATE);

        // VGRP, RGRP and IGRP start before their switch: the phase with the
        // VREP, RESV or REIN limit follows its parent (FLD). The switch check
        // skips a phase that is already on the mode, so it must start on
        // another one. The other phase is on its own RATE limit, which no
        // test breaks, so it does not switch. The check reads the control of
        // every phase a group has a limit for, and GroupState throws for a
        // phase with no control set, so the other phase must be set too.
        gs.injection_control("VGRP", Opm::Phase::WATER, Opm::Group::InjectionCMode::FLD);
        gs.injection_control("VGRP", Opm::Phase::GAS, Opm::Group::InjectionCMode::RATE);
        gs.injection_control("RGRP", Opm::Phase::WATER, Opm::Group::InjectionCMode::FLD);
        gs.injection_control("RGRP", Opm::Phase::GAS, Opm::Group::InjectionCMode::RATE);
        gs.injection_control("IGRP", Opm::Phase::GAS, Opm::Group::InjectionCMode::FLD);
        // TGRP's water and gas both follow the parent before their switch.
        gs.injection_control("TGRP", Opm::Phase::WATER, Opm::Group::InjectionCMode::FLD);
        gs.injection_control("TGRP", Opm::Phase::GAS, Opm::Group::InjectionCMode::FLD);
        gs.production_control("PLAT", Opm::Group::ProductionCMode::ORAT);
        gs.production_control("MANI", Opm::Group::ProductionCMode::FLD);
        gs.production_control("SUB", Opm::Group::ProductionCMode::FLD);
    }

    WellModel& wellModel() { return simulator_->problem().wellModel(); }

    const Opm::Group& group(const std::string& name) const
    {
        return simulator_->vanguard().schedule().getGroup(name, report_step_idx_);
    }

    //! Scales the wells below PLAT, as after a switch of PLAT's control.
    void scalePlat(const double factor,
                   const bool is_injector,
                   const std::optional<Opm::Phase> phase = std::nullopt)
    {
        wellModel().groupStateHelper().updateWellRatesFromGroupTargetScale(
            factor, group("PLAT"), is_injector, wellModel().wellState(), phase);
    }

    //! Runs the control update of one group, as in a well iteration: checks
    //! its limits, switches its control, and scales its wells. Returns true
    //! if a control was switched.
    bool updateGroupControl(const std::string& name)
    {
        const Opm::BlackoilWellModelConstraints<Scalar, IndexTraits> constraints(wellModel());
        std::map<std::string, std::array<std::vector<Opm::Group::InjectionCMode>, 3>> switched_inj;
        std::map<std::string, std::vector<Opm::Group::ProductionCMode>> switched_prod;
        std::map<std::string, std::pair<std::string, std::string>> closed_offending_wells;
        Opm::DeferredLogger deferred_logger;
        return constraints.updateGroupIndividualControl(group(name),
                                                        report_step_idx_,
                                                        /*max_number_of_group_switch=*/3,
                                                        /*update_group_switching_log=*/true,
                                                        switched_inj,
                                                        switched_prod,
                                                        closed_offending_wells,
                                                        wellModel().groupState(),
                                                        wellModel().wellState(),
                                                        deferred_logger);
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

    //! The same ratio for the surface and the reservoir rate.
    static void checkRatio(const Rates& actual, double both)
    {
        checkRatio(actual, both, both);
    }

    // Without rates given, the setters below set arbitrary rates: the tests
    // check ratios. The surface and the reservoir rate differ, so that a
    // mix-up of the two shows as a wrong ratio.

    //! Puts an injector under group control, with the given rates in its
    //! phase, and zero in the others.
    void setInjector(const std::string& name,
                     const int pos,
                     const Rates& rates = {.surface = 1000.0, .reservoir = 1100.0})
    {
        setRates_(name, pos, rates);
        wellModel().wellState().well(name).injection_cmode = Opm::Well::InjectorCMode::GRUP;
    }

    //! Puts a producer under group control, with the given oil rates.
    void setProducer(const std::string& name,
                     const Rates& rates = {.surface = -500.0, .reservoir = -600.0})
    {
        setProducer(name, oil_pos_, rates);
    }

    //! Puts a producer under group control, with the given rates in its
    //! phase, and zero in the others.
    void setProducer(const std::string& name, const int pos, const Rates& rates)
    {
        setRates_(name, pos, rates);
        wellModel().wellState().well(name).production_cmode = Opm::Well::ProducerCMode::GRUP;
    }

    //! Puts an injector under its own rate control, with the given rates
    //! in its phase, and zero in the others.
    void setOwnControlInjector(const std::string& name, const int pos, const Rates& rates)
    {
        setRates_(name, pos, rates);
        wellModel().wellState().well(name).injection_cmode = Opm::Well::InjectorCMode::RATE;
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

};

} // anonymous namespace

BOOST_FIXTURE_TEST_SUITE(InjectionRateScalingTests, RateScalingFixture)

//! \brief A water switch at PLAT scales the water injectors only, also the one
//!        below SUB, whose water follows PLAT.  Surface and reservoir rates are
//!        both scaled.
BOOST_AUTO_TEST_CASE(WaterScalesWaterInjectorsOnly)
{
    scalePlat(0.5, /*is_injector=*/true, Opm::Phase::WATER);

    checkRatio(ratio("WINJ"), 0.5);
    checkRatio(ratio("SWINJ"), 0.5);
    checkRatio(ratio("GINJ"), 1.0);
    checkRatio(ratio("SGINJ"), 1.0);
    checkRatio(ratio("PROD"), 1.0);
}

//! \brief A gas switch at PLAT scales the gas injector of MANI, and stops at
//!        SUB, which has its own gas control.
BOOST_AUTO_TEST_CASE(GasStopsAtSubgroupWithOwnGasControl)
{
    scalePlat(0.5, /*is_injector=*/true, Opm::Phase::GAS);

    checkRatio(ratio("GINJ"), 0.5);
    checkRatio(ratio("SGINJ"), 1.0);
    checkRatio(ratio("WINJ"), 1.0);
    checkRatio(ratio("SWINJ"), 1.0);
    checkRatio(ratio("PROD"), 1.0);
}

//! \brief Without a phase, the injectors of all phases are scaled, and SUB
//!        stops the recursion because it has its own control in one phase.
BOOST_AUTO_TEST_CASE(NoPhaseScalesAllInjectorPhases)
{
    scalePlat(0.5, /*is_injector=*/true);

    checkRatio(ratio("WINJ"), 0.5);
    checkRatio(ratio("GINJ"), 0.5);
    checkRatio(ratio("SWINJ"), 1.0);
    checkRatio(ratio("SGINJ"), 1.0);
    checkRatio(ratio("PROD"), 1.0);
}

//! \brief A production switch scales the surface rates of the producers only;
//!        their reservoir rates are left alone.
BOOST_AUTO_TEST_CASE(ProductionScalesProducerSurfaceRates)
{
    scalePlat(0.5, /*is_injector=*/false);

    checkRatio(ratio("PROD"), 0.5, 1.0);
    checkRatio(ratio("WINJ"), 1.0);
    checkRatio(ratio("GINJ"), 1.0);
    checkRatio(ratio("SWINJ"), 1.0);
    checkRatio(ratio("SGINJ"), 1.0);
}

//! \brief A well that is not under group control is not scaled.
BOOST_AUTO_TEST_CASE(IndividuallyControlledInjectorIsNotScaled)
{
    wellModel().wellState().well("WINJ").injection_cmode = Opm::Well::InjectorCMode::RATE;

    scalePlat(0.5, /*is_injector=*/true, Opm::Phase::WATER);

    checkRatio(ratio("WINJ"), 1.0);
    checkRatio(ratio("SWINJ"), 0.5);
}

//! \brief VGRP has a VREP limit of fraction 1.0 for water. The producer's
//!        reservoir rate gives a voidage target of 1000 rm3/day; the group
//!        injects 800 of water and 400 of gas. Water switches to VREP, and
//!        only water is scaled, to the target minus the gas: 600, a factor
//!        0.75.
BOOST_AUTO_TEST_CASE(VrepSwitchScalesWaterToItsShareOfTheTarget)
{
    setProducer("VPROD", {.surface = -500.0, .reservoir = -1000.0});
    setInjector("VWINJ", water_pos_, {.surface = 780.0, .reservoir = 800.0});
    setInjector("VGINJ", gas_pos_, {.surface = 40000.0, .reservoir = 400.0});
    auto& gs = wellModel().groupState();

    BOOST_CHECK(updateGroupControl("VGRP"));

    BOOST_CHECK(gs.injection_control("VGRP", Opm::Phase::WATER) == Opm::Group::InjectionCMode::VREP);
    checkRatio(ratio("VWINJ"), 0.75);
    checkRatio(ratio("VGINJ"), 1.0);
    checkRatio(ratio("VPROD"), 1.0);
}

//! \brief VGRP has a VREP limit of fraction 1.0 for water. The producer's
//!        reservoir rate gives a voidage target of 1000 rm3/day. The gas
//!        injection alone, 1100, is more than the target. Nothing is left for
//!        water, so it is scaled to zero, and gas is not touched.
BOOST_AUTO_TEST_CASE(VrepSwitchScalesWaterToZeroWhenGasExceedsTheTarget)
{
    setProducer("VPROD", {.surface = -500.0, .reservoir = -1000.0});
    setInjector("VWINJ", water_pos_, {.surface = 780.0, .reservoir = 800.0});
    setInjector("VGINJ", gas_pos_, {.surface = 110000.0, .reservoir = 1100.0});
    auto& gs = wellModel().groupState();

    BOOST_CHECK(updateGroupControl("VGRP"));

    BOOST_CHECK(gs.injection_control("VGRP", Opm::Phase::WATER) == Opm::Group::InjectionCMode::VREP);
    checkRatio(ratio("VWINJ"), 0.0);
    checkRatio(ratio("VGINJ"), 1.0);
    checkRatio(ratio("VPROD"), 1.0);
}

//! \brief RGRP has a RESV limit of 1500 rm3/day for water, which limits the
//!        reservoir injection of all phases. The group injects 2000 of water
//!        and 1000 of gas. Water switches to RESV, and only water is scaled,
//!        to the limit minus the gas: 500, a factor 0.25.
BOOST_AUTO_TEST_CASE(ResvSwitchScalesWaterToItsShareOfTheLimit)
{
    setInjector("RWINJ", water_pos_, {.surface = 1900.0, .reservoir = 2000.0});
    setInjector("RGINJ", gas_pos_, {.surface = 100000.0, .reservoir = 1000.0});
    auto& gs = wellModel().groupState();

    BOOST_CHECK(updateGroupControl("RGRP"));

    BOOST_CHECK(gs.injection_control("RGRP", Opm::Phase::WATER) == Opm::Group::InjectionCMode::RESV);
    checkRatio(ratio("RWINJ"), 0.25);
    checkRatio(ratio("RGINJ"), 1.0);
}

//! \brief PLAT has a water RATE limit of 2000. WINJ injects 2000 under group
//!        control, and SWINJ 500 under its own control: 2500 in all. Only
//!        WINJ is scaled, so it must take the whole reduction: to
//!        2000 - 500 = 1500, a factor 0.75.  SWINJ keeps its rate.
BOOST_AUTO_TEST_CASE(RateSwitchLeavesOutWellUnderOwnControl)
{
    setInjector("WINJ", water_pos_, {.surface = 2000.0, .reservoir = 2100.0});
    setOwnControlInjector("SWINJ", water_pos_, {.surface = 500.0, .reservoir = 520.0});
    auto& gs = wellModel().groupState();
    gs.injection_control("PLAT", Opm::Phase::WATER, Opm::Group::InjectionCMode::FLD);

    BOOST_CHECK(updateGroupControl("PLAT"));

    BOOST_CHECK(gs.injection_control("PLAT", Opm::Phase::WATER) == Opm::Group::InjectionCMode::RATE);
    checkRatio(ratio("WINJ"), 0.75);
    checkRatio(ratio("SWINJ"), 1.0);
}

//! \brief PLAT has a gas RATE limit of 200000. GINJ injects 180000 under
//!        group control; SGINJ injects 40000 below SUB, which has its own gas
//!        control, so the scaling does not reach it. GINJ is scaled to
//!        200000 - 40000 = 160000, a factor 8/9.
BOOST_AUTO_TEST_CASE(RateSwitchLeavesOutSubgroupWithOwnControl)
{
    setInjector("GINJ", gas_pos_, {.surface = 180000.0, .reservoir = 1800.0});
    setInjector("SGINJ", gas_pos_, {.surface = 40000.0, .reservoir = 400.0});
    auto& gs = wellModel().groupState();
    gs.injection_control("PLAT", Opm::Phase::GAS, Opm::Group::InjectionCMode::FLD);

    BOOST_CHECK(updateGroupControl("PLAT"));

    BOOST_CHECK(gs.injection_control("PLAT", Opm::Phase::GAS) == Opm::Group::InjectionCMode::RATE);
    checkRatio(ratio("GINJ"), 8.0 / 9.0);
    checkRatio(ratio("SGINJ"), 1.0);
}

//! \brief IGRP reinjects all the gas it produces, 100000. IGINJ injects
//!        100000 under group control and IGINJ2 40000 under its own control.
//!        IGINJ is scaled to 100000 - 40000 = 60000, a factor 0.6.
BOOST_AUTO_TEST_CASE(ReinSwitchLeavesOutWellUnderOwnControl)
{
    setProducer("IPROD", gas_pos_, {.surface = -100000.0, .reservoir = -1000.0});
    setInjector("IGINJ", gas_pos_, {.surface = 100000.0, .reservoir = 1000.0});
    setOwnControlInjector("IGINJ2", gas_pos_, {.surface = 40000.0, .reservoir = 400.0});
    auto& gs = wellModel().groupState();

    BOOST_CHECK(updateGroupControl("IGRP"));

    BOOST_CHECK(gs.injection_control("IGRP", Opm::Phase::GAS) == Opm::Group::InjectionCMode::REIN);
    checkRatio(ratio("IGINJ"), 0.6);
    checkRatio(ratio("IGINJ2"), 1.0);
    checkRatio(ratio("IPROD"), 1.0);
}

//! \brief PLAT has a water RATE limit of 2000. WINJ injects 1500 and SWINJ
//!        1000, both under their own control. The group switches to RATE,
//!        but no well is under group control, so there is nothing to scale:
//!        the factor is 1, and both wells keep their rates.
BOOST_AUTO_TEST_CASE(RateSwitchWithNothingToScale)
{
    setOwnControlInjector("WINJ", water_pos_, {.surface = 1500.0, .reservoir = 1600.0});
    setOwnControlInjector("SWINJ", water_pos_, {.surface = 1000.0, .reservoir = 1050.0});
    auto& gs = wellModel().groupState();
    gs.injection_control("PLAT", Opm::Phase::WATER, Opm::Group::InjectionCMode::FLD);

    BOOST_CHECK(updateGroupControl("PLAT"));

    BOOST_CHECK(gs.injection_control("PLAT", Opm::Phase::WATER) == Opm::Group::InjectionCMode::RATE);
    checkRatio(ratio("WINJ"), 1.0);
    checkRatio(ratio("SWINJ"), 1.0);
}

//! \brief IGRP reinjects all the gas it produces, 100000. IGINJ injects
//!        80000 under group control, IGINJ2 20000 under its own control, and
//!        ISGINJ 80000 under group control below ISUB, whose efficiency
//!        factor 0.5 makes it count as 40000: 140000 in all. IGINJ2 keeps
//!        its 20000, so IGINJ and ISGINJ together must come down from
//!        80000 + 40000 = 120000 to 100000 - 20000 = 80000. Both are scaled
//!        by 80000 / 120000 = 2/3: IGINJ to 53333, and ISGINJ to 53333,
//!        which counts as 26667.
BOOST_AUTO_TEST_CASE(ReinSwitchWeighsSubgroupByEfficiencyFactor)
{
    setProducer("IPROD", gas_pos_, {.surface = -100000.0, .reservoir = -1000.0});
    setInjector("IGINJ", gas_pos_, {.surface = 80000.0, .reservoir = 800.0});
    setOwnControlInjector("IGINJ2", gas_pos_, {.surface = 20000.0, .reservoir = 200.0});
    setInjector("ISGINJ", gas_pos_, {.surface = 80000.0, .reservoir = 850.0});
    auto& gs = wellModel().groupState();

    BOOST_CHECK(updateGroupControl("IGRP"));

    BOOST_CHECK(gs.injection_control("IGRP", Opm::Phase::GAS) == Opm::Group::InjectionCMode::REIN);
    checkRatio(ratio("IGINJ"), 2.0 / 3.0);
    checkRatio(ratio("ISGINJ"), 2.0 / 3.0);
    checkRatio(ratio("IGINJ2"), 1.0);
    checkRatio(ratio("IPROD"), 1.0);
}

//! \brief RGRP has a RESV limit of 1500 rm3/day for water, which limits the
//!        reservoir injection of all phases. RWINJ injects 1600 under group
//!        control, RWINJ2 400 under its own control, and RGINJ 1000 of gas,
//!        all in rm3/day. Water's share of the limit is 1500 - 1000 = 500,
//!        and RWINJ is scaled to 500 - 400 = 100, a factor 0.0625.
BOOST_AUTO_TEST_CASE(ResvSwitchLeavesOutWellUnderOwnControl)
{
    setInjector("RWINJ", water_pos_, {.surface = 1550.0, .reservoir = 1600.0});
    setOwnControlInjector("RWINJ2", water_pos_, {.surface = 390.0, .reservoir = 400.0});
    setInjector("RGINJ", gas_pos_, {.surface = 100000.0, .reservoir = 1000.0});
    auto& gs = wellModel().groupState();

    BOOST_CHECK(updateGroupControl("RGRP"));

    BOOST_CHECK(gs.injection_control("RGRP", Opm::Phase::WATER) == Opm::Group::InjectionCMode::RESV);
    checkRatio(ratio("RWINJ"), 0.0625);
    checkRatio(ratio("RWINJ2"), 1.0);
    checkRatio(ratio("RGINJ"), 1.0);
}

//! \brief RGRP's RESV limit of 1500 limits all phases together. Water alone,
//!        1000, is below it, but with the gas, 1000, the group injects 2000.
//!        Water switches to RESV, and is scaled to 1500 - 1000 = 500, a
//!        factor 0.5.
BOOST_AUTO_TEST_CASE(ResvSwitchComparesAllPhasesWithTheLimit)
{
    setInjector("RWINJ", water_pos_, {.surface = 950.0, .reservoir = 1000.0});
    setInjector("RGINJ", gas_pos_, {.surface = 100000.0, .reservoir = 1000.0});
    auto& gs = wellModel().groupState();

    BOOST_CHECK(updateGroupControl("RGRP"));

    BOOST_CHECK(gs.injection_control("RGRP", Opm::Phase::WATER) == Opm::Group::InjectionCMode::RESV);
    checkRatio(ratio("RWINJ"), 0.5);
    checkRatio(ratio("RGINJ"), 1.0);
}

//! \brief RGRP has a RESV limit of 1500 rm3/day for water, which limits the
//!        reservoir injection of all phases. RGRP injects no water, and gas
//!        alone, 2000, breaks the limit. Water does not switch: it has
//!        nothing to give.
BOOST_AUTO_TEST_CASE(ResvNoSwitchOfPhaseThatInjectsNothing)
{
    setInjector("RWINJ", water_pos_, {.surface = 0.0, .reservoir = 0.0});
    setInjector("RGINJ", gas_pos_, {.surface = 200000.0, .reservoir = 2000.0});
    auto& gs = wellModel().groupState();

    BOOST_CHECK(!updateGroupControl("RGRP"));

    BOOST_CHECK(gs.injection_control("RGRP", Opm::Phase::WATER) == Opm::Group::InjectionCMode::FLD);
}

//! \brief VGRP has a VREP limit of fraction 1.0 for water. The producer's
//!        reservoir rate gives a voidage target of 1000 rm3/day. VWINJ
//!        injects 800 under group control, VWINJ2 200 under its own control,
//!        and VGINJ 400 of gas. Water's share of the target is
//!        1000 - 400 = 600, and VWINJ is scaled to 600 - 200 = 400, a
//!        factor 0.5.
BOOST_AUTO_TEST_CASE(VrepSwitchLeavesOutWellUnderOwnControl)
{
    setProducer("VPROD", {.surface = -500.0, .reservoir = -1000.0});
    setInjector("VWINJ", water_pos_, {.surface = 780.0, .reservoir = 800.0});
    setOwnControlInjector("VWINJ2", water_pos_, {.surface = 195.0, .reservoir = 200.0});
    setInjector("VGINJ", gas_pos_, {.surface = 40000.0, .reservoir = 400.0});
    auto& gs = wellModel().groupState();

    BOOST_CHECK(updateGroupControl("VGRP"));

    BOOST_CHECK(gs.injection_control("VGRP", Opm::Phase::WATER) == Opm::Group::InjectionCMode::VREP);
    checkRatio(ratio("VWINJ"), 0.5);
    checkRatio(ratio("VWINJ2"), 1.0);
    checkRatio(ratio("VGINJ"), 1.0);
    checkRatio(ratio("VPROD"), 1.0);
}

//! \brief TGRP has a water RATE limit of 1500 sm3/day, and a RESV limit of
//!        2550 rm3/day for gas, its top-up phase, which limits the reservoir
//!        injection of all phases. TWINJ injects 2000 sm3/day of water
//!        (2050 rm3/day) and TGINJ 1000 rm3/day of gas: 3050 in all. Water
//!        is checked first, switches to RATE, and is scaled by 0.75, also in
//!        its reservoir rate: to 1537.5 rm3/day. The gas check then sees
//!        2537.5, below the limit, so gas does not switch, and is not
//!        scaled. With the reservoir rate of water left unscaled, the gas
//!        check would see 3050, and switch.
BOOST_AUTO_TEST_CASE(TopupResvCheckSeesRatesScaledByEarlierSwitch)
{
    setInjector("TWINJ", water_pos_, {.surface = 2000.0, .reservoir = 2050.0});
    setInjector("TGINJ", gas_pos_, {.surface = 100000.0, .reservoir = 1000.0});
    auto& gs = wellModel().groupState();

    BOOST_CHECK(updateGroupControl("TGRP"));

    BOOST_CHECK(gs.injection_control("TGRP", Opm::Phase::WATER) == Opm::Group::InjectionCMode::RATE);
    BOOST_CHECK(gs.injection_control("TGRP", Opm::Phase::GAS) == Opm::Group::InjectionCMode::FLD);
    checkRatio(ratio("TWINJ"), 0.75);
    checkRatio(ratio("TGINJ"), 1.0);
}

//! \brief As TopupResvCheckSeesRatesScaledByEarlierSwitch: TGRP has a water
//!        RATE limit of 1500 sm3/day, and a RESV limit of 2550 rm3/day for
//!        gas, its top-up phase. Here part of the water is under its own
//!        control: TWINJ injects 1600 under group control, TWINJ2 400 under
//!        its own control, and TGINJ 1000 of gas, in sm3/day and rm3/day
//!        alike for water. Water switches to RATE, and TWINJ is scaled to
//!        1500 - 400 = 1100, a factor 0.6875. The gas check then sees
//!        1100 + 400 + 1000 = 2500, below the limit, so gas does not switch.
//!        A factor that divided by all the water, 1500 / 2000 = 0.75, would
//!        leave TWINJ at 1200, and the gas check would see 2600 and switch
//!        gas to RESV.
BOOST_AUTO_TEST_CASE(TopupResvCheckSeesExactlyScaledWater)
{
    setInjector("TWINJ", water_pos_, {.surface = 1600.0, .reservoir = 1600.0});
    setOwnControlInjector("TWINJ2", water_pos_, {.surface = 400.0, .reservoir = 400.0});
    setInjector("TGINJ", gas_pos_, {.surface = 100000.0, .reservoir = 1000.0});
    auto& gs = wellModel().groupState();

    BOOST_CHECK(updateGroupControl("TGRP"));

    BOOST_CHECK(gs.injection_control("TGRP", Opm::Phase::WATER) == Opm::Group::InjectionCMode::RATE);
    BOOST_CHECK(gs.injection_control("TGRP", Opm::Phase::GAS) == Opm::Group::InjectionCMode::FLD);
    checkRatio(ratio("TWINJ"), 0.6875);
    checkRatio(ratio("TWINJ2"), 1.0);
    checkRatio(ratio("TGINJ"), 1.0);
}

//! \brief SGRP has a water RATE limit of 1500. SMWINJ injects 2000 under
//!        group control, and the satellite group SAT 500: 2500 in all. SAT
//!        is not scaled, so SMWINJ is scaled to 1500 - 500 = 1000, a
//!        factor 0.5.
BOOST_AUTO_TEST_CASE(RateSwitchLeavesOutSatelliteSubgroup)
{
    setInjector("SMWINJ", water_pos_, {.surface = 2000.0, .reservoir = 2100.0});
    auto& gs = wellModel().groupState();
    gs.injection_control("SGRP", Opm::Phase::WATER, Opm::Group::InjectionCMode::FLD);
    gs.injection_control("SMANI", Opm::Phase::WATER, Opm::Group::InjectionCMode::FLD);
    gs.injection_control("SAT", Opm::Phase::WATER, Opm::Group::InjectionCMode::FLD);

    BOOST_CHECK(updateGroupControl("SGRP"));

    BOOST_CHECK(gs.injection_control("SGRP", Opm::Phase::WATER) == Opm::Group::InjectionCMode::RATE);
    checkRatio(ratio("SMWINJ"), 0.5);
}

BOOST_AUTO_TEST_SUITE_END()
