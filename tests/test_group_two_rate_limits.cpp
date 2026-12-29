// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 Equinor ASA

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
 * \brief Test a group whose oil limit and gas limit hold at almost the same rates
 *
 * In GROUP_TWO_RATE_LIMITS.DATA the producers A and B share the target of the group
 * G1. The gas-oil ratio of A rises with its rate, that of B is constant. If the oil
 * limit is divided by the oil potentials, the gas limit is broken, and if the gas
 * limit is divided by the gas potentials, the oil limit is broken. The group must
 * find rates that keep both limits, not change its limit in every iteration.
 */

#define BOOST_TEST_MODULE GroupTwoRateLimits

#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Schedule/Group/Group.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/Well/WellEnums.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>
#include <opm/simulators/wells/WellGroupControls.hpp>

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace Opm::Properties::TTag {
    struct TestGroupTwoRateLimitsTypeTag {
        using InheritsFrom = std::tuple<TestTypeTag>;
    };
}

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

using TypeTag = Opm::Properties::TTag::TestGroupTwoRateLimitsTypeTag;
using CMode = Opm::Group::ProductionCMode;
using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
using IndexTraits = FluidSystem::IndexTraitsType;
using WellModel = Opm::BlackoilWellModel<TypeTag>;

constexpr double per_day = Opm::unit::cubic(Opm::unit::meter) / Opm::unit::day;
constexpr double oil_limit = 100.0 * per_day;
constexpr double gas_limit = 14900.0 * per_day;
constexpr double water_limit = 10.0 * per_day;
constexpr double oil_potential = 100.0 * per_day;

/// The last iterations of a time step, with wells that follow their targets exactly
class TwoLimitsFixture
{
public:
    /// \param[in] report_step Report step of the deck that sets the first control of G1
    /// \param[in] only_a_follows A is the only well that follows the group, and its
    ///            gas-oil ratio rises more than its oil rate
    explicit TwoLimitsFixture(const int report_step, const bool only_a_follows = false)
        : simulator_(Opm::initSimulator<TypeTag>("GROUP_TWO_RATE_LIMITS.DATA",
                                                 "test_group_two_rate_limits"))
        , report_step_(report_step)
        , only_a_follows_(only_a_follows)
    {
        simulator_->model().applyInitialSolution();
        simulator_->setEpisodeIndex(-1);
        simulator_->setEpisodeLength(0.0);
        for (int step = 0; step <= report_step_; ++step) {
            simulator_->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
        }
        simulator_->setTimeStepSize(Opm::unit::day);
        simulator_->problem().resetIterationForNewTimestep();
        for (int step = 0; step <= report_step_; ++step) {
            wellModel().beginReportStep(step);
        }
        wellModel().beginTimeStep();

        for (const auto* name : {"A", "B"}) {
            setRates(name, oil_potential);
            auto& ws = wellModel().wellState().well(name);
            for (std::size_t phase = 0; phase < ws.surface_rates.size(); ++phase) {
                ws.well_potentials[phase] = -ws.surface_rates[phase];
            }
        }
        wellModel().guideRateHandler().updateGuideRates(
            report_step_, simulator_->time(), wellModel().wellState(), wellModel().groupState());

        if (hasWater()) {
            // The group made little water in the last time step.
            setRates("A", 0.1 * oil_potential);
            setRates("B", 0.1 * oil_potential);
        }
    }

    /// Update the targets, the wells and the limit of the group
    /// \return How often the group changed from one limit to another
    int iterate(const int iterations)
    {
        const auto logger_guard = wellModel().groupStateHelper().pushLogger();
        const auto& group = simulator_->vanguard().schedule().getGroup("G1", report_step_);
        int changes = 0;
        for (int iteration = 0; iteration < iterations; ++iteration) {
            wellModel().wellState().well("A").production_cmode = Opm::Well::ProducerCMode::GRUP;
            wellModel().wellState().well("B").production_cmode = only_a_follows_
                ? Opm::Well::ProducerCMode::ORAT
                : Opm::Well::ProducerCMode::GRUP;
            if (only_a_follows_) {
                setRates("B", 0.1 * oil_potential);
            }
            wellModel().updateAndCommunicateGroupData(report_step_, /*update_wellgrouptarget=*/true);
            chooseTargets();
            followTarget("A");
            if (!only_a_follows_) {
                followTarget("B");
            }

            const auto control = control_();
            const auto broken = wellModel().groupStateHelper().checkGroupProductionConstraints(group).first;
            if (broken != CMode::NONE) {
                wellModel().groupState().production_control("G1", broken);
                changes += control != CMode::NONE;
            }
            simulator_->problem().advanceIteration();
        }
        return changes;
    }

    /// Let the group go from its oil limit to its gas limit, back, and to its gas limit again
    void returnToOilLimit()
    {
        const auto logger_guard = wellModel().groupStateHelper().pushLogger();
        for (const auto control : {CMode::ORAT, CMode::GRAT, CMode::ORAT, CMode::GRAT}) {
            wellModel().groupState().production_control("G1", control);
            wellModel().updateAndCommunicateGroupData(report_step_, /*update_wellgrouptarget=*/true);
        }
    }

    /// Start a time step at the water limit, let the group go to its oil limit and return
    /// \return The fallback targets of A and B at the water limit, before and after the return
    std::vector<std::pair<double, double>> fallbackTargetsAtWaterLimit()
    {
        const auto logger_guard = wellModel().groupStateHelper().pushLogger();
        const auto fallback = [this](const std::string& name) {
            const auto& target = wellModel().wellState().well(name).group_target_fallback;
            return target ? static_cast<double>(target->target_value) : 0.0;
        };
        std::vector<std::pair<double, double>> targets;
        wellModel().groupState().reset_rate_controls();
        for (const auto control : {CMode::WRAT, CMode::ORAT, CMode::WRAT}) {
            wellModel().groupState().production_control("G1", control);
            wellModel().updateAndCommunicateGroupData(report_step_, /*update_wellgrouptarget=*/true);
            if (control == CMode::WRAT) {
                targets.emplace_back(fallback("A"), fallback("B"));
            }
        }
        return targets;
    }

    double oil(const std::string& name) { return rate(name, IndexTraits::oilPhaseIdx); }
    double gas(const std::string& name) { return rate(name, IndexTraits::gasPhaseIdx); }
    double water(const std::string& name) { return rate(name, IndexTraits::waterPhaseIdx); }

    CMode targetMode(const std::string& name)
    {
        const auto& target = wellModel().wellState().well(name).group_target;
        return target ? target->production_cmode : CMode::NONE;
    }

    /// Both limits are kept and the group produces as much as one of them allows
    void checkLimits()
    {
        constexpr double tolerance = 1.0e-3; // --nupcol-group-rate-tolerance
        const double oil_part = (oil("A") + oil("B")) / oil_limit;
        const double gas_part = (gas("A") + gas("B")) / gas_limit;
        BOOST_CHECK_LE(oil_part, 1.0 + tolerance);
        BOOST_CHECK_LE(gas_part, 1.0 + tolerance);
        BOOST_CHECK_GE(std::max(oil_part, gas_part), 1.0 - tolerance);
    }

private:
    WellModel& wellModel() { return simulator_->problem().wellModel(); }

    CMode control_() { return wellModel().groupState().production_control("G1"); }

    int position(const int phase)
    {
        return wellModel().phaseUsage().canonicalToActivePhaseIdx(phase);
    }

    double rate(const std::string& name, const int phase)
    {
        return -wellModel().wellState().well(name).surface_rates[position(phase)];
    }

    /// Gas rate of a well for a given oil rate
    double gasRate(const std::string& name, const double oil_rate) const
    {
        if (name == "B") {
            return 200.0 * oil_rate;
        }
        const double x = oil_rate / per_day;
        return only_a_follows_ ? 0.025 * x * x * oil_rate : (50.0 + x) * oil_rate;
    }

    /// Water rate of a well for a given oil rate. Only A makes water, at the water limit of G1.
    double waterRate(const std::string& name, const double oil_rate) const
    {
        return name == "A" && hasWater() ? 0.012 * oil_rate / per_day * oil_rate : 0.0;
    }

    bool hasWater() const { return report_step_ == 3; }

    /// Choose between the target and the fallback target of each well, as before its assembly
    void chooseTargets()
    {
        for (const auto& well : wellModel().localNonshutWells()) {
            well->updatePrimaryVariables(wellModel().groupStateHelper());
            well->updateGroupTargetFallbackFlag(wellModel().wellState(),
                                                wellModel().groupStateHelper().deferredLogger());
        }
    }

    void setRates(const std::string& name, const double oil_rate)
    {
        auto& ws = wellModel().wellState().well(name);
        std::ranges::fill(ws.surface_rates, 0.0);
        ws.surface_rates[position(IndexTraits::oilPhaseIdx)] = -oil_rate;
        ws.surface_rates[position(IndexTraits::gasPhaseIdx)] = -gasRate(name, oil_rate);
        ws.surface_rates[position(IndexTraits::waterPhaseIdx)] = -waterRate(name, oil_rate);
        // The phase fractions of the well then follow from its rates.
        ws.primaryvar.clear();
    }

    /// Set the rates that satisfy the group control of the well
    void followTarget(const std::string& name)
    {
        if (!wellModel().wellState().well(name).group_target) {
            setRates(name, oil_potential);
            return;
        }

        using Scalar = WellModel::Scalar;
        const auto& group = simulator_->vanguard().schedule().getGroup("G1", report_step_);
        const auto no_conversion = [](const int, const int, const std::optional<std::string>&, std::vector<Scalar>&) {};
        const Opm::WellGroupControls<Scalar, IndexTraits> controls {wellModel().getWell(name)};
        double low = 0.0;
        double high = 10.0 * oil_potential;
        for (int i = 0; i < 100; ++i) {
            const double middle = 0.5 * (low + high);
            setRates(name, middle);
            const double target_by_rate = controls.getGroupProductionTargetRate(
                group, wellModel().groupStateHelper(), no_conversion, /*efficiencyFactor=*/1.0);
            (target_by_rate > 1.0 ? low : high) = middle;
        }
    }

    std::unique_ptr<Opm::Simulator<TypeTag>> simulator_;
    int report_step_;
    bool only_a_follows_;
};

} // namespace

// The group leaves its first limit, returns to it and may leave it once more.

BOOST_AUTO_TEST_CASE(OilLimitFirst)
{
    TwoLimitsFixture fixture(/*report_step=*/0);
    BOOST_CHECK_LE(fixture.iterate(20), 3);
    fixture.checkLimits();
    BOOST_CHECK(fixture.targetMode("A") == CMode::ORAT);
    BOOST_CHECK(fixture.targetMode("B") == CMode::ORAT);
}

BOOST_AUTO_TEST_CASE(GasLimitFirst)
{
    TwoLimitsFixture fixture(/*report_step=*/1);
    BOOST_CHECK_LE(fixture.iterate(20), 3);
    fixture.checkLimits();
}

BOOST_AUTO_TEST_CASE(NoLimitFirst)
{
    TwoLimitsFixture fixture(/*report_step=*/2);
    BOOST_CHECK_LE(fixture.iterate(20), 3);
    fixture.checkLimits();
}

BOOST_AUTO_TEST_CASE(OneWellFollowsTheGasLimit)
{
    // The ratio of the last iteration does not fit the new rate of the well.
    TwoLimitsFixture fixture(/*report_step=*/0, /*only_a_follows=*/true);
    fixture.returnToOilLimit();
    BOOST_CHECK_EQUAL(fixture.iterate(20), 0);
    fixture.checkLimits();
}

BOOST_AUTO_TEST_CASE(OneWellWithoutWater)
{
    // Only A makes water. At the water limit B must be reduced like A, or it breaks the oil limit.
    // The fallback target of B is too high, because the group made little water in the last step.
    TwoLimitsFixture fixture(/*report_step=*/3);
    BOOST_CHECK_LE(fixture.iterate(20), 3);
    BOOST_CHECK_CLOSE(fixture.water("A"), water_limit, 0.1);
    BOOST_CHECK_CLOSE(fixture.oil("B"), fixture.oil("A"), 0.1);
    BOOST_CHECK_LE(fixture.oil("A") + fixture.oil("B"), oil_limit);
}

BOOST_AUTO_TEST_CASE(FallbackTargetAfterReturn)
{
    // B makes no water, so at the water limit it follows its fallback target, an oil rate.
    // A and B have the same oil potential, so their fallback targets are equal. This must
    // not change when the group returns to its water limit.
    TwoLimitsFixture fixture(/*report_step=*/3);
    const auto targets = fixture.fallbackTargetsAtWaterLimit();
    BOOST_REQUIRE_EQUAL(targets.size(), 2);
    for (const auto& [target_a, target_b] : targets) {
        BOOST_CHECK_GT(target_b, 0.0);
        BOOST_CHECK_CLOSE(target_b, target_a, 1.0e-6);
        BOOST_CHECK_CLOSE(target_b, targets.front().second, 1.0e-6);
    }
}

BOOST_AUTO_TEST_CASE(GuideRates)
{
    // Guide rates of the groups below G1, then of only one of the two wells. The division
    // must not change for a part of the wells, so all targets stay in the rate that G1 limits.
    for (const int report_step : {4, 5}) {
        BOOST_TEST_CONTEXT("Report step " << report_step) {
            TwoLimitsFixture fixture(report_step);
            fixture.returnToOilLimit();
            BOOST_CHECK(fixture.targetMode("A") == CMode::GRAT);
            BOOST_CHECK(fixture.targetMode("B") == CMode::GRAT);
        }
    }
}
