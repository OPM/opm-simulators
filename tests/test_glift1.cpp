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

#define BOOST_TEST_MODULE Glift1

#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/EclipseState/SummaryConfig/SummaryConfig.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/simulators/utils/DeferredLogger.hpp>
#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/flow/equil/EquilibrationHelpers.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>
#include <opm/simulators/wells/StandardWell.hpp>
#include <opm/simulators/wells/GasLiftSingleWell.hpp>
#include <opm/simulators/wells/GasLiftSingleWellGeneric.hpp>
#include <opm/simulators/wells/GasLiftGroupInfo.hpp>
#include <opm/simulators/wells/GasLiftStage2.hpp>
#include <opm/simulators/wells/BlackoilWellModelGasLift.hpp>
#include <opm/simulators/wells/WellState.hpp>

#include <algorithm>
#include <memory>
#include <numeric>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace Opm::Properties::TTag {
    struct TestGliftTypeTag {
        using InheritsFrom = std::tuple<TestTypeTag>;
    };
}

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

BOOST_AUTO_TEST_CASE(G1)
{
    //using TypeTag = Opm::Properties::TTag::FlowProblemBlackoil;
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    //using EclProblem = Opm::EclProblem<TypeTag>;
    //using EclWellModel = typename EclProblem::EclWellModel;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;
    using WellState = Opm::WellState<double, IndexTraits>;
    using StdWell = Opm::StandardWell<TypeTag>;
    using GasLiftSingleWell = Opm::GasLiftSingleWell<TypeTag>;
    using GasLiftGroupInfo = Opm::GasLiftGroupInfo<double, IndexTraits>;
    using GasLiftSingleWellGeneric = Opm::GasLiftSingleWellGeneric<double, IndexTraits>;
    using GLiftEclWells = typename GasLiftGroupInfo::GLiftEclWells;
    const std::string filename = "GLIFT1.DATA";
    using GLiftSyncGroups = typename GasLiftSingleWellGeneric::GLiftSyncGroups;

    auto simulator = Opm::initSimulator<TypeTag>(filename.data(), "test_glift1", /*threads=*/2);

    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(43200);  // 12 hours
    // Reset iteration context so code using problem().iterationContext() sees first iteration
    simulator->problem().resetIterationForNewTimestep();
    WellModel& well_model = simulator->problem().wellModel();

    // we tests 4 different setups given in the .DATA file
    // we only look at B-1H
    // 1) No rate limit -> well should be limited by alq
    // 2) No alq is needed. ORAT limit -> oil_rate = oil_limit and gas_rate is scaled
    // 3) Alq is needed. ORAT limit -> oil_rate = oil_limit and gas_rate is scaled
    // 4) Alq is needed. GRAT limit -> gas_rate = gas_limit and oil_rate is scaled
    for (int report_step_idx = 0; report_step_idx < 4; report_step_idx++ ) {
        well_model.beginReportStep(report_step_idx);
        well_model.beginTimeStep();
        auto logger_guard = well_model.groupStateHelper().pushLogger();
        auto& deferred_logger = well_model.groupStateHelper().deferredLogger();
        well_model.calculateExplicitQuantities();
        well_model.prepareTimeStep(deferred_logger);
        well_model.updateWellControls(deferred_logger);
        const Opm::WellInterface<TypeTag>* well_ptr = &well_model.getWell("B-1H");
        const StdWell *std_well = dynamic_cast<const StdWell *>(well_ptr);
        const auto& schedule = simulator->vanguard().schedule();
        auto wells_ecl = schedule.getWells(report_step_idx);
        std::optional<std::size_t> idx;
        int num_producers = 0;
        for(std::size_t i = 0; i < wells_ecl.size(); ++i) {
            const auto &well =  wells_ecl[i];
            if (well.isProducer() && well.name()=="B-1H") {
                idx = i;
                num_producers++;
            }
        }
        BOOST_CHECK_EQUAL( num_producers, 1);
        const auto &well = wells_ecl[*idx];
        BOOST_CHECK_EQUAL( well.name(), "B-1H");
        const auto& summary_state = simulator->vanguard().summaryState();
        WellState &well_state = well_model.wellState();
        const auto &group_state = well_model.groupState();
        GLiftEclWells ecl_well_map;
        Opm::BlackoilWellModelGasLift<TypeTag>::
            initGliftEclWellMap(well_model.localNonshutWells(), ecl_well_map);
        const auto& iterCtx = simulator->problem().iterationContext();
        const auto& comm = simulator->vanguard().grid().comm();
        GasLiftGroupInfo group_info {
            ecl_well_map,
            schedule,
            summary_state,
            simulator->episodeIndex(),
            iterCtx,
            deferred_logger,
            well_state,
            group_state,
            comm,
            /*glift_debug=*/false,
            well_model.groupStateHelper()
        };
        GLiftSyncGroups sync_groups;
        auto std_well_unconst = *std_well;
        GasLiftSingleWell glift {std_well_unconst, *(simulator.get()), summary_state,
            deferred_logger, well_state, group_state, group_info, sync_groups,
            comm, /*glift_debug=*/false
        };
        group_info.initialize();
        const auto& controls = well.productionControls(summary_state);
        auto state = glift.runOptimize(iterCtx.iteration());
        auto pot = well_state[well.name()].well_potentials;

        const auto& glo = schedule.glo(report_step_idx);
        const auto increment = glo.gaslift_increment();
        const auto gl_well = glo.well(well.name());

        // no well limit -> alq limited
        if (report_step_idx == 0) {
            BOOST_CHECK(state->alqIsLimited());
            BOOST_CHECK(state->increase().has_value());
            BOOST_CHECK(!state->gasIsLimited());
            BOOST_CHECK(!state->oilIsLimited());
            BOOST_CHECK_CLOSE(state->alq(), *gl_well.max_rate(), 1e-8);
            BOOST_CHECK_CLOSE(state->oilRate(), pot[1], 1e-8);
            BOOST_CHECK_CLOSE(state->gasRate(), pot[2], 1e-8);
        }
        // ORAT limit no alq needed
        if (report_step_idx == 1) {
            BOOST_CHECK(!state->alqIsLimited());
            BOOST_CHECK(!state->gasIsLimited());
            BOOST_CHECK(state->oilIsLimited());
            // the oil rate is constraint by the oil target
            BOOST_CHECK_CLOSE(state->oilRate(), controls.oil_rate, 1e-8);
            // the gas rate is scaled by the oil target / oil potential
            BOOST_CHECK_CLOSE(state->gasRate(), pot[2] * controls.oil_rate / pot[1], 1e-6);
            BOOST_CHECK(!state->increase().has_value());
            BOOST_CHECK_CLOSE(state->alq(), 0.0, 1e-8);
        }
        // ORAT limit, alq needed
        if (report_step_idx == 2) {
            BOOST_CHECK(!state->alqIsLimited());
            BOOST_CHECK(!state->gasIsLimited());
            BOOST_CHECK(state->oilIsLimited());
            // the oil rate is constraint by the oil target
            BOOST_CHECK_CLOSE(state->oilRate(), controls.oil_rate, 1e-8);
            // the gas rate is scaled by the oil target / oil potential
            BOOST_CHECK_CLOSE(state->gasRate(), pot[2] * controls.oil_rate / pot[1], 1e-6);
            BOOST_CHECK(state->increase().has_value());
            // for this setup we needed one alq increment
            BOOST_CHECK_CLOSE(state->alq(), increment*1, 1e-8);
        }
        // GRAT limit, alq needed
        if (report_step_idx == 3) {
            BOOST_CHECK(!state->alqIsLimited());
            BOOST_CHECK(state->gasIsLimited());
            BOOST_CHECK(!state->oilIsLimited());
            // the gas rate is constraint by the gas target
            BOOST_CHECK_CLOSE(state->gasRate(), controls.gas_rate, 1e-8);
            // the oil rate is scaled by the gas target / gas potential
            BOOST_CHECK_CLOSE(state->oilRate(), pot[1] * controls.gas_rate / pot[2], 1e-6);
            BOOST_CHECK(state->increase().has_value());
            // for this setup we needed five alq increment
            BOOST_CHECK_CLOSE(state->alq(), increment*5, 1e-8);
        }
    }
}


BOOST_AUTO_TEST_CASE(G2)
{
    //using TypeTag = Opm::Properties::TTag::FlowProblemBlackoil;
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    //using EclProblem = Opm::EclProblem<TypeTag>;
    //using EclWellModel = typename EclProblem::EclWellModel;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;
    using WellState = Opm::WellState<double, IndexTraits>;
    using GasLiftSingleWell = Opm::GasLiftSingleWell<TypeTag>;
    using GasLiftGroupInfo = Opm::GasLiftGroupInfo<double, IndexTraits>;
    using GasLiftSingleWellGeneric = Opm::GasLiftSingleWellGeneric<double, IndexTraits>;
    using GLiftEclWells = typename GasLiftGroupInfo::GLiftEclWells;
    using GLiftOptWells = typename Opm::BlackoilWellModelGasLift<TypeTag>::GLiftOptWells;
    using GLiftProdWells = typename Opm::BlackoilWellModelGasLift<TypeTag>::GLiftProdWells;
    using GLiftWellStateMap = typename Opm::BlackoilWellModelGasLift<TypeTag>::GLiftWellStateMap;
    using GasLiftStage2 = Opm::GasLiftStage2<double, IndexTraits>;


    // we use the same file but start from report idx 4
    // where more wells and group controll are added
    const std::string filename = "GLIFT1.DATA";
    using GLiftSyncGroups = typename GasLiftSingleWellGeneric::GLiftSyncGroups;

    auto simulator = Opm::initSimulator<TypeTag>(filename.data(), "test_glift1", /*threads=*/2);

    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(43200);  // 12 hours
    // Reset iteration context so code using problem().iterationContext() sees first iteration
    simulator->problem().resetIterationForNewTimestep();
    WellModel& well_model = simulator->problem().wellModel();

    const auto& comm = simulator->vanguard().grid().comm();
    const auto& summary_state = simulator->vanguard().summaryState();

    // we tests 4 different setups for stage 2 optimization
    // starting from report step 5 as given in the .DATA file
    // 1) No group rate limit -> group should be limited by max alq
    // 2) Group is limited by ORAT -> sufficient ALQ to production the target
    // 3) Group is limited by ORAT for PLAT-1 and GRAT for M5S
    // 4) No group limits but restriction on total gas
    for (int report_step_idx = 5; report_step_idx < 9; report_step_idx++ ) {
        GLiftOptWells glift_wells;
        GLiftProdWells prod_wells;
        GLiftWellStateMap state_map;
        simulator->setEpisodeIndex(report_step_idx);
        well_model.beginReportStep(report_step_idx);
        well_model.beginTimeStep();
        auto logger_guard = well_model.groupStateHelper().pushLogger();
        auto& deferred_logger = well_model.groupStateHelper().deferredLogger();
        well_model.calculateExplicitQuantities();
        const auto& schedule = simulator->vanguard().schedule();
        auto wells_ecl = schedule.getWells(report_step_idx);
        GLiftEclWells ecl_well_map;
        Opm::BlackoilWellModelGasLift<TypeTag>::
            initGliftEclWellMap(well_model.localNonshutWells(), ecl_well_map);
        const auto& iterCtx = simulator->problem().iterationContext();
        WellState& well_state = well_model.wellState();
        const auto& group_state = well_model.groupState();
        GasLiftGroupInfo group_info {
            ecl_well_map,
            schedule,
            summary_state,
            report_step_idx,
            iterCtx,
            deferred_logger,
            well_state,
            group_state,
            comm,
            /*glift_debug=*/false,
            well_model.groupStateHelper()
        };
        group_info.initialize();
        GLiftSyncGroups sync_groups;
        for (const auto& well : well_model.localNonshutWells()) {
            if (group_info.hasWell(well->name())) {
                auto glift = std::make_unique<GasLiftSingleWell> (*well, *(simulator.get()), summary_state,
                    deferred_logger, well_state, group_state, group_info, sync_groups,
                    comm, /*glift_debug=*/false
                );
                auto state = glift->runOptimize(iterCtx.iteration());
                if (state) {
                    state_map.emplace(well->name(), std::move(state));
                    glift_wells.emplace(well->name(), std::move(glift));
                }
                prod_wells.insert({well->name(), well.get()});
            }
        }
        GasLiftStage2 glift2 {report_step_idx,
                            comm,
                            schedule,
                            summary_state,
                            deferred_logger,
                            well_state,
                            group_state,
                            prod_wells,
                            glift_wells,
                            group_info,
                            state_map,
                            /*glift_debug=*/false
        };
        glift2.runOptimize();

        // no group rate limits -> alq is limited by GLIFTOPT item 1
        if (report_step_idx == 5) {
            BOOST_CHECK_CLOSE(group_info.alqRate("PLAT-A")*86400, 450000, 1e-8);
        }
        // group oil rate limit -> give sufficient alq to produce group target
        if (report_step_idx == 6) {
            BOOST_CHECK_CLOSE(group_info.alqRate("PLAT-A")*86400, 150000, 1e-8);
            BOOST_CHECK(group_info.oilRate("PLAT-A") > *group_info.oilTarget("PLAT-A"));

            // also test wells
            std::vector<std::pair<std::string, double>> wells = {{"B-1H",25000}, {"B-2H",37500}, {"B-3H",25000},
                                                                 {"C-1H",37500}, {"C-2H",25000}};
            for (auto well: wells) {
                BOOST_CHECK_CLOSE(state_map[well.first]->alq()*86400, well.second, 1e-8);
            }
        }

        // same as above but with GRAT limit on sub-group (i.e need some more alq)
        if (report_step_idx == 7) {
            BOOST_CHECK_CLOSE(group_info.alqRate("PLAT-A")*86400, 187500, 1e-8);
            BOOST_CHECK(group_info.oilRate("PLAT-A") > *group_info.oilTarget("PLAT-A"));
        }

        // max alq + gas limit
        if (report_step_idx == 8) {
            BOOST_CHECK_CLOSE( (group_info.alqRate("PLAT-A") + group_info.gasRate("PLAT-A"))*86400, 800000, 1);
        }
        well_model.endTimeStep();
        well_model.endEpisode();
    }
}

namespace {

// The max_flow_alq of a well that can flow with any ALQ up to its maximum ALQ.
constexpr double unlimited_max_flow_alq = 1.0e6;

// Absolute tolerance on rates in m3/s, for differences that should be zero.
constexpr double rate_tol = 1e-10;

// A gas lift well with a synthetic inflow and VFP response. The well has no
// solution at the THP limit for ALQ values below min_flow_alq, as a well that
// needs lift gas to flow against its THP limit, and none above max_flow_alq.
// In between the lift gas lowers the bhp.
template<class IndexTraits>
class SyntheticGasLiftWell : public Opm::GasLiftSingleWellGeneric<double, IndexTraits>
{
    using Base = Opm::GasLiftSingleWellGeneric<double, IndexTraits>;

public:
    // The maximum ALQ of the well, in increments
    static constexpr double max_alq_increments = 20.0;

    SyntheticGasLiftWell(const Opm::WellInterfaceGeneric<double, IndexTraits>& well,
                         Opm::DeferredLogger& deferred_logger,
                         Opm::WellState<double, IndexTraits>& well_state,
                         const Opm::GroupState<double>& group_state,
                         const Opm::SummaryState& summary_state,
                         Opm::GasLiftGroupInfo<double, IndexTraits>& group_info,
                         const Opm::Schedule& schedule,
                         const int report_step_idx,
                         typename Base::GLiftSyncGroups& sync_groups,
                         const Opm::Parallel::Communication& comm,
                         const double min_flow_alq,
                         const double max_flow_alq)
        : Base(deferred_logger, well_state, group_state, well.wellEcl(), summary_state,
               group_info, schedule, report_step_idx, sync_groups, comm, /*glift_debug=*/false)
        , well_(well)
        , min_flow_alq_(min_flow_alq)
        , max_flow_alq_(max_flow_alq)
    {
        this->optimize_ = true;
        this->min_alq_ = 0.0;
        this->max_alq_ = max_alq_increments * this->increment_;
        this->orig_alq_ = 0.0;
        this->alpha_w_ = 1.0;
        this->alpha_g_ = 0.0;
        this->max_iterations_ = 1000;
        this->oil_pos_ = IndexTraits::oilPhaseIdx;
        this->gas_pos_ = IndexTraits::gasPhaseIdx;
        this->water_pos_ = IndexTraits::waterPhaseIdx;
    }

    double increment() const { return this->increment_; }
    double maxAlq() const { return this->max_alq_; }
    void setMaxAlq(const double alq) { this->max_alq_ = alq; }
    void setOrigAlq(const double alq) { this->orig_alq_ = alq; }
    void limitAlq() { this->limitAlqToMax_(); }
    double initialOilRate() { return this->getInitialRatesWithLimit_().first->oil; }
    double oilRate(const double alq) const { return this->computeWellRatesWithALQ_(alq, 0.0)->oil; }

    // The oil rate the optimization starts from, and the ALQ to which the lift gas is reduced
    // towards the group targets before it.
    std::pair<double, double> reduceAlqToGroupTarget()
    {
        const auto rates = this->getInitialRatesWithLimit_().first;
        return {rates->oil, this->reduceALQtoGroupTarget(this->orig_alq_, *rates).second};
    }

    const Opm::WellInterfaceGeneric<double, IndexTraits>& getWell() const override
    {
        return well_;
    }

private:
    static constexpr double p_res = 200.0e5;

    bool checkThpControl_() const override { return true; }

    std::optional<double> computeBhpAtThpLimit_(double alq, double, bool) const override
    {
        if (alq < min_flow_alq_ - 1e-8 || alq > max_flow_alq_ + 1e-8) {
            return std::nullopt; // no solution at the THP limit
        }
        return p_res - 10.0e5 - 1.0e5 * (alq - min_flow_alq_) / this->increment_;
    }

    typename Base::RatesAndBhp computeWellRates_(double bhp, bool bhp_is_limited, bool) const override
    {
        const double oil = 1.0e-8 * (p_res - bhp);
        return {oil, 10.0 * oil, 0.0, bhp, bhp_is_limited};
    }

    const Opm::WellInterfaceGeneric<double, IndexTraits>& well_;
    double min_flow_alq_;
    double max_flow_alq_;
};

// The gas lift optimization of a well of the simulator, with access to the oil rate it
// computes with a given ALQ.
template<class TypeTag>
class GasLiftSingleWellProbe : public Opm::GasLiftSingleWell<TypeTag>
{
public:
    using Opm::GasLiftSingleWell<TypeTag>::GasLiftSingleWell;

    std::optional<double> oilRate(const double alq, const double bhp) const
    {
        const auto rates = this->computeWellRatesWithALQ_(alq, bhp);
        return rates ? std::optional<double>{rates->oil} : std::nullopt;
    }
};

// A well of the well model, which the test may modify.
template<class Wells>
auto& wellByName(const Wells& wells, const std::string& name)
{
    const auto it = std::ranges::find_if(wells, [&name](const auto& well)
                                         { return well->name() == name; });
    BOOST_REQUIRE(it != wells.end());
    return **it;
}

// A simulator at the start of the first time step of a report step.
template<class TypeTag>
auto initSimulatorAtReportStep(const char* filename, const char* test_name, const int report_step)
{
    auto simulator = Opm::initSimulator<TypeTag>(filename, test_name, /*threads=*/2);
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(43200);
    simulator->problem().resetIterationForNewTimestep();
    simulator->setEpisodeIndex(report_step);
    auto& well_model = simulator->problem().wellModel();
    well_model.beginReportStep(report_step);
    well_model.beginTimeStep();
    return simulator;
}

} // anonymous namespace

BOOST_AUTO_TEST_CASE(WellTestALQ)
{
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;
    using GasLiftGroupInfo = Opm::GasLiftGroupInfo<double, IndexTraits>;
    using GLiftEclWells = typename GasLiftGroupInfo::GLiftEclWells;
    using Synthetic = SyntheticGasLiftWell<IndexTraits>;

    auto simulator = Opm::initSimulator<TypeTag>("GLIFT1.DATA", "test_glift1_welltest", /*threads=*/2);
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(43200);
    simulator->problem().resetIterationForNewTimestep();
    WellModel& well_model = simulator->problem().wellModel();

    well_model.beginReportStep(0);
    well_model.beginTimeStep();
    auto logger_guard = well_model.groupStateHelper().pushLogger();
    auto& deferred_logger = well_model.groupStateHelper().deferredLogger();
    well_model.calculateExplicitQuantities();
    well_model.prepareTimeStep(deferred_logger);
    well_model.updateWellControls(deferred_logger);

    const auto& well = well_model.getWell("B-1H");
    const auto& schedule = simulator->vanguard().schedule();
    const auto& summary_state = simulator->vanguard().summaryState();
    auto& well_state = well_model.wellState();
    const auto& group_state = well_model.groupState();
    GLiftEclWells ecl_well_map;
    Opm::BlackoilWellModelGasLift<TypeTag>::
        initGliftEclWellMap(well_model.localNonshutWells(), ecl_well_map);
    const auto& iterCtx = simulator->problem().iterationContext();
    const auto& comm = simulator->vanguard().grid().comm();
    GasLiftGroupInfo group_info {ecl_well_map, schedule, summary_state,
                                 simulator->episodeIndex(), iterCtx, deferred_logger,
                                 well_state, group_state, comm, /*glift_debug=*/false,
                                 well_model.groupStateHelper()};
    group_info.initialize();

    const auto increment = schedule.glo(0).gaslift_increment();
    typename Synthetic::GLiftSyncGroups sync_groups;
    auto makeWell = [&](const double min_flow_alq, const double max_flow_alq) {
        return Synthetic {well, deferred_logger, well_state, group_state, summary_state,
                          group_info, schedule, simulator->episodeIndex(), sync_groups,
                          comm, min_flow_alq, max_flow_alq};
    };

    // The well flows at ALQ = 0: no ALQ increase is needed to start the search.
    {
        auto glift = makeWell(0.0, unlimited_max_flow_alq);
        const auto [alq, success] = glift.wellTestALQ();
        BOOST_CHECK(success);
        BOOST_CHECK_GE(alq, 0.0);
    }

    // The well has no solution at the THP limit until it gets three increments of
    // lift gas. The test must raise the ALQ until the well flows, not give up at 0.
    {
        const double min_flow_alq = 3.0 * increment;
        auto glift = makeWell(min_flow_alq, unlimited_max_flow_alq);
        const auto [alq, success] = glift.wellTestALQ();
        BOOST_CHECK(success);
        BOOST_CHECK_GE(alq, min_flow_alq - 1e-8);
        BOOST_CHECK_LE(alq, glift.maxAlq() + 1e-8);
    }

    // As above, but the well can only flow at that one ALQ, so a further increase
    // is not possible. The ALQ that made the well flow is still a valid test ALQ.
    {
        const double min_flow_alq = 3.0 * increment;
        auto glift = makeWell(min_flow_alq, min_flow_alq);
        const auto [alq, success] = glift.wellTestALQ();
        BOOST_CHECK(success);
        BOOST_CHECK_CLOSE(alq, min_flow_alq, 1e-6);
    }

    // The maximum ALQ is not reached by whole increments and the well only flows at
    // the maximum: the last increment is limited to the maximum, as in the optimization.
    {
        const double max_alq = 2.5 * increment;
        auto glift = makeWell(max_alq, unlimited_max_flow_alq);
        glift.setMaxAlq(max_alq);
        const auto [alq, success] = glift.wellTestALQ();
        BOOST_CHECK(success);
        BOOST_CHECK_CLOSE(alq, max_alq, 1e-6);
    }

    // The well needs more lift gas than the maximum ALQ (20 increments) allows: the test fails.
    {
        auto glift = makeWell(100.0 * increment, unlimited_max_flow_alq);
        const auto [alq, success] = glift.wellTestALQ();
        BOOST_CHECK(!success);
    }
}

// The ALQ set by gas lift optimization is kept to the next report step, unless the
// well gets a new target from the schedule.
BOOST_AUTO_TEST_CASE(AlqCarryOver)
{
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;

    auto simulator = Opm::initSimulator<TypeTag>("GLIFT2.DATA", "test_glift1_alq", /*threads=*/2);
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(43200);
    simulator->problem().resetIterationForNewTimestep();
    WellModel& well_model = simulator->problem().wellModel();

    const double day = 86400.0;
    const double alq = 50000.0 / day;
    auto alqOfWell = [&well_model]() {
        return well_model.wellState().well("B-1H").alq_state.get();
    };

    // Report step 0: set an ALQ as the optimization would do
    simulator->setEpisodeIndex(0);
    well_model.beginReportStep(0);
    BOOST_CHECK_SMALL(alqOfWell(), 1e-12);
    well_model.wellState().well("B-1H").alq_state.set(alq);
    well_model.commitWGState();

    // Report step 1: no event for the well, the ALQ is kept
    simulator->setEpisodeIndex(1);
    well_model.beginReportStep(1);
    BOOST_CHECK_CLOSE(alqOfWell(), alq, 1e-8);
    well_model.commitWGState();

    // Report step 2: WLIFTOPT lowers the maximum ALQ, which is no well event. The ALQ is
    // kept here and limited to the maximum when the optimization starts.
    simulator->setEpisodeIndex(2);
    well_model.beginReportStep(2);
    BOOST_CHECK_CLOSE(alqOfWell(), alq, 1e-8);
    well_model.commitWGState();

    // Report step 3: new target for the well, the ALQ is reset to the default
    simulator->setEpisodeIndex(3);
    well_model.beginReportStep(3);
    BOOST_CHECK_SMALL(alqOfWell(), 1e-12);
}

// An ALQ above the maximum ALQ is limited before the optimization starts, also in the group rates.
BOOST_AUTO_TEST_CASE(AlqLimitedToMax)
{
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;
    using GasLiftGroupInfo = Opm::GasLiftGroupInfo<double, IndexTraits>;
    using GLiftEclWells = typename GasLiftGroupInfo::GLiftEclWells;
    using Synthetic = SyntheticGasLiftWell<IndexTraits>;

    auto simulator = Opm::initSimulator<TypeTag>("GLIFT1.DATA", "test_glift1_maxalq", /*threads=*/2);
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(43200);
    simulator->problem().resetIterationForNewTimestep();
    WellModel& well_model = simulator->problem().wellModel();

    // report step 5 has the group PLAT-A with a limit on the lift gas
    const int report_step = 5;
    simulator->setEpisodeIndex(report_step);
    well_model.beginReportStep(report_step);
    well_model.beginTimeStep();
    auto logger_guard = well_model.groupStateHelper().pushLogger();
    auto& deferred_logger = well_model.groupStateHelper().deferredLogger();
    well_model.calculateExplicitQuantities();

    const auto& well = well_model.getWell("B-1H");
    const auto& schedule = simulator->vanguard().schedule();
    const auto& summary_state = simulator->vanguard().summaryState();
    auto& well_state = well_model.wellState();
    const auto& group_state = well_model.groupState();
    const auto& comm = simulator->vanguard().grid().comm();
    const double increment = schedule.glo(report_step).gaslift_increment();
    const double max_alq = Synthetic::max_alq_increments * increment;
    const double high_alq = max_alq + 5.0 * increment; // above the maximum ALQ
    typename Synthetic::GLiftSyncGroups sync_groups;

    auto test = [&](const double start_alq, const double expected_alq, const bool init_groups = true) {
        well_state.well("B-1H").alq_state.set(start_alq);
        GLiftEclWells ecl_well_map;
        Opm::BlackoilWellModelGasLift<TypeTag>::
            initGliftEclWellMap(well_model.localNonshutWells(), ecl_well_map);
        const auto& iterCtx = simulator->problem().iterationContext();
        GasLiftGroupInfo group_info {ecl_well_map, schedule, summary_state, report_step, iterCtx,
                                     deferred_logger, well_state, group_state, comm,
                                     /*glift_debug=*/false,
                                     well_model.groupStateHelper()};
        // the group info is not initialized when only used for a well test
        if (init_groups) {
            group_info.initialize();
        }
        const double group_alq = init_groups ? group_info.alqRate("PLAT-A") : 0.0;
        Synthetic glift {well, deferred_logger, well_state, group_state, summary_state,
                         group_info, schedule, report_step, sync_groups, comm, /*min_flow_alq=*/0.0,
                         /*max_flow_alq=*/unlimited_max_flow_alq};
        glift.setOrigAlq(start_alq);
        glift.limitAlq();
        BOOST_CHECK_CLOSE(well_state.well("B-1H").alq_state.get(), expected_alq, 1e-8);
        if (init_groups) {
            // the group ALQ follows the change of the well
            BOOST_CHECK_SMALL(group_info.alqRate("PLAT-A") - group_alq - (expected_alq - start_alq), rate_tol);
        }
    };

    // above the maximum: limited to the maximum
    test(high_alq, max_alq);
    // not above the maximum: unchanged
    test(10.0 * increment, 10.0 * increment);
    test(max_alq, max_alq);
    // uninitialized group info (well test): the ALQ is limited without a group lookup
    test(high_alq, max_alq, /*init_groups=*/false);
    // The rates of the optimization are computed with the limited ALQ, the group oil rate
    // and the well potentials are moved from the rates of the well state to those rates.
    {
        const auto oil_pos = well_state.phaseUsageInfo().canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx);
        well_state.well("B-1H").alq_state.set(high_alq);
        const double old_oil = well_state.well("B-1H").well_potentials[oil_pos];
        GLiftEclWells ecl_well_map;
        Opm::BlackoilWellModelGasLift<TypeTag>::
            initGliftEclWellMap(well_model.localNonshutWells(), ecl_well_map);
        const auto& iterCtx = simulator->problem().iterationContext();
        GasLiftGroupInfo group_info {ecl_well_map, schedule, summary_state, report_step, iterCtx,
                                     deferred_logger, well_state, group_state, comm,
                                     /*glift_debug=*/false,
                                     well_model.groupStateHelper()};
        group_info.initialize();
        const double group_oil = group_info.oilRate("PLAT-A");
        Synthetic glift {well, deferred_logger, well_state, group_state, summary_state,
                         group_info, schedule, report_step, sync_groups, comm, /*min_flow_alq=*/0.0,
                         /*max_flow_alq=*/unlimited_max_flow_alq};
        glift.setOrigAlq(high_alq);
        glift.limitAlq();
        const double new_oil = glift.initialOilRate();
        BOOST_CHECK(std::abs(new_oil - old_oil) > 1e-12); // the test needs the rates to differ
        BOOST_CHECK_SMALL(group_info.oilRate("PLAT-A") - group_oil - (new_oil - old_oil), rate_tol);
        BOOST_CHECK_SMALL(well_state.well("B-1H").well_potentials[oil_pos] - new_oil, rate_tol);
        // doing it again changes nothing
        glift.initialOilRate();
        BOOST_CHECK_SMALL(group_info.oilRate("PLAT-A") - group_oil - (new_oil - old_oil), rate_tol);
    }
}

// The group rates of a well that is limited by its own target are those of the limited rates.
// Reducing the ALQ to the maximum moves the group rates from the limited rates with the old ALQ
// to the limited rates with the new, and does not subtract the potentials, which are above the target.
// GLIFT3.DATA is GLIFT1.DATA with an ORAT limit on B-1H in report step 5.
BOOST_AUTO_TEST_CASE(AlqLimitedToMaxWithWellTarget)
{
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;
    using GasLiftGroupInfo = Opm::GasLiftGroupInfo<double, IndexTraits>;
    using GLiftEclWells = typename GasLiftGroupInfo::GLiftEclWells;
    using Synthetic = SyntheticGasLiftWell<IndexTraits>;

    auto simulator = Opm::initSimulator<TypeTag>("GLIFT3.DATA", "test_glift3_maxalq", /*threads=*/2);
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(43200);
    simulator->problem().resetIterationForNewTimestep();
    WellModel& well_model = simulator->problem().wellModel();

    const int report_step = 5;
    simulator->setEpisodeIndex(report_step);
    well_model.beginReportStep(report_step);
    well_model.beginTimeStep();
    auto logger_guard = well_model.groupStateHelper().pushLogger();
    auto& deferred_logger = well_model.groupStateHelper().deferredLogger();
    well_model.calculateExplicitQuantities();

    const auto& well = well_model.getWell("B-1H");
    const auto& schedule = simulator->vanguard().schedule();
    const auto& summary_state = simulator->vanguard().summaryState();
    auto& well_state = well_model.wellState();
    const auto& group_state = well_model.groupState();
    const auto& comm = simulator->vanguard().grid().comm();
    const double increment = schedule.glo(report_step).gaslift_increment();
    const double max_alq = Synthetic::max_alq_increments * increment;
    const double high_alq = max_alq + 5.0 * increment; // above the maximum ALQ
    typename Synthetic::GLiftSyncGroups sync_groups;

    const auto oil_pos = well_state.phaseUsageInfo().canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx);
    const double target = well.wellEcl().productionControls(summary_state).oil_rate;
    well_state.well("B-1H").alq_state.set(high_alq);
    const double old_pot = well_state.well("B-1H").well_potentials[oil_pos];
    BOOST_REQUIRE_GT(old_pot, target);

    GLiftEclWells ecl_well_map;
    Opm::BlackoilWellModelGasLift<TypeTag>::
        initGliftEclWellMap(well_model.localNonshutWells(), ecl_well_map);
    const auto& iterCtx = simulator->problem().iterationContext();
    GasLiftGroupInfo group_info {ecl_well_map, schedule, summary_state, report_step, iterCtx,
                                 deferred_logger, well_state, group_state, comm,
                                 /*glift_debug=*/false,
                                 well_model.groupStateHelper()};
    group_info.initialize();
    const double group_oil = group_info.oilRate("PLAT-A");
    Synthetic glift {well, deferred_logger, well_state, group_state, summary_state,
                     group_info, schedule, report_step, sync_groups, comm, /*min_flow_alq=*/0.0,
                     /*max_flow_alq=*/unlimited_max_flow_alq};
    glift.setOrigAlq(high_alq);
    glift.limitAlq();
    const double new_oil = glift.initialOilRate();
    const double new_pot = well_state.well("B-1H").well_potentials[oil_pos];
    // The test needs the potential to be above the target also with the limited ALQ, and to
    // differ from the old one
    BOOST_REQUIRE_GT(new_pot, target);
    BOOST_CHECK(std::abs(new_pot - old_pot) > 1e-12);
    // Limited by the target before and after: the group oil rate does not change
    BOOST_CHECK_SMALL(new_oil - target, rate_tol);
    BOOST_CHECK_SMALL(group_info.oilRate("PLAT-A") - group_oil, rate_tol);
    // doing it again changes nothing
    glift.initialOilRate();
    BOOST_CHECK_SMALL(group_info.oilRate("PLAT-A") - group_oil, rate_tol);
}

// When the ALQ is limited to the maximum and a group target limits the rate of the well, the
// reconciled rates are the baseline of both the increase and the decrease pass of the
// optimization: the second pass must not rebuild unlimited rates from the updated potentials,
// the cached group rates are those of the first.
// GLIFT4.DATA is GLIFT1.DATA with an ORAT target on PLAT-A in report step 5.  The oil rate of the
// group is above it, and the potential of B-1H is set below the rate it has with the maximum ALQ,
// so the group does not allow the well to increase its rate.
BOOST_AUTO_TEST_CASE(AlqLimitedToMaxWithGroupTarget)
{
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;
    using GasLiftGroupInfo = Opm::GasLiftGroupInfo<double, IndexTraits>;
    using GLiftEclWells = typename GasLiftGroupInfo::GLiftEclWells;
    using Synthetic = SyntheticGasLiftWell<IndexTraits>;

    auto simulator = Opm::initSimulator<TypeTag>("GLIFT4.DATA", "test_glift4_maxalq", /*threads=*/2);
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(43200);
    simulator->problem().resetIterationForNewTimestep();
    WellModel& well_model = simulator->problem().wellModel();

    const int report_step = 5;
    simulator->setEpisodeIndex(report_step);
    well_model.beginReportStep(report_step);
    well_model.beginTimeStep();
    auto logger_guard = well_model.groupStateHelper().pushLogger();
    auto& deferred_logger = well_model.groupStateHelper().deferredLogger();
    well_model.calculateExplicitQuantities();

    const auto& well = well_model.getWell("B-1H");
    const auto& schedule = simulator->vanguard().schedule();
    const auto& summary_state = simulator->vanguard().summaryState();
    auto& well_state = well_model.wellState();
    const auto& group_state = well_model.groupState();
    const auto& comm = simulator->vanguard().grid().comm();
    const double increment = schedule.glo(report_step).gaslift_increment();
    const double max_alq = Synthetic::max_alq_increments * increment;
    const double high_alq = max_alq + 5.0 * increment; // above the maximum ALQ
    typename Synthetic::GLiftSyncGroups sync_groups;

    const auto oil_pos = well_state.phaseUsageInfo().canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx);
    well_state.well("B-1H").alq_state.set(high_alq);
    well_state.well("B-1H").well_potentials[oil_pos] = 0.01;
    GLiftEclWells ecl_well_map;
    Opm::BlackoilWellModelGasLift<TypeTag>::
        initGliftEclWellMap(well_model.localNonshutWells(), ecl_well_map);
    const auto& iterCtx = simulator->problem().iterationContext();
    GasLiftGroupInfo group_info {ecl_well_map, schedule, summary_state, report_step, iterCtx,
                                 deferred_logger, well_state, group_state, comm,
                                 /*glift_debug=*/false,
                                 well_model.groupStateHelper()};
    group_info.initialize();
    const double target = *group_info.oilTarget("PLAT-A");
    const double initial_group_oil = group_info.oilRate("PLAT-A");
    BOOST_REQUIRE_GT(initial_group_oil, target);
    Synthetic glift {well, deferred_logger, well_state, group_state, summary_state,
                     group_info, schedule, report_step, sync_groups, comm, /*min_flow_alq=*/0.0,
                     /*max_flow_alq=*/unlimited_max_flow_alq};
    glift.setOrigAlq(high_alq);
    glift.limitAlq();
    const double first = glift.initialOilRate();
    const double group_oil = group_info.oilRate("PLAT-A");
    const double new_pot = well_state.well("B-1H").well_potentials[oil_pos];
    // the group limits the rate of the well in the first pass to the rate it had, which the group
    // rate holds
    BOOST_REQUIRE_LT(first, new_pot - 1e-6);
    BOOST_CHECK_SMALL(first - 0.01, rate_tol);
    BOOST_CHECK_SMALL(group_oil - initial_group_oil, rate_tol);
    // the second pass starts from the same rates, and the group rates do not change
    const double second = glift.initialOilRate();
    BOOST_CHECK_SMALL(second - first, rate_tol);
    BOOST_CHECK_SMALL(group_info.oilRate("PLAT-A") - group_oil, rate_tol);
}

// Before the optimization the lift gas of a well is reduced towards the group targets, but not
// below what the well needs to keep the rate it starts from: a lower rate does not help the group
// meet its targets. GLIFT4.DATA, report step 5, has an ORAT target on PLAT-A, which the oil rate
// of the group is above, so the group limits the rate of B-1H to its potential.
BOOST_AUTO_TEST_CASE(ReduceAlqToGroupTargetKeepsRate)
{
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;
    using GasLiftGroupInfo = Opm::GasLiftGroupInfo<double, IndexTraits>;
    using GLiftEclWells = typename GasLiftGroupInfo::GLiftEclWells;
    using Synthetic = SyntheticGasLiftWell<IndexTraits>;

    const int report_step = 5;
    auto simulator = initSimulatorAtReportStep<TypeTag>("GLIFT4.DATA", "test_glift4_reduce", report_step);
    WellModel& well_model = simulator->problem().wellModel();
    auto logger_guard = well_model.groupStateHelper().pushLogger();
    auto& deferred_logger = well_model.groupStateHelper().deferredLogger();
    well_model.calculateExplicitQuantities();

    const auto& well = well_model.getWell("B-1H");
    const auto& schedule = simulator->vanguard().schedule();
    const auto& summary_state = simulator->vanguard().summaryState();
    auto& well_state = well_model.wellState();
    const auto& group_state = well_model.groupState();
    const auto& comm = simulator->vanguard().grid().comm();
    const double increment = schedule.glo(report_step).gaslift_increment();
    const auto oil_pos = well_state.phaseUsageInfo().canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx);
    typename Synthetic::GLiftSyncGroups sync_groups;

    // The ALQ to which the lift gas of B-1H is reduced from six increments, when its potential,
    // and so the rate it starts from, is the given rate. The oil rate of the synthetic well is
    // 0.01 m3/s without lift gas and grows by 0.001 m3/s per increment.
    auto reduced_alq = [&](const double potential) {
        const double start_alq = 6.0 * increment;
        well_state.well("B-1H").alq_state.set(start_alq);
        well_state.well("B-1H").well_potentials[oil_pos] = potential;
        GLiftEclWells ecl_well_map;
        Opm::BlackoilWellModelGasLift<TypeTag>::
            initGliftEclWellMap(well_model.localNonshutWells(), ecl_well_map);
        const auto& iterCtx = simulator->problem().iterationContext();
        GasLiftGroupInfo group_info {ecl_well_map, schedule, summary_state, report_step, iterCtx,
                                     deferred_logger, well_state, group_state, comm,
                                     /*glift_debug=*/false,
                                     well_model.groupStateHelper()};
        group_info.initialize();
        // The test needs the group to stay above its target when the well reduces its rate by
        // one increment.
        BOOST_REQUIRE_GT(group_info.oilRate("PLAT-A") - *group_info.oilTarget("PLAT-A"), 0.0015);
        Synthetic glift {well, deferred_logger, well_state, group_state, summary_state,
                         group_info, schedule, report_step, sync_groups, comm, /*min_flow_alq=*/0.0,
                         /*max_flow_alq=*/unlimited_max_flow_alq};
        glift.setOrigAlq(start_alq);
        const auto [start_oil, alq] = glift.reduceAlqToGroupTarget();
        BOOST_REQUIRE_SMALL(start_oil - potential, rate_tol);
        BOOST_CHECK_GE(glift.oilRate(alq), start_oil);
        return alq;
    };

    // The well needs three increments to keep its rate
    BOOST_CHECK_CLOSE(reduced_alq(0.0125), 3.0 * increment, 1e-8);
    // The well keeps its rate without lift gas
    BOOST_CHECK_SMALL(reduced_alq(0.009), 1e-8);
}

// Lift gas rates up to the highest one with which the well could not operate earlier in the time
// step give no rates in the optimization, higher ones do. The record starts anew in the next time
// step. GLIFT1.DATA, report step 0: B-1H on THP control.
BOOST_AUTO_TEST_CASE(InoperableAlqRejected)
{
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;
    using GasLiftGroupInfo = Opm::GasLiftGroupInfo<double, IndexTraits>;
    using GLiftEclWells = typename GasLiftGroupInfo::GLiftEclWells;
    using GLiftSyncGroups = typename Opm::GasLiftSingleWellGeneric<double, IndexTraits>::GLiftSyncGroups;

    const int report_step = 0;
    auto simulator = initSimulatorAtReportStep<TypeTag>("GLIFT1.DATA", "test_glift1_inoperable", report_step);
    WellModel& well_model = simulator->problem().wellModel();
    const auto& schedule = simulator->vanguard().schedule();
    const double increment = schedule.glo(report_step).gaslift_increment();
    {
        auto logger_guard = well_model.groupStateHelper().pushLogger();
        auto& deferred_logger = well_model.groupStateHelper().deferredLogger();
        well_model.calculateExplicitQuantities();
        well_model.prepareTimeStep(deferred_logger);
        well_model.updateWellControls(deferred_logger);

        auto& well = wellByName(well_model.localNonshutWells(), "B-1H");
        const auto& summary_state = simulator->vanguard().summaryState();
        auto& well_state = well_model.wellState();
        const auto& group_state = well_model.groupState();
        const auto& comm = simulator->vanguard().grid().comm();
        GLiftEclWells ecl_well_map;
        Opm::BlackoilWellModelGasLift<TypeTag>::
            initGliftEclWellMap(well_model.localNonshutWells(), ecl_well_map);
        const auto& iterCtx = simulator->problem().iterationContext();
        GasLiftGroupInfo group_info {ecl_well_map, schedule, summary_state, report_step, iterCtx,
                                     deferred_logger, well_state, group_state, comm,
                                     /*glift_debug=*/false,
                                     well_model.groupStateHelper()};
        GLiftSyncGroups sync_groups;
        GasLiftSingleWellProbe<TypeTag> glift {well, *simulator, summary_state, deferred_logger,
                                               well_state, group_state, group_info, sync_groups,
                                               comm, /*glift_debug=*/false};
        group_info.initialize();
        const double bhp = well_state.well("B-1H").bhp;

        // the test needs the well to operate with these rates without a record
        BOOST_CHECK(!well.maxInoperableAlq());
        BOOST_REQUIRE(glift.oilRate(2.0 * increment, bhp).has_value());
        BOOST_REQUIRE(glift.oilRate(3.0 * increment, bhp).has_value());

        well.recordInoperableAlq(increment);
        well.recordInoperableAlq(2.0 * increment);
        well.recordInoperableAlq(increment); // a lower rate does not lower the record
        BOOST_CHECK(!glift.oilRate(0.0, bhp).has_value());
        BOOST_CHECK(!glift.oilRate(increment, bhp).has_value());
        BOOST_CHECK(!glift.oilRate(2.0 * increment, bhp).has_value());
        BOOST_CHECK(glift.oilRate(3.0 * increment, bhp).has_value());
        BOOST_REQUIRE(well.maxInoperableAlq().has_value());
        BOOST_CHECK_CLOSE(*well.maxInoperableAlq(), 2.0 * increment, 1e-8);
    }
    well_model.beginTimeStep();
    BOOST_CHECK(!well_model.getWell("B-1H").maxInoperableAlq().has_value());
}

// A well that is stopped with a lift gas rate at which it could not operate is optimized also
// after the first NUPCOL iterations, and after an oscillation of its lift gas, as it would
// otherwise be closed without trying more lift gas. GLIFT1.DATA, report step 5: five wells on
// THP control, gas lift optimization in all NUPCOL iterations (LIFTOPT item 4).
BOOST_AUTO_TEST_CASE(StoppedWellOptimizedAfterNupcol)
{
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;
    using GasLiftGroupInfo = Opm::GasLiftGroupInfo<double, IndexTraits>;
    using GLiftEclWells = typename GasLiftGroupInfo::GLiftEclWells;
    using GasLift = Opm::BlackoilWellModelGasLift<TypeTag>;

    const int report_step = 5;
    auto simulator = initSimulatorAtReportStep<TypeTag>("GLIFT1.DATA", "test_glift1_stopped", report_step);
    WellModel& well_model = simulator->problem().wellModel();
    auto logger_guard = well_model.groupStateHelper().pushLogger();
    auto& deferred_logger = well_model.groupStateHelper().deferredLogger();
    well_model.calculateExplicitQuantities();

    const auto& schedule = simulator->vanguard().schedule();
    const auto& summary_state = simulator->vanguard().summaryState();
    auto& well_state = well_model.wellState();
    const auto& group_state = well_model.groupState();
    const auto& comm = simulator->vanguard().grid().comm();
    const auto& wells = well_model.localNonshutWells();
    const double increment = schedule.glo(report_step).gaslift_increment();
    BOOST_REQUIRE(schedule.glo(report_step).all_newton());

    for (const auto* name : {"B-1H", "B-2H", "B-3H", "C-1H"}) {
        well_state.well(name).alq_state.set(2.0 * increment);
    }
    // stopped with the lift gas rate at which it could not operate
    wellByName(wells, "B-1H").recordInoperableAlq(2.0 * increment);
    wellByName(wells, "B-1H").stopWell();
    // stopped, but has more lift gas than when it could not operate
    wellByName(wells, "B-2H").recordInoperableAlq(increment);
    wellByName(wells, "B-2H").stopWell();
    // could not operate, but is open again
    wellByName(wells, "B-3H").recordInoperableAlq(2.0 * increment);
    // stopped, but not for want of lift gas
    wellByName(wells, "C-1H").stopWell();
    const auto stopped = GasLift::stoppedWellsNeedingLiftGas(wells, well_state);
    BOOST_CHECK(stopped == std::set<std::string>{"B-1H"});

    auto optimized = [&](const std::string& well_name, const std::set<std::string>& stopped_wells) {
        GLiftEclWells ecl_well_map;
        GasLift::initGliftEclWellMap(wells, ecl_well_map);
        const auto& iterCtx = simulator->problem().iterationContext();
        GasLiftGroupInfo group_info {ecl_well_map, schedule, summary_state, report_step, iterCtx,
                                     deferred_logger, well_state, group_state, comm,
                                     /*glift_debug=*/false,
                                     well_model.groupStateHelper()};
        group_info.setStoppedWells(stopped_wells);
        group_info.initialize();
        return group_info.hasWell(well_name);
    };

    // within the first NUPCOL iterations
    BOOST_CHECK(optimized("B-1H", {}));
    BOOST_CHECK(optimized("B-3H", stopped));
    // after them
    const int nupcol = schedule[report_step].nupcol();
    for (int i = 0; i < nupcol; ++i) {
        simulator->problem().advanceIteration();
    }
    BOOST_CHECK(!optimized("B-1H", {}));
    BOOST_CHECK(optimized("B-1H", stopped));
    BOOST_CHECK(!optimized("B-3H", stopped));

    // after an oscillation of the lift gas
    simulator->problem().resetIterationForNewTimestep();
    for (const auto* name : {"B-1H", "B-3H"}) {
        auto& alq_state = well_state.well(name).alq_state;
        alq_state.update_count(/*increase=*/true);
        alq_state.update_count(/*increase=*/false);
        BOOST_REQUIRE(alq_state.oscillation());
    }
    BOOST_CHECK(!optimized("B-1H", {}));
    BOOST_CHECK(optimized("B-1H", stopped));
    BOOST_CHECK(!optimized("B-3H", stopped));
}

// The bhp at the THP limit for a lift gas rate of a well that does not flow at the given bhp, as a
// stopped well, is that at the stable intersection of its inflow with the VFP curve, as when the
// well is revived. GLIFT1.DATA, report step 0: B-1H on THP control, which it can flow against.
BOOST_AUTO_TEST_CASE(BhpAtThpLimitOfStoppedWell)
{
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;

    const int report_step = 0;
    auto simulator = initSimulatorAtReportStep<TypeTag>("GLIFT1.DATA", "test_glift1_stopped_bhp", report_step);
    WellModel& well_model = simulator->problem().wellModel();
    auto logger_guard = well_model.groupStateHelper().pushLogger();
    auto& deferred_logger = well_model.groupStateHelper().deferredLogger();
    well_model.calculateExplicitQuantities();
    well_model.prepareTimeStep(deferred_logger);
    well_model.updateWellControls(deferred_logger);

    const auto& summary_state = simulator->vanguard().summaryState();
    const auto& well_state = well_model.wellState();
    auto& well = wellByName(well_model.localNonshutWells(), "B-1H");
    const double alq = 2.0 * simulator->vanguard().schedule().glo(report_step).gaslift_increment();
    const double bhp = well_state.well("B-1H").bhp;
    const double no_flow_bhp = 300.0e5; // above the reservoir pressure

    const auto open_bhp = well.computeBhpAtThpLimitProdWithAlqUsingIPR(*simulator, well_state, bhp,
                                                                       summary_state, alq);
    BOOST_REQUIRE(open_bhp.has_value());
    BOOST_REQUIRE_LT(*open_bhp, no_flow_bhp);
    BOOST_REQUIRE(!well.wellIsStopped());
    well.stopWell();
    const auto stopped_bhp = well.computeBhpAtThpLimitProdWithAlqUsingIPR(*simulator, well_state, no_flow_bhp,
                                                                          summary_state, alq);
    BOOST_CHECK(well.wellIsStopped());
    BOOST_REQUIRE(stopped_bhp.has_value());
    BOOST_CHECK_CLOSE(*stopped_bhp, *open_bhp, 0.5);
}

// A well that cannot flow against its THP limit is stopped with the lift gas rate it has, and has
// no bhp at the THP limit with any lift gas rate up to its maximum. GLIFT5.DATA, report step 1:
// B-1H with a THP limit of 200 bar. With the maximum lift gas rate the bhp(thp) solver finds an
// approximate solution below the THP limit, far outside the VFP table.
BOOST_AUTO_TEST_CASE(StoppedWellWithoutBhpAtThpLimit)
{
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;

    const int report_step = 1;
    auto simulator = initSimulatorAtReportStep<TypeTag>("GLIFT5.DATA", "test_glift5_stopped_bhp", report_step);
    WellModel& well_model = simulator->problem().wellModel();
    auto logger_guard = well_model.groupStateHelper().pushLogger();
    auto& deferred_logger = well_model.groupStateHelper().deferredLogger();
    well_model.calculateExplicitQuantities();
    well_model.prepareTimeStep(deferred_logger);
    well_model.updateWellControls(deferred_logger);

    const auto& summary_state = simulator->vanguard().summaryState();
    const auto& glo = simulator->vanguard().schedule().glo(report_step);
    auto& well_state = well_model.wellState();
    auto& well = wellByName(well_model.localNonshutWells(), "B-1H");
    const double alq = 2.0 * glo.gaslift_increment();
    well_state.well("B-1H").alq_state.set(alq);

    well.prepareWellBeforeAssembling(*simulator, simulator->timeStepSize(),
                                     well_model.groupStateHelper(), well_state);
    BOOST_REQUIRE(well.wellIsStopped());
    BOOST_REQUIRE(well.maxInoperableAlq().has_value());
    BOOST_CHECK_CLOSE(*well.maxInoperableAlq(), alq, 1e-8);

    const double no_flow_bhp = 300.0e5; // above the reservoir pressure
    for (const double test_alq : {0.0, alq, *glo.well("B-1H").max_rate()}) {
        BOOST_CHECK_MESSAGE(!well.computeBhpAtThpLimitProdWithAlqUsingIPR(*simulator, well_state, no_flow_bhp,
                                                                          summary_state, test_alq).has_value(),
                            "bhp at the THP limit with ALQ " << test_alq);
        BOOST_CHECK(well.wellIsStopped());
    }
}

// The rates of a producer against a THP are cut back to the WELDRAW drawdown limit held in the
// well state, a liquid rate limit for an oil well.
BOOST_AUTO_TEST_CASE(ThpLimitedRatesHonourWeldraw)
{
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using IndexTraits = typename FluidSystem::IndexTraitsType;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;

    auto simulator = Opm::initSimulator<TypeTag>("GLIFT1.DATA", "test_glift1_weldraw",
                                                 /*threads=*/2);
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(43200);
    simulator->problem().resetIterationForNewTimestep();
    WellModel& well_model = simulator->problem().wellModel();

    well_model.beginReportStep(0);
    well_model.beginTimeStep();
    const auto& group_state_helper = well_model.groupStateHelper();
    auto logger_guard = group_state_helper.pushLogger();
    well_model.calculateExplicitQuantities();

    const auto& wells = well_model.localNonshutWells();
    const auto well = std::ranges::find_if(wells,
                                           [](const auto& w) { return w->name() == "B-1H"; });
    BOOST_REQUIRE(well != wells.end());
    auto& well_state = well_model.wellState();
    const auto& pu = well_state.phaseUsageInfo();
    const auto liquid = [&pu](const std::vector<double>& rates) {
        return -rates[pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx)]
               - rates[pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx)];
    };
    const auto& summary_state = simulator->vanguard().summaryState();
    const double thp = (*well)->wellEcl().productionControls(summary_state).thp_limit;

    const auto unlimited = (*well)->computeWellRatesAtThpLimitProd(*simulator, group_state_helper,
                                                                   well_state, thp);
    BOOST_REQUIRE(unlimited.has_value());
    const double max_rate = 0.5 * liquid(unlimited->rates);
    BOOST_REQUIRE_GT(max_rate, 0.0);

    well_state.well("B-1H").weldraw_max_rate = max_rate;
    const auto limited = (*well)->computeWellRatesAtThpLimitProd(*simulator, group_state_helper,
                                                                 well_state, thp);
    BOOST_REQUIRE(limited.has_value());
    BOOST_CHECK(!limited->flowing_bhp);
    BOOST_CHECK_CLOSE(liquid(limited->rates), max_rate, 1e-6);
}

// The rates of a producer against a THP are cut back to its reservoir volume limit.
BOOST_AUTO_TEST_CASE(ThpLimitedRatesHonourResv)
{
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    using WellModel = Opm::BlackoilWellModel<TypeTag>;

    auto simulator = Opm::initSimulator<TypeTag>("GLIFT1_RESV.DATA", "test_glift1_resv",
                                                 /*threads=*/2);
    simulator->model().applyInitialSolution();
    simulator->setEpisodeIndex(-1);
    simulator->setEpisodeLength(0.0);
    simulator->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
    simulator->setTimeStepSize(43200);
    simulator->problem().resetIterationForNewTimestep();
    WellModel& well_model = simulator->problem().wellModel();

    // The limit is set in report step 1.
    simulator->setEpisodeIndex(0);
    well_model.beginReportStep(0);
    well_model.commitWGState();
    simulator->setEpisodeIndex(1);
    well_model.beginReportStep(1);
    well_model.beginTimeStep();
    const auto& group_state_helper = well_model.groupStateHelper();
    auto logger_guard = group_state_helper.pushLogger();
    well_model.calculateExplicitQuantities();

    const auto& wells = well_model.localNonshutWells();
    const auto well = std::ranges::find_if(wells,
                                           [](const auto& w) { return w->name() == "B-1H"; });
    BOOST_REQUIRE(well != wells.end());
    const auto& summary_state = simulator->vanguard().summaryState();
    const auto controls = (*well)->wellEcl().productionControls(summary_state);
    BOOST_REQUIRE(controls.hasControl(Opm::Well::ProducerCMode::RESV));

    const auto solution = (*well)->computeWellRatesAtThpLimitProd(*simulator, group_state_helper,
                                                                  well_model.wellState(),
                                                                  controls.thp_limit);
    BOOST_REQUIRE(solution.has_value());
    BOOST_CHECK(!solution->flowing_bhp);
    const auto& rates = solution->rates;
    std::vector<double> coeff(rates.size(), 1.0);
    (*well)->rateConverter().calcCoeff(/*fipreg*/ 0, (*well)->pvtRegionIdx(), rates, coeff);
    const double resv = -std::inner_product(rates.begin(), rates.end(), coeff.begin(), 0.0);
    BOOST_CHECK_CLOSE(resv, controls.resv_rate, 1e-6);
}

namespace {

// At report step 1 WELL-A takes the common THP and WELL-A2 produces
// 200 Sm3/day on individual oil rate control without a VFP table.
struct ManifoldFixture
{
    using TypeTag = Opm::Properties::TTag::TestGliftTypeTag;
    using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
    using Mode = Opm::Group::ProductionCMode;
    static constexpr int step = 1;

    std::unique_ptr<Opm::Simulator<TypeTag>> simulator = initSimulatorAtReportStep<TypeTag>(
        "GROUP_HIGHER_CONSTRAINTS_NETWORK_MANI_ORAT.DATA", "test_manifold", step);
    Opm::BlackoilWellModel<TypeTag>& model = simulator->problem().wellModel();
    const int oil = model.phaseUsage().canonicalToActivePhaseIdx(
        FluidSystem::IndexTraitsType::oilPhaseIdx);

    ManifoldFixture()
    {
        auto logger = model.groupStateHelper().pushLogger();
        model.calculateExplicitQuantities();
        BOOST_REQUIRE_GT(model.getWell("WELL-A").wellEcl().vfp_table_number(), 0);
        BOOST_REQUIRE_EQUAL(model.getWell("WELL-A2").wellEcl().vfp_table_number(), 0);
        model.wellState().well("WELL-A2").surface_rates[oil] = -200.0 / Opm::unit::day;
    }

    void balance(const Mode mode)
    {
        auto& helper = model.groupStateHelper();
        auto logger = helper.pushLogger();
        model.groupState().production_control("MANI", mode);
        model.updateAndCommunicateGroupData(step, /*update_wellgrouptarget=*/true);
        model.network().update(/*mandatory_network_balance=*/true, helper.deferredLogger());
    }

    void skipInnerIterations()
    {
        auto& problem = simulator->problem();
        while (problem.iterationContext().shouldRunInnerWellIterations(
                   model.param().max_niter_inner_well_iter_)) {
            problem.advanceIteration();
        }
    }

    double oilRate(const std::string& well) const
    {
        return -model.wellState().well(well).surface_rates[oil] * Opm::unit::day;
    }
};

} // anonymous namespace

BOOST_FIXTURE_TEST_CASE(ManifoldInheritsTargetWithEfficiency, ManifoldFixture)
{
    // PLAT needs 800, so MANI at GEFAC 0.8 must deliver 1000 before scaling.
    balance(Mode::FLD);
    BOOST_CHECK_CLOSE(oilRate("WELL-A2"), 200.0, 1e-4);
    BOOST_CHECK_CLOSE(oilRate("WELL-A"), 800.0, 1e-4);
}

BOOST_FIXTURE_TEST_CASE(ManifoldRestoresFlowingSolution, ManifoldFixture)
{
    // Leave 50 Sm3/day of MANI's own target for the THP-controlled well.
    model.wellState().well("WELL-A2").surface_rates[oil] = -50.0 / Opm::unit::day;
    auto& ws = model.wellState().well("WELL-A");
    BOOST_REQUIRE(ws.production_cmode == Opm::Well::ProducerCMode::THP);

    // Mimic a failed local iterate. With inner well iterations disabled the
    // network must itself pass the producing solution to the well.
    skipInnerIterations();
    ws.bhp += 20.0 * Opm::unit::barsa;
    ws.thp += 20.0 * Opm::unit::barsa;
    std::ranges::fill(ws.surface_rates, 0.0);
    balance(Mode::ORAT);

    // This table needs a constant 10 bar of lift pressure.
    const double thp = model.groupState().well_group_thp("MANI");
    BOOST_CHECK_CLOSE(ws.bhp, thp + 10.0 * Opm::unit::barsa, 1e-4);
    BOOST_CHECK_CLOSE(ws.thp, thp, 1e-4);
    BOOST_CHECK_CLOSE(oilRate("WELL-A"), 50.0, 1e-4);
    BOOST_CHECK_CLOSE(oilRate("WELL-A2"), 50.0, 1e-4);
}

BOOST_FIXTURE_TEST_CASE(ManifoldCorrectsFlowWithinPressureTolerance, ManifoldFixture)
{
    auto& fixed = model.wellState().well("WELL-A2");
    fixed.surface_rates[oil] = -50.0 / Opm::unit::day;
    skipInnerIterations();
    balance(Mode::ORAT);
    BOOST_REQUIRE_CLOSE(oilRate("WELL-A"), 50.0, 1e-4);
    const auto old_thp = model.wellState().well("WELL-A").thp;

    // The change in the fixed contribution calls for a pressure correction
    // smaller than NETBALAN's 1 bar, but a material change in the flowing rate.
    fixed.surface_rates[oil] = -60.0 / Opm::unit::day;
    balance(Mode::ORAT);
    const auto& ws = model.wellState().well("WELL-A");
    BOOST_CHECK_GT(ws.thp, old_thp);
    BOOST_CHECK_LT(ws.thp - old_thp, Opm::unit::barsa);
    BOOST_CHECK_CLOSE(ws.bhp, ws.thp + 10.0 * Opm::unit::barsa, 1e-4);
    BOOST_CHECK_CLOSE(oilRate("WELL-A"), 40.0, 1e-4);
}

BOOST_FIXTURE_TEST_CASE(ManifoldFixedProductionExceedsTarget, ManifoldFixture)
{
    // MANI's own target of 100 is already exceeded by the fixed producer.
    const auto& controlled = model.getWell("WELL-A");
    balance(Mode::ORAT);
    BOOST_CHECK(controlled.wellIsStopped());
    BOOST_CHECK(controlled.isOperableAndSolvable());
    BOOST_CHECK_SMALL(oilRate("WELL-A"), 1e-8);
    BOOST_CHECK_CLOSE(oilRate("WELL-A2"), 200.0, 1e-4);

    // Returning to the parent target must release the choke.
    balance(Mode::FLD);
    BOOST_CHECK(!controlled.wellIsStopped());
    BOOST_CHECK_CLOSE(oilRate("WELL-A"), 800.0, 1e-4);
}

BOOST_FIXTURE_TEST_CASE(ManifoldReservoirVolumeTarget, ManifoldFixture)
{
    const auto voidage = [this](const std::string& name) {
        const auto& well = model.getWell(name);
        const auto& rates = model.wellState().well(name).surface_rates;
        std::vector<double> reservoir_rates(rates.size());
        well.rateConverter().calcReservoirVoidageRates(/*fipreg=*/0, well.pvtRegionIdx(),
                                                        rates, reservoir_rates);
        return -std::accumulate(reservoir_rates.begin(), reservoir_rates.end(), 0.0)
            * Opm::unit::day;
    };

    // Both the fixed and the THP-controlled well contribute reservoir volumes.
    balance(Mode::RESV);
    BOOST_CHECK_CLOSE(oilRate("WELL-A2"), 200.0, 1e-4);
    BOOST_CHECK_CLOSE(voidage("WELL-A") + voidage("WELL-A2"), 600.0, 1e-4);

    // The inherited target of 720 includes MANI's efficiency factor of 0.8.
    model.groupState().production_control("PLAT", Mode::RESV);
    balance(Mode::FLD);
    BOOST_CHECK_CLOSE(voidage("WELL-A") + voidage("WELL-A2"), 900.0, 1e-4);
}

BOOST_FIXTURE_TEST_CASE(ManifoldRetainsSolvedPressureWithinTolerance, ManifoldFixture)
{
    balance(Mode::FLD);
    auto& state = model.groupState();
    const double thp = state.well_group_thp("MANI");
    // A small correction need not trigger another outer network iteration,
    // but the pressure imposed on the well must still be the solved one.
    state.update_well_group_thp("MANI", thp + 0.05 * Opm::unit::barsa);
    balance(Mode::FLD);
    BOOST_CHECK_CLOSE(state.well_group_thp("MANI"), thp, 1e-6);
    const auto limit = model.getWell("WELL-A").getDynamicThpLimit();
    BOOST_REQUIRE(limit.has_value());
    BOOST_CHECK_CLOSE(*limit, thp, 1e-6);
}

BOOST_FIXTURE_TEST_CASE(ManifoldCachedPressureCannotLiftWell, ManifoldFixture)
{
    // Leave only ten Sm3/day of the 100 Sm3/day target for WELL-A.
    model.wellState().well("WELL-A2").surface_rates[oil] = -90.0 / Opm::unit::day;
    balance(Mode::ORAT);
    auto& state = model.groupState();
    const double thp = state.well_group_thp("MANI");
    const double cached = thp + 0.9 * Opm::unit::barsa;

    // The cached pressure is within NETBALAN's pressure tolerance but
    // above the highest THP at which WELL-A can produce.
    const auto& wells = model.localNonshutWells();
    const auto well = std::ranges::find_if(wells,
                                           [](const auto& w) { return w->name() == "WELL-A"; });
    BOOST_REQUIRE(well != wells.end());
    {
        auto& helper = model.groupStateHelper();
        auto logger = helper.pushLogger();
        BOOST_REQUIRE(!(*well)->computeWellRatesAtThpLimitProd(
            *simulator, helper, model.wellState(), cached));
    }
    state.update_well_group_thp("MANI", cached);
    model.wellState().well("WELL-A2").surface_rates[oil] = -90.0 / Opm::unit::day;
    balance(Mode::ORAT);
    const auto imposed = state.well_group_thp("MANI");
    BOOST_CHECK_LT(imposed, cached);
    auto& helper = model.groupStateHelper();
    auto logger = helper.pushLogger();
    BOOST_CHECK((*well)->computeWellRatesAtThpLimitProd(
        *simulator, helper, model.wellState(), imposed).has_value());
    BOOST_CHECK(!(*well)->wellIsStopped());
    BOOST_CHECK_GT(oilRate("WELL-A"), 0.0);
}
