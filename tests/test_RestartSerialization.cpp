/*
  Copyright 2019 SINTEF Digital, Mathematics and Cybernetics.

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

#include "TestTypeTag.hpp"

#include <opm/common/utility/Serializer.hpp>

#include <opm/input/eclipse/Schedule/Action/SimulatorUpdate.hpp>
#include <opm/input/eclipse/Schedule/Action/State.hpp>
#include <opm/input/eclipse/EclipseState/SummaryConfig/SummaryConfig.hpp>
#include <opm/input/eclipse/Schedule/Events.hpp>
#include <opm/input/eclipse/Schedule/SummaryState.hpp>
#include <opm/input/eclipse/Schedule/UDQ/UDQState.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/output/eclipse/Inplace.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/WagHysteresisConfig.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Python/Python.hpp>

#include <opm/material/fluidmatrixinteractions/EclHysteresisTwoPhaseLawParams.hpp>
#include <opm/material/thermal/EnergyModuleType.hpp>

#include <opm/models/blackoil/blackoilenergymodules.hh>
#include <opm/models/blackoil/blackoilprimaryvariables.hh>

#include <opm/simulators/flow/BlackoilModelParameters.hpp>
#include <opm/simulators/flow/FemCpGridCompat.hpp>
#include <opm/simulators/flow/FlowGenericVanguard.hpp>
#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/flow/TemperatureModel.hpp>
#include <opm/simulators/timestepping/AdaptiveTimeStepping.hpp>
#include <opm/simulators/timestepping/SimulatorReport.hpp>
#include <opm/simulators/timestepping/SimulatorTimer.hpp>
#include <opm/simulators/timestepping/TimeStepControl.hpp>
#include <opm/simulators/utils/SerializationPackers.hpp>
#include <opm/simulators/wells/ALQState.hpp>
#include <opm/simulators/wells/BlackoilWellModelGeneric.hpp>
#include <opm/simulators/wells/GroupState.hpp>
#include <opm/simulators/wells/ParallelWellInfo.hpp>
#include <opm/simulators/wells/PerfData.hpp>
#include <opm/simulators/wells/PerforationData.hpp>
#include <opm/simulators/wells/SegmentState.hpp>
#include <opm/simulators/wells/SingleWellState.hpp>
#include <opm/simulators/wells/WellFilterCake.hpp>
#include <opm/simulators/wells/WellState.hpp>

#define BOOST_TEST_MODULE TestRestartSerialization
#define BOOST_TEST_NO_MAIN

#include <boost/date_time/gregorian/gregorian.hpp>
#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <functional>
#include <map>
#include <string>
#include <vector>

namespace Opm::Properties {
    namespace TTag {
    struct TestRestartTypeTag {
            using InheritsFrom = std::tuple<TestTypeTag>;
        };

    struct TestSequentialTemperatureTypeTag {
            using InheritsFrom = std::tuple<TestTypeTag>;
        };
    }

    template<class TypeTag>
    struct EnergyModuleType<TypeTag, TTag::TestSequentialTemperatureTypeTag>
    { static constexpr EnergyModules value = EnergyModules::SequentialImplicitThermal; };

    template<>
    struct LinearSolverBackend<TTag::TestRestartTypeTag, TTag::FlowIstlSolverParams> {
        using type = ISTLSolver<TTag::TestRestartTypeTag>;
    };
}

template<class T>
std::tuple<T,int,int> PackUnpack(T& in)
{
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(in);
    const size_t pos1 = ser.position();
    T out{};
    ser.unpack(out);
    const size_t pos2 = ser.position();

    return std::make_tuple(std::move(out), pos1, pos2);
}

#define TEST_FOR_TYPE_NAMED_OBJ(TYPE, NAME, OBJ) \
BOOST_AUTO_TEST_CASE(NAME) \
{ \
    auto val1 = Opm::TYPE::OBJ(); \
    auto val2 = PackUnpack(val1); \
    BOOST_CHECK_MESSAGE(std::get<1>(val2) == std::get<2>(val2), "Packed size differ from unpack size for " #TYPE); \
    BOOST_CHECK_MESSAGE(val1 == std::get<0>(val2), "Deserialized " #TYPE " differ"); \
}

#define TEST_FOR_TYPE_NAMED(TYPE, NAME) \
    TEST_FOR_TYPE_NAMED_OBJ(TYPE, NAME, serializationTestObject)

#define TEST_FOR_TYPE(TYPE) \
    TEST_FOR_TYPE_NAMED(TYPE, TYPE)

namespace Opm { using ALQS = ALQState<double>; }
TEST_FOR_TYPE_NAMED(ALQS, ALQState)
namespace Opm { using GroupS = GroupState<double>; }
TEST_FOR_TYPE_NAMED(GroupS, GroupState)
TEST_FOR_TYPE(HardcodedTimeStepControl)
TEST_FOR_TYPE(Inplace)
namespace Opm { using PerfD = PerfData<double>; }
TEST_FOR_TYPE_NAMED(PerfD, PerfData)
namespace Opm { using Perf = PerforationData<double>; }
TEST_FOR_TYPE_NAMED(Perf, PerforationData)
TEST_FOR_TYPE(PIDAndIterationCountTimeStepControl)
TEST_FOR_TYPE(PIDTimeStepControl)
namespace Opm { using SegmState = SegmentState<double>; }
TEST_FOR_TYPE_NAMED(SegmState, SegmentState)
TEST_FOR_TYPE(SimpleIterationCountTimeStepControl)
TEST_FOR_TYPE(SimulatorReport)
TEST_FOR_TYPE(SimulatorReportSingle)
TEST_FOR_TYPE(SimulatorTimer)

namespace Opm { using ATS = AdaptiveTimeStepping<Properties::TTag::TestTypeTag>; }
TEST_FOR_TYPE(WellPerformanceEventTracker)
TEST_FOR_TYPE_NAMED_OBJ(ATS, AdaptiveTimeSteppingHardcoded, serializationTestObjectHardcoded)
TEST_FOR_TYPE_NAMED_OBJ(ATS, AdaptiveTimeSteppingPID, serializationTestObjectPID)
TEST_FOR_TYPE_NAMED_OBJ(ATS, AdaptiveTimeSteppingPIDIt, serializationTestObjectPIDIt)
TEST_FOR_TYPE_NAMED_OBJ(ATS, AdaptiveTimeSteppingSimple, serializationTestObjectSimple)
TEST_FOR_TYPE_NAMED_OBJ(ATS, AdaptiveTimeStepping3rdOrder, serializationTestObject3rdOrder)

namespace Opm { using BPV = BlackOilPrimaryVariables<Properties::TTag::TestTypeTag>; }
TEST_FOR_TYPE_NAMED(BPV, BlackoilPrimaryVariables)

namespace Opm { using BMP = BlackoilModelParameters<double>; }
TEST_FOR_TYPE_NAMED(BMP, BlackoilModelParameters)
namespace Opm { using WFC = WellFilterCake<double, BlackOilDefaultFluidSystemIndices>; }
TEST_FOR_TYPE_NAMED(WFC, WellFilterCake)

BOOST_AUTO_TEST_CASE(EnabledTemperatureModel)
{
    using TypeTag = Opm::Properties::TTag::TestSequentialTemperatureTypeTag;
    Opm::FlowGenericVanguard::readDeck("GLIFT1.DATA", /*ignoredKeywords=*/"");
    using Simulator = Opm::GetPropType<TypeTag, Opm::Properties::Simulator>;
    Simulator simulator;
    auto data_out = Opm::TemperatureModel<TypeTag>::serializationTestObject(simulator);
    Opm::Serialization::MemPacker packer;
    Opm::Serializer serializer(packer);
    serializer.pack(data_out);
    const auto packedSize = serializer.position();
    auto data_in = Opm::TemperatureModel<TypeTag>::serializationTestObject(simulator);
    serializer.unpack(data_in);
    BOOST_CHECK_EQUAL(packedSize, serializer.position());
    BOOST_CHECK(data_out == data_in);
}

namespace Opm {
    struct DummyMaterial {
        struct Params {
            struct Traits {
                using Scalar = double;
            };
        };
    };

    using HystParam = EclHysteresisTwoPhaseLawParams<DummyMaterial>;
}

TEST_FOR_TYPE_NAMED(HystParam, EclHysteresisTwoPhaseLawParams)

namespace Opm {
    using Disc = Opm::FvBaseDiscretization<Opm::Properties::TTag::TestTypeTag>;
    using BVec = typename Disc::BlockVectorWrapper;
}
TEST_FOR_TYPE_NAMED(BVec, BlockVectorWrapper)

BOOST_AUTO_TEST_CASE(SingleWellState)
{
    Opm::ParallelWellInfo<double> dummy;
    using IndexTraits = Opm::BlackOilDefaultFluidSystemIndices;
    using PhaseUsage = Opm::PhaseUsageInfo<IndexTraits>;
    auto data_out = Opm::SingleWellState<double, IndexTraits>::serializationTestObject(dummy);
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(data_out);
    const size_t pos1 = ser.position();
    decltype(data_out) data_in("", dummy, PhaseUsage{}, false, 0.0, {}, 0.0);
    ser.unpack(data_in);
    const size_t pos2 = ser.position();
    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for SingleWellState");
    BOOST_CHECK_MESSAGE(data_out == data_in, "Deserialized SingleWellState differ");
}

BOOST_AUTO_TEST_CASE(WellContainer)
{
    auto data_out = Opm::WellContainer<double>::serializationTestObject(1.0);
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(data_out);
    const size_t pos1 = ser.position();
    decltype(data_out) data_in;
    ser.unpack(data_in);
    const size_t pos2 = ser.position();
    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for WellContainer");
    BOOST_CHECK_MESSAGE(data_out == data_in, "Deserialized WellContainer differ");
}

BOOST_AUTO_TEST_CASE(WellState)
{
    Opm::ParallelWellInfo<double> dummy;
    using IndexTraits = Opm::BlackOilDefaultFluidSystemIndices;
    auto data_out = Opm::WellState<double, IndexTraits>::serializationTestObject(dummy);
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(data_out);
    const size_t pos1 = ser.position();
    decltype(data_out) data_in(dummy);
    ser.unpack(data_in);
    const size_t pos2 = ser.position();
    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for WellState");
    BOOST_CHECK_MESSAGE(data_out == data_in, "Deserialized WellState differ");
}

BOOST_AUTO_TEST_CASE(WGState)
{
    Opm::ParallelWellInfo<double> dummy;
    using IndexTraits = Opm::BlackOilDefaultFluidSystemIndices;
    using PhaseUsage = Opm::PhaseUsageInfo<IndexTraits>;
    auto data_out = Opm::WGState<double, IndexTraits>::serializationTestObject(dummy);
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(data_out);
    const size_t pos1 = ser.position();
    decltype(data_out) data_in(PhaseUsage{});
    data_in.well_state = Opm::WellState<double, IndexTraits>(dummy);
    ser.unpack(data_in);
    const size_t pos2 = ser.position();
    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for WGState");
    BOOST_CHECK_MESSAGE(data_out == data_in, "Deserialized WGState differ");
}

BOOST_AUTO_TEST_CASE(FlowGenericVanguard)
{
    auto in_params = Opm::FlowGenericVanguard::serializationTestParams();
    Opm::FlowGenericVanguard val1(std::move(in_params));
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(val1);
    const size_t pos1 = ser.position();
    Opm::FlowGenericVanguard::SimulationModelParams out_params;
    out_params.setupTime_ = 0.0;
    out_params.actionState_ = std::make_unique<Opm::Action::State>();
    out_params.udqState_ = std::make_unique<Opm::UDQState>();
    out_params.eclSchedule_ = std::make_shared<Opm::Schedule>();
    out_params.summaryState_ = std::make_unique<Opm::SummaryState>();
    Opm::FlowGenericVanguard val2(std::move(out_params));
    ser.unpack(val2);
    const size_t pos2 = ser.position();

    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for FlowGenericVanguard");
    BOOST_CHECK_MESSAGE(val1 == val2, "Deserialized FlowGenericVanguard differ");
}

BOOST_AUTO_TEST_CASE(FlowGenericProblem)
{
    Opm::EclipseState eclState;
    Opm::Schedule schedule;
    Dune::CpGrid grid;
    using GridView = Dune::GridView<Dune::DefaultLeafGridViewTraits<Dune::CpGrid>>;
    auto gridView = grid.leafGridView();
    auto data_out
        = Opm::FlowGenericProblem<GridView, Opm::BlackOilFluidSystem<double, Opm::BlackOilDefaultFluidSystemIndices>>::
            serializationTestObject(eclState, schedule, gridView);
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(data_out);
    const size_t pos1 = ser.position();
    decltype(data_out) data_in(eclState, schedule, gridView);
    ser.unpack(data_in);
    const size_t pos2 = ser.position();
    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for FlowGenericProblem");
    BOOST_CHECK_MESSAGE(data_out == data_in, "Deserialized FlowGenericProblem differ");
}

BOOST_AUTO_TEST_CASE(MixingRateControls)
{
    Opm::Schedule schedule;
    using FS = Opm::BlackOilFluidSystem<double, Opm::BlackOilDefaultFluidSystemIndices>;
    auto data_out = Opm::MixingRateControls<FS>::serializationTestObject(schedule);
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(data_out);
    const size_t pos1 = ser.position();
    decltype(data_out) data_in(schedule);
    ser.unpack(data_in);
    const size_t pos2 = ser.position();
    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for MixingRateControls");
    BOOST_CHECK_MESSAGE(data_out == data_in, "Deserialized MixingRateControls differ");
}

#if HAVE_DUNE_FEM
BOOST_AUTO_TEST_CASE(FlowGenericProblemFem)
{
    Opm::EclipseState eclState;
    Opm::Schedule schedule;
    Dune::CpGrid grid;
    using GridPart = Dune::Fem::AdaptiveLeafGridPart<Dune::CpGrid, Dune::PartitionIteratorType(4), false>;
    using GridView = GridPart::GridViewType;
    auto gridPart = GridPart(grid);
    auto gridView = gridPart.gridView();
    auto data_out
        = Opm::FlowGenericProblem<GridView, Opm::BlackOilFluidSystem<double, Opm::BlackOilDefaultFluidSystemIndices>>::
            serializationTestObject(eclState, schedule, gridView);
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(data_out);
    const size_t pos1 = ser.position();
    decltype(data_out) data_in(eclState, schedule, gridView);
    ser.unpack(data_in);
    const size_t pos2 = ser.position();
    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for EclGenericProblem");
    BOOST_CHECK_MESSAGE(data_out == data_in, "Deserialized EclGenericProblem differ");
}
#endif // HAVE_DUNE_FEM

namespace Opm {
using IndexTraits = Opm::BlackOilDefaultFluidSystemIndices;
using PhaseUsage = Opm::PhaseUsageInfo<IndexTraits>;
class BlackoilWellModelGenericTest : public BlackoilWellModelGeneric<double, IndexTraits>
{
public:
    using BlackoilWellModelGeneric<double, IndexTraits>::closedWellStatus;

    BlackoilWellModelGenericTest(Schedule& schedule,
                                 BlackoilWellModelGasLiftGeneric<double, IndexTraits>& gaslift,
                                 const SummaryState& summaryState,
                                 const EclipseState& eclState,
                                 const PhaseUsage& phase_usage,
                                 const Parallel::Communication& comm,
                                 bool deserialize)
        : BlackoilWellModelGeneric<double, IndexTraits>(schedule, gaslift, network_, summaryState,
                                           eclState, phase_usage, comm, iter_ctx_)
        , network_(*this)
    {
        if (deserialize) {
            active_wgstate_.well_state = WellState<double, IndexTraits>(dummy);
            last_valid_wgstate_.well_state = WellState<double, IndexTraits>(dummy);
            nupcol_wgstate_.well_state = WellState<double, IndexTraits>(dummy);
        }
    }

    using BlackoilWellModelGeneric<double, IndexTraits>::closeWellForRetry;
    using BlackoilWellModelGeneric<double, IndexTraits>::honorOpenRequest;

    void setRollbackEnabled(bool value) { enable_state_rollback_ = value; }

    void setActionKeepWellState(bool value) { action_keep_well_state_ = value; }

    // Well states for the wells of a report step, initialised as at the start
    // of that step, with 100 bar in every cell.
    void initWellState(const int reportStep)
    {
        wells_ecl_ = schedule_.getWells(reportStep);
        const auto& grid = eclState_.getInputGrid();

        test_pinfos_.clear();
        test_pinfos_.reserve(wells_ecl_.size());
        std::vector<std::reference_wrapper<ParallelWellInfo<double>>> pinfos;
        std::vector<std::vector<PerforationData<double>>> perfs;
        for (const auto& well : wells_ecl_) {
            auto& pinfo = test_pinfos_.emplace_back(well.name());
            pinfo.communicateFirstPerforation(true);
            pinfos.push_back(std::ref(pinfo));
            auto& wellPerfs = perfs.emplace_back();
            for (const auto& conn : well.getConnections()) {
                PerforationData<double> pd;
                pd.cell_index = grid.activeIndex(conn.getI(), conn.getJ(), conn.getK());
                pd.connection_transmissibility_factor = conn.CF();
                wellPerfs.push_back(pd);
            }
        }

        const auto numCells = grid.getNumActive();
        auto& ws = active_wgstate_.well_state;
        ws = WellState<double, IndexTraits>(phase_usage_info_);
        ws.init(std::vector<double>(numCells, 100.0*unit::barsa),
                std::vector<double>(numCells, 300.0),
                schedule_, wells_ecl_, pinfos, reportStep, nullptr,
                perfs, summaryState_, false);
    }

    void setSerializationTestData()
    {
        initial_step_ =  true;
        report_step_starts_ = true;
        last_run_wellpi_ = 1;
        local_shut_wells_ = {2, 3};
        closed_this_step_ = {"test1", "test2"};
        guideRate_.setSerializationTestData();
        genNetwork_.setNodePressures({{"test3", 4.0}});
        active_wgstate_ = WGState<double, IndexTraits>::serializationTestObject(dummy);
        last_valid_wgstate_ = WGState<double, IndexTraits>::serializationTestObject(dummy);
        nupcol_wgstate_ = WGState<double, IndexTraits>::serializationTestObject(dummy);
        switched_prod_groups_ = {{"test4", {Group::ProductionCMode::NONE, Group::ProductionCMode::ORAT}}};
        const auto controls = {Group::InjectionCMode::NONE, Group::InjectionCMode::RATE, Group::InjectionCMode::RATE };
        switched_inj_groups_ = {{"test4", {controls, {}, controls} }};
        closed_offending_wells_ = {{"test4", {"test5", "test6"}}};
        well_performance_event_tracker_ = WellPerformanceEventTracker::serializationTestObject();
    }

    void calcResvCoeff(const int, const int, const std::vector<double>&, std::vector<double>&) const override
    {}

    void calcInjResvCoeff(const int, const int, std::vector<double>&) const override
    {}

    void computePotentials(const std::size_t,
                           const WellState<double, IndexTraits>&,
                           std::string&,
                           ExceptionType::ExcEnum&) override
    {}

    void createWellContainer(const int) override
    {}

    void initWellContainer(const int) override
    {}

    void calculateProductivityIndexValuesShutWells(const int,
                                                   DeferredLogger&) override
    {}

    void calculateProductivityIndexValues(DeferredLogger&) override
    {}


    int compressedIndexForInterior(int) const override
    {
        return 0;
    }

private:
    BlackoilWellModelNetworkGeneric<double, IndexTraits> network_;
    NewtonIterationContext iter_ctx_;
    ParallelWellInfo<double> dummy;
    std::vector<ParallelWellInfo<double>> test_pinfos_;
};

class BlackoilWellModelGasLiftGenericTest : public BlackoilWellModelGasLiftGeneric<double, IndexTraits>
{
public:
    BlackoilWellModelGasLiftGenericTest()
        : BlackoilWellModelGasLiftGeneric<double, IndexTraits>(false)
    {
        this->last_glift_opt_time_ = 1234.5;
    }
};

}

BOOST_AUTO_TEST_CASE(BlackoilWellModelGeneric)
{
    Opm::Schedule schedule{};
    Opm::SummaryState summaryState{};
    Opm::EclipseState eclState{};
    Opm::PhaseUsage phase_usage{};
    Opm::Parallel::Communication comm{};
    Opm::BlackoilWellModelGasLiftGenericTest gaslift;
    Opm::BlackoilWellModelGenericTest data_out(schedule, gaslift, summaryState,
                                               eclState, phase_usage, comm, false);
    data_out.setSerializationTestData();
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(data_out);
    const size_t pos1 = ser.position();
    Opm::BlackoilWellModelGenericTest data_in(schedule, gaslift, summaryState,
                                              eclState, phase_usage, comm, true);
    ser.unpack(data_in);
    const size_t pos2 = ser.position();
    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for BlackoilWellModelGeneric");
    BOOST_CHECK_MESSAGE(data_out == data_in, "Deserialized BlackoilWellModelGeneric differ");
}

BOOST_AUTO_TEST_CASE(ClosedWellStatusAtSetup)
{
    // Reuse the well-model fixture to check the status applied when time-step
    // setup materializes a closure recorded in WellTestState.
    const auto deck = Opm::Parser{}.parseString(R"(
RUNSPEC
DIMENS
 1 1 2 /
OIL
GRID
DX
 2*100 /
DY
 2*100 /
DZ
 2*10 /
BOX
 1 1 1 1 1 1 /
TOPS
 1*1000 /
ENDBOX
PORO
 2*0.3 /
PERMX
 2*100 /
PERMY
 2*100 /
PERMZ
 2*10 /
SCHEDULE
WELSPECS
 'W1' 'G1' 1 1 1* 'OIL' 2* 'STOP' 'YES' /
/
COMPDAT
 'W1' 1 1 1 2 'OPEN' 1* 1.0 0.2 /
/
)");
    Opm::EclipseState es{deck};
    Opm::Schedule schedule{deck, es, std::make_shared<Opm::Python>()};
    Opm::SummaryState summary;
    Opm::PhaseUsage phaseUsage;
    Opm::Parallel::Communication comm;
    Opm::BlackoilWellModelGasLiftGenericTest gaslift;
    Opm::BlackoilWellModelGenericTest model{schedule, gaslift, summary, es, phaseUsage, comm, false};
    auto well = schedule.getWell("W1", 0);
    auto& state = model.wellTestState();
    state.close_well("W1", Opm::WellTestConfig::Reason::ECONOMIC, 1.0);

    BOOST_CHECK(model.closedWellStatus(well) == Opm::WellStatus::STOP);
    state.close_completion("W1", 1, 1.0);
    BOOST_CHECK(model.closedWellStatus(well) == Opm::WellStatus::STOP);
    state.close_completion("W1", 2, 1.0);
    BOOST_CHECK(model.closedWellStatus(well) == Opm::WellStatus::SHUT);

    state.open_completions("W1");
    well.updateCrossFlow(false);
    BOOST_CHECK(model.closedWellStatus(well) == Opm::WellStatus::SHUT);
}

BOOST_AUTO_TEST_CASE(ActionKeepWellState)
{
    // Report step 1 holds what an action would change: P1 gets a new oil rate
    // limit, P2 is shut, P3 becomes an injector and the shut P4 is opened.
    const auto deck = Opm::Parser{}.parseString(R"(
RUNSPEC
DIMENS
 4 1 1 /
OIL
WATER
START
 1 JAN 2020 /
GRID
DX
 4*100 /
DY
 4*100 /
DZ
 4*10 /
TOPS
 4*1000 /
PORO
 4*0.3 /
PERMX
 4*100 /
PERMY
 4*100 /
PERMZ
 4*10 /
SCHEDULE
WELSPECS
 'P1' 'G1' 1 1 1* 'OIL' /
 'P2' 'G1' 2 1 1* 'OIL' /
 'P3' 'G1' 3 1 1* 'OIL' /
 'P4' 'G1' 4 1 1* 'OIL' /
/
COMPDAT
 'P1' 1 1 1 1 'OPEN' 1* 1.0 0.2 /
 'P2' 2 1 1 1 'OPEN' 1* 1.0 0.2 /
 'P3' 3 1 1 1 'OPEN' 1* 1.0 0.2 /
 'P4' 4 1 1 1 'OPEN' 1* 1.0 0.2 /
/
WCONPROD
 'P1' 'OPEN' 'ORAT' 1000 4* 50 /
 'P2' 'OPEN' 'ORAT' 1000 4* 50 /
 'P3' 'OPEN' 'ORAT' 1000 4* 50 /
 'P4' 'SHUT' 'ORAT' 1000 4* 50 /
/
TSTEP
 1 /
WCONPROD
 'P1' 'OPEN' 'ORAT' 500 4* 50 /
/
WELOPEN
 'P2' 'SHUT' /
 'P4' 'OPEN' /
/
WCONINJE
 'P3' 'WATER' 'OPEN' 'RATE' 800 1* 400 /
/
TSTEP
 1 /
)");
    Opm::EclipseState es{deck};
    Opm::Schedule schedule{deck, es, std::make_shared<Opm::Python>()};
    Opm::SummaryState summary;
    Opm::PhaseUsage phaseUsage;
    phaseUsage.initFromState(es);
    Opm::Parallel::Communication comm;
    Opm::BlackoilWellModelGasLiftGenericTest gaslift;

    const auto rates = std::vector<double>{-1.0e-3, -2.0e-3};
    const double bhp = 150.0*Opm::unit::barsa;
    const double thp = 30.0*Opm::unit::barsa;

    struct Result
    {
        std::vector<double> rates;
        double bhp;
        double thp;
        Opm::WellStatus status;
        bool producer;
    };

    // The well states after the update of report step 1, starting from the
    // same rates and pressures for every well.
    auto update = [&](const bool keep)
    {
        Opm::BlackoilWellModelGenericTest model{schedule, gaslift, summary, es, phaseUsage, comm, false};
        model.setActionKeepWellState(keep);
        model.initWellState(0);
        for (std::size_t w = 0; w < model.wellState().size(); ++w) {
            auto& ws = model.wellState().well(w);
            ws.surface_rates = rates;
            ws.bhp = bhp;
            ws.thp = thp;
        }

        Opm::SimulatorUpdate simUpdate;
        simUpdate.affected_wells = {"P1", "P2", "P3", "P4"};
        model.updateEclWells(1, simUpdate, summary);

        const auto& p1 = model.eclWells().front();
        BOOST_CHECK_EQUAL(p1.name(), "P1");
        BOOST_CHECK_CLOSE(p1.productionControls(summary).oil_rate,
                          500.0*Opm::unit::cubic(Opm::unit::meter)/Opm::unit::day, 1.0e-10);

        auto result = std::map<std::string, Result>{};
        for (const auto& name : {"P1", "P2", "P3", "P4"}) {
            const auto& ws = model.wellState().well(name);
            result.emplace(name, Result{ws.surface_rates, ws.bhp, ws.thp, ws.status, ws.producer});
        }
        return result;
    };

    const auto kept = update(true);
    const auto reset = update(false);

    // An open producer that stays open keeps its rates, bhp and thp with the
    // option, and restarts from its new target without it.
    BOOST_CHECK(kept.at("P1").rates == rates);
    BOOST_CHECK_EQUAL(kept.at("P1").bhp, bhp);
    BOOST_CHECK_EQUAL(kept.at("P1").thp, thp);
    const auto oil = phaseUsage.canonicalToActivePhaseIdx(Opm::IndexTraits::oilPhaseIdx);
    BOOST_CHECK_CLOSE(reset.at("P1").rates[oil],
                      -500.0*Opm::unit::cubic(Opm::unit::meter)/Opm::unit::day, 1.0e-10);
    BOOST_CHECK(reset.at("P1").bhp != bhp);

    BOOST_CHECK(kept.at("P2").status == Opm::WellStatus::SHUT);
    BOOST_CHECK(!kept.at("P3").producer);
    BOOST_CHECK(kept.at("P4").status == Opm::WellStatus::OPEN);

    // A change of status or of well type is applied as without the option.
    for (const auto& name : {"P2", "P3", "P4"}) {
        BOOST_TEST_CONTEXT("Well " << name) {
            BOOST_CHECK(kept.at(name).rates == reset.at(name).rates);
            BOOST_CHECK_EQUAL(kept.at(name).bhp, reset.at(name).bhp);
            BOOST_CHECK_EQUAL(kept.at(name).thp, reset.at(name).thp);
            BOOST_CHECK(kept.at(name).status == reset.at(name).status);
            BOOST_CHECK_EQUAL(kept.at(name).producer, reset.at(name).producer);
        }
    }
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
class GenericTracerModelTest : public Opm::GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>
{
    using Base = Opm::GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>;
public:
    GenericTracerModelTest(const GridView& gridView,
                              const Opm::EclipseState& eclState,
                              const Dune::CartesianIndexMapper<Grid>& cartMapper,
                              const DofMapper& dofMapper,
                              const std::function<std::array<double,Grid::dimensionworld>(int)> centroids) :
        Base(gridView, eclState, cartMapper, dofMapper, centroids)
    {}

    static GenericTracerModelTest
    serializationTestObject(const GridView& gridView,
                            const Opm::EclipseState& eclState,
                            const Dune::CartesianIndexMapper<Grid>& cartMapper,
                            const DofMapper& dofMapper,
                            const std::function<std::array<double,Grid::dimensionworld>(int)> centroids)
    {
        GenericTracerModelTest result(gridView, eclState, cartMapper, dofMapper, centroids);
        result.tracerConcentration_ = {{{1.0, 2.0}}, {{3.0, 4.0}}, {{5.0, 6.0}}};
        result.wellTracerRate_.emplace(1, std::vector{Opm::WellTracerRate<double>{"foo", 4.0}});

        return result;
    }

    bool operator==(const GenericTracerModelTest& rhs) const
    {
        if (this->tracerConcentration_.size() != rhs.tracerConcentration_.size()) {
            return false;
        }
        for (size_t i = 0; i < this->tracerConcentration_.size(); ++i) {
            if (!std::ranges::equal(this->tracerConcentration_[i], rhs.tracerConcentration_[i])) {
                return false;
            }
        }
        return this->wellTracerRate_ == rhs.wellTracerRate_;
    }
};

BOOST_AUTO_TEST_CASE(FlowGenericTracerModel)
{
    Dune::CpGrid grid;
    Opm::EclipseState eclState;
    Dune::CartesianIndexMapper<Dune::CpGrid> mapper(grid);
    auto centroids = [](int) { return std::array<double,Dune::CpGrid::dimensionworld>{}; };
    using GridView = Dune::GridView<Dune::DefaultLeafGridViewTraits<Dune::CpGrid>>;
    auto gridView = grid.leafGridView();
    Dune::MultipleCodimMultipleGeomTypeMapper<GridView> dofMapper(gridView, Dune::mcmgElementLayout());
    auto data_out = GenericTracerModelTest<Dune::CpGrid,
                                           GridView,
                                           Dune::MultipleCodimMultipleGeomTypeMapper<GridView>,
                                           Opm::EcfvStencil<double, GridView, false, false>,
                                           Opm::BlackOilFluidSystem<double, Opm::BlackOilDefaultFluidSystemIndices>,
                                           double>
        ::serializationTestObject(gridView, eclState, mapper, dofMapper, centroids);
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(data_out);
    const size_t pos1 = ser.position();
    decltype(data_out) data_in(gridView, eclState, mapper, dofMapper, centroids);
    ser.unpack(data_in);
    const size_t pos2 = ser.position();
    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for EclGenericTracerModel");
    BOOST_CHECK_MESSAGE(data_out == data_in, "Deserialized EclGenericTracerModel differ");
}

#if HAVE_DUNE_FEM
BOOST_AUTO_TEST_CASE(FlowGenericTracerModelFem)
{
    Dune::CpGrid grid;
    Opm::EclipseState eclState;
    Dune::CartesianIndexMapper<Dune::CpGrid> mapper(grid);
    auto centroids = [](int) { return std::array<double,Dune::CpGrid::dimensionworld>{}; };
    using GridPart = Dune::Fem::AdaptiveLeafGridPart<Dune::CpGrid, Dune::PartitionIteratorType(4), false>;
    using GridView = GridPart::GridViewType;
    auto gridPart = GridPart(grid);
    auto gridView = gridPart.gridView();
    Dune::MultipleCodimMultipleGeomTypeMapper<GridView> dofMapper(gridView, Dune::mcmgElementLayout());
    auto data_out = GenericTracerModelTest<Dune::CpGrid,
                                           GridView,
                                           Dune::MultipleCodimMultipleGeomTypeMapper<GridView>,
                                           Opm::EcfvStencil<double, GridView, false, false>,
                                           Opm::BlackOilFluidSystem<double, Opm::BlackOilDefaultFluidSystemIndices>,
                                           double>
        ::serializationTestObject(gridView, eclState, mapper, dofMapper, centroids);
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(data_out);
    const size_t pos1 = ser.position();
    decltype(data_out) data_in(gridView, eclState, mapper, dofMapper, centroids);
    ser.unpack(data_in);
    const size_t pos2 = ser.position();
    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for EclGenericTracerModel");
    BOOST_CHECK_MESSAGE(data_out == data_in, "Deserialized EclGenericTracerModel differ");
}
#endif // HAVE_DUNE_FEM

BOOST_AUTO_TEST_CASE(RestoredClosureIsNotARetryClosure)
{
    Opm::Schedule schedule{};
    Opm::SummaryState summary;
    Opm::EclipseState es;
    Opm::PhaseUsage phaseUsage;
    Opm::Parallel::Communication comm;
    Opm::BlackoilWellModelGasLiftGenericTest gaslift;
    Opm::BlackoilWellModelGenericTest model{schedule, gaslift, summary, es, phaseUsage, comm, false};

    // Restart reconstruction and a failed-attempt closure can have identical
    // timestamps and reasons. Only the latter must block a schedule OPEN.
    constexpr double restart_time = 2 * 86400.0;
    model.wellTestState().close_well("RESTORED", Opm::WellTestConfig::Reason::PHYSICAL,
                                    restart_time);
    model.closeWellForRetry("FAILING", restart_time);
    BOOST_CHECK_EQUAL(model.wellTestState().lastTestTime("RESTORED"), restart_time);
    BOOST_CHECK_EQUAL(model.wellTestState().lastTestTime("FAILING"), restart_time);
    BOOST_CHECK(!model.wasClosedForRetry("RESTORED"));
    BOOST_CHECK(model.wasClosedForRetry("FAILING"));
    BOOST_CHECK(!model.wasDynamicallyShutThisTimeStep("FAILING"));

    // Further failed attempts must not discard the retry guard. Closure state
    // is restored separately by the normal well-state recovery path.
    model.setRollbackEnabled(true);
    model.advanceTimeLevel();
    model.closeWellForRetry("ANOTHER_FAILING", restart_time);
    model.updateFailed();
    BOOST_CHECK(model.wasClosedForRetry("FAILING"));
    BOOST_CHECK(model.wasClosedForRetry("ANOTHER_FAILING"));
    BOOST_CHECK(!model.wasClosedForRetry("RESTORED"));

    // Precondition: both wells are still closed before the OPEN request.
    BOOST_CHECK(model.wellTestState().well_is_closed("RESTORED"));
    BOOST_CHECK(model.wellTestState().well_is_closed("FAILING"));

    // OPEN must reopen the restored well while the retry-closed well stays shut.
    Opm::Events restored_events;
    restored_events.addEvent(Opm::ScheduleEvents::REQUEST_OPEN_WELL);
    model.honorOpenRequest("RESTORED", restored_events, restart_time);

    Opm::Events failing_events;
    failing_events.addEvent(Opm::ScheduleEvents::REQUEST_OPEN_WELL);
    model.honorOpenRequest("FAILING", failing_events, restart_time);

    BOOST_CHECK(!model.wellTestState().well_is_closed("RESTORED"));
    BOOST_CHECK(model.wellTestState().well_is_closed("FAILING"));
    // Both requests are consumed.
    BOOST_CHECK(!restored_events.hasEvent(Opm::ScheduleEvents::REQUEST_OPEN_WELL));
    BOOST_CHECK(!failing_events.hasEvent(Opm::ScheduleEvents::REQUEST_OPEN_WELL));
}


namespace Opm {

class TBatchExport : public TracerModel<Properties::TTag::TestTypeTag> {
public:
    using TBatch = TracerBatch<double>;
};

}

TEST_FOR_TYPE_NAMED(TBatchExport::TBatch, TracerBatch)

namespace {

struct AquiferFixture {
    AquiferFixture() {
        using namespace Opm;
        using TT = Properties::TTag::TestRestartTypeTag;
        const char* argv[] = {
            "test_RestartSerialization",
            "--ecl-deck-file-name=GLIFT1.DATA"
        };
        // Since this parameter is registered in opm/models/nonlinear/newtonmethodparams.cpp but not accessed here
        Parameters::Register<Parameters::NewtonMaxIterations>("The maximum number of Newton iterations per time step");
        Opm::ThreadManager::registerParameters();
        AdaptiveTimeStepping<TT>::registerParameters();
        Opm::BlackoilModelParameters<double>::registerParameters();
        Parameters::Register<Parameters::EnableTerminalOutput>("Do *NOT* use!");
        setupParameters_<TT>(2, argv, /*registerParams=*/true, false, true, 0);
        Opm::FlowGenericVanguard::setCommunication(std::make_unique<Opm::Parallel::Communication>());
    }
};

}

BOOST_GLOBAL_FIXTURE(AquiferFixture);

#define TEST_FOR_AQUIFER(TYPE) \
BOOST_AUTO_TEST_CASE(TYPE) \
{ \
    using TT = Opm::Properties::TTag::TestRestartTypeTag; \
    Opm::FlowGenericVanguard::readDeck("GLIFT1.DATA", /*ignoredKeywords=*/""); \
    using Simulator = Opm::GetPropType<TT, Opm::Properties::Simulator>; \
    Simulator sim; \
    auto data_out = Opm::TYPE<TT>::serializationTestObject(sim); \
    Opm::Serialization::MemPacker packer; \
    Opm::Serializer ser(packer); \
    ser.pack(data_out); \
    const size_t pos1 = ser.position(); \
    decltype(data_out) data_in({}, sim, {}); \
    ser.unpack(data_in); \
    const size_t pos2 = ser.position(); \
    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for " #TYPE); \
    BOOST_CHECK_MESSAGE(data_out == data_in, "Deserialized " #TYPE " differ"); \
}

TEST_FOR_AQUIFER(AquiferCarterTracy)
TEST_FOR_AQUIFER(AquiferFetkovich)

BOOST_AUTO_TEST_CASE(AquiferNumerical)
{
    using TT = Opm::Properties::TTag::TestRestartTypeTag;
    Opm::FlowGenericVanguard::readDeck("GLIFT1.DATA", /*ignoredKeywords=*/"");
    using Simulator = Opm::GetPropType<TT, Opm::Properties::Simulator>;
    Simulator sim;
    auto data_out = Opm::AquiferNumerical<TT>::serializationTestObject(sim);
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(data_out);
    const size_t pos1 = ser.position();
    decltype(data_out) data_in({}, sim);
    ser.unpack(data_in);
    const size_t pos2 = ser.position();
    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for AquiferNumerical");
    BOOST_CHECK_MESSAGE(data_out == data_in, "Deserialized AquiferNumerical differ");
}

BOOST_AUTO_TEST_CASE(AquiferConstantFlux)
{
    using TT = Opm::Properties::TTag::TestRestartTypeTag;
    Opm::FlowGenericVanguard::readDeck("GLIFT1.DATA", /*ignoredKeywords=*/"");
    using Simulator = Opm::GetPropType<TT, Opm::Properties::Simulator>;
    Simulator sim;
    auto data_out = Opm::AquiferConstantFlux<TT>::serializationTestObject(sim);
    Opm::Serialization::MemPacker packer;
    Opm::Serializer ser(packer);
    ser.pack(data_out);
    const size_t pos1 = ser.position();
    decltype(data_out) data_in({}, sim, {});
    ser.unpack(data_in);
    const size_t pos2 = ser.position();
    BOOST_CHECK_MESSAGE(pos1 == pos2, "Packed size differ from unpack size for AquiferConstantFlux");
    BOOST_CHECK_MESSAGE(data_out == data_in, "Deserialized AquiferConstantFlux differ");
}

bool init_unit_test_func()
{
    return true;
}

int main(int argc, char** argv)
{
    // MPI setup.
    int argcDummy = 1;
    const char *tmp[] = {"test_RestartSerialization", nullptr};
    char **argvDummy = const_cast<char**>(tmp);
#if HAVE_DUNE_FEM
    Dune::Fem::MPIManager::initialize(argcDummy, argvDummy);
#else
    Dune::MPIHelper::instance(argcDummy, argvDummy);
#endif

    return boost::unit_test::unit_test_main(&init_unit_test_func, argc, argv);
}
