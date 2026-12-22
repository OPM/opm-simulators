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
#include "config.h"

#define BOOST_TEST_MODULE ResCoup_ChopStep
#include <opm/models/utils/propertysystem.hh>
#include <opm/models/utils/parametersystem.hpp>
#include <opm/models/utils/start.hh>

#include <opm/input/eclipse/EclipseState/SummaryConfig/SummaryConfig.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/ResCoup/ReservoirCouplingInfo.hpp>
#include <opm/input/eclipse/Schedule/ResCoup/MasterGroup.hpp>
#include <opm/input/eclipse/Schedule/ResCoup/Slaves.hpp>
#include <opm/simulators/flow/DisabledTracerModel.hpp>
#include <opm/simulators/flow/FlowGenericVanguard.hpp>
#include <opm/simulators/flow/Main.hpp>
#include <opm/simulators/flow/TTagFlowProblemTPFA.hpp>
#include <opm/simulators/flow/rescoup/ReservoirCoupling.hpp>
#include <opm/simulators/flow/rescoup/ReservoirCouplingMaster.hpp>
#include <opm/simulators/flow/rescoup/ReservoirCouplingSlave.hpp>
#include <opm/simulators/utils/DeferredLogger.hpp>
#include <opm/simulators/flow/NonlinearSystemBlackOilReservoir.hpp>
#include <opm/simulators/flow/FlowProblemBlackoil.hpp>

#if HAVE_DUNE_FEM
#include <dune/fem/misc/mpimanager.hh>
#else
#include <dune/common/parallel/mpihelper.hh>
#endif

#include <boost/test/unit_test.hpp>
#include <boost/version.hpp>
#if BOOST_VERSION / 100000 == 1 && BOOST_VERSION / 100 % 1000 < 71
#include <boost/test/floating_point_comparison.hpp>
#else
#include <boost/test/tools/floating_point_comparison.hpp>
#endif

#include <ctime>
#include <tuple>

namespace Opm::Properties::TTag {

struct TestTypeTag
{ using InheritsFrom = std::tuple<FlowProblemTPFA>; };

}

namespace Opm::Properties {

// Disable convective mixing
template<class TypeTag>
struct EnableConvectiveMixing<TypeTag, TTag::TestTypeTag>
{ static constexpr bool value = false; };

// Disable diffusion
template<class TypeTag>
struct EnableDiffusion<TypeTag, TTag::TestTypeTag>
{ static constexpr bool value = false; };

// The tracer model needs the TpfaLinearizer
template<class TypeTag>
struct TracerModel<TypeTag, TTag::TestTypeTag>
{ using type = DisabledTracerModel<TypeTag>; };

}

namespace Opm {

class MainTestWrapper : public Main
{
public:
    using TypeTag = Properties::TTag::TestTypeTag;
    using FlowMainPtr = std::unique_ptr<FlowMain<TypeTag>>;
    using Simulator = GetPropType<TypeTag, Properties::Simulator>;

    MainTestWrapper(int argc, char** argv) :
    // NOTE: passing ownMPI=false to prevent each test from initializing MPI (which is illegal)
          Main{argc, argv, /*ownMPI=*/false}
        , exit_code_{EXIT_SUCCESS}
        , flow_main_{nullptr}
        , simulator_{nullptr}
    {
        this->exit_code_ = EXIT_SUCCESS;
        if (initialize_<Properties::TTag::FlowEarlyBird>(this->exit_code_, /*keep_keywords=*/false)) {
            this->setupVanguard();
            this->flow_main_ = std::make_unique<FlowMain<TypeTag>>(
                this->argc_, this->argv_, this->outputCout_, this->outputFiles_
            );
            this->exit_code_ = this->flow_main_->executeInitStep();
            if (this->exit_code_ == EXIT_SUCCESS) {
                this->simulator_ = this->flow_main_->getSimulatorPtr();
            }
        }
    }
    Simulator* getSimulator() { return simulator_; }

private:
    int exit_code_;
    FlowMainPtr flow_main_;
    Simulator *simulator_;
};

} // namespace Opm

namespace {
class OpmSimulatorTestCase
{
public:
    using MainTestWrapper = Opm::MainTestWrapper;
    using Simulator = Opm::MainTestWrapper::Simulator;

    OpmSimulatorTestCase(
        const std::string& prog_name,
        const std::string& deck_filename,
        const std::vector<std::string>& args
    )
    {
        this->save_argv_.push_back(prog_name);
        this->save_argv_.insert(save_argv_.end(), args.begin(), args.end());
        this->save_argv_.push_back(deck_filename);
        this->argv_.reserve(this->save_argv_.size() + 1);  // +1 for nullptr
        for (const auto& arg : this->save_argv_) {
            this->argv_.push_back(const_cast<char*>(arg.c_str()));
        }
        // Make sure the last element is nullptr, this is required by MPI_Init()
        this->argv_.push_back(nullptr);
        char **argv = this->argv_.data();
        int argc = static_cast<int>(this->argv_.size()) - 1;
        this->main_ = std::make_unique<MainTestWrapper>(argc, argv);
    }

    MainTestWrapper& getMain()
    {
        return *main_;
    }

    Simulator* getSimulatorPtr()
    {
        return main_->getSimulator();
    }

    private:
        std::unique_ptr<MainTestWrapper> main_;
        std::vector<std::string> save_argv_;
        std::vector<char *> argv_;
};

struct SimulatorFixture
{
    using Simulator = Opm::MainTestWrapper::Simulator;
    SimulatorFixture() :
        simulator_wrapper_{
            /*prog_name=*/"flow_test_chopstep",
            /*deck_filename=*/"RC-01_MAST_PRED.DATA",
            /*args=*/{}
        },
        simulator_{simulator_wrapper_.getSimulatorPtr()},
        schedule_{simulator_->vanguard().schedule()},
        rc_master_{Opm::FlowGenericVanguard::comm(), schedule_, 0, nullptr},
        start_date_{static_cast<double>(Opm::TimeService::to_time_t(schedule_.getStartTime()))}
    {
        rc_master_.addSlaveName("RES-1");
        rc_master_.addSlaveName("RES-2");
        rc_master_.initTimeStepping();
        rc_master_.initStartOfReportStep(0);
        rc_master_.resizeSlaveActivationDates(2);
        rc_master_.resizeNextReportDates(2);
        rc_master_.resizeSlaveStartDates(2);
        rc_master_.setSlaveStartDate(0, Opm::TimeService::to_time_t(schedule_.getStartTime()));
        rc_master_.setSlaveStartDate(1, Opm::TimeService::to_time_t(schedule_.getStartTime()));
    }

    void checkEq(double a, double b) const { BOOST_CHECK_CLOSE(a, b, 1e-16); }
    const Opm::ReservoirCouplingMaster<double>& getRcMaster() const { return rc_master_; }
    double getStartDate() const { return start_date_; }
    double runChopSubStep(double report_time_step_size) const {
        return rc_master_.maybeChopSubStep(report_time_step_size, /*elapsed_time=*/0.0);
    }

    double runChopSubStep(double suggested_time_step, double elapsed_time) const {
        return rc_master_.maybeChopSubStep(suggested_time_step, elapsed_time);
    }

    void setSlaveStartDate(int slave_number, double start_date)
    {
        rc_master_.setSlaveStartDate(slave_number, static_cast<std::time_t>(start_date));
    }

    void updateSlaveData(int slave_number, double activation_date, double report_time_step_size)
    {
        rc_master_.setSlaveActivationDate(slave_number, activation_date);
        rc_master_.setSlaveNextReportTimeOffset(slave_number, report_time_step_size);
    }

private:
    OpmSimulatorTestCase simulator_wrapper_;
    Simulator *simulator_;
    Opm::Schedule& schedule_;
    Opm::ReservoirCouplingMaster<double> rc_master_;
    double start_date_;
};

struct GlobalTestFixture
{
    // NOTE: We can only call MPI_Init() and MPI_Finalize() once per process, so we prevent
    // Opm::Main() from initializing MPI by setting ownMPI=false in the constructor, and instead do
    // the initialization once for the whole test case process here.
    GlobalTestFixture()
    {
        int argc = boost::unit_test::framework::master_test_suite().argc;
        char** argv = boost::unit_test::framework::master_test_suite().argv;
    #if HAVE_DUNE_FEM
        Dune::Fem::MPIManager::initialize(argc, argv);
    #else
        Dune::MPIHelper::instance(argc, argv);
#endif
        Opm::FlowGenericVanguard::setCommunication(std::make_unique<Opm::Parallel::Communication>());
    }
};

} // Anonymous namespace


BOOST_GLOBAL_FIXTURE(GlobalTestFixture);

BOOST_FIXTURE_TEST_SUITE(ResCoupTestSuite, SimulatorFixture)

BOOST_AUTO_TEST_CASE(NoChop)
{
    auto master_start_date = getStartDate();
    BOOST_CHECK_EQUAL(master_start_date, 1538352000);  // 1538352000 = 2018-10-01 00:00:00
    auto master_activation_date = master_start_date;
    double master_suggested_time_step = 60*60*24;  // 1 day
    auto tol = Opm::ReservoirCoupling::Seconds::reltol / 2;

    {
        // Check that the time step is not chopped when slave processes have identical activation dates
        auto activation_date = master_activation_date;
        auto report_time_step_size = master_suggested_time_step;
        updateSlaveData(/*slave_number=*/0, activation_date, report_time_step_size);
        updateSlaveData(/*slave_number=*/1, activation_date, report_time_step_size);
        auto new_suggested_time_step = runChopSubStep(master_suggested_time_step);
        checkEq(new_suggested_time_step, master_suggested_time_step);
    }

    {
        // Check that the time step is not chopped when slave processes start at the same time as
        // the master but their report steps end after the master process
        auto activation_date = master_activation_date;
        auto report_time_step_size = master_suggested_time_step;
        updateSlaveData(/*slave_number=*/0, activation_date, report_time_step_size+1);
        updateSlaveData(/*slave_number=*/1, activation_date, report_time_step_size+2);
        auto new_suggested_time_step = runChopSubStep(master_suggested_time_step);
        checkEq(new_suggested_time_step, master_suggested_time_step);
    }

    {
        // Check that the time step is not chopped when slave processes start at the same time as
        // the master but their report steps end before the master process but within the tolerance
        auto activation_date = master_activation_date;
        auto report_time_step_size = master_suggested_time_step;
        updateSlaveData(/*slave_number=*/0, activation_date, report_time_step_size-tol);
        updateSlaveData(/*slave_number=*/1, activation_date, report_time_step_size+2);
        auto new_suggested_time_step = runChopSubStep(master_suggested_time_step);
        checkEq(new_suggested_time_step, master_suggested_time_step);
    }

    {
        // Check that the time step is not chopped when slave processes start before
        // the master but their report steps end after the master process
        auto activation_date1 = master_activation_date-1;
        auto activation_date2 = master_activation_date-2;
        auto report_time_step_size = master_suggested_time_step;
        updateSlaveData(/*slave_number=*/0, activation_date1, report_time_step_size+1+tol);
        updateSlaveData(/*slave_number=*/1, activation_date2, report_time_step_size+2+tol);
        auto new_suggested_time_step = runChopSubStep(master_suggested_time_step);
        checkEq(new_suggested_time_step, master_suggested_time_step);
    }

    {
        // Check that the time step is not chopped when slave processes starts after the master's
        // report step has ended
        auto activation_date1 = master_activation_date+master_suggested_time_step+1;
        auto activation_date2 = master_activation_date+master_suggested_time_step+tol;
        auto report_time_step_size = master_suggested_time_step;
        updateSlaveData(/*slave_number=*/0, activation_date1, report_time_step_size);
        updateSlaveData(/*slave_number=*/1, activation_date2, report_time_step_size);
        auto new_suggested_time_step = runChopSubStep(master_suggested_time_step);
        checkEq(new_suggested_time_step, master_suggested_time_step);
    }
}

BOOST_AUTO_TEST_CASE(Chop)
{
    auto master_start_date = getStartDate();
    BOOST_CHECK_EQUAL(master_start_date, 1538352000);  // 1538352000 = 2018-10-01 00:00:00
    auto master_activation_date = master_start_date;
    double master_suggested_time_step = 60*60*24;  // 1 day

    {
        // Check that the time step is chopped when slave processes start in the middle of the master's
        // report step
        auto activation_date = master_activation_date + master_suggested_time_step/2;
        auto report_time_step_size = master_suggested_time_step;
        updateSlaveData(/*slave_number=*/0, activation_date, report_time_step_size);
        updateSlaveData(/*slave_number=*/1, activation_date, report_time_step_size);
        auto new_suggested_time_step = runChopSubStep(master_suggested_time_step);
        checkEq(new_suggested_time_step, master_suggested_time_step/2);
    }
    {
        // Check that the time step is chopped when slave processes start at the beginning of the master's
        // report step, but ends within but just outside the tolerance of the master's report step
        // NOTE: microseconds are approximately the smallest time units that can be represented accurately
        // for epoch values in this century (2000-2100), so first check this
        double tol = 1e-8;  // This is then too small, and should not cause the time step to be chopped
        auto activation_date = master_activation_date;
        auto report_time_step_size = master_suggested_time_step;
        updateSlaveData(/*slave_number=*/0, activation_date, report_time_step_size - tol);
        updateSlaveData(/*slave_number=*/1, activation_date, report_time_step_size);
        auto new_suggested_time_step = runChopSubStep(master_suggested_time_step);
        checkEq(new_suggested_time_step, master_suggested_time_step);
    }

    {
        // This is greater than 1e-6 small, and should cause the time step to be chopped
        double tol = 1e-5;
        auto activation_date = master_activation_date;
        auto report_time_step_size = master_suggested_time_step;
        updateSlaveData(/*slave_number=*/0, activation_date, report_time_step_size - tol);
        updateSlaveData(/*slave_number=*/1, activation_date, report_time_step_size);
        auto new_suggested_time_step = runChopSubStep(master_suggested_time_step);
        BOOST_CHECK(!Opm::ReservoirCoupling::Seconds::compare_gt_or_eq(
            new_suggested_time_step, master_suggested_time_step));
    }
}

BOOST_AUTO_TEST_CASE(ChopAtNonIntegerElapsedTime)
{
    // After sync steps that are not whole seconds, the master's elapsed time has a fractional part
    // that an epoch date (about 1.5e9 seconds) cannot resolve. The chopped step must still end at the
    // slave's report date, as the master's substep loop sees it: that loop sums the elapsed time and
    // ends the report step only when the sum reaches the report step end within the tolerance of
    // Seconds. A step that falls short by a fraction of a microsecond is chopped to zero next time,
    // and the loop never ends.
    auto master_start_date = getStartDate();
    double day = 60*60*24;
    double slave_report_time = 31*day;
    double elapsed_time = 29.5*day + 0.9;
    updateSlaveData(/*slave_number=*/0, /*activation_date=*/master_start_date, slave_report_time);
    updateSlaveData(/*slave_number=*/1, /*activation_date=*/master_start_date, slave_report_time + day);
    {
        // A suggested step beyond the slave's report date is chopped to end at that date
        auto new_suggested_time_step = runChopSubStep(2*day, elapsed_time);
        BOOST_CHECK(new_suggested_time_step < 2*day);
        BOOST_CHECK(Opm::ReservoirCoupling::Seconds::compare_eq(
            elapsed_time + new_suggested_time_step, slave_report_time));
    }
    {
        // A suggested step that ends at the slave's report date is not changed
        double remaining = slave_report_time - elapsed_time;
        auto new_suggested_time_step = runChopSubStep(remaining, elapsed_time);
        checkEq(new_suggested_time_step, remaining);
    }
}

BOOST_AUTO_TEST_CASE(ChopAtNonIntegerElapsedTimeLaterSlaveStart)
{
    // As ChopAtNonIntegerElapsedTime, but the slave starts later than the master. Its next report
    // time is an offset from its own start date, so the chopped step must also account for the
    // difference between the two start dates.
    auto master_start_date = getStartDate();
    double day = 60*60*24;
    double slave_start_offset = 92*day;  // the slave starts 92 days after the master
    double slave_start_date = master_start_date + slave_start_offset;
    double slave_report_offset = 59*day;  // relative to the slave's start date
    double slave_report_time = slave_start_offset + slave_report_offset;  // master elapsed time
    double elapsed_time = 149.5*day + 0.9;
    setSlaveStartDate(/*slave_number=*/0, slave_start_date);
    updateSlaveData(/*slave_number=*/0, /*activation_date=*/slave_start_date, slave_report_offset);
    updateSlaveData(/*slave_number=*/1, /*activation_date=*/master_start_date, slave_report_time + day);
    {
        // A suggested step beyond the slave's report date is chopped to end at that date
        auto new_suggested_time_step = runChopSubStep(2*day, elapsed_time);
        BOOST_CHECK(new_suggested_time_step < 2*day);
        BOOST_CHECK(Opm::ReservoirCoupling::Seconds::compare_eq(
            elapsed_time + new_suggested_time_step, slave_report_time));
    }
    {
        // A suggested step that ends at the slave's report date is not changed
        double remaining = slave_report_time - elapsed_time;
        auto new_suggested_time_step = runChopSubStep(remaining, elapsed_time);
        checkEq(new_suggested_time_step, remaining);
    }
}

BOOST_AUTO_TEST_CASE(SlaveReportStepEndWithinDateTolerance)
{
    // A slave sums the sync steps it receives from the start of its report step. After sync steps
    // that are not whole seconds, the sum can end a fraction of a microsecond before the report
    // step end (about 2e-8 seconds in TEST2A_GL_WD_OWN_FLOW with
    // --solver-max-time-step-in-days=1.08333). The master compares epoch dates and takes the
    // slave's report date as reached; the slave must do the same, or the master answers with sync
    // steps of length zero forever.
    using Opm::ReservoirCoupling::Seconds;
    using Opm::ReservoirCoupling::syncStepEndsReportStep;
    const double start_date = getStartDate();
    const double day = 60*60*24;
    const double step_end_time = 120*day;
    const double sync_step = 0.75009*day;
    {
        const double elapsed_time = step_end_time - sync_step - 2e-8;
        // Compared as elapsed times, the step does not end the report step,
        BOOST_CHECK(!Seconds::compare_gt_or_eq(elapsed_time + sync_step, step_end_time));
        // but compared as epoch dates, as the master compares them, it does.
        BOOST_CHECK(syncStepEndsReportStep(start_date, elapsed_time, sync_step, step_end_time));
    }
    // A step that ends clearly before the end of the report step does not end it
    BOOST_CHECK(!syncStepEndsReportStep(start_date, step_end_time - sync_step - 1e-3,
                                        sync_step, step_end_time));
    // Steps that end at or after the end of the report step end it
    BOOST_CHECK(syncStepEndsReportStep(start_date, step_end_time - sync_step,
                                       sync_step, step_end_time));
    BOOST_CHECK(syncStepEndsReportStep(start_date, step_end_time - sync_step + 1.0,
                                       sync_step, step_end_time));
}

BOOST_AUTO_TEST_SUITE_END()
