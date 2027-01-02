/*
  Copyright 2025 SINTEF Digital, Mathematics and Cybernetics.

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

#define BOOST_TEST_MODULE TestSetupPropertyTree

#ifndef HAVE_MPI
#define HAVE_MPI 0
#endif

#include <boost/test/unit_test.hpp>

#include <opm/models/utils/parametersystem.hpp>
#include <opm/simulators/linalg/FlowLinearSolverParameters.hpp>
#include <opm/simulators/linalg/PropertyTree.hpp>
#include <opm/simulators/linalg/setupPropertyTree.hpp>

#include <stdexcept>
#include <string>

BOOST_AUTO_TEST_SUITE(SystemCPR)

// Unit test 1: JSON file with system_cpr but missing well_solver must throw.
//
// options_system_cpr_missing_well.json contains reservoir_smoother and
// reservoir_solver but no well_solver. validateSystemCPRTree must catch this
// at setup time so the error is clear rather than a cryptic PropertyTree
// exception from deep inside SystemPreconditioner::initSubSolvers.
BOOST_AUTO_TEST_CASE(JSONMissingWellSolver)
{
    Opm::PropertyTree prm("options_system_cpr_missing_well.json");
    BOOST_CHECK_THROW(Opm::validateSystemCPRTree(prm), std::invalid_argument);
}

// Unit test 2: JSON file with system_cpr but missing reservoir_solver must throw.
BOOST_AUTO_TEST_CASE(JSONMissingReservoirSolver)
{
    Opm::PropertyTree prm("options_system_cpr_missing_ressolver.json");
    BOOST_CHECK_THROW(Opm::validateSystemCPRTree(prm), std::invalid_argument);
}

// Unit test 3: JSON file with system_cpr but missing reservoir_smoother must throw.
BOOST_AUTO_TEST_CASE(JSONMissingReservoirSmoother)
{
    Opm::PropertyTree prm("options_system_cpr_missing_smoother.json");
    BOOST_CHECK_THROW(Opm::validateSystemCPRTree(prm), std::invalid_argument);
}

// Unit test 3: JSON has reservoir_solver but no preconditioner.type (or no preconditioner at all)
BOOST_AUTO_TEST_CASE(JSONReservoirSolverPreconditionerTypeMissingOrWrong)
{
    // Test missing type
    Opm::PropertyTree prm("options_system_cpr_missing_precond_type.json");
    BOOST_CHECK_THROW(Opm::validateSystemCPRTree(prm), std::invalid_argument);

    // Test wrong type (e.g., "ilu")
    Opm::PropertyTree prm2("options_system_cpr_res_precond_not_cpr.json");
    BOOST_CHECK_THROW(Opm::validateSystemCPRTree(prm2), std::invalid_argument);
}

// Regression test: --matrix-add-well-contributions=true is incompatible
// with system_cpr and must throw in both serial and parallel (MPI) runs.
//
// system_cpr handles reservoir-well coupling in the outer three-stage
// SystemPreconditioner. Enabling matrix well contributions merges well rows
// into the reservoir block before that preconditioner runs, which would
// double-count the coupling and corrupt the linear system.
// ISTLSolverRuntimeOptionProxy::createSolver delegates to this function,
// making the invariant unit-testable without the full simulator framework.
BOOST_AUTO_TEST_CASE(MatrixAddWellContributionsIncompatible)
{
    BOOST_CHECK_THROW(Opm::checkSystemCPRMatrixAddWell(true),  std::invalid_argument);
    BOOST_CHECK_NO_THROW(Opm::checkSystemCPRMatrixAddWell(false));
}

// UMFPACK factorizes the matrix alone, so it may only be used when the wells
// add their coupling to the matrix, or when there are no wells.
BOOST_AUTO_TEST_CASE(UmfpackNeedsWellContributionsInMatrix)
{
    const Opm::FlowLinearSolverParameters p;
    const auto umfpack = Opm::setupUMFPack("umfpack", p);
    const auto ilu0 = Opm::setupILU("ilu0", p);

    BOOST_CHECK_THROW(Opm::checkUmfpackMatrixAddWell(umfpack, false, true), std::invalid_argument);
    BOOST_CHECK_NO_THROW(Opm::checkUmfpackMatrixAddWell(umfpack, true, true));
    BOOST_CHECK_NO_THROW(Opm::checkUmfpackMatrixAddWell(umfpack, false, false));
    BOOST_CHECK_NO_THROW(Opm::checkUmfpackMatrixAddWell(ilu0, false, true));
}

// An approximate (Krylov) well solver stops on a tolerance and therefore does
// a different number of inner iterations per right-hand side, so the system
// preconditioner is no longer a fixed operator. Only a flexible outer solver
// may be combined with it; bicgstab must be rejected.
BOOST_AUTO_TEST_CASE(ApproximateWellSolverRequiresFlexibleOuterSolver)
{
    Opm::PropertyTree ok("options_system_cprw_approx_wells.json");
    BOOST_CHECK_NO_THROW(Opm::validateSystemCPRTree(ok));

    Opm::PropertyTree bad("options_system_cprw_approx_wells_bad_outer.json");
    BOOST_CHECK_THROW(Opm::validateSystemCPRTree(bad), std::invalid_argument);

    // The stationary well solvers stay valid with the default outer solver.
    Opm::PropertyTree exact("options_system_cprw_complete.json");
    BOOST_CHECK_EQUAL(exact.get<std::string>("preconditioner.well_solver.solver"), "umfpack");
    BOOST_CHECK_NO_THROW(Opm::validateSystemCPRTree(exact));
}

// system_cprw must produce the same tree as system_cpr apart from add_wells.
BOOST_AUTO_TEST_CASE(SystemCPRWEnablesAddWells)
{
    const Opm::FlowLinearSolverParameters p;
    const auto cpr = Opm::setupSystemCPR("system_cpr", p);
    const auto cprw = Opm::setupSystemCPR("system_cprw", p);

    const std::string key = "preconditioner.reservoir_solver.preconditioner.add_wells";
    BOOST_CHECK_EQUAL(cpr.get<bool>(key), false);
    BOOST_CHECK_EQUAL(cprw.get<bool>(key), true);

    // Same coarse solver in both, since that is what solves the pressure
    // system in either case.
    const std::string coarse
        = "preconditioner.reservoir_solver.preconditioner.coarsesolver.preconditioner.type";
    BOOST_CHECK_EQUAL(cpr.get<std::string>(coarse), cprw.get<std::string>(coarse));

    // The pressure stage must default to the same weighting the standard cprw
    // solver uses: trueimpes on the reservoir equations and the perforated-cell
    // average on the well equations (cprw's use_well_weights = false).
    BOOST_CHECK_EQUAL(
        cprw.get<std::string>("preconditioner.reservoir_solver.preconditioner.weight_type"),
        "trueimpes");
    BOOST_CHECK_EQUAL(cprw.get<std::string>("preconditioner.well_weight_type"), "cellavg");

    const auto classic = Opm::setupCPRW("cprw", p);
    BOOST_CHECK_EQUAL(classic.get<std::string>("preconditioner.weight_type"),
                      cprw.get<std::string>(
                          "preconditioner.reservoir_solver.preconditioner.weight_type"));
    BOOST_CHECK_EQUAL(classic.get<bool>("preconditioner.use_well_weights"), false);
}

BOOST_AUTO_TEST_SUITE_END() // SystemCPR

// The CPR preconditioners smooth once after the pressure correction, and
// before it as many times as CprPreSmooth asks.
BOOST_AUTO_TEST_CASE(PreSmoothingFollowsCprPreSmooth)
{
    Opm::FlowLinearSolverParameters p;
    BOOST_CHECK_EQUAL(Opm::setupCPR("cpr_trueimpes", p).get<int>("preconditioner.pre_smooth"), 0);
    BOOST_CHECK_EQUAL(Opm::setupCPRW("cprw", p).get<int>("preconditioner.pre_smooth"), 0);

    p.cpr_pre_smooth_ = 1;
    const auto cpr = Opm::setupCPR("cpr_trueimpes", p);
    const auto cprw = Opm::setupCPRW("cprw", p);
    BOOST_CHECK_EQUAL(cpr.get<int>("preconditioner.pre_smooth"), 1);
    BOOST_CHECK_EQUAL(cprw.get<int>("preconditioner.pre_smooth"), 1);
    BOOST_CHECK_EQUAL(cpr.get<int>("preconditioner.post_smooth"), 1);
    BOOST_CHECK_EQUAL(cprw.get<int>("preconditioner.post_smooth"), 1);
}

// CprPreSmooth reaches the solver parameters, and a negative value is rejected
// instead of becoming a huge unsigned step count.
BOOST_AUTO_TEST_CASE(CprPreSmoothIsReadAndValidated)
{
    for (const int value : {2, -1}) {
        Opm::Parameters::reset();
        Opm::FlowLinearSolverParameters::registerParameters();
        Opm::Parameters::SetDefault<Opm::Parameters::CprPreSmooth>(value);
        Opm::Parameters::endRegistration();

        Opm::FlowLinearSolverParameters p;
        if (value < 0) {
            BOOST_CHECK_THROW(p.init(false), std::invalid_argument);
        } else {
            p.init(false);
            BOOST_CHECK_EQUAL(p.cpr_pre_smooth_, value);
        }
    }
    Opm::Parameters::reset();
}

// --ilu-redblack and --ilu-reorder-spheres reach the ILU preconditioner of the
// tree, as --ilu-relaxation and --ilu-fillin-level do.
BOOST_AUTO_TEST_CASE(IluRedBlackOptionsReachTheIluPreconditioner)
{
    Opm::Parameters::reset();
    Opm::FlowLinearSolverParameters::registerParameters();
    Opm::Parameters::SetDefault<Opm::Parameters::IluRedblack>(true);
    Opm::Parameters::SetDefault<Opm::Parameters::IluReorderSpheres>(true);
    Opm::Parameters::endRegistration();

    Opm::FlowLinearSolverParameters p;
    p.init(false);
    const auto ilu0 = Opm::setupILU("ilu0", p);
    BOOST_CHECK_EQUAL(ilu0.get<std::string>("preconditioner.type"), "paroverilu0");
    BOOST_CHECK(ilu0.get<bool>("preconditioner.redblack", false));
    BOOST_CHECK(ilu0.get<bool>("preconditioner.reorder_spheres", false));
    Opm::Parameters::reset();

    // Both are off by default.
    const Opm::FlowLinearSolverParameters defaults;
    const auto plain = Opm::setupILU("ilu0", defaults);
    BOOST_CHECK(!plain.get<bool>("preconditioner.redblack", false));
    BOOST_CHECK(!plain.get<bool>("preconditioner.reorder_spheres", false));
}
