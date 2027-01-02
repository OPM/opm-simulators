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
*/

#include "config.h"

#define BOOST_TEST_MODULE TracerDiffusion
#include "SimulatorFixture.hpp"

#include <opm/models/blackoil/blackoilconvectivemixingmodule.hh>
#include <opm/models/blackoil/blackoillocalresidualtpfa.hh>
#include <opm/models/discretization/common/tpfalinearizer.hh>

#include <opm/simulators/flow/FlowMain.hpp>
#include <opm/simulators/flow/Main.hpp>
#include <opm/simulators/flow/TracerModel.hpp>

#include <boost/test/data/monomorphic.hpp>
#include <boost/test/data/test_case.hpp>

#include <fmt/format.h>

#include <cstdlib>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace Opm::Properties {

namespace TTag {
struct TestTracerDiffusion
{ using InheritsFrom = std::tuple<FlowProblem>; };
}

template<class TypeTag>
struct Linearizer<TypeTag, TTag::TestTracerDiffusion>
{ using type = TpfaLinearizer<TypeTag>; };

template<class TypeTag>
struct LocalResidual<TypeTag, TTag::TestTracerDiffusion>
{ using type = BlackOilLocalResidualTPFA<TypeTag>; };

template<class TypeTag>
struct EnableDiffusion<TypeTag, TTag::TestTracerDiffusion>
{ static constexpr bool value = true; };

template<class TypeTag>
struct EnableDispersion<TypeTag, TTag::TestTracerDiffusion>
{ static constexpr bool value = true; };

} // namespace Opm::Properties

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

using TypeTag = Opm::Properties::TTag::TestTracerDiffusion;

// A closed row of ten cells with a step in Rs. The gas tracer (free and in solution) and the
// oil tracer have unit concentration in the right half, and tracerLeft in the left half.
std::string deck(const double dispersivity, const double diffusion,
                 const double pressureLeft, const double pressureRight,
                 const double tracerLeft)
{
    return fmt::format(R"(RUNSPEC
DIMENS
 10 1 1 /
WATER
OIL
GAS
DISGAS
DIFFUSE
METRIC
TABDIMS
/
TRACERS
 1 0 1 0 /
START
 1 JAN 2025 /
GRID
DX
 10*0.2 /
DY
 10*1 /
DZ
 10*1 /
TOPS
 10*2000 /
PORO
 10*0.3 /
PERMX
 10*100 /
PERMY
 10*100 /
PERMZ
 10*100 /
{}
PROPS
TRACER
 GT GAS /
 OT OIL /
/
DIFFC
 100 16 {} {} {} {} /
SWOF
 0.2 0 1 0
 1.0 1 0 0 /
SGOF
 0.0 0 1 0
 0.8 1 0 0 /
DENSITY
 800 1000 1 /
ROCK
 200 4e-5 /
PVTW
 200 1 4e-5 0.5 0 /
PVDG
 100 0.010 0.015
 400 0.003 0.030 /
PVTO
  20 100 1.10 1.0 /
 100 300 1.30 0.6
     400 1.28 0.7 /
 150 400 1.45 0.5
     500 1.43 0.6 /
/
SOLUTION
PRESSURE
 5*{} 5*{} /
SWAT
 10*0.2 /
SGAS
 10*0 /
RS
 5*80 5*30 /
TBLKFGT
 5*{} 5*1 /
TBLKSGT
 5*{} 5*1 /
TBLKFOT
 5*{} 5*1 /
SCHEDULE
TSTEP
 5*0.2 /
END
)", dispersivity > 0.0 ? fmt::format("DISPERC\n 10*{} /", dispersivity) : std::string{},
        diffusion, diffusion, diffusion, diffusion, pressureLeft, pressureRight,
        tracerLeft, tracerLeft, tracerLeft);
}

class FlowRun : public Opm::Main
{
public:
    FlowRun(int argc, char** argv)
        : Opm::Main(argc, argv, /*ownMPI=*/false)
    {
        int exitCode = EXIT_SUCCESS;
        if (!this->initialize_<TypeTag>(exitCode)) {
            throw std::runtime_error("Could not initialize the run");
        }
        this->setupVanguard();
        flowMain_ = std::make_unique<Opm::FlowMain<TypeTag>>
            (this->argc_, this->argv_, /*output_cout=*/false, /*output_files=*/false);
        if (flowMain_->execute() != EXIT_SUCCESS) {
            throw std::runtime_error("The simulation failed");
        }
    }

    auto& simulator()
    { return *flowMain_->getSimulatorPtr(); }

private:
    std::unique_ptr<Opm::FlowMain<TypeTag>> flowMain_;
};

// Runs the deck and calls check(cell, gas tracer in solution, free oil tracer) for each cell.
template<class Check>
void checkTracers(const std::string& deckString, const std::string& tracerSolver, Check&& check)
{
    const std::string filename = "TRACER_DIFFUSION_TEST.DATA";
    std::ofstream(filename) << deckString;

    // The tracers inherit the volume error of the flow solution, so solve it accurately.
    std::vector<std::string> args {
        "test_tracer_diffusion", filename, "--tracer-solver=" + tracerSolver,
        "--tolerance-cnv=1e-8", "--tolerance-cnv-relaxed=1e-8", "--tolerance-mb=1e-10",
        "--enable-terminal-output=false", "--output-mode=none", "--enable-ecl-output=false",
        "--threads-per-process=1",
    };
    std::vector<char*> argv;
    for (auto& arg : args) {
        argv.push_back(arg.data());
    }
    argv.push_back(nullptr);

    Opm::Parameters::reset();
    FlowRun run(static_cast<int>(args.size()), argv.data());
    auto& simulator = run.simulator();
    const auto& tracers = simulator.problem().tracerModel();
    BOOST_REQUIRE_EQUAL(tracers.numTracers(), 2);

    // The gas must have moved for the check to mean anything.
    const auto rs = [&simulator](const unsigned cell) {
        const auto& intQuants = simulator.model().intensiveQuantities(cell, /*timeIdx=*/0);
        return Opm::getValue(intQuants.fluidState().Rs());
    };
    BOOST_CHECK_LT(rs(4), 75.0);
    BOOST_CHECK_GT(rs(5), 35.0);

    for (int cell = 0; cell < 10; ++cell) {
        BOOST_TEST_CONTEXT("cell " << cell) {
            check(cell,
                  tracers.solTracerConcentration(/*tracerIdx=*/0, cell),
                  tracers.freeTracerConcentration(/*tracerIdx=*/1, cell));
        }
    }
}

void checkUniform(const int, const double gasTracer, const double oilTracer)
{
    BOOST_CHECK_CLOSE(gasTracer, 1.0, 1e-3);
    BOOST_CHECK_CLOSE(oilTracer, 1.0, 1e-3);
}

// Oil diffuses to the left, against the Darcy flow. With the upstream cell of the Darcy flow
// the oil tracer would not follow, and its concentration would exceed 1.
void checkStep(const int cell, const double gasTracer, const double oilTracer)
{
    for (const double tracer : {gasTracer, oilTracer}) {
        BOOST_CHECK_GT(tracer, -1e-5);
        BOOST_CHECK_LT(tracer, 1.0 + 1e-5);
    }
    if (cell == 4) {
        BOOST_CHECK_GT(oilTracer, 0.01);
    }
    if (cell == 5) {
        BOOST_CHECK_LT(gasTracer, 0.99);
    }
}

} // anonymous namespace

BOOST_DATA_TEST_CASE(UniformTracersWithDiffusion,
                     boost::unit_test::data::make({"istl", "reorder"}), tracerSolver)
{
    checkTracers(deck(/*dispersivity=*/0.0, /*diffusion=*/0.01, 450.0, 450.0, /*tracerLeft=*/1.0),
                 tracerSolver, checkUniform);
}

BOOST_AUTO_TEST_CASE(UniformTracersWithDispersion)
{
    // The initial pressure step drives the flow that disperses the gas.
    checkTracers(deck(/*dispersivity=*/5.0, /*diffusion=*/0.0, 480.0, 420.0, /*tracerLeft=*/1.0),
                 "istl", checkUniform);
}

BOOST_DATA_TEST_CASE(TracerStepWithDiffusion,
                     boost::unit_test::data::make({"istl", "reorder"}), tracerSolver)
{
    checkTracers(deck(/*dispersivity=*/0.0, /*diffusion=*/0.01, 450.0, 450.0, /*tracerLeft=*/0.0),
                 tracerSolver, checkStep);
}
