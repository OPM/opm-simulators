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
 * \brief Test that a restart section of an LGR that does not fit the grid
 *        stops every process.
 *
 * The restart file of a refined run holds one solution section per grid
 * level. Refined before it is distributed, the grid of each process has one
 * level, so the I/O process reads the sections with its refined grid and
 * sends the solution to the others: a section that does not fit its level
 * must stop the others as well, instead of leaving them waiting for the
 * solution.
 */

#define BOOST_TEST_MODULE LgrRestartSection

#include "SimulatorFixture.hpp"

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/flow/Main.hpp>

#include <boost/test/unit_test.hpp>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

// An 8x4x1 grid with oil, water and gas, as the type tag of the test solves.
// LGR1 refines cell (2,2,1) into the given number of cells in each horizontal
// direction.
std::string deck(const std::string& refinement,
                 const std::string& solution,
                 const std::string& schedule)
{
    return R"(RUNSPEC
DIMENS
 8 4 1 /
OIL
WATER
GAS
METRIC
START
 1 'JAN' 2020 /
EQLDIMS
/
TABDIMS
/
UNIFIN
UNIFOUT
GRID
CARFIN
'LGR1' 2 2 2 2 1 1 )" + refinement + " " + refinement + R"( 1 /
ENDFIN
DX
 32*100 /
DY
 32*100 /
DZ
 32*10 /
TOPS
 32*2000 /
PORO
 32*0.25 /
PERMX
 32*100 /
PERMY
 32*100 /
PERMZ
 32*10 /
PROPS
SWOF
 0.2 0.0 1.0 0
 1.0 1.0 0.0 0 /
SGOF
 0.0 0.0 1.0 0
 0.7 1.0 0.0 0 /
PVTW
 200 1.0 4e-5 0.5 0 /
PVDO
 100 1.05 1.0
 300 1.03 1.0 /
PVDG
 100 0.010 0.02
 300 0.004 0.03 /
DENSITY
 800 1000 1 /
ROCK
 200 1e-5 /
SOLUTION
)" + solution + R"(
SCHEDULE
)" + schedule + R"(
END
)";
}

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(AShortLevelSectionStopsEveryProcess)
{
    using TypeTag = Opm::Properties::TTag::TestTypeTag;
    using Simulator = Opm::GetPropType<TypeTag, Opm::Properties::Simulator>;

    const auto& comm = Opm::FlowGenericVanguard::comm();
    const auto dir = std::filesystem::temp_directory_path()
        / ("test_lgr_restart_section_np" + std::to_string(comm.size()));
    const auto base_file = (dir / "LGR_RESTART_BASE.DATA").string();
    const auto restart_file = (dir / "LGR_RESTART_SHORT.DATA").string();
    if (comm.rank() == 0) {
        std::filesystem::create_directories(dir);
        std::ofstream(base_file) << deck("2", "EQUIL\n 2000 200 2100 0 1000 0 /\n",
                                         "RPTRST\n 'BASIC=2' /\nTSTEP\n 1 /\n");
        // LGR1 now has 3x3 cells; the restart file holds 2x2 for it.
        std::ofstream(restart_file) << deck("3", "RESTART\n 'LGR_RESTART_BASE' 1 /\n",
                                            "SKIPREST\nTSTEP\n 1 1 /\n");
    }
    comm.barrier();

    // The base run writes the restart file.
    {
        std::vector<std::string> args = { boost::unit_test::framework::master_test_suite().argv[0],
                                          base_file,
                                          "--output-dir=" + dir.string(),
                                          "--lgr-backend=conforming",
                                          "--refine-before-redistribute=true" };
        std::vector<char*> argv;
        for (auto& arg : args) {
            argv.push_back(arg.data());
        }
        argv.push_back(nullptr);
        Opm::Parameters::reset();
        const int status = Opm::Main(static_cast<int>(args.size()), argv.data(), /*ownMPI=*/false)
                               .runStatic<TypeTag>();
        comm.barrier();
        BOOST_REQUIRE_EQUAL(status, EXIT_SUCCESS);
    }

    // The restart run: the I/O process finds 4 values for the 9 cells of LGR1.
    Opm::setupSimulatorParameters<TypeTag>(restart_file, "test_lgr_restart_section",
                                           /*threads_per_process=*/1,
                                           { "--output-dir=" + dir.string(),
                                             "--lgr-backend=conforming",
                                             "--refine-before-redistribute=true" });
    Opm::FlowGenericVanguard::readDeck(restart_file, /*ignoredKeywords=*/"", "normal");
    BOOST_CHECK_EXCEPTION(std::make_unique<Simulator>(), std::runtime_error,
                          [&comm](const std::runtime_error& error) {
                              BOOST_TEST_MESSAGE("rank " << comm.rank() << ": " << error.what());
                              return comm.rank() != 0
                                  || std::string(error.what()).find("mismatched number of cells")
                                      != std::string::npos;
                          });

    comm.barrier();
    if (comm.rank() == 0) {
        std::filesystem::remove_all(dir);
    }
}
