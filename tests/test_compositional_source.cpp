/*
  Copyright 2026 NORCE Research AS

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

#define BOOST_TEST_MODULE CompositionalSource
#include <boost/test/unit_test.hpp>

#include <opm/simulators/flow/FlowGenericProblem_impl.hpp>

#include <flowexperimental/comp/flow_comp.hpp>

#include "RunDeckHelper.hpp"
#include "TemporaryDirectory.hpp"

#include <opm/io/eclipse/ESmry.hpp>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

// Tests of the keyword SOURCE in a compositional run (flow_comp): the sources are given per component by the
// name in CNAMES, and the names are checked when the problem is initialised.

namespace {

// A closed box of two cells, without wells, 75 bar, gas with CO2, methane and decane. The SOURCE keyword is given by the
// caller (the text of the records), in the first report step.
std::string boxDeck(const std::string& sourceRecords)
{
    const std::string source = sourceRecords.empty() ? "" : "SOURCE\n" + sourceRecords + "/\n";
    return R"(RUNSPEC
METRIC
TABDIMS
/
OIL
GAS
DIMENS
2 1 1 /
COMPS
3 /
FULLIMP
START
1 'JAN' 2016 /
UNIFOUT

GRID
DX
2*10 /
DY
2*1 /
DZ
2*1 /
TOPS
2*0 /
PERMX
2*100 /
PERMY
2*100 /
PERMZ
2*100 /
PORO
2*0.1 /

PROPS
CNAMES
CO2
METHANE
DECANE
/
ROCK
68.9476 0 /
EOS
PR /
BIC
0
0
0
/
ACF
0.22394 0.01142 0.4884 /
PCRIT
73.773 45.992 21.03 /
TCRIT
304.128 190.564 617.7 /
MW
44.00 16.04 142.28 /
VCRIT
0.09412 0.09863 0.60980 /
SGOF
0.0 0.00 1.00 0.0
0.2 0.04 0.64 0.0
0.4 0.16 0.36 0.0
0.6 0.36 0.16 0.0
0.8 0.64 0.04 0.0
1.0 1.00 0.00 0.0
/
STCOND
15.0 1.0 /

SOLUTION
PRESSURE
2*75 /
SGAS
2*1 /
TEMPI
2*150 /
ZMF
2*0.1
2*0.3
2*0.6
/

SUMMARY
BPR
1 1 1 /
2 1 1 /
/

SCHEDULE
)" + source + R"(TSTEP
3*0.5 /
END
)";
}

// the pressure of a cell at the end of the run
float lastPressure(const Opm::EclIO::ESmry& smry, const std::string& cell)
{
    return smry.get("BPR:" + cell).back();
}

// the messages of the run: the print file
std::string printFile(const std::filesystem::path& dir, const std::string& name)
{
    std::ifstream file(dir / (name + ".PRT"));
    return {std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>()};
}

// The decks have no water phase.
using TypeTag = Opm::Properties::TTag::FlowCompProblem<3, false>;

} // namespace

using RunDeckFixture = Opm::RunDeckFixture;
BOOST_GLOBAL_FIXTURE(RunDeckFixture);

// A positive rate injects the component into the cell, a negative rate removes it: the pressure of the closed box
// goes up or down.
BOOST_AUTO_TEST_CASE(RatesInjectAndRemoveTheNamedComponent)
{
    const Opm::TemporaryDirectory dir("compositional_source_rates");

    const auto reference = Opm::runDeck<TypeTag>(dir.path(), "NO_SOURCE", boxDeck(""));
    const auto injection = Opm::runDeck<TypeTag>(dir.path(), "CO2_IN", boxDeck("1 1 1 CO2 20 /\n"));
    const auto removal = Opm::runDeck<TypeTag>(dir.path(), "DECANE_OUT", boxDeck("2 1 1 DECANE -20 /\n"));

    BOOST_CHECK_GT(lastPressure(injection, "1,1,1"), lastPressure(reference, "1,1,1") + 0.1f);
    BOOST_CHECK_LT(lastPressure(removal, "2,1,1"), lastPressure(reference, "2,1,1") - 0.01f);
}

// The names are not case sensitive.
BOOST_AUTO_TEST_CASE(NamesAreNotCaseSensitive)
{
    const Opm::TemporaryDirectory dir("compositional_source_case");

    const auto upper = Opm::runDeck<TypeTag>(dir.path(), "UPPER", boxDeck("1 1 1 CO2 20 /\n"));
    const auto lower = Opm::runDeck<TypeTag>(dir.path(), "LOWER", boxDeck("1 1 1 co2 20 /\n"));
    BOOST_CHECK_EQUAL(lastPressure(upper, "1,1,1"), lastPressure(lower, "1,1,1"));
    BOOST_CHECK_EQUAL(lastPressure(upper, "2,1,1"), lastPressure(lower, "2,1,1"));
}

// A name that is not a component of the deck stops the run before it starts, also the black-oil names and WATER of a
// deck without water.
BOOST_AUTO_TEST_CASE(UnknownComponentsAreRefused)
{
    const Opm::TemporaryDirectory dir("compositional_source_unknown");

    for (const std::string name : {"ETHANE", "GAS", "OIL", "WATER"}) {
        BOOST_TEST_CONTEXT("component " << name) {
            const auto status = Opm::runDeckStatus<TypeTag>(dir.path(), "BAD_" + name, boxDeck("1 1 1 " + name + " 20 /\n"));
            BOOST_CHECK_NE(status, EXIT_SUCCESS);
            const auto messages = printFile(dir.path(), "BAD_" + name);
            BOOST_CHECK_MESSAGE(messages.find("SOURCE: unknown component " + name) != std::string::npos,
                                "the print file does not name the unknown component");
            BOOST_CHECK_MESSAGE(messages.find("the components are CO2 METHANE DECANE") != std::string::npos,
                                "the print file does not list the components of the deck");
        }
    }
}

// A source in a cell that is not in the grid is an input error.
BOOST_AUTO_TEST_CASE(CellOutsideTheGridIsRefused)
{
    const Opm::TemporaryDirectory dir("compositional_source_cell");

    BOOST_CHECK_NE(Opm::runDeckStatus<TypeTag>(dir.path(), "OUTSIDE", boxDeck("3 1 1 CO2 20 /\n")), EXIT_SUCCESS);
}
