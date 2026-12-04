/*
  Copyright 2026 Equinor ASA.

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

#define BOOST_TEST_MODULE RescoupInputChecks
#include <boost/test/unit_test.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/Aquifer/NumericalAquifer/NumericalAquifers.hpp>
#include <opm/input/eclipse/EclipseState/Grid/EclipseGrid.hpp>
#include <opm/input/eclipse/EclipseState/Grid/FieldPropsManager.hpp>
#include <opm/input/eclipse/EclipseState/Runspec.hpp>
#include <opm/input/eclipse/EclipseState/Tables/TableManager.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Python/Python.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>

#include <opm/simulators/flow/rescoup/ReservoirCouplingEnabled.hpp>
#include <opm/simulators/utils/readDeck.hpp>

#include <memory>
#include <stdexcept>
#include <string>

namespace {

Opm::Schedule makeSchedule(const std::string& deck_string, const bool slave_mode)
{
    const auto deck = Opm::Parser{}.parseString(deck_string);
    Opm::EclipseGrid grid(10, 10, 10);
    const Opm::TableManager tables(deck);
    const Opm::FieldPropsManager fp(deck, Opm::Phases{true, true, true}, grid, tables);
    const Opm::Runspec runspec(deck);

    return {
        deck, grid, fp, Opm::NumericalAquifers{},
        runspec, std::make_shared<Opm::Python>(),
        /*lowActionParsingStrictness=*/ false,
        slave_mode
    };
}

// Checks that the message of the error names the keyword
void checkLateKeywordError(const Opm::Schedule& schedule, const std::string& keyword)
{
    try {
        Opm::checkReservoirCouplingSchedule(schedule);
        BOOST_ERROR("No error for " + keyword + " after the first report step");
    }
    catch (const std::logic_error& e) {
        const std::string expected = keyword + " must be given before the first DATES or TSTEP";
        BOOST_CHECK_MESSAGE(std::string(e.what()).find(expected) != std::string::npos,
                            "Unexpected message: " << e.what());
    }
}

// Checks that the run options of a coupled run give an error with this text
void checkRunOptionsError(const bool adaptiveTimeStepping,
                          const bool loadSavedState,
                          const std::string& expected)
{
    try {
        Opm::checkReservoirCouplingRunOptions(/*coupled=*/true,
                                              adaptiveTimeStepping,
                                              loadSavedState);
        BOOST_ERROR("No error for the run options of a coupled run");
    }
    catch (const std::runtime_error& e) {
        BOOST_CHECK_MESSAGE(std::string(e.what()).find(expected) != std::string::npos,
                            "Unexpected message: " << e.what());
    }
}

const std::string grouptree = R"(
SCHEDULE
GRUPTREE
 'PLAT-A'  'FIELD' /
 'MANI-B'  'PLAT-A' /
/
)";

const std::string slaves = R"(
SLAVES
  'RES-1'  'RES1'  '*'  '../res1'  1 /
/
)";

const std::string grupmast = R"(
GRUPMAST
  'MANI-B'  'RES-1'  'MANI-B'  1* /
/
)";

const std::string grupslav = R"(
GRUPSLAV
  'MANI-B'  1* /
/
)";

const std::string tstep = R"(
TSTEP
  10 /
)";

} // anonymous namespace

#ifdef RESERVOIR_COUPLING_ENABLED

BOOST_AUTO_TEST_CASE(MasterKeywordsInFirstReportStep)
{
    const auto schedule = makeSchedule(grouptree + slaves + grupmast + tstep + tstep, /*slave_mode=*/false);
    BOOST_CHECK_NO_THROW(Opm::checkReservoirCouplingSchedule(schedule));
}

BOOST_AUTO_TEST_CASE(HistoryModeMasterWithoutGrupmast)
{
    const auto schedule = makeSchedule(grouptree + slaves + tstep, /*slave_mode=*/false);
    BOOST_CHECK_NO_THROW(Opm::checkReservoirCouplingSchedule(schedule));
}

BOOST_AUTO_TEST_CASE(LateSlaves)
{
    const auto schedule = makeSchedule(grouptree + tstep + slaves + grupmast + tstep, /*slave_mode=*/false);
    checkLateKeywordError(schedule, "SLAVES");
}

BOOST_AUTO_TEST_CASE(LateGrupmast)
{
    const auto schedule = makeSchedule(grouptree + slaves + tstep + grupmast + tstep, /*slave_mode=*/false);
    checkLateKeywordError(schedule, "GRUPMAST");
}

#else // RESERVOIR_COUPLING_ENABLED

BOOST_AUTO_TEST_CASE(SlavesNeedMpi)
{
    const auto schedule = makeSchedule(grouptree + slaves + tstep, /*slave_mode=*/false);
    try {
        Opm::checkReservoirCouplingSchedule(schedule);
        BOOST_ERROR("No error for SLAVES in a build without MPI");
    }
    catch (const std::logic_error& e) {
        BOOST_CHECK_MESSAGE(std::string(e.what()).find("needs a build of OPM Flow with MPI")
                            != std::string::npos,
                            "Unexpected message: " << e.what());
    }
}

#endif // RESERVOIR_COUPLING_ENABLED

BOOST_AUTO_TEST_CASE(SlaveKeywordInFirstReportStep)
{
    const auto schedule = makeSchedule(grouptree + grupslav + tstep + tstep, /*slave_mode=*/true);
    BOOST_CHECK_NO_THROW(Opm::checkReservoirCouplingSchedule(schedule));
}

BOOST_AUTO_TEST_CASE(LateGrupslav)
{
    const auto schedule = makeSchedule(grouptree + tstep + grupslav + tstep, /*slave_mode=*/true);
    checkLateKeywordError(schedule, "GRUPSLAV");
}

BOOST_AUTO_TEST_CASE(RestartOfCoupledRun)
{
    const auto master = Opm::Parser{}.parseString(grouptree + slaves + grupmast);
    BOOST_CHECK_THROW(Opm::checkReservoirCouplingRestart(master, false), std::logic_error);

    const auto master_groups_only = Opm::Parser{}.parseString(grouptree + grupmast);
    BOOST_CHECK_THROW(Opm::checkReservoirCouplingRestart(master_groups_only, false),
                      std::logic_error);

    const auto slave = Opm::Parser{}.parseString(grouptree + grupslav);
    BOOST_CHECK_THROW(Opm::checkReservoirCouplingRestart(slave, false), std::logic_error);

    // A slave in history mode has no GRUPSLAV; slave mode alone is enough
    const auto history_slave = Opm::Parser{}.parseString(grouptree);
    BOOST_CHECK_THROW(Opm::checkReservoirCouplingRestart(history_slave, true), std::logic_error);
}

BOOST_AUTO_TEST_CASE(RestartOfUncoupledRun)
{
    const auto deck = Opm::Parser{}.parseString(grouptree);
    BOOST_CHECK_NO_THROW(Opm::checkReservoirCouplingRestart(deck, false));
}

BOOST_AUTO_TEST_CASE(RunOptionsOfCoupledRun)
{
    BOOST_CHECK_NO_THROW(Opm::checkReservoirCouplingRunOptions(/*coupled=*/true,
                                                               /*adaptiveTimeStepping=*/true,
                                                               /*loadSavedState=*/false));
    checkRunOptionsError(/*adaptiveTimeStepping=*/false, /*loadSavedState=*/false,
                         "needs adaptive time stepping");
    checkRunOptionsError(/*adaptiveTimeStepping=*/true, /*loadSavedState=*/true,
                         "--load-step");
}

BOOST_AUTO_TEST_CASE(RunOptionsOfUncoupledRun)
{
    BOOST_CHECK_NO_THROW(Opm::checkReservoirCouplingRunOptions(/*coupled=*/false,
                                                               /*adaptiveTimeStepping=*/false,
                                                               /*loadSavedState=*/true));
}
