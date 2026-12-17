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
/*!
 * \file
 *
 * \brief Compositional wells with the GASWAT option: the aqueous liquid of
 *        the surface flash is the water of the wells, a water injector injects
 *        H2O, and there is no oil.
 */
#include "config.h"

#define BOOST_TEST_MODULE CompWellGasWat
#include <boost/test/unit_test.hpp>

#include <opm/simulators/flow/FlowGenericProblem_impl.hpp>

#include <flowexperimental/comp/flow_comp.hpp>

#include "RunDeckHelper.hpp"

#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

namespace {

using TypeTag = Opm::Properties::TTag::FlowCompProblem<3, false>;

// A row of ten cells of methane, carbon dioxide and brine with the GASWAT
// option, half filled with each of brine and gas, so that both are mobile.
// The schedule follows.
constexpr auto deckHead = R"(RUNSPEC
METRIC
GASWAT
TABDIMS
/
DIMENS
10 1 1 /
COMPS
3 /
WELLDIMS
 4 1 1 4 /
FULLIMP
START
 1 'JAN' 2026 /
UNIFOUT
GRID
DXV
 10*20 /
DYV
 20 /
DZV
 10 /
TOPS
 10*1000 /
PERMX
 10*200 /
PERMY
 10*200 /
PERMZ
 10*200 /
PORO
 10*0.2 /
PROPS
CNAMES
 C1 CO2 H2O /
TCRIT
 190.56 304.13 647.1 /
PCRIT
 45.99 73.77 220.64 /
VCRIT
 0.0986 0.0940 0.0559 /
MW
 16.043 44.010 18.015 /
ACF
 0.0115 0.2236 0.3449 /
BIC
 0.1
 0.4850 0.1896 /
SALINITY
 1.0 /
ROCK
 100 0 /
WSF
 0.2 0.0
 1.0 1.0 /
GSF
 0.0 0.0 0.0
 0.8 1.0 0.0 /
STCOND
 15.0 1.0 /
RTEMP
 60 /
SOLUTION
PRESSURE
 10*100 /
SWAT
 10*0.5 /
AMF
 10*0.001
 10*0.005
 10*0.994 /
YMF
 10*0.90
 10*0.09
 10*0.01 /
SUMMARY
WGIR
/
WWIR
/
WGPR
/
WWPR
/
WMCTL
/
SCHEDULE
)";

// A CO2 injector, a water injector, and producers under gas and water rate
// control, each at its rate target.
constexpr auto ratesSchedule = R"(
WELSPECS
INJ_G  FIELD  1 1 1* GAS /
INJ_W  FIELD  3 1 1* WATER /
PROD_G FIELD  7 1 1* GAS /
PROD_W FIELD 10 1 1* WATER /
/
COMPDAT
INJ_G   1 1 1 1 OPEN 2* 0.15 /
INJ_W   3 1 1 1 OPEN 2* 0.15 /
PROD_G  7 1 1 1 OPEN 2* 0.15 /
PROD_W 10 1 1 1 OPEN 2* 0.15 /
/
WELLSTRE
CO2 0.0 1.0 0.0 /
/
WINJGAS
INJ_G STREAM CO2 /
/
WCONINJE
INJ_G GAS   OPEN RATE 2000 1* 200 /
INJ_W WATER OPEN RATE 20   1* 200 /
/
WCONPROD
PROD_G OPEN GRAT 2* 1000 2* 50 /
PROD_W OPEN WRAT 1* 10 3* 50 /
/
TSTEP
 0.1 0.4 0.5 /
END
)";

// A producer under oil rate control, which GASWAT has no oil for. The oil
// phase is inactive, so the input already rejects it.
constexpr auto oilProducerSchedule = R"(
WELSPECS
PROD_O FIELD 10 1 1* GAS /
/
COMPDAT
PROD_O 10 1 1 1 OPEN 2* 0.15 /
/
WCONPROD
PROD_O OPEN ORAT 10 4* 50 /
/
TSTEP
 0.1 /
END
)";

// An oil injector, which GASWAT has no oil for. The oil phase is inactive,
// so the input already rejects it.
constexpr auto oilInjectorSchedule = R"(
WELSPECS
INJ_O FIELD 1 1 1* GAS /
/
COMPDAT
INJ_O 1 1 1 1 OPEN 2* 0.15 /
/
WCONINJE
INJ_O OIL OPEN RATE 10 1* 200 /
/
TSTEP
 0.1 /
END
)";

// Run a deck that must fail, and return its log.
std::string failingRunLog(const std::filesystem::path& dir,
                          const std::string& name,
                          const std::string& deckText)
{
    BOOST_CHECK_NE(Opm::runDeckStatus<TypeTag>(dir, name, deckText), EXIT_SUCCESS);

    std::stringstream log;
    for (const auto* extension : {".PRT", ".DBG"}) {
        log << std::ifstream(dir / (name + extension)).rdbuf();
    }
    return log.str();
}

} // namespace

using RunDeckFixture = Opm::RunDeckFixture;
BOOST_GLOBAL_FIXTURE(RunDeckFixture);

BOOST_AUTO_TEST_CASE(WellsAtTheirRateTargets)
{
    const Opm::TemporaryDirectory dir("compwell_gaswat_rates");
    const auto smry = Opm::runDeck<TypeTag>(dir.path(), "GASWAT_RATES",
                                            std::string{deckHead} + ratesSchedule);

    // Each well holds its rate target, with the summary rates in sm3/day.
    const auto checkTarget = [&smry](const std::string& key, const float target) {
        BOOST_TEST_CONTEXT(key)
        {
            for (const float value : smry.get(key)) {
                BOOST_CHECK_CLOSE(value, target, 1.0e-3);
            }
        }
    };
    checkTarget("WGIR:INJ_G", 2000.0f);
    checkTarget("WWIR:INJ_W", 20.0f);
    checkTarget("WGPR:PROD_G", 1000.0f);
    checkTarget("WWPR:PROD_W", 10.0f);

    // The water injector injects no gas, and the gas injector no water.
    for (const std::string key : {"WGIR:INJ_W", "WWIR:INJ_G"}) {
        BOOST_TEST_CONTEXT(key)
        {
            BOOST_CHECK_SMALL(std::ranges::max(smry.get(key)), 1.0e-6f);
        }
    }

    // Both phases are mobile, so each producer also produces the other one.
    for (const std::string key : {"WWPR:PROD_G", "WGPR:PROD_W"}) {
        BOOST_TEST_CONTEXT(key)
        {
            BOOST_CHECK_GT(std::ranges::min(smry.get(key)), 0.0f);
        }
    }

    // The controls: water and gas injection at their rate, gas and water
    // production rates.
    for (const auto& [well, control] : {std::pair{"INJ_G", 3.0f}, std::pair{"INJ_W", 2.0f},
                                        std::pair{"PROD_G", 3.0f}, std::pair{"PROD_W", 2.0f}}) {
        const auto [lowest, highest] = std::ranges::minmax(smry.get(std::string{"WMCTL:"} + well));
        BOOST_TEST_CONTEXT("WMCTL:" << well)
        {
            BOOST_CHECK_EQUAL(lowest, control);
            BOOST_CHECK_EQUAL(highest, control);
        }
    }
}

BOOST_AUTO_TEST_CASE(OilRateControlIsRejected)
{
    const Opm::TemporaryDirectory dir("compwell_gaswat_orat");
    const auto log = failingRunLog(dir.path(), "GASWAT_ORAT",
                                   std::string{deckHead} + oilProducerSchedule);
    BOOST_CHECK(log.find("Control mode ORAT for well PROD_O has no target or limit specified")
                != std::string::npos);
}

BOOST_AUTO_TEST_CASE(OilInjectorIsRejected)
{
    const Opm::TemporaryDirectory dir("compwell_gaswat_oil_injector");
    const auto log = failingRunLog(dir.path(), "GASWAT_OIL_INJECTOR",
                                   std::string{deckHead} + oilInjectorSchedule);
    BOOST_CHECK(log.find("OIL is not active in the run and cannot be injected in OIL "
                         "injector INJ_O")
                != std::string::npos);
}
