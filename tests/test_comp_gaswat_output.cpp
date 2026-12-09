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
 * \brief Restart and summary output of compositional runs with the GASWAT
 *        option: the liquid phase of the equation of state is reported as
 *        water, and there is no oil.
 */
#include "config.h"

#define BOOST_TEST_MODULE CompGasWatOutput
#include <boost/test/unit_test.hpp>

#include <opm/simulators/flow/FlowGenericProblem_impl.hpp>

#include <flowexperimental/comp/flow_comp.hpp>

#include <opm/io/eclipse/ERst.hpp>

#include "RunDeckHelper.hpp"

#include <cstddef>
#include <string>
#include <vector>

namespace {

using TypeTag = Opm::Properties::TTag::FlowCompProblem<3, false>;

// Three cells of methane, carbon dioxide and brine with the GASWAT option:
// brine and gas, brine alone, undersaturated so that no gas comes out of it,
// and mostly gas. Every restart array and block vector of the phases is
// requested.
constexpr auto deck = R"(RUNSPEC
METRIC
GASWAT
TABDIMS
/
DIMENS
3 1 1 /
COMPS
3 /
FULLIMP
START
 1 'JAN' 2026 /
UNIFOUT
GRID
DXV
 3*20 /
DYV
 20 /
DZV
 10 /
TOPS
 3*1000 /
PERMX
 3*200 /
PERMY
 3*200 /
PERMZ
 3*200 /
PORO
 3*0.2 /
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
 3*100 /
SWAT
 0.5 1.0 0.3 /
AMF
 0.001 0.0001 0.001
 0.005 0.001  0.005
 0.994 0.9989 0.994 /
YMF
 3*0.90
 3*0.09
 3*0.01 /
RPTRST
 BASIC=2 ZMF XMF AMF YMF PWAT PGAS DENW DENG VWAT VGAS KRW KRG /
SUMMARY
BSWAT
 1 1 1 /
/
BSOIL
 1 1 1 /
/
BSGAS
 1 1 1 /
/
BDENW
 1 1 1 /
/
BDENO
 1 1 1 /
/
BVWAT
 1 1 1 /
/
BVOIL
 1 1 1 /
/
BWPV
 1 1 1 /
/
BOPV
 1 1 1 /
/
BGPV
 1 1 1 /
/
BRPV
 1 1 1 /
/
BWPR
 1 1 1 /
/
BPR
 1 1 1 /
/
SCHEDULE
TSTEP
 0.1 /
END
)";

} // namespace

using RunDeckFixture = Opm::RunDeckFixture;
BOOST_GLOBAL_FIXTURE(RunDeckFixture);

BOOST_AUTO_TEST_CASE(AqueousPhaseIsReportedAsWater)
{
    const Opm::TemporaryDirectory dir("comp_gaswat_output");
    const auto smry = Opm::runDeck<TypeTag>(dir.path(), "GASWAT_OUTPUT", deck);

    Opm::EclIO::ERst restart(dir.path() / "GASWAT_OUTPUT.UNRST");
    const int step = restart.listOfReportStepNumbers().back();
    BOOST_REQUIRE_EQUAL(step, 1);
    restart.loadReportStepNumber(step);
    const auto get = [&restart, step](const std::string& name) -> const std::vector<float>&
    { return restart.getRestartData<float>(name, step); };

    // The liquid phase is the aqueous phase, and there is no oil.
    for (const std::string name : {"SWAT", "SGAS", "PWAT", "PGAS", "DENW", "DENG",
                                   "VWAT", "VGAS", "KRW", "KRG"}) {
        BOOST_CHECK_MESSAGE(restart.hasArray(name, step), name << " is missing");
    }
    for (const std::string name : {"SOIL", "POIL", "DENO", "VOIL", "KRO"}) {
        BOOST_CHECK_MESSAGE(!restart.hasArray(name, step), name << " is written");
    }

    // The saturations add up, and the second cell holds brine alone.
    const auto& swat = get("SWAT");
    const auto& sgas = get("SGAS");
    BOOST_REQUIRE_EQUAL(swat.size(), std::size_t{3});
    for (std::size_t cell = 0; cell < swat.size(); ++cell) {
        BOOST_TEST_CONTEXT("cell " << cell)
        {
            BOOST_CHECK_CLOSE(swat[cell] + sgas[cell], 1.0f, 1.0e-4);
            BOOST_CHECK_GT(get("DENW")[cell], 0.0f);
            BOOST_CHECK_GT(get("VWAT")[cell], 0.0f);
            // There is no capillary pressure between the phases.
            BOOST_CHECK_CLOSE(get("PWAT")[cell], get("PRESSURE")[cell], 1.0e-4);
        }
    }
    BOOST_CHECK_EQUAL(swat[1], 1.0f);
    BOOST_CHECK_EQUAL(get("DENG")[1], 0.0f);

    // XMF and AMF both hold the composition of the aqueous phase, which is
    // mostly water.
    for (int comp = 1; comp <= 3; ++comp) {
        const auto xmf = "XMF" + std::to_string(comp);
        const auto amf = "AMF" + std::to_string(comp);
        BOOST_REQUIRE(restart.hasArray(xmf, step));
        BOOST_REQUIRE(restart.hasArray(amf, step));
        BOOST_CHECK(get(xmf) == get(amf));
    }
    for (const float water : get("AMF3")) {
        BOOST_CHECK_GT(water, 0.9f);
    }

    // The water block vectors of the first cell are those of the aqueous
    // phase, and the oil ones are zero.
    const auto last = [&smry](const std::string& key) { return smry.get(key).back(); };
    BOOST_CHECK_CLOSE(last("BSWAT:1,1,1"), swat[0], 1.0e-4);
    BOOST_CHECK_CLOSE(last("BSGAS:1,1,1"), sgas[0], 1.0e-4);
    BOOST_CHECK_CLOSE(last("BDENW:1,1,1"), get("DENW")[0], 1.0e-4);
    BOOST_CHECK_CLOSE(last("BVWAT:1,1,1"), get("VWAT")[0], 1.0e-4);
    BOOST_CHECK_CLOSE(last("BWPR:1,1,1"), last("BPR:1,1,1"), 1.0e-4);
    BOOST_CHECK_CLOSE(last("BWPV:1,1,1") + last("BGPV:1,1,1"), last("BRPV:1,1,1"), 1.0e-4);
    for (const std::string key : {"BSOIL:1,1,1", "BDENO:1,1,1", "BVOIL:1,1,1", "BOPV:1,1,1"}) {
        BOOST_TEST_CONTEXT(key)
        {
            BOOST_CHECK_EQUAL(last(key), 0.0f);
        }
    }
}
