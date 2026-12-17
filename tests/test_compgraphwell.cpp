/*
  Copyright 2026, SINTEF Digital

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

#define BOOST_TEST_MODULE CompGraphWell
#include <boost/test/unit_test.hpp>

#include <opm/simulators/flow/FlowGenericProblem_impl.hpp>

#include <flowexperimental/comp/flow_comp.hpp>

#include "RunDeckHelper.hpp"

#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

namespace {

// Three 10 m layers without flow between them: gas, oil and gas again. A
// producer is connected to all three, with its reference depth at the top
// connection.
const std::string deck = R"(RUNSPEC
METRIC
TABDIMS
/
OIL
GAS
DIMENS
1 1 3 /
COMPS
3 /
FULLIMP
WELLDIMS
1 3 1 1 /
WSEGDIMS
1 3 1 /
START
1 'JAN' 2016 /
UNIFOUT

GRID
DX
3*1000 /
DY
3*1 /
DZ
3*10 /
BOX
1 1 1 1 1 1 /
TOPS
0 /
ENDBOX
PERMX
3*100 /
PERMY
3*100 /
PERMZ
3*0 /
PORO
3*0.1 /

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
3*100 /
SGAS
1 0 1 /
TEMPI
3*150 /
ZMF
0.5 0.05 0.5
0.5 0.05 0.5
0.0 0.90 0.0
/

SUMMARY
WBHP
/
WOPR
/
WGPR
/
WGIR
/
CPR
'PROD' /
/
CGFR
'PROD' /
/
COFR
'PROD' /
/
SPR
'PROD' /
/
SOFR
'PROD' /
/
SGFR
'PROD' /
/
SPRDH
'PROD' /
/
SPRDF
'PROD' /
/

SCHEDULE
WELSPECS
PROD FIELD 1 1 1* GAS /
/
COMPDAT
PROD 1 1 1 3 OPEN 2* 0.0151 /
/
)";

// A segment for each connection, with its node at the connection depth.
std::string segments(const std::string& pressure_drop, const double diameter)
{
    const auto d = std::to_string(diameter);
    return "WELSEGS\n"
           "PROD 5 5 1.0e-3 ABS '" + pressure_drop + "' HO /\n"
           "2 2 1 1 15 15 " + d + " 1.0e-4 /\n"
           "3 3 1 2 25 25 " + d + " 1.0e-4 /\n"
           "/\n"
           "COMPSEGS\n"
           "PROD /\n"
           "1 1 1 1 0 10 /\n"
           "1 1 2 1 10 20 /\n"
           "1 1 3 1 20 30 /\n"
           "/\n";
}

// The producer at 70 bar.
const std::string bhp_control = R"(WCONPROD
PROD OPEN BHP 5* 70 /
/
TSTEP
5*0.1 /
END
)";

// The producer at 70 bar, from a first time step of about a second.
const std::string bhp_control_short_start = R"(WCONPROD
PROD OPEN BHP 5* 70 /
/
TSTEP
1.0e-5 1.0e-4 /
END
)";

// The producer at a gas rate it reaches above its BHP limit.
const std::string gas_rate_control = R"(WCONPROD
PROD OPEN GRAT 2* 2000 2* 70 /
/
TSTEP
5*0.1 /
END
)";

// The well injects CO2 at 130 bar.
const std::string gas_injection = R"(WELLSTRE
ISTR 1.0 0.0 0.0 /
/
WINJGAS
PROD STREAM ISTR /
/
WCONINJE
PROD GAS OPEN BHP 100000 1* 130 /
/
TSTEP
5*0.1 /
END
)";

const std::string use_graph_well = "--use-comp-graph-well=true";

// the density [kg/m^3] of the wellbore column between two connections
float columnDensity(const float upper, const float lower)
{
    constexpr float gravity = 9.80665f;
    constexpr float layer_thickness = 10.0f;
    return (lower - upper) * 1.0e5f / (gravity * layer_thickness);
}

const std::vector<std::string> well_vectors = {"WBHP:PROD", "WOPR:PROD", "WGPR:PROD",
                                               "CPR:PROD:1,1,1", "CPR:PROD:1,1,2",
                                               "CPR:PROD:1,1,3"};

// The deck has no water phase.
using TypeTag = Opm::Properties::TTag::FlowCompProblem<3, false>;

} // namespace

using RunDeckFixture = Opm::RunDeckFixture;
BOOST_GLOBAL_FIXTURE(RunDeckFixture);

// A standard well is one segment, with the same unknowns, equations and
// hydrostatic offsets as the single wellbore node of CompWell.
BOOST_AUTO_TEST_CASE(StandardWellMatchesCompWell)
{
    const Opm::TemporaryDirectory dir("compgraphwell_standard");
    for (const auto& schedule : {bhp_control, gas_rate_control}) {
        const auto node = Opm::runDeck<TypeTag>(dir.path(), "NODE", deck + schedule);
        const auto graph = Opm::runDeck<TypeTag>(dir.path(), "GRAPH", deck + schedule,
                                                 {use_graph_well});
        for (const auto& key : well_vectors) {
            const auto& expected = node.get(key);
            const auto& actual = graph.get(key);
            BOOST_REQUIRE_EQUAL(actual.size(), expected.size());
            for (std::size_t step = 0; step < expected.size(); ++step) {
                BOOST_TEST_CONTEXT(key << " at time step " << step) {
                    BOOST_CHECK_SMALL(actual[step] - expected[step],
                                      1.0e-4f * (1.0f + std::abs(expected[step])));
                }
            }
        }
    }
}

// In a multisegment well, each segment carries its own fluid. The column
// between two connections holds the fluid of the lower segment: the gas of the
// bottom layer alone below the oil layer, and gas with oil above it, which gets
// lighter as the oil layer depletes.
BOOST_AUTO_TEST_CASE(SegmentColumnsHoldTheirOwnFluid)
{
    const Opm::TemporaryDirectory dir("compgraphwell_segments");
    const auto smry = Opm::runDeck<TypeTag>(dir.path(), "SEGMENTS",
                                            deck + segments("H--", 0.1) + bhp_control,
                                            {use_graph_well});

    const auto& bhp = smry.get("WBHP:PROD");
    const auto& top = smry.get("CPR:PROD:1,1,1");
    const auto& middle = smry.get("CPR:PROD:1,1,2");
    const auto& bottom = smry.get("CPR:PROD:1,1,3");
    BOOST_REQUIRE_EQUAL(bhp.size(), 5u);
    const float first_gas_column = columnDensity(middle[0], bottom[0]);
    BOOST_CHECK_GT(first_gas_column, 50.0f);
    BOOST_CHECK_LT(first_gas_column, 100.0f);
    BOOST_CHECK_GT(columnDensity(top[0], middle[0]), 1.15f * first_gas_column);
    for (std::size_t step = 0; step < bhp.size(); ++step) {
        BOOST_TEST_CONTEXT("time step " << step) {
            BOOST_CHECK_SMALL(top[step] - bhp[step], 1.0e-4f);
            const float gas_column = columnDensity(middle[step], bottom[step]);
            const float mixed_column = columnDensity(top[step], middle[step]);
            BOOST_CHECK_CLOSE(gas_column, first_gas_column, 0.5f);
            BOOST_CHECK_GT(mixed_column, gas_column);
            if (step > 0) {
                BOOST_CHECK_LT(mixed_column, columnDensity(top[step - 1], middle[step - 1]));
            }
        }
    }
}

// Friction adds to the pressure drop up the tubing of a producer.
BOOST_AUTO_TEST_CASE(FrictionAddsToTheDropUpTheTubing)
{
    const Opm::TemporaryDirectory dir("compgraphwell_friction");
    constexpr double diameter = 0.02;
    const auto hydrostatic = Opm::runDeck<TypeTag>(dir.path(), "HYDROSTATIC",
                                                   deck + segments("H--", diameter)
                                                   + bhp_control,
                                                   {use_graph_well});
    const auto friction = Opm::runDeck<TypeTag>(dir.path(), "FRICTION",
                                                deck + segments("HF-", diameter)
                                                + bhp_control,
                                                {use_graph_well});

    const auto& without = hydrostatic.get("CPR:PROD:1,1,3");
    const auto& with = friction.get("CPR:PROD:1,1,3");
    BOOST_REQUIRE_EQUAL(with.size(), without.size());
    for (std::size_t step = 0; step < with.size(); ++step) {
        BOOST_TEST_CONTEXT("time step " << step) {
            BOOST_CHECK_GT(with[step] - without[step], 0.01f);
        }
    }
}

// Friction opposes the flow, so it lowers the pressure down the tubing of an
// injector.
BOOST_AUTO_TEST_CASE(FrictionTakesFromTheRiseDownTheTubing)
{
    const Opm::TemporaryDirectory dir("compgraphwell_injector_friction");
    constexpr double diameter = 0.02;
    const auto hydrostatic = Opm::runDeck<TypeTag>(dir.path(), "HYDROSTATIC",
                                                   deck + segments("H--", diameter)
                                                   + gas_injection,
                                                   {use_graph_well});
    const auto friction = Opm::runDeck<TypeTag>(dir.path(), "FRICTION",
                                                deck + segments("HF-", diameter)
                                                + gas_injection,
                                                {use_graph_well});

    const auto& without = hydrostatic.get("CPR:PROD:1,1,3");
    const auto& with = friction.get("CPR:PROD:1,1,3");
    BOOST_REQUIRE_EQUAL(with.size(), 5u);
    for (std::size_t step = 0; step < with.size(); ++step) {
        BOOST_TEST_CONTEXT("time step " << step) {
            BOOST_CHECK_GT(hydrostatic.get("WGIR:PROD")[step], 0.0f);
            BOOST_CHECK_GT(without[step] - with[step], 0.01f);
        }
    }
}

// A multisegment producer meets its gas rate target, with the surface split of
// the fluid in its top segment.
BOOST_AUTO_TEST_CASE(SegmentedProducerMeetsRateTarget)
{
    const Opm::TemporaryDirectory dir("compgraphwell_rate_target");
    const auto smry = Opm::runDeck<TypeTag>(dir.path(), "RATE",
                                            deck + segments("HF-", 0.1) + gas_rate_control,
                                            {use_graph_well});

    const auto& gas_rate = smry.get("WGPR:PROD");
    const auto& bhp = smry.get("WBHP:PROD");
    BOOST_REQUIRE_EQUAL(gas_rate.size(), 5u);
    for (std::size_t step = 0; step < gas_rate.size(); ++step) {
        BOOST_TEST_CONTEXT("time step " << step) {
            BOOST_CHECK_CLOSE(gas_rate[step], 2000.0f, 1.0e-3f);
            BOOST_CHECK_GT(bhp[step], 70.0f);
            BOOST_CHECK_SMALL(smry.get("CPR:PROD:1,1,1")[step] - bhp[step], 1.0e-4f);
        }
    }
}

// The well part of the reservoir matrix, -C^T inv(D) B, gives the reservoir
// solver the same operator as applying it to each vector.
BOOST_AUTO_TEST_CASE(WellContributionsInTheMatrixGiveTheSameResult)
{
    const Opm::TemporaryDirectory dir("compgraphwell_matrix_contributions");
    const auto schedule = deck + segments("HF-", 0.1) + bhp_control;
    // The same linear solver for both, since the default one differs, and a
    // tight Newton tolerance, since the oil rate of the depleted layer is
    // sensitive to its saturation.
    const std::vector<std::string> args = {use_graph_well, "--linear-solver=ilu0",
                                           "--newton-tolerance=1e-11"};
    auto added_args = args;
    added_args.push_back("--matrix-add-well-contributions=true");
    const auto applied = Opm::runDeck<TypeTag>(dir.path(), "APPLIED", schedule, args);
    const auto added = Opm::runDeck<TypeTag>(dir.path(), "ADDED", schedule, added_args);
    for (const auto& key : well_vectors) {
        const auto& expected = applied.get(key);
        const auto& actual = added.get(key);
        BOOST_REQUIRE_EQUAL(actual.size(), expected.size());
        for (std::size_t step = 0; step < expected.size(); ++step) {
            BOOST_TEST_CONTEXT(key << " at time step " << step) {
                BOOST_CHECK_SMALL(actual[step] - expected[step],
                                  1.0e-4f * (1.0f + std::abs(expected[step])));
            }
        }
    }
}

// The segment vectors of a producer: the top segment carries the well, the
// bottom one the gas of the bottom layer alone, and the drops from each segment
// to its outlet add up to the pressure difference between them.
BOOST_AUTO_TEST_CASE(SegmentResults)
{
    const Opm::TemporaryDirectory dir("compgraphwell_segment_results");
    const auto smry = Opm::runDeck<TypeTag>(dir.path(), "SEGMENTRESULTS",
                                            deck + segments("HF-", 0.1) + bhp_control,
                                            {use_graph_well});

    const auto& bhp = smry.get("WBHP:PROD");
    BOOST_REQUIRE_EQUAL(bhp.size(), 5u);
    for (std::size_t step = 0; step < bhp.size(); ++step) {
        BOOST_TEST_CONTEXT("time step " << step) {
            const auto value = [&smry, step](const std::string& key) {
                return smry.get(key)[step];
            };
            BOOST_CHECK_CLOSE(value("SPR:PROD:1"), bhp[step], 1.0e-4f);
            BOOST_CHECK_CLOSE(value("SOFR:PROD:1"), value("WOPR:PROD"), 1.0e-3f);
            BOOST_CHECK_CLOSE(value("SGFR:PROD:1"), value("WGPR:PROD"), 1.0e-3f);
            // the bottom connection is at the node of the bottom segment
            BOOST_CHECK_CLOSE(value("SPR:PROD:3"), value("CPR:PROD:1,1,3"), 1.0e-4f);
            BOOST_CHECK_CLOSE(value("SGFR:PROD:3"), value("CGFR:PROD:1,1,3"), 0.5f);
            BOOST_CHECK_SMALL(value("SOFR:PROD:3"), 1.0e-3f * value("WOPR:PROD"));
            BOOST_CHECK_SMALL(value("SPRDH:PROD:1") + value("SPRDF:PROD:1"), 1.0e-6f);
            for (const int seg : {2, 3}) {
                BOOST_TEST_CONTEXT("segment " << seg) {
                    const auto num = std::to_string(seg);
                    const auto outlet = std::to_string(seg - 1);
                    BOOST_CHECK_GT(value("SPRDH:PROD:" + num), 0.0f);
                    BOOST_CHECK_GT(value("SPRDF:PROD:" + num), 0.0f);
                    BOOST_CHECK_SMALL(value("SPR:PROD:" + num) - value("SPR:PROD:" + outlet)
                                      - value("SPRDH:PROD:" + num)
                                      - value("SPRDF:PROD:" + num), 1.0e-4f);
                }
            }
        }
    }
}

// A new producer starts with each segment full of the stream flowing through
// it, so even its first second produces about what its connections take in,
// instead of filling the segments with the oil of the middle layer.
BOOST_AUTO_TEST_CASE(NewSegmentsHoldTheStreamFlowingIn)
{
    const Opm::TemporaryDirectory dir("compgraphwell_initial_segments");
    const auto smry = Opm::runDeck<TypeTag>(dir.path(), "INITIAL",
                                            deck + segments("H--", 0.1)
                                            + bhp_control_short_start,
                                            {use_graph_well});

    float connection_oil = 0.0f;
    for (const std::string cell : {"1,1,1", "1,1,2", "1,1,3"}) {
        connection_oil += smry.get("COFR:PROD:" + cell).front();
    }
    // The stream of all three layers leaves about 1.4 % less oil at the
    // surface than the streams of the layers each on its own.
    BOOST_CHECK_CLOSE(smry.get("WOPR:PROD").front(), connection_oil, 3.0f);
}
