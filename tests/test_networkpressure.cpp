/*
  Copyright 2026 Equinor ASA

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

#define BOOST_TEST_MODULE NetworkPressureTests

#include <opm/simulators/wells/BlackoilWellModelNetworkPressureComputation.hpp>

#include <opm/common/utility/platform_dependent/disable_warnings.h>
#include <boost/test/unit_test.hpp>
#include <opm/common/utility/platform_dependent/reenable_warnings.h>

#include <dune/common/parallel/mpihelper.hh>

// The pressure computation uses a Dune parallel Communication, which requires
// MPIHelper::instance() to have been called first when built with MPI. Do it
// once via a global fixture (a no-op in a serial build). Mirrors the fixture in
// test_parallelwellinfo.cpp.
struct MPIFixture
{
    MPIFixture()
    {
#if HAVE_MPI
        int argc = boost::unit_test::framework::master_test_suite().argc;
        char** argv = boost::unit_test::framework::master_test_suite().argv;
        Dune::MPIHelper::instance(argc, argv);
#endif
    }
    ~MPIFixture()
    {
#if HAVE_MPI
        MPI_Finalize();
#endif
    }
};
BOOST_GLOBAL_FIXTURE(MPIFixture);

#include <opm/input/eclipse/Deck/Deck.hpp>

#include <opm/common/utility/TimeService.hpp>

#include <opm/input/eclipse/EclipseState/Aquifer/NumericalAquifer/NumericalAquifers.hpp>
#include <opm/input/eclipse/EclipseState/Grid/EclipseGrid.hpp>
#include <opm/input/eclipse/EclipseState/Grid/FieldPropsManager.hpp>
#include <opm/input/eclipse/EclipseState/Phase.hpp>
#include <opm/input/eclipse/EclipseState/Runspec.hpp>
#include <opm/input/eclipse/EclipseState/Tables/TableManager.hpp>
#include <opm/input/eclipse/Python/Python.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Schedule/Network/Branch.hpp>
#include <opm/input/eclipse/Schedule/Network/ExtNetwork.hpp>
#include <opm/input/eclipse/Schedule/Network/Node.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/SummaryState.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/simulators/wells/VFPInjProperties.hpp>
#include <opm/input/eclipse/Schedule/VFPInjTable.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

using namespace Opm;
using namespace Opm::unit;

// -------------------------------------------------------
// Strings with VFP tables, to be used in the test below.
// -------------------------------------------------------

// Extracted from opm-tests file network/include/vfp_gi_flowl_from_plata_to_m5s.inc
std::string vfp_string_gi3 = R"(
VFPINJ
      3        285.0         GAS /
-- gas rates Sm3/d
    5000   35227   85606  135985  186364  236742  287121  337500
  387879  488636  589394  690151  790909  891667  992424 1193939
 1395454 1596969 1798485 2000000 /

-- Tubing head pressure [bar]
  50.00 100.00 150.00 200.00 250.00 300.00 350.00 400.00
 450.00 500.00 /

  1   68.834  67.861  64.174  57.211  45.128  16.789   0.000
   0.000   0.000   0.000   0.000   0.000   0.000   0.000
   0.000   0.000   0.000   0.000   0.000   0.000 /

  2  135.406 134.907 133.320 130.594 126.600 121.173 114.056
 104.827  92.718  49.403   0.000   0.000   0.000   0.000
   0.000   0.000   0.000   0.000   0.000   0.000 /

  3  201.928 201.480 200.430 198.702 196.232 192.981 188.910
 183.957 178.030 162.798 141.512 109.806  42.709   0.000
   0.000   0.000   0.000   0.000   0.000   0.000 /

  4  267.925 267.490 266.645 265.275 263.368 260.885 257.813
 254.126 249.813 239.150 225.493 208.238 186.338 157.525
 115.285   0.000   0.000   0.000   0.000   0.000 /

  5  333.410 333.013 332.258 331.080 329.442 327.317 324.706
 321.608 317.986 309.166 298.133 284.667 268.488 249.147
 225.851 159.496   0.000   0.000   0.000   0.000 /

  6  398.562 398.178 397.499 396.424 394.952 393.045 390.702
 387.925 384.699 376.891 367.189 355.515 341.742 325.666
 307.029 260.283 193.390   0.000   0.000   0.000 /

  7  463.483 463.125 462.485 461.499 460.130 458.363 456.200
 453.640 450.670 443.490 434.632 424.034 411.618 397.282
 380.898 341.205 289.966 220.258  86.011   0.000 /

  8  528.251 527.918 527.304 526.370 525.077 523.413 521.378
 518.971 516.194 509.474 501.192 491.323 479.803 466.581
 451.566 415.765 371.106 315.080 241.288 113.915 /

  9  592.917 592.584 592.008 591.112 589.870 588.296 586.363
 584.072 581.422 575.035 567.189 557.858 546.990 534.549
 520.494 487.240 446.434 396.770 335.726 256.968 /

 10  657.480 657.173 656.610 655.752 654.562 653.038 651.182
 648.981 646.446 640.328 632.814 623.893 613.525 601.685
 588.334 556.910 518.715 472.942 418.222 351.918 /
)";

// Extracted from opm-tests file network/include/vfp_wi_flowl_from_m5s_to_m5n.inc
// (but changed table ID to 3)
std::string vfp_string_wi3 = R"(
VFPINJ
      3        235.0         WAT /
-- water rates Sm3/d
      50     100     200     300     500     750    1000    1500
    2000    3000    5000    7500   10000   12000 /

-- Tubing head pressure [bar]
  15.00  20.00  25.00  50.00  75.00 100.00 150.00 200.00
 250.00 300.00 350.00 /

1   16.785    16.644    16.360    16.073    15.488    14.729    13.928    12.162
   10.108     4.805     0.000     0.000     0.000     0.000  /
2   21.785    21.644    21.360    21.073    20.488    19.729    18.928    17.162
   15.108     9.805     0.000     0.000     0.000     0.000  /
3   26.785    26.644    26.360    26.073    25.488    24.729    23.928    22.162
   20.108    14.805     0.000     0.000     0.000     0.000  /
4   51.785    51.644    51.360    51.073    50.488    49.729    48.928    47.162
   45.108    39.805    22.114     0.000     0.000     0.000  /
5   76.785    76.644    76.360    76.073    75.488    74.729    73.928    72.162
   70.108    64.805    47.114     4.911     0.000     0.000  /
6  101.785   101.644   101.360   101.073   100.488    99.729    98.928    97.162
   95.108    89.805    72.114    29.911     0.000     0.000  /
7  151.785   151.644   151.360   151.073   150.488   149.729   148.928   147.162
  145.108   139.805   122.114    79.911     5.769     0.000  /
8  201.785   201.644   201.360   201.073   200.488   199.729   198.928   197.162
  195.108   189.805   172.114   129.911    55.769     0.000  /
9  251.785   251.644   251.360   251.073   250.488   249.729   248.928   247.162
  245.108   239.805   222.114   179.911   105.769    16.533  /
10  301.785   301.644   301.360   301.073   300.488   299.729   298.928   297.162
  295.108   289.805   272.114   229.911   155.769    66.533  /
11  351.785   351.644   351.360   351.073   350.488   349.729   348.928   347.162
  345.108   339.805   322.114   279.911   205.769   116.533  /
)";

// Production table, hand-written to get a simple case.
std::string vfp_string_prod = R"(
VFPPROD
-- Table  Datum Depth  Rate Type  WFR Type   GFR Type   THP Type   ALQ Type    UNITS     TAB Type
     3     250.00      LIQ        WCT         GOR         THP        GRAT      METRIC   BHP      /
-- FLO: LIQ rates
       20.0       100.0    1000.0     2000.0 /
-- thp values
      10.00      30.00 /
-- WFR: WCT values
      0.000      0.5      1.0 /
-- GFR: GOR values
       100.0 /
-- ALQ: GRAT values
        0.0 /

  1  1  1  1    12.0   15.0   20.0   30.0 /
  1  2  1  1    13.0   16.0   21.0   31.0 /
  1  3  1  1    14.0   17.0   22.0   32.0 /
  2  1  1  1    32.0   35.0   40.0   50.0 /
  2  2  1  1    33.0   36.0   41.0   51.0 /
  2  3  1  1    34.0   37.0   42.0   52.0 /
/
)";

// Mock objects to represent minimally sufficient data from a single point in time.
struct MockWellModel
{
    using Scalar = double;
    struct IndexTraits
    {
        static constexpr std::size_t waterPhaseIdx = 0;
        static constexpr std::size_t oilPhaseIdx = 1;
        static constexpr std::size_t gasPhaseIdx = 2;
    };

    struct MockSchedule
    {
        struct MockGroup
        {
            const std::vector<std::string>& wells() const
            {
                static const std::vector<std::string> wells {"B-1H", "B-2H", "B-3H",
                                                             "G-3H", "G-4H",
                                                             "C-1H", "C-2H",
                                                             "F-1H", "F-2H"};
                return wells;
            }
            bool hasSatelliteProduction() const { return false; }
        };
        struct MockGSatProd
        {
            template <typename GSatProdRateType, typename SummaryState>
            double getRate(const GSatProdRateType, const SummaryState&) const { return 0.0; }
        };
        struct MockScheduleStep { MockGSatProd satelliteProduction(std::string_view) const { return {}; } };
        const MockGroup& getGroup(const std::string&, int) const
        {
            static const MockGroup group {};
            return group;
        }
        const Well& getWell(const std::string&, int) const { static const Well well {}; return well; }
        MockScheduleStep operator[](int) const { return {}; }
    };

    struct MockGroupStateHelper
    {
        struct MockWellState
        {
            struct MockALQState { Scalar get() const { return 0.0; } };
            struct MockWellRates { MockALQState alq_state {}; };
            bool isOpen(const std::string&) const { return true; }
            Scalar getGlobalEfficiencyScalingFactor(const std::string&) const { return 1.0; }
            std::optional<std::size_t> index(const std::string&) const { return {}; }
            bool wellIsOwned(std::size_t, const std::string&) const { return true; }
            MockWellRates well(const std::string&) const { return {}; }
        };

        struct MockGroupState
        {
            // Leaf rates in Sm3/day, one entry per active phase (water, oil, gas when
            // all three are active). Tests may override these before running the
            // computation.
            static inline std::vector<double> injection_rates_sm3_day {500.0, 0.0, 5000.0};
            static inline std::vector<double> production_rates_sm3_day {500.0, 500.0, 5000.0};

            static std::vector<double> toSI(const std::vector<double>& r)
            {
                std::vector<double> out(r.size());
                std::ranges::transform(r, out.begin(), [](double v) { return convert::from(v, cubic(meter) / day); });
                return out;
            }

            bool has_production_rates(const std::string) const { return true; }
            bool has_network_leaf_node_injection_rates(const std::string) const { return true; }
            bool has_network_leaf_node_production_rates(const std::string) const { return true; }
            std::vector<double> network_leaf_node_injection_rates(const std::string) const
            {
                return toSI(injection_rates_sm3_day);
            }
            std::vector<double> network_leaf_node_production_rates(const std::string) const
            {
                return toSI(production_rates_sm3_day);
            }
            Scalar well_group_thp(const std::string&) const { return convert::from(100.0, bars); }
        };

        // The active phases of the run, as canonical phase indices in active phase
        // order. Tests may override these before running the computation.
        struct MockPhaseUsage
        {
            static inline std::vector<short> active_to_canonical {0, 1, 2};

            unsigned numActivePhases() const { return active_to_canonical.size(); }
            short activeToCanonicalPhaseIdx(unsigned activePhaseIdx) const
            {
                return active_to_canonical[activePhaseIdx];
            }
        };

        MockGroupState groupState() const { return {}; }
        MockWellState wellState() const { return {}; }
        MockPhaseUsage phaseUsage() const { return {}; }
    };

    MockGroupStateHelper groupStateHelper() const { return MockGroupStateHelper {}; }
    MockSchedule schedule() const { return {}; }
    int summaryState() const { return 0; }
};

enum class NetworkScenario
{
    GasInjection,
    WaterInjection,
    Production
};

std::string inputString(NetworkScenario scenario)
{
    switch (scenario) {
    case NetworkScenario::GasInjection:
        return vfp_string_gi3;
    case NetworkScenario::WaterInjection:
        return vfp_string_wi3;
    case NetworkScenario::Production:
        return vfp_string_prod;
    }
    throw std::runtime_error("Unknown scenario.");
}

double terminalPressure(NetworkScenario scenario)
{
    switch (scenario) {
    case NetworkScenario::GasInjection:
        return convert::from(350.0, bars);
    case NetworkScenario::WaterInjection:
        return convert::from(150.0, bars);
    case NetworkScenario::Production:
        return convert::from(20.0, bars);
    }
    throw std::runtime_error("Unknown scenario.");
}

struct NetworkSetup
{
    NetworkSetup(NetworkScenario scenario, std::optional<double> terminal_pressure_override = std::nullopt)
        : deck{Parser{}.parseString(inputString(scenario))}
    {
        // Set up VFP property objects.
        if (scenario == NetworkScenario::Production) {
            vfp_prod_table = VFPProdTable{deck["VFPPROD"].front(), false, UnitSystem {}};
            vfp_prod_props.addTable(vfp_prod_table);
        } else {
            vfp_inj_table = VFPInjTable{deck["VFPINJ"].front(), UnitSystem {}};
            vfp_inj_props.addTable(vfp_inj_table);
        }

        // Build a simple network.
        network.add_branch(Network::Branch{"M5S", "PLAT-A", 3, 0.0});
        network.add_branch(Network::Branch{"G1", "M5S", 9999, 0.0});
        Network::Node node{"PLAT-A"};
        node.terminal_pressure(terminal_pressure_override.value_or(terminalPressure(scenario)));
        network.update_node(node);
        // Restore the default leaf rates so tests do not leak state into each other.
        MockWellModel::MockGroupStateHelper::MockGroupState::injection_rates_sm3_day = {500.0, 0.0, 5000.0};
        MockWellModel::MockGroupStateHelper::MockGroupState::production_rates_sm3_day = {500.0, 500.0, 5000.0};
        MockWellModel::MockGroupStateHelper::MockPhaseUsage::active_to_canonical = {0, 1, 2};
    }

    Deck deck;
    VFPInjTable vfp_inj_table;
    VFPInjProperties<double> vfp_inj_props;
    VFPProdTable vfp_prod_table;
    VFPProdProperties<double> vfp_prod_props;
    MockWellModel well_model;
    Network::ExtNetwork network;
};

double sm3PerDay(const double value)
{
    return convert::from(value, cubic(meter) / day);
}

BOOST_AUTO_TEST_SUITE(NetworkPressureComputationTests)

BOOST_AUTO_TEST_CASE(gas_injection_pressure_computation)
{
    auto s = NetworkSetup{NetworkScenario::GasInjection};

    // Sanity check to ensure the table is read correctly.
    const auto gasrate = convert::from(5000.0, cubic(meter) / day);
    const auto thp = convert::from(100.0, bars);
    const auto expected_bhp = convert::from(135.406, bars);
    BOOST_CHECK_CLOSE(s.vfp_inj_props.bhp(3, 0.0, 0.0, gasrate, thp), expected_bhp, 1e-7);
    using Comm = Dune::Communication<int>;

    // NetworkPressureComputation stores const references to comm and unit system, hence
    // we need to make sure that their lifetime is longer than the constructor lasts
    auto comm = Comm{};
    auto unit_system = UnitSystem {};
    // Test using mock setup.
    NetworkPressureComputation<MockWellModel, VFPInjProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_inj_props, unit_system, 0, comm);
    const auto [pressures, branch_data] = comp.run();
    BOOST_REQUIRE(pressures.find("G1") != pressures.end());
    const auto expected_pressure = convert::from(463.483, bars);
    BOOST_CHECK_CLOSE(pressures.at("G1"), expected_pressure, 1e-7);
}

BOOST_AUTO_TEST_CASE(water_injection_pressure_computation)
{
    auto s = NetworkSetup{NetworkScenario::WaterInjection};

    // Sanity check to ensure the table is read correctly.
    const auto waterrate = convert::from(50.0, cubic(meter) / day);
    const auto thp = convert::from(20.0, bars);
    const auto expected_bhp = convert::from(21.785, bars);
    BOOST_CHECK_CLOSE(s.vfp_inj_props.bhp(3, waterrate, 0.0, 0.0, thp), expected_bhp, 1e-7);

    // Test using mock setup.
    using Comm = Dune::Communication<int>;
    // NetworkPressureComputation stores const references to comm and unit system, hence
    // we need to make sure that their lifetime is longer than the constructor lasts
    auto comm = Comm{};
    auto unit_system = UnitSystem {};
    NetworkPressureComputation<MockWellModel, VFPInjProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_inj_props, unit_system, 0, comm);
    const auto [pressures, branch_data] = comp.run();
    BOOST_REQUIRE(pressures.find("G1") != pressures.end());
    const auto expected_pressure = convert::from(150.488, bars);
    BOOST_CHECK_CLOSE(pressures.at("G1"), expected_pressure, 1e-7);
}

BOOST_AUTO_TEST_CASE(production_pressure_computation)
{
    auto s = NetworkSetup{NetworkScenario::Production};

    // Sanity check to ensure the table is read correctly.
    const auto oilrate = -convert::from(1000.0, cubic(meter) / day);
    const auto waterrate = oilrate;
    const auto thp = convert::from(30.0, bars);
    const auto expected_bhp = convert::from(51.0, bars);
    BOOST_CHECK_CLOSE(s.vfp_prod_props.bhp(3, waterrate, oilrate, 0.0, thp, 0.0, 0.5, 0.0, false), expected_bhp, 1e-7);

    // Test using mock setup.
    using Comm = Dune::Communication<int>;    // NetworkPressureComputation stores const references to comm and unit system, hence
    // we need to make sure that their lifetime is longer than the constructor lasts
    auto comm = Comm{};
    auto unit_system = UnitSystem {};
    NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_prod_props, unit_system, 0, comm);
    const auto [pressures, branch_data] = comp.run();
    BOOST_REQUIRE(pressures.find("G1") != pressures.end());
    const auto expected_pressure = convert::from(31.0, bars);
    BOOST_CHECK_CLOSE(pressures.at("G1"), expected_pressure, 1e-7);
}

BOOST_AUTO_TEST_CASE(production_pressure_for_other_leaf_inflows)
{
    // The pressures can be calculated for another flow into the leaf nodes than the one in the
    // group state, for example with the rate that a closed well would have.
    auto s = NetworkSetup{NetworkScenario::Production};
    using Comm = Dune::Communication<int>;
    using PressureComputation = NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm>;
    auto comm = Comm{};
    auto unit_system = UnitSystem{};

    auto inflows = PressureComputation(s.well_model, s.network, s.vfp_prod_props, unit_system, 0, comm).leafInflows();
    BOOST_REQUIRE_EQUAL(inflows.size(), 1U);
    BOOST_REQUIRE_EQUAL(inflows.at("G1").size(), 3U);
    BOOST_CHECK_CLOSE(inflows.at("G1")[0], sm3PerDay(500.0), 1e-7);
    BOOST_CHECK_CLOSE(inflows.at("G1")[1], sm3PerDay(500.0), 1e-7);
    BOOST_CHECK_CLOSE(inflows.at("G1")[2], sm3PerDay(5000.0), 1e-7);

    const auto pressure = [&]
    {
        PressureComputation comp(s.well_model, s.network, s.vfp_prod_props, unit_system, 0, comm,
                                 nullptr, {}, &inflows);
        return convert::to(comp.run().first.at("G1"), bars);
    };
    // The same flow gives the pressure of production_pressure_computation, twice the flow needs more.
    BOOST_CHECK_CLOSE(pressure(), 31.0, 1e-7);
    for (auto& rate : inflows.at("G1")) {
        rate *= 2.0;
    }
    BOOST_CHECK_CLOSE(pressure(), 41.0, 1e-7);
}

BOOST_AUTO_TEST_CASE(production_pressure_computation_gas_water)
{
    // Without an oil phase the leaf rates have two entries, water and gas.
    auto s = NetworkSetup{NetworkScenario::Production};
    MockWellModel::MockGroupStateHelper::MockPhaseUsage::active_to_canonical = {0, 2};
    MockWellModel::MockGroupStateHelper::MockGroupState::production_rates_sm3_day = {500.0, 5000.0};

    using Comm = Dune::Communication<int>;
    auto comm = Comm{};
    auto unit_system = UnitSystem{};
    NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_prod_props, unit_system, 0, comm);
    const auto [pressures, branch_data] = comp.run();

    BOOST_CHECK_CLOSE(branch_data.at("G1").water_rate, sm3PerDay(500.0), 1e-7);
    BOOST_CHECK_EQUAL(branch_data.at("G1").oil_rate, 0.0);
    BOOST_CHECK_CLOSE(branch_data.at("G1").gas_rate, sm3PerDay(5000.0), 1e-7);
    // Liquid rate 500 Sm3/d at a water cut of one: 19.22 bar at 10 bar THP
    // and 39.22 bar at 30 bar THP, hence 29.22 bar at 20 bar THP.
    BOOST_REQUIRE(pressures.find("G1") != pressures.end());
    BOOST_CHECK_CLOSE(pressures.at("G1"), convert::from(27.0 + 20.0 / 9.0, bars), 1e-7);
    BOOST_CHECK(comp.invalidNodes().empty());
}

BOOST_AUTO_TEST_CASE(production_pressure_computation_oil_water)
{
    // Without a gas phase the leaf rates have two entries, water and oil.
    auto s = NetworkSetup{NetworkScenario::Production};
    MockWellModel::MockGroupStateHelper::MockPhaseUsage::active_to_canonical = {0, 1};
    MockWellModel::MockGroupStateHelper::MockGroupState::production_rates_sm3_day = {500.0, 500.0};

    using Comm = Dune::Communication<int>;
    auto comm = Comm{};
    auto unit_system = UnitSystem{};
    NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_prod_props, unit_system, 0, comm);
    const auto [pressures, branch_data] = comp.run();

    BOOST_CHECK_CLOSE(branch_data.at("G1").water_rate, sm3PerDay(500.0), 1e-7);
    BOOST_CHECK_CLOSE(branch_data.at("G1").oil_rate, sm3PerDay(500.0), 1e-7);
    BOOST_CHECK_EQUAL(branch_data.at("G1").gas_rate, 0.0);
    // Same liquid rate and water cut as in the three-phase case.
    BOOST_REQUIRE(pressures.find("G1") != pressures.end());
    BOOST_CHECK_CLOSE(pressures.at("G1"), convert::from(31.0, bars), 1e-7);
    BOOST_CHECK(comp.invalidNodes().empty());
}

BOOST_AUTO_TEST_CASE(production_rate_beyond_flow_axis_is_extrapolated)
{
    auto s = NetworkSetup{NetworkScenario::Production};
    // The last flow-axis value is 2000 Sm3/d. At 2500 Sm3/d and 20 bar
    // THP, legacy linear extrapolation gives 45 bar; clamping gives 40 bar.
    MockWellModel::MockGroupStateHelper::MockGroupState::production_rates_sm3_day =
        {0.0, 2500.0, 0.0};

    using Comm = Dune::Communication<int>;
    auto comm = Comm{};
    auto unit_system = UnitSystem{};
    NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_prod_props, unit_system, 0, comm);
    const auto [pressures, branch_data] = comp.run();
    BOOST_REQUIRE(pressures.find("G1") != pressures.end());
    BOOST_CHECK_CLOSE(pressures.at("G1"), convert::from(45.0, bars), 1e-7);
    BOOST_CHECK(comp.invalidNodes().empty());
}

// The tables below use zero-filled cells for (rate, THP) combinations the flow line
// cannot deliver, and their axes do not cover every state the wells may be in during
// network iterations. A network branch lookup must never extrapolate into that region
// (it gives negative pressures) nor accept a zero-filled cell as a node pressure.

BOOST_AUTO_TEST_CASE(gas_injection_rate_beyond_flow_axis)
{
    auto s = NetworkSetup{NetworkScenario::GasInjection};
    // 2.5e6 Sm3/d is beyond the last flow-axis point (2.0e6); a linear extrapolation of the
    // THP=350 row (..., 86.011, 0.000) gives a pressure of about -213 bar.
    MockWellModel::MockGroupStateHelper::MockGroupState::injection_rates_sm3_day = {0.0, 0.0, 2.5e6};

    using Comm = Dune::Communication<int>;
    auto comm = Comm{};
    auto unit_system = UnitSystem {};
    NetworkPressureComputation<MockWellModel, VFPInjProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_inj_props, unit_system, 0, comm);
    const auto [pressures, branch_data] = comp.run();
    BOOST_REQUIRE(pressures.find("G1") != pressures.end());
    // Clamped to the axis end the table gives 0.0 -> no solution: the node is flagged and the
    // placeholder pressure is the upstream (terminal) pressure, never a negative value.
    BOOST_CHECK(pressures.at("M5S") >= unit::atm);
    BOOST_CHECK(pressures.at("G1") >= unit::atm);
    BOOST_CHECK(comp.invalidNodes().count("M5S") == 1);
    BOOST_CHECK(comp.invalidNodes().count("G1") == 1);
}

BOOST_AUTO_TEST_CASE(gas_injection_zero_cell_region)
{
    // At THP=100 bar the table is zero for rates >= 589394 Sm3/d.
    auto s = NetworkSetup{NetworkScenario::GasInjection, convert::from(100.0, bars)};
    MockWellModel::MockGroupStateHelper::MockGroupState::injection_rates_sm3_day = {0.0, 0.0, 6.0e5};

    using Comm = Dune::Communication<int>;
    auto comm = Comm{};
    auto unit_system = UnitSystem {};
    NetworkPressureComputation<MockWellModel, VFPInjProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_inj_props, unit_system, 0, comm);
    const auto [pressures, branch_data] = comp.run();
    BOOST_REQUIRE(pressures.find("G1") != pressures.end());
    BOOST_CHECK(pressures.at("G1") >= unit::atm);
    BOOST_CHECK(comp.invalidNodes().count("M5S") == 1);
    BOOST_CHECK(comp.invalidNodes().count("G1") == 1);
}

BOOST_AUTO_TEST_CASE(gas_injection_thp_below_axis)
{
    // Terminal pressure 20 bar is below the first THP-axis point (50 bar). Extrapolating the
    // first interval gives 68.834 - 0.6*(135.406 - 68.834) = 28.9 bar; clamping to the axis
    // gives the THP=50 row value 68.834 bar.
    auto s = NetworkSetup{NetworkScenario::GasInjection, convert::from(20.0, bars)};

    using Comm = Dune::Communication<int>;
    auto comm = Comm{};
    auto unit_system = UnitSystem {};
    NetworkPressureComputation<MockWellModel, VFPInjProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_inj_props, unit_system, 0, comm);
    const auto [pressures, branch_data] = comp.run();
    BOOST_REQUIRE(pressures.find("G1") != pressures.end());
    BOOST_CHECK_CLOSE(pressures.at("G1"), convert::from(68.834, bars), 1e-7);
    BOOST_CHECK(comp.invalidNodes().empty());
}

BOOST_AUTO_TEST_CASE(water_injection_rate_below_flow_axis)
{
    auto s = NetworkSetup{NetworkScenario::WaterInjection};
    // The first flow-axis value is 50 Sm3/d. A 25 Sm3/d lookup must use
    // that endpoint rather than extrapolating the first interval.
    MockWellModel::MockGroupStateHelper::MockGroupState::injection_rates_sm3_day = {25.0, 0.0, 0.0};

    using Comm = Dune::Communication<int>;
    auto comm = Comm{};
    auto unit_system = UnitSystem{};
    NetworkPressureComputation<MockWellModel, VFPInjProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_inj_props, unit_system, 0, comm);
    const auto [pressures, branch_data] = comp.run();
    BOOST_CHECK_CLOSE(pressures.at("G1"), convert::from(151.785, bars), 1e-7);
    BOOST_CHECK(comp.invalidNodes().empty());
}

BOOST_AUTO_TEST_CASE(water_injection_zero_rate_uses_first_flow_point)
{
    auto s = NetworkSetup{NetworkScenario::WaterInjection};
    MockWellModel::MockGroupStateHelper::MockGroupState::injection_rates_sm3_day = {0.0, 0.0, 0.0};

    using Comm = Dune::Communication<int>;
    auto comm = Comm{};
    auto unit_system = UnitSystem{};
    NetworkPressureComputation<MockWellModel, VFPInjProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_inj_props, unit_system, 0, comm);
    const auto [pressures, branch_data] = comp.run();
    BOOST_CHECK_CLOSE(pressures.at("G1"), convert::from(151.785, bars), 1e-7);
    BOOST_CHECK(comp.invalidNodes().empty());
}

BOOST_AUTO_TEST_CASE(production_node_above_fixed_pressure_is_ignored)
{
    // FIELD sits above the fixed pressure node PLAT-A and has no pressure of
    // its own.  It carries no flow of consequence and must neither affect the
    // solution nor be assigned a pressure.
    auto s = NetworkSetup{NetworkScenario::Production};
    s.network.add_branch(Network::Branch{"PLAT-A", "FIELD", 9999, 0.0});

    using Comm = Dune::Communication<int>;
    auto comm = Comm{};
    auto unit_system = UnitSystem{};
    NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_prod_props, unit_system, 0, comm);
    const auto [pressures, branch_data] = comp.run();
    BOOST_CHECK_CLOSE(pressures.at("G1"), convert::from(31.0, bars), 1e-7);
    BOOST_CHECK_CLOSE(pressures.at("PLAT-A"), convert::from(20.0, bars), 1e-7);
    BOOST_CHECK(pressures.find("FIELD") == pressures.end());
    BOOST_REQUIRE(branch_data.find("PLAT-A") != branch_data.end());
    BOOST_CHECK_EQUAL(branch_data.at("PLAT-A").pressure_drop, 0.0);
}

BOOST_AUTO_TEST_CASE(production_fixed_pressure_node_above_fixed_pressure)
{
    // FIELD has a fixed pressure of its own, above the fixed pressure node
    // PLAT-A.  Both keep their input pressures, whichever order the roots are
    // visited in, and the branch between them reports the difference.
    auto s = NetworkSetup{NetworkScenario::Production};
    s.network.add_branch(Network::Branch{"PLAT-A", "FIELD", 9999, 0.0});
    Network::Node field{"FIELD"};
    field.terminal_pressure(convert::from(10.0, bars));
    s.network.update_node(field);

    using Comm = Dune::Communication<int>;
    auto comm = Comm{};
    auto unit_system = UnitSystem{};
    NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_prod_props, unit_system, 0, comm);
    const auto [pressures, branch_data] = comp.run();
    BOOST_CHECK_CLOSE(pressures.at("G1"), convert::from(31.0, bars), 1e-7);
    BOOST_CHECK_CLOSE(pressures.at("PLAT-A"), convert::from(20.0, bars), 1e-7);
    BOOST_CHECK_CLOSE(pressures.at("FIELD"), convert::from(10.0, bars), 1e-7);
    BOOST_REQUIRE(branch_data.find("PLAT-A") != branch_data.end());
    BOOST_CHECK_CLOSE(branch_data.at("PLAT-A").pressure_drop, convert::from(10.0, bars), 1e-7);
}

BOOST_AUTO_TEST_CASE(production_terminal_pressure_override_replaces_fixed_pressure)
{
    // A reservoir coupling slave takes the pressure of a fixed pressure node from its master.
    // The override must give the same result as a network whose node has that pressure itself,
    // and the nodes below the node must follow it.
    const auto override_pressure = convert::from(30.0, bars);

    using Comm = Dune::Communication<int>;
    auto comm = Comm{};
    auto unit_system = UnitSystem{};

    auto reference = NetworkSetup{NetworkScenario::Production, override_pressure};
    NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm> reference_comp(
        reference.well_model, reference.network, reference.vfp_prod_props, unit_system, 0, comm);
    const auto [reference_pressures, reference_branch_data] = reference_comp.run();

    auto s = NetworkSetup{NetworkScenario::Production};
    const std::map<std::string, double> overrides{{"PLAT-A", override_pressure}};
    NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_prod_props, unit_system, 0, comm, &overrides);
    const auto [pressures, branch_data] = comp.run();

    BOOST_CHECK_CLOSE(pressures.at("PLAT-A"), override_pressure, 1e-7);
    BOOST_REQUIRE(pressures.find("G1") != pressures.end());
    BOOST_CHECK_CLOSE(pressures.at("G1"), reference_pressures.at("G1"), 1e-7);
    // Without the override, the node below is at 31 bar (see production_pressure_computation).
    BOOST_CHECK_GT(pressures.at("G1"), convert::from(31.0, bars));
    BOOST_REQUIRE(branch_data.find("M5S") != branch_data.end());
    BOOST_CHECK_CLOSE(branch_data.at("M5S").pressure_drop,
                      reference_branch_data.at("M5S").pressure_drop, 1e-7);
}

BOOST_AUTO_TEST_CASE(production_terminal_pressure_override_ignored_for_other_nodes)
{
    // Only a node with a fixed pressure of its own can be overridden.  Entries for a node
    // that is computed from the node above it, or for a node not in the network, change nothing.
    using Comm = Dune::Communication<int>;
    auto comm = Comm{};
    auto unit_system = UnitSystem{};

    auto reference = NetworkSetup{NetworkScenario::Production};
    NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm> reference_comp(
        reference.well_model, reference.network, reference.vfp_prod_props, unit_system, 0, comm);
    const auto [reference_pressures, reference_branch_data] = reference_comp.run();

    auto s = NetworkSetup{NetworkScenario::Production};
    const std::map<std::string, double> overrides{{"G1", convert::from(50.0, bars)},
                                                  {"M5S", convert::from(40.0, bars)},
                                                  {"UNKNOWN", convert::from(1.0, bars)}};
    NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm> comp(
        s.well_model, s.network, s.vfp_prod_props, unit_system, 0, comm, &overrides);
    const auto [pressures, branch_data] = comp.run();

    BOOST_REQUIRE_EQUAL(pressures.size(), reference_pressures.size());
    for (const auto& [node, pressure] : reference_pressures) {
        BOOST_REQUIRE(pressures.find(node) != pressures.end());
        BOOST_CHECK_CLOSE(pressures.at(node), pressure, 1e-7);
    }
    BOOST_CHECK_CLOSE(pressures.at("PLAT-A"), convert::from(20.0, bars), 1e-7);
}

BOOST_AUTO_TEST_CASE(node_follows_overridden_node_stops_at_fixed_pressure)
{
    // A is the overridden node.  B has a fixed pressure of its own, below A, with the node G below
    // it.  C has no fixed pressure, below A, with the node H below it.
    Network::ExtNetwork network;
    network.add_branch(Network::Branch{"B", "A", 9999, 0.0});
    network.add_branch(Network::Branch{"G", "B", 9999, 0.0});
    network.add_branch(Network::Branch{"C", "A", 9999, 0.0});
    network.add_branch(Network::Branch{"H", "C", 9999, 0.0});
    for (const auto& [name, bar] : {std::pair<const char*, double>{"A", 20.0}, {"B", 25.0}}) {
        Network::Node node{name};
        node.terminal_pressure(convert::from(bar, bars));
        network.update_node(node);
    }
    const std::map<std::string, double> overrides{{"A", convert::from(30.0, bars)}};

    BOOST_CHECK(nodeFollowsOverriddenNode(network, "A", overrides));
    // B has a fixed pressure of its own, so neither it nor the nodes below it follow A.
    BOOST_CHECK(!nodeFollowsOverriddenNode(network, "B", overrides));
    BOOST_CHECK(!nodeFollowsOverriddenNode(network, "G", overrides));
    // C has none, so C and the nodes below it do.
    BOOST_CHECK(nodeFollowsOverriddenNode(network, "C", overrides));
    BOOST_CHECK(nodeFollowsOverriddenNode(network, "H", overrides));
    // Nothing is overridden.
    BOOST_CHECK(!nodeFollowsOverriddenNode(network, "H", std::map<std::string, double>{}));
}

BOOST_AUTO_TEST_CASE(node_follows_overridden_node_agrees_with_the_pressure_computation)
{
    // The node below follows the overridden node exactly when its pressure changes with the
    // override: not when a node with a fixed pressure of its own lies between them.
    using Comm = Dune::Communication<int>;
    auto comm = Comm{};
    auto unit_system = UnitSystem{};
    const std::map<std::string, double> overrides{{"PLAT-A", convert::from(30.0, bars)}};

    for (const bool middle_node_is_fixed : {true, false}) {
        auto s = NetworkSetup{NetworkScenario::Production};
        // G1 -> M5S (VFP table 3) -> MID -> PLAT-A
        Network::ExtNetwork network;
        network.add_branch(Network::Branch{"G1", "M5S", 9999, 0.0});
        network.add_branch(Network::Branch{"M5S", "MID", 3, 0.0});
        network.add_branch(Network::Branch{"MID", "PLAT-A", 9999, 0.0});
        Network::Node plat{"PLAT-A"};
        plat.terminal_pressure(convert::from(20.0, bars));
        network.update_node(plat);
        if (middle_node_is_fixed) {
            Network::Node mid{"MID"};
            mid.terminal_pressure(convert::from(25.0, bars));
            network.update_node(mid);
        }

        NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm> without(
            s.well_model, network, s.vfp_prod_props, unit_system, 0, comm);
        const auto [pressures, branch_data] = without.run();
        NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm> with(
            s.well_model, network, s.vfp_prod_props, unit_system, 0, comm, &overrides);
        const auto [pressures_override, branch_data_override] = with.run();

        const bool changes = std::abs(pressures_override.at("G1") - pressures.at("G1")) > 1.0;
        BOOST_CHECK_EQUAL(changes, !middle_node_is_fixed);
        BOOST_CHECK_EQUAL(nodeFollowsOverriddenNode(network, "G1", overrides), changes);
    }
}

namespace {
    std::pair<std::map<std::string, double>, std::map<std::string, data::BranchData>>
    runProductionWithGasConsumption(NetworkSetup& s,
                                    const std::map<std::string, double>& consumption_sm3_day)
    {
        auto consumption = std::map<std::string, double>{};
        for (const auto& [node, rate] : consumption_sm3_day) {
            consumption[node] = sm3PerDay(rate);
        }

        using Comm = Dune::Communication<int>;
        const auto comm = Comm{};
        const auto unit_system = UnitSystem{};
        NetworkPressureComputation<MockWellModel, VFPProdProperties<double>, Comm> comp(
            s.well_model, s.network, s.vfp_prod_props, unit_system, 0, comm,
            /*terminal_pressure_overrides=*/nullptr, consumption);
        return comp.run();
    }
} // Anonymous namespace

BOOST_AUTO_TEST_CASE(production_gas_consumption_at_source_node)
{
    // Leaf G1 produces 5000 Sm3/d gas, of which 1000 Sm3/d is consumed at G1.
    auto s = NetworkSetup{NetworkScenario::Production};
    const auto [pressures, branch_data] = runProductionWithGasConsumption(s, {{"G1", 1000.0}});

    BOOST_CHECK_CLOSE(branch_data.at("G1").gas_rate, sm3PerDay(4000.0), 1e-7);
    BOOST_CHECK_CLOSE(branch_data.at("M5S").gas_rate, sm3PerDay(4000.0), 1e-7);
    BOOST_CHECK_CLOSE(branch_data.at("M5S").oil_rate, sm3PerDay(500.0), 1e-7);
    BOOST_CHECK_CLOSE(branch_data.at("M5S").water_rate, sm3PerDay(500.0), 1e-7);
    // The table has a single GOR point, so the pressure is unaffected.
    BOOST_CHECK_CLOSE(pressures.at("G1"), convert::from(31.0, bars), 1e-7);
}

BOOST_AUTO_TEST_CASE(production_gas_consumption_at_intermediate_node)
{
    // Consumption at the non-leaf node M5S affects branch M5S -> PLAT-A
    // only, and adds to the consumption at G1.
    auto s = NetworkSetup{NetworkScenario::Production};
    const auto [pressures, branch_data] =
        runProductionWithGasConsumption(s, {{"G1", 1000.0}, {"M5S", 2000.0}});

    BOOST_CHECK_CLOSE(branch_data.at("G1").gas_rate, sm3PerDay(4000.0), 1e-7);
    BOOST_CHECK_CLOSE(branch_data.at("M5S").gas_rate, sm3PerDay(2000.0), 1e-7);
}

BOOST_AUTO_TEST_CASE(production_gas_consumption_limited_to_available_gas)
{
    auto s = NetworkSetup{NetworkScenario::Production};
    const auto [pressures, branch_data] = runProductionWithGasConsumption(s, {{"G1", 6000.0}});

    BOOST_CHECK_EQUAL(branch_data.at("G1").gas_rate, 0.0);
    BOOST_CHECK_EQUAL(branch_data.at("M5S").gas_rate, 0.0);
    BOOST_CHECK_CLOSE(branch_data.at("M5S").oil_rate, sm3PerDay(500.0), 1e-7);
}

BOOST_AUTO_TEST_CASE(production_gas_import)
{
    // A net import (negative consumption) adds gas at the node.
    auto s = NetworkSetup{NetworkScenario::Production};
    const auto [pressures, branch_data] = runProductionWithGasConsumption(s, {{"M5S", -1500.0}});

    BOOST_CHECK_CLOSE(branch_data.at("G1").gas_rate, sm3PerDay(5000.0), 1e-7);
    BOOST_CHECK_CLOSE(branch_data.at("M5S").gas_rate, sm3PerDay(6500.0), 1e-7);
}

BOOST_AUTO_TEST_CASE(production_gas_consumption_at_unknown_node_is_ignored)
{
    auto s = NetworkSetup{NetworkScenario::Production};
    const auto [pressures, branch_data] = runProductionWithGasConsumption(s, {{"NOT-A-NODE", 1000.0}});

    BOOST_CHECK_CLOSE(branch_data.at("G1").gas_rate, sm3PerDay(5000.0), 1e-7);
    BOOST_CHECK_CLOSE(branch_data.at("M5S").gas_rate, sm3PerDay(5000.0), 1e-7);
}

BOOST_AUTO_TEST_CASE(production_gas_consumption_gas_water)
{
    // The consumption is taken from the gas rate also when gas is the second
    // of two active phases.
    auto s = NetworkSetup{NetworkScenario::Production};
    MockWellModel::MockGroupStateHelper::MockPhaseUsage::active_to_canonical = {0, 2};
    MockWellModel::MockGroupStateHelper::MockGroupState::production_rates_sm3_day = {500.0, 5000.0};
    const auto [pressures, branch_data] = runProductionWithGasConsumption(s, {{"G1", 1000.0}});

    BOOST_CHECK_CLOSE(branch_data.at("G1").gas_rate, sm3PerDay(4000.0), 1e-7);
    BOOST_CHECK_CLOSE(branch_data.at("M5S").gas_rate, sm3PerDay(4000.0), 1e-7);
    BOOST_CHECK_EQUAL(branch_data.at("M5S").oil_rate, 0.0);
    BOOST_CHECK_CLOSE(branch_data.at("M5S").water_rate, sm3PerDay(500.0), 1e-7);
}

BOOST_AUTO_TEST_SUITE_END() // NetworkPressureComputationTests

// ===========================================================================

BOOST_AUTO_TEST_SUITE(NetworkGasConsumptionRates)

namespace {
    Schedule makeSchedule(const std::string& schedule_string)
    {
        const auto deck = Parser{}.parseString(schedule_string);
        EclipseGrid grid(10, 10, 10);
        const TableManager table(deck);
        const FieldPropsManager fp(deck, Phases{true, true, true}, grid, table);
        const Runspec runspec(deck);

        return { deck, grid, fp, NumericalAquifers{}, runspec, std::make_shared<Python>() };
    }

    // Group tree and extended network:
    //
    //   FIELD
    //    |-- PLAT    (node, fixed pressure, not a source)
    //    |    |-- PROD   (source node PROD -> PLAT)
    //    |    |    `-- SUB1   (GEFAC 0.5, not a node)
    //    |    |         `-- SUB2   (GEFAC 0.8, not a node)
    //    |    |-- L2     (source node L2 -> PLAT)
    //    |    `-- MAN    (not a node)
    //    |-- OTHER  (not a node)
    //    `-- GX     (not a node)
    std::string consumptionDeck(const std::string& gconsump)
    {
        return R"(
START
 1 JAN 2026 /
RUNSPEC
NETWORK
 4 3 /

SCHEDULE

GRUPTREE
 'PLAT'  'FIELD' /
 'OTHER' 'FIELD' /
 'GX'    'FIELD' /
 'PROD'  'PLAT'  /
 'L2'    'PLAT'  /
 'MAN'   'PLAT'  /
 'SUB1'  'PROD'  /
 'SUB2'  'SUB1'  /
/

GEFAC
 'SUB1' 0.5 'YES' /
 'SUB2' 0.8 'YES' /
/

BRANPROP
 'PROD'  'PLAT'  9999 /
 'L2'    'PLAT'  9999 /
/

NODEPROP
 'PLAT'  50.0 /
 'PROD'  1*   /
 'L2'    1*   /
/
)" + gconsump + R"(
TSTEP
 1 /
)";
    }

    std::map<std::string, double>
    consumptionRates(const Schedule& schedule)
    {
        const auto st = SummaryState{TimeService::now(), 0.0};
        return networkGasConsumptionRates<double>(schedule[0].network(), schedule[0], st);
    }
} // Anonymous namespace

BOOST_AUTO_TEST_CASE(Item4_Defaulted_And_Named)
{
    const auto schedule = makeSchedule(consumptionDeck(R"(
GCONSUMP
-- Group   Consumption  Import  Node
  'PROD'   1000.0       200.0   1* /           -- source node: 800
  'SUB1'   100.0        1*      1* /           -- below source PROD: 0.5*100 = 50
  'SUB2'   100.0        1*      1* /           -- below source PROD: 0.8*0.5*100 = 40
  'PLAT'   3000.0       1*      1* /           -- not a source node: ignored
  'MAN'    500.0        1*      1* /           -- nearest node PLAT is not a source: ignored
  'L2'     400.0        1*      'NO-NODES' /   -- excluded from the network
  'OTHER'  700.0        1*      'PLAT' /       -- named non-source node: 700
  'GX'     50.0         1*      'PROD' /       -- named source node: 50
/
)"));

    const auto rates = consumptionRates(schedule);

    BOOST_CHECK_EQUAL(rates.size(), std::size_t{2});
    BOOST_REQUIRE(rates.count("PROD") == 1);
    BOOST_REQUIRE(rates.count("PLAT") == 1);
    BOOST_CHECK_CLOSE(rates.at("PROD"), sm3PerDay(800.0 + 50.0 + 40.0 + 50.0), 1e-10);
    BOOST_CHECK_CLOSE(rates.at("PLAT"), sm3PerDay(700.0), 1e-10);
}

BOOST_AUTO_TEST_CASE(Item4_Names_Own_Non_Source_Node)
{
    const auto schedule = makeSchedule(consumptionDeck(R"(
GCONSUMP
-- Group   Consumption  Import  Node
  'PLAT'   3000.0       1000.0  'PLAT' /
/
)"));

    const auto rates = consumptionRates(schedule);

    BOOST_CHECK_EQUAL(rates.size(), std::size_t{1});
    BOOST_CHECK_CLOSE(rates.at("PLAT"), sm3PerDay(2000.0), 1e-10);
}

BOOST_AUTO_TEST_CASE(No_Network)
{
    const auto schedule = makeSchedule(R"(
START
 1 JAN 2026 /
SCHEDULE
GRUPTREE
 'PROD'  'FIELD' /
/
GCONSUMP
 'PROD'  1000.0 /
/
TSTEP
 1 /
)");

    BOOST_CHECK(consumptionRates(schedule).empty());
}

BOOST_AUTO_TEST_SUITE_END() // NetworkGasConsumptionRates
