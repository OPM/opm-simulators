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

#define BOOST_TEST_MODULE NetworkInjectionSystemTests

#include <opm/simulators/wells/NetworkInjectionSystem.hpp>

#include <opm/common/utility/platform_dependent/disable_warnings.h>
#include <boost/test/unit_test.hpp>
#include <opm/common/utility/platform_dependent/reenable_warnings.h>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Schedule/VFPInjTable.hpp>
#include <opm/input/eclipse/Units/Units.hpp>
#include <opm/input/eclipse/Units/UnitSystem.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <random>
#include <string>
#include <vector>

using namespace Opm;
using namespace Opm::NetworkSolve;

namespace {

using System = InjectionSystem<double>;
using Control = System::Control;

constexpr double bar = unit::barsa;
constexpr double sm3_day = unit::cubic(unit::meter) / unit::day;

constexpr Parameters<double> kParams{1e-3, 100};

// The tables of opm-tests/network/GNETINJE_GAS-01.DATA: 1 for the wells, 2 for
// the flowline M5S -> M5N and 3 for PLAT-A -> M5S.
const std::string kTables = R"(
VFPINJ
      1        2011         GAS /
-- gas rates Sm3/d
    5000   42642   92830  168113  243396  368868  494340  619811
  745283  870755  996226 1121698 1247170 1498113 1749057 2000000 /
-- Tubing head pressure [bar]
  50.00 100.00 150.00 200.00 250.00 300.00 350.00 400.00
 450.00 500.00 /
  1   71.916  71.436  69.906  65.520  58.044  32.523   0.000
   0.000   0.000   0.000   0.000   0.000   0.000   0.000
   0.000   0.000 /
  2  148.936 148.783 148.181 146.416 143.591 136.308 125.221
 109.013  84.309  33.054   0.000   0.000   0.000   0.000
   0.000   0.000 /
  3  223.875 223.824 223.518 222.519 220.866 216.643 210.493
 202.241 191.582 178.067 160.870 138.369 106.524   0.000
   0.000   0.000 /
  4  292.521 292.511 292.307 291.583 290.369 287.238 282.709
 276.721 269.214 260.055 249.100 236.105 220.723 180.046
 111.512   0.000 /
  5  356.485 356.465 356.302 355.710 354.690 352.069 348.274
 343.287 337.085 329.619 320.806 310.596 298.855 270.132
 232.423 180.015 /
  6  417.573 417.471 417.328 416.798 415.900 413.565 410.188
 405.762 400.274 393.685 385.994 377.130 367.053 342.950
 312.850 275.232 /
  7  476.662 476.560 476.427 475.948 475.111 472.959 469.858
 465.789 460.760 454.742 447.714 439.687 430.578 409.026
 382.638 350.712 /
  8  534.424 534.322 534.200 533.741 532.966 530.946 528.029
 524.214 519.502 513.882 507.323 499.836 491.401 471.501
 447.388 418.644 /
  9  591.218 591.126 591.004 590.565 589.821 587.903 585.129
 581.508 577.030 571.695 565.494 558.415 550.438 531.742
 509.190 482.537 /
 10  647.287 647.185 647.063 646.645 645.931 644.085 641.422
 637.954 633.660 628.560 622.624 615.851 608.242 590.443
 569.053 543.900 /
VFPINJ
      2        288.0         GAS /
-- gas rates Sm3/d
    5000   35227   85606  135985  186364  236742  287121  337500
  387879  488636  589394  690151  790909  891667  992424 1193939
 1395454 1596969 1798485 2000000 /
-- Tubing head pressure [bar]
  50.00 100.00 150.00 200.00 250.00 300.00 350.00 400.00
 450.00 500.00 /
  1   56.550  55.729  52.618  46.743  36.548  12.637   0.000
   0.000   0.000   0.000   0.000   0.000   0.000   0.000
   0.000   0.000   0.000   0.000   0.000   0.000 /
  2  112.720 112.299 110.960 108.660 105.290 100.711  94.706
  86.919  76.702  40.155   0.000   0.000   0.000   0.000
   0.000   0.000   0.000   0.000   0.000   0.000 /
  3  168.848 168.470 167.584 166.126 164.042 161.299 157.864
 153.685 148.684 135.832 117.872  91.120  34.507   0.000
   0.000   0.000   0.000   0.000   0.000   0.000 /
  4  224.533 224.166 223.453 222.297 220.688 218.593 216.001
 212.890 209.251 200.254 188.731 174.172 155.694 131.383
  95.743   0.000   0.000   0.000   0.000   0.000 /
  5  279.786 279.451 278.814 277.820 276.438 274.645 272.442
 269.828 266.772 259.330 250.021 238.659 225.008 208.689
 189.033 133.046   0.000   0.000   0.000   0.000 /
  6  334.758 334.434 333.861 332.954 331.712 330.103 328.126
 325.783 323.061 316.473 308.287 298.437 286.816 273.252
 257.527 218.085 161.644   0.000   0.000   0.000 /
  7  389.535 389.233 388.693 387.861 386.706 385.215 383.390
 381.230 378.724 372.666 365.192 356.250 345.774 333.678
 319.854 286.363 243.130 184.314  71.043   0.000 /
  8  444.183 443.902 443.384 442.596 441.505 440.101 438.384
 436.353 434.010 428.340 421.352 413.025 403.305 392.149
 379.480 349.273 311.592 264.320 202.058  94.587 /
  9  498.745 498.464 497.978 497.222 496.174 494.846 493.215
 491.282 489.046 483.657 477.037 469.164 459.994 449.497
 437.638 409.580 375.150 333.246 281.740 215.288 /
 10  553.220 552.961 552.486 551.762 550.758 549.472 547.906
 546.049 543.910 538.748 532.408 524.881 516.133 506.143
 494.878 468.364 436.137 397.516 351.346 295.402 /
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

struct Tables
{
    Tables()
    {
        const auto deck = Parser{}.parseString(kTables);
        for (const auto& keyword : deck.getKeywordList("VFPINJ")) {
            tables.push_back(std::make_unique<VFPInjTable>(*keyword, UnitSystem{UnitSystem::UnitType::UNIT_TYPE_METRIC}));
            props.addTable(*tables.back());
        }
    }

    std::vector<std::unique_ptr<VFPInjTable>> tables;
    VFPInjProperties<double> props;
};

// The network of the deck: PLAT-A -> M5S -> {G1, M5N -> F1}, four wells under
// one group target. Inflow lines as in a simulation of it.
struct GasNetwork : Tables
{
    System system(const std::optional<double> target) const
    {
        System s(props, Phase::GAS);
        const int plat = s.addNode({"PLAT-A", -1, NoTable, 1.0, 340.0 * bar});
        const int m5s = s.addNode({"M5S", plat, 3});
        const int g1 = s.addNode({"G1", m5s});
        const int m5n = s.addNode({"M5N", m5s, 2});
        const int f1 = s.addNode({"F1", m5n});
        if (target.has_value()) {
            s.addGroup({"FIELD", -1, 1.0, *target * sm3_day});
        }
        const auto add = [&](const std::string& name, const int node, const double pi, const double shutin) {
            System::Well w;
            w.name = name;
            w.node = node;
            w.group = target.has_value() ? 0 : -1;
            w.takes_share = target.has_value();
            w.guide_rate = 1.0;
            w.vfp_table = 1;
            w.ipr_b = pi * sm3_day / bar;
            w.ipr_a = w.ipr_b * shutin * bar;
            w.rate_limit = 1.0e6 * sm3_day;
            w.bhp_limit = 425.0 * bar;
            s.addWell(std::move(w));
        };
        add("F-1H", f1, 1.4e6, 295.02);
        add("F-2H", f1, 1.5e6, 294.92);
        add("G-3H", g1, 2.2e6, 295.19);
        add("G-4H", g1, 2.0e6, 295.10);
        s.finalize();
        return s;
    }
};

System plainWells(const VFPInjProperties<double>& props,
                  const std::vector<std::pair<double, double>>& rate_limit_and_guide)
{
    System s(props, Phase::GAS);
    for (const auto& [limit, guide] : rate_limit_and_guide) {
        System::Well w;
        w.group = 0;
        w.takes_share = true;
        w.guide_rate = guide;
        w.rate_limit = limit;
        s.addWell(std::move(w));
    }
    return s;
}

double total(const std::vector<double>& q)
{
    double sum = 0.0;
    for (const auto e : q) {
        sum += e;
    }
    return sum;
}

} // namespace

BOOST_AUTO_TEST_CASE(GroupSharesByGuideRate)
{
    const Tables t;
    auto s = plainWells(t.props, {{100.0, 1.0}, {100.0, 3.0}});
    s.addGroup({"G", -1, 1.0, 40.0});
    s.finalize();
    const auto a = s.allocate(std::vector<double>{});
    BOOST_CHECK_CLOSE(a.rate[0], 10.0, 1e-10);
    BOOST_CHECK_CLOSE(a.rate[1], 30.0, 1e-10);
    BOOST_CHECK(a.control[0] == Control::Grup && a.control[1] == Control::Grup);
    BOOST_CHECK_CLOSE(a.offer[0], 10.0, 1e-10);
    BOOST_CHECK_CLOSE(a.weight[1], 3.0, 1e-10);
}

BOOST_AUTO_TEST_CASE(GroupMakesUpForALimitedWell)
{
    const Tables t;
    // The second well reaches its limit; the others share the rest.
    auto s = plainWells(t.props, {{100.0, 1.0}, {20.0, 3.0}, {100.0, 1.0}});
    s.addGroup({"G", -1, 1.0, 100.0});
    s.finalize();
    const auto a = s.allocate(std::vector<double>{});
    BOOST_CHECK_CLOSE(a.rate[0], 40.0, 1e-10);
    BOOST_CHECK_CLOSE(a.rate[1], 20.0, 1e-10);
    BOOST_CHECK_CLOSE(a.rate[2], 40.0, 1e-10);
    BOOST_CHECK(a.control[1] == Control::Rate);
    BOOST_CHECK_CLOSE(a.group_rate[0], 100.0, 1e-10);
    // The group would give it more than it takes.
    BOOST_CHECK_CLOSE(a.offer[1], 120.0, 1e-10);
}

BOOST_AUTO_TEST_CASE(WellsWithoutGuideRate)
{
    const Tables t;
    // The first two take the target: nothing for the third.
    auto s = plainWells(t.props, {{100.0, 1.0}, {100.0, 1.0}, {100.0, 0.0}});
    s.addGroup({"G", -1, 1.0, 150.0});
    s.finalize();
    const auto a = s.allocate(std::vector<double>{});
    BOOST_CHECK_CLOSE(a.rate[0], 75.0, 1e-10);
    BOOST_CHECK_SMALL(a.rate[2], 1e-14);
    BOOST_CHECK(a.control[2] == Control::Grup);
    // It does not follow the group's other wells either.
    BOOST_CHECK_SMALL(s.allocationTangent(a, {0.0, 0.0, 1.0})[2], 1e-14);

    // They can't: it takes what they leave, and they stay on their own limits.
    auto s2 = plainWells(t.props, {{60.0, 1.0}, {50.0, 1.0}, {100.0, 0.0}, {100.0, 0.0}});
    s2.addGroup({"G", -1, 1.0, 150.0});
    s2.finalize();
    const auto b = s2.allocate(std::vector<double>{});
    BOOST_CHECK_CLOSE(b.rate[0], 60.0, 1e-10);
    BOOST_CHECK_CLOSE(b.rate[1], 50.0, 1e-10);
    BOOST_CHECK_CLOSE(b.rate[2], 20.0, 1e-10);
    BOOST_CHECK_CLOSE(b.rate[3], 20.0, 1e-10);
    BOOST_CHECK(b.control[0] == Control::Rate && b.control[2] == Control::Grup);
    BOOST_CHECK_CLOSE(b.group_rate[0], 150.0, 1e-10);
    const auto dq = s2.allocationTangent(b, {1.0, 0.0, 0.0, 0.0});
    BOOST_CHECK_CLOSE(dq[2], -0.5, 1e-10);

    // All of them without one: equal shares.
    auto s3 = plainWells(t.props, {{60.0, 0.0}, {50.0, 0.0}});
    s3.addGroup({"G", -1, 1.0, 80.0});
    s3.finalize();
    const auto c = s3.allocate(std::vector<double>{});
    BOOST_CHECK_CLOSE(c.rate[0], 40.0, 1e-10);
    BOOST_CHECK_CLOSE(c.rate[1], 40.0, 1e-10);
}

BOOST_AUTO_TEST_CASE(WellsThatCannotInject)
{
    const Tables t;
    // The last one has no capacity and no guide rate (its potential is zero at
    // the network's pressure). It must not change what the others are offered:
    // an offer below a well's rate would have it put on the group by its own solve.
    auto s = plainWells(t.props, {{30.0, 2.0}, {20.0, 1.0}, {0.0, 0.0}});
    s.addGroup({"G", -1, 1.0, 100.0});
    s.finalize();
    const auto a = s.allocate(std::vector<double>{});
    BOOST_CHECK_CLOSE(a.rate[0], 30.0, 1e-10);
    BOOST_CHECK_CLOSE(a.rate[1], 20.0, 1e-10);
    BOOST_CHECK_SMALL(a.rate[2], 1e-14);
    BOOST_CHECK(a.control[0] == Control::Rate && a.control[1] == Control::Rate);
    BOOST_CHECK(a.control[2] == Control::Rate);
    BOOST_CHECK_CLOSE(a.offer[0], 80.0, 1e-10);
    BOOST_CHECK_CLOSE(a.offer[1], 70.0, 1e-10);
    for (int w = 0; w < s.numWells(); ++w) {
        BOOST_CHECK_GE(a.offer[w], a.rate[w]);
    }
}

BOOST_AUTO_TEST_CASE(TargetBeyondTheWells)
{
    const Tables t;
    auto s = plainWells(t.props, {{30.0, 1.0}, {20.0, 3.0}});
    s.addGroup({"G", -1, 1.0, 100.0});
    s.finalize();
    const auto a = s.allocate(std::vector<double>{});
    BOOST_CHECK_CLOSE(a.rate[0], 30.0, 1e-10);
    BOOST_CHECK_CLOSE(a.rate[1], 20.0, 1e-10);
    BOOST_CHECK_CLOSE(a.offer[0], 80.0, 1e-10);
    BOOST_CHECK_SMALL(a.weight[0] + a.weight[1], 1e-14);
}

BOOST_AUTO_TEST_CASE(WellsWithoutAShareAndChildGroupsCountFirst)
{
    const Tables t;
    System s(t.props, Phase::GAS);
    const int field = s.addGroup({"FIELD", -1, 1.0, 100.0});
    const int child = s.addGroup({"CHILD", field, 0.5, 30.0});
    const auto add = [&s](const int group, const bool share, const double limit, const double efficiency) {
        System::Well w;
        w.group = group;
        w.takes_share = share;
        w.guide_rate = 1.0;
        w.group_efficiency = efficiency;
        w.rate_limit = limit;
        s.addWell(std::move(w));
    };
    add(field, true, 1000.0, 1.0);
    add(field, false, 25.0, 1.0);    // on its own limit, counts 25
    add(child, true, 1000.0, 1.0);   // holds its own group's 30, counts 15
    add(field, true, 1000.0, 0.5);   // same guide rate, half the weight
    s.finalize();
    const auto a = s.allocate(std::vector<double>{});
    // 100 - 25 - 15 = 60 = (1 + 0.5) lambda
    BOOST_CHECK_CLOSE(a.rate[0], 40.0, 1e-10);
    BOOST_CHECK_CLOSE(a.rate[1], 25.0, 1e-10);
    BOOST_CHECK_CLOSE(a.rate[2], 30.0, 1e-10);
    BOOST_CHECK_CLOSE(a.rate[3], 40.0, 1e-10);
    BOOST_CHECK_CLOSE(a.group_rate[field], 100.0, 1e-10);

    // A change in the limited well is made up for by the two on the group.
    const auto dq = s.allocationTangent(a, {0.0, 1.0, 0.0, 0.0});
    BOOST_CHECK_CLOSE(dq[0], -2.0 / 3.0, 1e-10);
    BOOST_CHECK_CLOSE(dq[1], 1.0, 1e-10);
    BOOST_CHECK_SMALL(dq[2], 1e-14);
    BOOST_CHECK_CLOSE(dq[3], -2.0 / 3.0, 1e-10);
}

BOOST_AUTO_TEST_CASE(NothingLeftToShare)
{
    const Tables t;
    auto s = plainWells(t.props, {{100.0, 1.0}, {100.0, 1.0}});
    System::Well own;
    own.group = 0;
    own.fixed_rate = 50.0;
    s.addWell(own);
    s.addGroup({"G", -1, 1.0, 40.0});
    s.finalize();
    const auto a = s.allocate(std::vector<double>{});
    BOOST_CHECK_SMALL(a.rate[0], 1e-14);
    BOOST_CHECK_SMALL(a.rate[1], 1e-14);
    BOOST_CHECK_CLOSE(a.rate[2], 50.0, 1e-10);
    const auto dq = s.allocationTangent(a, {0.0, 0.0, 1.0});
    BOOST_CHECK_SMALL(dq[0], 1e-14);
}

BOOST_AUTO_TEST_CASE(ThpCapacityIsTheCrossing)
{
    const GasNetwork net;
    const auto s = net.system(std::nullopt);
    for (const double p : {120.0, 195.0, 203.0, 207.0, 221.0, 240.0, 260.0}) {
        std::vector<double> x(s.size(), p * bar);
        for (int w = 0; w < s.numWells(); ++w) {
            const auto cap = s.capacity(w, x);
            const auto& well = s.wells()[w];
            if (cap.control != Control::Thp || cap.rate == 0.0) {
                continue;
            }
            const double bhp_ipr = (cap.rate + well.ipr_a) / well.ipr_b;
            const double bhp_vfp = net.props.bhp(1, 0.0, 0.0, cap.rate, p * bar);
            BOOST_CHECK_SMALL((bhp_ipr - bhp_vfp) / bar, 1e-8);
            // and its slope
            const double h = 1e-3 * bar;
            auto up = x, down = x;
            up[well.node] += h;
            down[well.node] -= h;
            const double dq = (s.capacity(w, up).rate - s.capacity(w, down).rate) / (2 * h);
            BOOST_CHECK_CLOSE(cap.slope, dq, 1e-3);
        }
    }
    // Too low a pressure to inject at all.
    const std::vector<double> low(s.size(), 120.0 * bar);
    BOOST_CHECK_SMALL(s.capacity(0, low).rate, 1e-14);
    // High enough that the rate limit takes over.
    const std::vector<double> high(s.size(), 300.0 * bar);
    BOOST_CHECK(s.capacity(0, high).control == Control::Rate);
}

BOOST_AUTO_TEST_CASE(JacobianMatchesDifferences)
{
    const GasNetwork net;
    const std::vector<std::vector<double>> states{
        {340.0, 209.4, 209.4, 204.4, 204.4},     // everything on thp
        {340.0, 221.7, 221.7, 205.5, 205.5},     // some wells on the group
        {340.0, 364.0, 364.0, 388.0, 388.0},     // all on the group
        {340.0, 230.0, 226.0, 215.0, 203.0},     // not a solution
        {340.0, 600.0, 120.0, 30.0, 210.0},      // off the tables
    };
    for (const auto& target : {std::optional<double>{}, std::optional<double>{1.0e6},
                               std::optional<double>{1.5e6}, std::optional<double>{1.9e6}}) {
        auto s = net.system(target);
        for (auto x : states) {
            for (auto& p : x) {
                p *= bar;
            }
            const auto J = s.jacobian(x);
            for (int j = 0; j < s.size(); ++j) {
                const double h = 1e-4 * bar;
                auto up = x, down = x;
                up[j] += h;
                down[j] -= h;
                const auto r_up = s.residual(up), r_down = s.residual(down);
                for (int i = 0; i < s.size(); ++i) {
                    const double fd = (r_up[i] - r_down[i]) / (2 * h);
                    BOOST_CHECK_SMALL((J(i, j) - fd) * bar, 1e-4 * (1.0 + std::abs(fd) * bar));
                }
            }
        }
    }
}

// Reference: an independent solve of the same network by nested bisection.
BOOST_AUTO_TEST_CASE(GasNetworkReferenceSolutions)
{
    struct Case { std::optional<double> target; double total, m5s, m5n; };
    const GasNetwork net;
    for (const auto& c : {Case{1.0e6, 1.0e6, 364.58, 388.07},
                          Case{1.3e6, 1.3e6, 296.40, 298.11},
                          Case{1.5e6, 1.5e6, 221.65, 205.45},
                          // more than the network carries
                          Case{1.5836e6, 1.5260e6, 209.45, 204.36},
                          Case{1.903e6, 1.5260e6, 209.45, 204.36},
                          Case{std::nullopt, 1.5260e6, 209.45, 204.36}}) {
        auto s = net.system(c.target);
        const auto result = solveInjection(s, s.staticPressures(), kParams);
        BOOST_REQUIRE(result.converged);
        BOOST_CHECK_CLOSE(total(result.well_rate) / sm3_day, c.total, 0.02);
        BOOST_CHECK_SMALL(result.node_pressure[1] / bar - c.m5s, 0.02);
        BOOST_CHECK_SMALL(result.node_pressure[3] / bar - c.m5n, 0.02);
        BOOST_CHECK_SMALL((result.node_pressure[2] - result.node_pressure[1]) / bar, 2e-3);
    }
}

BOOST_AUTO_TEST_CASE(GasNetworkFromAnyStart)
{
    const GasNetwork net;
    std::mt19937 gen(1);
    std::uniform_real_distribution<double> pressure(1.0, 550.0);
    for (const auto& target : {std::optional<double>{1.0e6}, std::optional<double>{1.5e6},
                               std::optional<double>{1.5836e6}, std::optional<double>{1.903e6},
                               std::optional<double>{}}) {
        int worst = 0;
        std::optional<std::vector<double>> solution;
        for (int i = 0; i < 200; ++i) {
            auto s = net.system(target);
            std::vector<double> x(s.size());
            for (auto& p : x) {
                p = pressure(gen) * bar;
            }
            const auto result = solve(s, x, kParams, LineSearch{});
            BOOST_REQUIRE(result.converged);
            worst = std::max(worst, result.iterations);
            if (!solution.has_value()) {
                solution = result.node_pressure;
            }
            for (std::size_t n = 0; n < x.size(); ++n) {
                BOOST_CHECK_SMALL((result.node_pressure[n] - (*solution)[n]) / bar, 5e-3);
            }
        }
        BOOST_TEST_MESSAGE("target " << target.value_or(-1.0) << ": at most " << worst << " iterations");
    }
}

BOOST_AUTO_TEST_CASE(FixedPressureBelowTheRoot)
{
    // M5N held at a pressure of its own: its wells see that pressure, and their
    // flow still goes through the branch above M5S.
    const GasNetwork net;
    System s(net.props, Phase::GAS);
    const int plat = s.addNode({"PLAT-A", -1, NoTable, 1.0, 340.0 * bar});
    const int m5s = s.addNode({"M5S", plat, 3});
    const int m5n = s.addNode({"M5N", m5s, 2, 1.0, 206.0 * bar});
    System::Well w;
    w.name = "F-1H";
    w.node = m5n;
    w.vfp_table = 1;
    w.ipr_b = 1.4e6 * sm3_day / bar;
    w.ipr_a = w.ipr_b * 295.02 * bar;
    w.rate_limit = 1.0e6 * sm3_day;
    s.addWell(w);
    s.finalize();
    const auto result = solveInjection(s, s.staticPressures(), kParams);
    BOOST_REQUIRE(result.converged);
    BOOST_CHECK_CLOSE(result.node_pressure[m5n] / bar, 206.0, 1e-9);
    BOOST_CHECK_GT(result.well_rate[0], 0.0);
    BOOST_CHECK_CLOSE(result.node_pressure[m5s],
                      net.props.bhp(3, 0.0, 0.0, result.well_rate[0], 340.0 * bar), 1e-3);
}
