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

#define BOOST_TEST_MODULE TestHysteresisConsistencyChecks
#define BOOST_TEST_NO_MAIN

#include <boost/test/unit_test.hpp>

#include <opm/simulators/utils/satfunc/HysteresisConsistencyChecks.hpp>

#include <opm/grid/CpGrid.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>

#include <dune/common/parallel/mpihelper.hh>

#include <cstddef>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>

#include <fmt/format.h>

namespace {

    bool init_unit_test_func()
    {
        return true;
    }

    using Scalar = double;
    using CheckMgr = Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>;
    using ViolationLevel = CheckMgr::ViolationLevel;

    constexpr auto root = 0;
    constexpr auto numSamplePoints = std::size_t{1};
    const auto localToGlobal = [](const int) { return std::size_t{0}; };

    // Drainage (SATNUM = 1) and imbibition (IMBNUM = 2) tables are equal:
    // SWL = 0.15, SGCR = 0.05, SOWCR = 0.15.
    Opm::Deck makeDeck(std::string_view ehystr, std::string_view epsSpec)
    {
        return Opm::Parser{}.parseString(fmt::format(R"(RUNSPEC
DIMENS
 1 1 1 /
OIL
GAS
WATER
TABDIMS
 2 /
ENDSCALE
/
SATOPTS
 'HYSTER' /
GRID
DXV
 100 /
DYV
 100 /
DZV
 5 /
DEPTHZ
 4*2000 /
PERMX
 100 /
PERMY
 100 /
PERMZ
 10 /
PORO
 0.3 /
PROPS
EHYSTR
 {} /
SGOF
 0.00  0.0  1.0 0.0
 0.05  0.0  0.8 0.0
 0.85  1.0  0.0 0.0
/
 0.00  0.0  1.0 0.0
 0.05  0.0  0.8 0.0
 0.85  1.0  0.0 0.0
/
SWOF
 0.15  0.0  1.0 0.0
 0.85  0.8  0.0 0.0
 1.0   1.0  0.0 0.0
/
 0.15  0.0  1.0 0.0
 0.85  0.8  0.0 0.0
 1.0   1.0  0.0 0.0
/
{}
REGIONS
SATNUM
 1 /
IMBNUM
 2 /
END
)", ehystr, epsSpec));
    }

    std::pair<Dune::CpGrid, Opm::EclipseState>
    setup(std::string_view epsSpec, std::string_view ehystr = "1* 2 1* 1* KR")
    {
        auto ret = std::pair<Dune::CpGrid, Opm::EclipseState> {
            std::piecewise_construct,
            std::forward_as_tuple(),
            std::forward_as_tuple(makeDeck(ehystr, epsSpec))
        };

        auto& [cpgrid, es] = ret;

        cpgrid.processEclipseFormat(&es.getInputGrid(), &es,
                                    /* periodic_extension = */ false,
                                    /* turn_normals = */       false,
                                    /* clip_z = */             false,
                                    /* pinchActive = */        false);

        return ret;
    }

    std::string report(const CheckMgr& checkMgr, const ViolationLevel level)
    {
        auto msg = std::string{};
        checkMgr.reportFailures(level, [&msg](std::string_view record)
                                { msg += fmt::format("{}\n", record); });
        return msg;
    }

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(Applicability)
{
    // Carlson model, relative permeability only: no Killough model.
    BOOST_CHECK(! CheckMgr::isApplicable(setup("", "1* 0 1* 1* KR").second));

    // Killough model for the non-wetting phase.
    BOOST_CHECK(CheckMgr::isApplicable(setup("", "1* 2 1* 1* KR").second));

    // Killough model for capillary pressure.
    BOOST_CHECK(CheckMgr::isApplicable(setup("", "1* 0 1* 1* PC").second));
}

BOOST_AUTO_TEST_CASE(Consistent_EndPoints)
{
    const auto& [grid, es] = setup(R"(
SWL
 0.3 /
ISWL
 0.3 /
)");

    auto checkMgr = CheckMgr(numSamplePoints, es, localToGlobal);
    checkMgr.collectFailuresTo(root)
        .run(grid.leafGridView(), [](const auto&) { return 0; });

    BOOST_CHECK_MESSAGE(! checkMgr.anyFailedStandardChecks(),
                        "There must not be any failed checks at the standard level");
    BOOST_CHECK_MESSAGE(! checkMgr.anyFailedCriticalChecks(),
                        "There must not be any failed checks at the critical level");
}

BOOST_AUTO_TEST_CASE(Drainage_SWL_Above_Imbibition)
{
    // Scaled drainage SWL, imbibition SWL from the table (0.15).
    const auto& [grid, es] = setup(R"(
SWL
 0.3 /
)");

    auto checkMgr = CheckMgr(numSamplePoints, es, localToGlobal);
    checkMgr.collectFailuresTo(root)
        .run(grid.leafGridView(), [](const auto&) { return 0; });

    BOOST_CHECK_MESSAGE(checkMgr.anyFailedCriticalChecks(),
                        "There must be failed checks at the critical level");
    BOOST_CHECK_MESSAGE(checkMgr.anyFailedStandardChecks(),
                        "There must be failed checks at the standard level");

    BOOST_CHECK_EQUAL(report(checkMgr, ViolationLevel::Critical), R"(Consistency Problem:
  Killough hysteresis, gas-oil: imbibition critical gas saturation not below drainage (both including connate water)
  SGCR + SWL <= ISGCR + ISWL
  Total Violations: 1

List of Violations
+------------+---------------+---------------+---------------+---------------+
| Grid Block | SWL           | SGCR          | ISWL          | ISGCR         |
+------------+---------------+---------------+---------------+---------------+
| (1, 1, 1)  |  3.000000e-01 |  5.000000e-02 |  1.500000e-01 |  5.000000e-02 |
+------------+---------------+---------------+---------------+---------------+


)");

    BOOST_CHECK_EQUAL(report(checkMgr, ViolationLevel::Standard), R"(Consistency Problem:
  Killough hysteresis: imbibition connate water saturation equal to drainage
  ISWL = SWL
  Total Violations: 1

List of Violations
+------------+---------------+---------------+
| Grid Block | SWL           | ISWL          |
+------------+---------------+---------------+
| (1, 1, 1)  |  3.000000e-01 |  1.500000e-01 |
+------------+---------------+---------------+


)");
}

BOOST_AUTO_TEST_CASE(Drainage_SWL_Below_Imbibition)
{
    // Imbibition critical gas saturation above drainage: warning only.
    const auto& [grid, es] = setup(R"(
SWL
 0.1 /
)");

    auto checkMgr = CheckMgr(numSamplePoints, es, localToGlobal);
    checkMgr.collectFailuresTo(root)
        .run(grid.leafGridView(), [](const auto&) { return 0; });

    BOOST_CHECK_MESSAGE(! checkMgr.anyFailedCriticalChecks(),
                        "There must not be any failed checks at the critical level");
    BOOST_CHECK_MESSAGE(checkMgr.anyFailedStandardChecks(),
                        "There must be failed checks at the standard level");
}

BOOST_AUTO_TEST_CASE(Imbibition_SOWCR_Below_Drainage)
{
    const auto& [grid, es] = setup(R"(
ISOWCR
 0.1 /
)");

    auto checkMgr = CheckMgr(numSamplePoints, es, localToGlobal);
    checkMgr.collectFailuresTo(root)
        .run(grid.leafGridView(), [](const auto&) { return 0; });

    BOOST_CHECK_MESSAGE(! checkMgr.anyFailedStandardChecks(),
                        "There must not be any failed checks at the standard level");

    BOOST_CHECK_EQUAL(report(checkMgr, ViolationLevel::Critical), R"(Consistency Problem:
  Killough hysteresis, oil-water: imbibition critical oil saturation not below drainage
  SOWCR <= ISOWCR
  Total Violations: 1

List of Violations
+------------+---------------+---------------+
| Grid Block | SOWCR         | ISOWCR        |
+------------+---------------+---------------+
| (1, 1, 1)  |  1.500000e-01 |  1.000000e-01 |
+------------+---------------+---------------+


)");
}

int main(int argc, char** argv)
{
    Dune::MPIHelper::instance(argc, argv);

    return boost::unit_test::unit_test_main(&init_unit_test_func, argc, argv);
}
