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

    constexpr auto root = 0;
    constexpr auto numSamplePoints = std::size_t{1};

    // Grid with nx cells in a row.
    std::string gridSection(const int nx)
    {
        return fmt::format(R"(GRID
DXV
 {0}*100 /
DYV
 100 /
DZV
 5 /
DEPTHZ
 {1}*2000 /
PERMX
 {0}*100 /
PERMY
 {0}*100 /
PERMZ
 {0}*10 /
PORO
 {0}*0.3 /
)", nx, 2 * (nx + 1));
    }

    // Three-phase deck.  The tables have SWL = 0.15 and SOWCR = 0.15;
    // SGCR is 0.02 in table 1 and 0.05 in table 2.
    Opm::Deck makeDeck(std::string_view epsSpec,
                       std::string_view regions,
                       std::string_view ehystr = "1* 2 1* 1* KR",
                       const int nx = 1)
    {
        return Opm::Parser{}.parseString(fmt::format(R"(RUNSPEC
DIMENS
 {3} 1 1 /
OIL
GAS
WATER
TABDIMS
 2 /
ENDSCALE
/
SATOPTS
 'HYSTER' /
{4}
PROPS
EHYSTR
 {0} /
SGOF
 0.00  0.0  1.0 0.0
 0.02  0.0  0.9 0.0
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
{1}
REGIONS
{2}
END
)", ehystr, epsSpec, regions, nx, gridSection(nx)));
    }

    // Gas-water deck with SWL = 0.15 and SGCR = 0.05.
    Opm::Deck makeGasWaterDeck(std::string_view epsSpec)
    {
        return Opm::Parser{}.parseString(fmt::format(R"(RUNSPEC
DIMENS
 1 1 1 /
GAS
WATER
TABDIMS
 1 /
ENDSCALE
/
SATOPTS
 'HYSTER' /
{1}
PROPS
EHYSTR
 1* 2 1* 1* KR /
SGFN
 0.00  0.0  0.0
 0.05  0.0  0.0
 0.85  1.0  0.0
/
SWFN
 0.15  0.0  0.0
 1.0   1.0  0.0
/
{0}
REGIONS
SATNUM
 1 /
IMBNUM
 1 /
END
)", epsSpec, gridSection(1)));
    }

    std::pair<Dune::CpGrid, Opm::EclipseState> setup(const Opm::Deck& deck)
    {
        auto ret = std::pair<Dune::CpGrid, Opm::EclipseState> {
            std::piecewise_construct,
            std::forward_as_tuple(),
            std::forward_as_tuple(deck)
        };

        auto& [cpgrid, es] = ret;

        cpgrid.processEclipseFormat(&es.getInputGrid(), &es,
                                    /* periodic_extension = */ false,
                                    /* turn_normals = */       false,
                                    /* clip_z = */             false,
                                    /* pinchActive = */        false);

        return ret;
    }

    std::pair<Dune::CpGrid, Opm::EclipseState>
    setup(std::string_view epsSpec,
          std::string_view regions = "SATNUM\n 1 /\nIMBNUM\n 1 /")
    {
        return setup(makeDeck(epsSpec, regions));
    }

    // Cells in a row: the point ID is the cell index.
    void run(CheckMgr& checkMgr, const Dune::CpGrid& grid)
    {
        const auto& gv = grid.leafGridView();
        checkMgr.collectFailuresTo(root)
            .run(gv, [&gv](const auto& elem)
                 { return static_cast<int>(gv.indexSet().index(elem)); });
    }

    CheckMgr::LocalToGlobal identity()
    {
        return [](const int cellIdx) { return static_cast<std::size_t>(cellIdx); };
    }

    std::string failures(const CheckMgr& checkMgr)
    {
        auto msg = std::string{};
        checkMgr.reportFailures([&msg](std::string_view record)
                                { msg += fmt::format("{}\n", record); });
        return msg;
    }

    std::string warnings(const CheckMgr& checkMgr)
    {
        auto msg = std::string{};
        checkMgr.reportWarnings([&msg](std::string_view record)
                                { msg += fmt::format("{}\n", record); });
        return msg;
    }

    bool contains(const std::string& text, std::string_view part)
    {
        return text.find(part) != std::string::npos;
    }

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(Applicability)
{
    // Carlson model, relative permeability only: no Killough model.
    BOOST_CHECK(! CheckMgr::isApplicable(setup(makeDeck("", "", "1* 0 1* 1* KR")).second));

    // Killough model for the non-wetting phase.
    BOOST_CHECK(CheckMgr::isApplicable(setup(makeDeck("", "", "1* 2 1* 1* KR")).second));

    // Killough model for capillary pressure.
    BOOST_CHECK(CheckMgr::isApplicable(setup(makeDeck("", "", "1* 0 1* 1* PC")).second));
}

BOOST_AUTO_TEST_CASE(Consistent_EndPoints)
{
    const auto& [grid, es] = setup(R"(
SWL
 0.3 /
ISWL
 0.3 /
)");

    auto checkMgr = CheckMgr(numSamplePoints, es, identity());
    run(checkMgr, grid);

    BOOST_CHECK(! checkMgr.anyFailedCriticalChecks());
    BOOST_CHECK(! checkMgr.anyWarnings());
    BOOST_CHECK(checkMgr.suggestedFix().empty());
}

BOOST_AUTO_TEST_CASE(Drainage_SWL_Above_Imbibition)
{
    // Scaled drainage SWL, imbibition SWL from the table (0.15).
    const auto& [grid, es] = setup(R"(
SWL
 0.3 /
)");

    auto checkMgr = CheckMgr(numSamplePoints, es, identity());
    run(checkMgr, grid);

    BOOST_CHECK(checkMgr.anyFailedCriticalChecks());
    BOOST_CHECK(checkMgr.anyWarnings());

    BOOST_CHECK_EQUAL(failures(checkMgr), R"(Consistency Problem:
  Killough hysteresis, gas-oil, SATNUM/IMBNUM: imbibition critical gas saturation not below drainage (both including connate water)
  SGCR + SWL <= ISGCR + ISWL
  Total Violations: 1

List of Violations
+------------+---------------+---------------+---------------+---------------+
| Grid Block | SWL           | SGCR          | ISWL          | ISGCR         |
+------------+---------------+---------------+---------------+---------------+
| (1, 1, 1)  |  3.000000e-01 |  2.000000e-02 |  1.500000e-01 |  2.000000e-02 |
+------------+---------------+---------------+---------------+---------------+


)");

    // The fix is to copy the connate water saturation, not the critical
    // gas saturation.
    const auto fix = checkMgr.suggestedFix();
    BOOST_CHECK_MESSAGE(contains(fix, "SWL ISWL /"), fix);
    BOOST_CHECK_MESSAGE(contains(fix, "SGU ISGU /"), fix);
    BOOST_CHECK_MESSAGE(! contains(fix, "SGCR ISGCR"), fix);
    BOOST_CHECK_MESSAGE(! contains(fix, "SOWCR ISOWCR"), fix);
}

BOOST_AUTO_TEST_CASE(Connate_Water_Warning_Is_Compact)
{
    // Imbibition critical gas saturation above drainage: warning only, for
    // the first cell and the number of further cells.
    const auto& [grid, es] = setup(makeDeck(R"(
SWL
 0.15 0.1 0.12 /
)", "SATNUM\n 3*1 /\nIMBNUM\n 3*1 /", "1* 2 1* 1* KR", 3));

    auto checkMgr = CheckMgr(numSamplePoints, es, identity());
    run(checkMgr, grid);

    BOOST_CHECK(! checkMgr.anyFailedCriticalChecks());
    BOOST_CHECK(checkMgr.anyWarnings());

    BOOST_CHECK_EQUAL(warnings(checkMgr),
                      "Killough hysteresis, SATNUM/IMBNUM: the imbibition connate water "
                      "saturation differs from the drainage one in cell (2, 1, 1) "
                      "(SWL = 0.1, ISWL = 0.15) and in 1 further cell.\n");

    const auto fix = checkMgr.suggestedFix();
    BOOST_CHECK_MESSAGE(contains(fix, "SWL ISWL /"), fix);
}

BOOST_AUTO_TEST_CASE(Imbibition_SOWCR_Below_Drainage)
{
    const auto& [grid, es] = setup(R"(
ISOWCR
 0.1 /
)");

    auto checkMgr = CheckMgr(numSamplePoints, es, identity());
    run(checkMgr, grid);

    BOOST_CHECK(! checkMgr.anyWarnings());

    BOOST_CHECK_EQUAL(failures(checkMgr), R"(Consistency Problem:
  Killough hysteresis, oil-water, SATNUM/IMBNUM: imbibition critical oil saturation not below drainage
  SOWCR <= ISOWCR
  Total Violations: 1

List of Violations
+------------+---------------+---------------+
| Grid Block | SOWCR         | ISOWCR        |
+------------+---------------+---------------+
| (1, 1, 1)  |  1.500000e-01 |  1.000000e-01 |
+------------+---------------+---------------+


)");

    const auto fix = checkMgr.suggestedFix();
    BOOST_CHECK_MESSAGE(contains(fix, "SOWCR ISOWCR /"), fix);
    BOOST_CHECK_MESSAGE(! contains(fix, "SWL ISWL"), fix);
}

BOOST_AUTO_TEST_CASE(Small_Negative_Gap_Is_Critical)
{
    {
        const auto& [grid, es] = setup(R"(
ISOWCR
 0.1499995 /
)");

        auto checkMgr = CheckMgr(numSamplePoints, es, identity());
        run(checkMgr, grid);

        BOOST_CHECK(checkMgr.anyFailedCriticalChecks());
    }

    {
        // The drainage SOWCR from the table is 1 - 0.85, which differs from
        // 0.15 by round-off only: not a violation.
        const auto& [grid, es] = setup(R"(
ISOWCR
 0.15 /
)");

        auto checkMgr = CheckMgr(numSamplePoints, es, identity());
        run(checkMgr, grid);

        BOOST_CHECK(! checkMgr.anyFailedCriticalChecks());
    }
}

BOOST_AUTO_TEST_CASE(Omitted_IMBNUM_Defaults_To_One)
{
    // Drainage table 2 (SGCR = 0.05), imbibition table 1 (SGCR = 0.02).
    const auto& [grid, es] = setup("", "SATNUM\n 2 /");

    auto checkMgr = CheckMgr(numSamplePoints, es, identity());
    run(checkMgr, grid);

    BOOST_CHECK(checkMgr.anyFailedCriticalChecks());

    const auto fix = checkMgr.suggestedFix();
    BOOST_CHECK_MESSAGE(contains(fix, "SGCR ISGCR /"), fix);
}

BOOST_AUTO_TEST_CASE(Directional_Pair_Only)
{
    // SATNUM/IMBNUM is consistent, KRNUMX/IMBNUMX is not.
    const auto& [grid, es] = setup("", R"(
SATNUM
 2 /
IMBNUM
 2 /
KRNUMX
 2 /
IMBNUMX
 1 /
)");

    auto checkMgr = CheckMgr(numSamplePoints, es, identity());
    run(checkMgr, grid);

    BOOST_CHECK(checkMgr.anyFailedCriticalChecks());

    const auto msg = failures(checkMgr);
    BOOST_CHECK_MESSAGE(contains(msg, "gas-oil, KRNUMX/IMBNUMX:"), msg);
    BOOST_CHECK_MESSAGE(! contains(msg, "SATNUM/IMBNUM:"), msg);
}

BOOST_AUTO_TEST_CASE(Gas_Water)
{
    {
        const auto& [grid, es] = setup(makeGasWaterDeck(R"(
ISGCR
 0.02 /
)"));

        auto checkMgr = CheckMgr(numSamplePoints, es, identity());
        run(checkMgr, grid);

        BOOST_CHECK_EQUAL(failures(checkMgr), R"(Consistency Problem:
  Killough hysteresis, gas-water, SATNUM/IMBNUM: imbibition critical gas saturation not below drainage
  SGCR <= ISGCR
  Total Violations: 1

List of Violations
+------------+---------------+---------------+
| Grid Block | SGCR          | ISGCR         |
+------------+---------------+---------------+
| (1, 1, 1)  |  5.000000e-02 |  2.000000e-02 |
+------------+---------------+---------------+


)");

        const auto fix = checkMgr.suggestedFix();
        BOOST_CHECK_MESSAGE(contains(fix, "SGCR ISGCR /"), fix);
    }

    {
        // Consistent critical gas saturations.  The connate water check
        // applies to oil only, so a different ISWL gives no warning.
        const auto& [grid, es] = setup(makeGasWaterDeck(R"(
ISGCR
 0.08 /
ISWL
 0.2 /
)"));

        auto checkMgr = CheckMgr(numSamplePoints, es, identity());
        run(checkMgr, grid);

        BOOST_CHECK(! checkMgr.anyFailedCriticalChecks());
        BOOST_CHECK(! checkMgr.anyWarnings());
    }
}

int main(int argc, char** argv)
{
    Dune::MPIHelper::instance(argc, argv);

    return boost::unit_test::unit_test_main(&init_unit_test_func, argc, argv);
}
