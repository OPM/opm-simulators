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

#define BOOST_TEST_MODULE RestartSaturationPrecision

#include <boost/test/unit_test.hpp>

#include <opm/io/eclipse/EclOutput.hpp>

#include <opm/simulators/utils/ParallelRestart.hpp>

#include "TemporaryDirectory.hpp"

#include <limits>
#include <string>
#include <vector>

namespace {

using Opm::RestartSaturationPrecision;

std::string file(const Opm::TemporaryDirectory& dir, const std::string& name)
{
    return (dir.path() / name).string();
}

RestartSaturationPrecision precision(const std::string& filename, const int step)
{
    return Opm::restartSaturationPrecision(filename, step);
}

const std::vector<double> swatDouble {0.3, 1.0 - 5.0e-7};
const std::vector<double> sgasDouble {0.2, 0.0};
const std::vector<float>  swatFloat  {0.3f, 1.0f};
const std::vector<float>  sgasFloat  {0.2f, 0.0f};

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(UnifiedFileOneStepEachPrecision)
{
    const Opm::TemporaryDirectory dir("opm-rst-precision");
    const auto filename = file(dir, "CASE.UNRST");
    {
        Opm::EclIO::EclOutput out(filename, /*formatted=*/false);

        out.write("SEQNUM", std::vector<int>{3});
        out.write("PRESSURE", std::vector<float>{200.0f, 210.0f});
        out.write("SWAT", swatDouble);
        out.write("SGAS", sgasDouble);

        out.write("SEQNUM", std::vector<int>{4});
        out.write("PRESSURE", std::vector<float>{200.0f, 210.0f});
        out.write("SWAT", swatFloat);
        out.write("SGAS", sgasFloat);
    }

    BOOST_CHECK(precision(filename, 3) == RestartSaturationPrecision::Double);
    BOOST_CHECK(precision(filename, 4) == RestartSaturationPrecision::Single);

    // A report step that is not in the file
    BOOST_CHECK(precision(filename, 5) == RestartSaturationPrecision::Single);
}

BOOST_AUTO_TEST_CASE(MixedPrecision)
{
    const Opm::TemporaryDirectory dir("opm-rst-precision");
    const auto filename = file(dir, "CASE.UNRST");
    {
        Opm::EclIO::EclOutput out(filename, /*formatted=*/false);

        out.write("SEQNUM", std::vector<int>{1});
        out.write("SWAT", swatDouble);
        out.write("SGAS", sgasFloat);
    }

    BOOST_CHECK(precision(filename, 1) == RestartSaturationPrecision::Single);
}

BOOST_AUTO_TEST_CASE(OnlyWaterSaturation)
{
    const Opm::TemporaryDirectory dir("opm-rst-precision");
    const auto filename = file(dir, "CASE.UNRST");
    {
        Opm::EclIO::EclOutput out(filename, /*formatted=*/false);

        out.write("SEQNUM", std::vector<int>{1});
        out.write("SWAT", swatDouble);
    }

    BOOST_CHECK(precision(filename, 1) == RestartSaturationPrecision::Double);
}

BOOST_AUTO_TEST_CASE(NoSaturations)
{
    const Opm::TemporaryDirectory dir("opm-rst-precision");
    const auto filename = file(dir, "CASE.UNRST");
    {
        Opm::EclIO::EclOutput out(filename, /*formatted=*/false);

        out.write("SEQNUM", std::vector<int>{1});
        out.write("PRESSURE", std::vector<double>{200.0, 210.0});
    }

    BOOST_CHECK(precision(filename, 1) == RestartSaturationPrecision::Single);
}

BOOST_AUTO_TEST_CASE(SolventSaturation)
{
    const Opm::TemporaryDirectory dir("opm-rst-precision");
    const auto filename = file(dir, "CASE.UNRST");
    {
        Opm::EclIO::EclOutput out(filename, /*formatted=*/false);

        out.write("SEQNUM", std::vector<int>{1});
        out.write("SWAT", swatDouble);
        out.write("SGAS", sgasDouble);
        out.write("SSOLVENT", std::vector<float>{0.1f, 0.0f});

        out.write("SEQNUM", std::vector<int>{2});
        out.write("SWAT", swatDouble);
        out.write("SGAS", sgasDouble);
        out.write("SSOLVENT", std::vector<double>{0.1, 0.0});

        out.write("SEQNUM", std::vector<int>{3});
        out.write("SWAT", swatDouble);
        out.write("SGAS", sgasDouble);
        out.write("SSOL", std::vector<float>{0.1f, 0.0f});
    }

    BOOST_CHECK(precision(filename, 1) == RestartSaturationPrecision::Single);
    BOOST_CHECK(precision(filename, 2) == RestartSaturationPrecision::Double);
    BOOST_CHECK(precision(filename, 3) == RestartSaturationPrecision::Single);
}

BOOST_AUTO_TEST_CASE(FormattedFile)
{
    const Opm::TemporaryDirectory dir("opm-rst-precision");
    const auto filename = file(dir, "CASE.FUNRST");
    {
        Opm::EclIO::EclOutput out(filename, /*formatted=*/true);

        out.write("SEQNUM", std::vector<int>{1});
        out.write("SWAT", swatDouble);
        out.write("SGAS", sgasDouble);

        out.write("SEQNUM", std::vector<int>{2});
        out.write("SWAT", swatFloat);
        out.write("SGAS", sgasFloat);
    }

    BOOST_CHECK(precision(filename, 1) == RestartSaturationPrecision::FormattedDouble);
    BOOST_CHECK(precision(filename, 2) == RestartSaturationPrecision::Single);
}

BOOST_AUTO_TEST_CASE(SeparateFiles)
{
    const Opm::TemporaryDirectory dir("opm-rst-precision");
    {
        Opm::EclIO::EclOutput out(file(dir, "CASE.X0003"), /*formatted=*/false);

        out.write("SEQNUM", std::vector<int>{3});
        out.write("SWAT", swatDouble);
        out.write("SGAS", sgasDouble);
    }

    // The report step comes from the file name when there is no SEQNUM
    {
        Opm::EclIO::EclOutput out(file(dir, "CASE.X0005"), /*formatted=*/false);

        out.write("SWAT", swatDouble);
        out.write("SGAS", sgasDouble);
    }

    BOOST_CHECK(precision(file(dir, "CASE.X0003"), 3) == RestartSaturationPrecision::Double);
    BOOST_CHECK(precision(file(dir, "CASE.X0005"), 5) == RestartSaturationPrecision::Double);

    // Step 0 was not written
    BOOST_CHECK(precision(file(dir, "CASE.X0000"), 0) == RestartSaturationPrecision::Single);
}

BOOST_AUTO_TEST_CASE(ToleranceDouble)
{
    using Opm::restartSaturationTolerance;

    const auto single = restartSaturationTolerance<double>(RestartSaturationPrecision::Single);
    const auto formatted = restartSaturationTolerance<double>(RestartSaturationPrecision::FormattedDouble);
    const auto unformatted = restartSaturationTolerance<double>(RestartSaturationPrecision::Double);

    BOOST_CHECK_EQUAL(single, 1.0e-6);
    BOOST_CHECK_EQUAL(formatted, 1.0e-13);
    BOOST_CHECK_EQUAL(unformatted, 10 * std::numeric_limits<double>::epsilon());

    // Trace oil of 5e-7 is kept from both double-precision files, and
    // 5e-14 only from an unformatted one.
    BOOST_CHECK(5.0e-7 < single);
    BOOST_CHECK(5.0e-7 >= formatted);
    BOOST_CHECK(5.0e-14 < formatted);
    BOOST_CHECK(5.0e-14 >= unformatted);
}

BOOST_AUTO_TEST_CASE(ToleranceFloat)
{
    using Opm::restartSaturationTolerance;

    // Ten epsilons of float are about 1.2e-6, so all cases are capped at
    // the single-precision cut-off.
    for (const auto precision : {RestartSaturationPrecision::Single,
                                 RestartSaturationPrecision::FormattedDouble,
                                 RestartSaturationPrecision::Double})
    {
        BOOST_CHECK_EQUAL(restartSaturationTolerance<float>(precision), 1.0e-6f);
    }
}
