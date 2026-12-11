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

#define BOOST_TEST_MODULE PrePostTimings
#include <boost/test/unit_test.hpp>

#include "MpiFixture.hpp"

#include <opm/simulators/utils/PrePostTimings.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <chrono>
#include <stdexcept>
#include <string>
#include <thread>

BOOST_GLOBAL_FIXTURE(MPIFixture);

namespace PPT = Opm::PrePostTimings;

namespace {

Opm::Parallel::Communication comm()
{
    return Opm::Parallel::Communication{Dune::MPIHelper::getCommunicator()};
}

bool contains(const std::string& text, const std::string& part)
{
    return text.find(part) != std::string::npos;
}

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(ScopeRecordsWhenUnwinding)
{
    PPT::reset();
    BOOST_CHECK_THROW({
        PPT::Scope scope(PPT::Actions);
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
        throw std::runtime_error("action failed");
    }, std::runtime_error);

    const auto& e = PPT::entries()[PPT::Actions];
    BOOST_CHECK_EQUAL(e.calls, 1);
    BOOST_CHECK_GE(e.seconds, 2.0e-3);
}

BOOST_AUTO_TEST_CASE(ResetClearsAll)
{
    PPT::reset();
    {
        PPT::Scope scope(PPT::WellTesting);
    }
    PPT::addCount(PPT::WellTesting, 3);
    PPT::entries()[PPT::SummaryEval].seconds = 1.0;

    PPT::reset();
    for (const auto& e : PPT::entries()) {
        BOOST_CHECK_EQUAL(e.seconds, 0.0);
        BOOST_CHECK_EQUAL(e.calls, 0);
        BOOST_CHECK_EQUAL(e.count, 0);
    }

    // Only the header is left.
    const auto out = PPT::report(comm());
    BOOST_CHECK(contains(out, "Pre/post step breakdown:"));
    BOOST_CHECK_EQUAL(out.find('\n'), out.size() - 1);
}

BOOST_AUTO_TEST_CASE(ReduceOverRanks)
{
    const auto c = comm();
    const int size = c.size();
    const int rank = c.rank();

    // Rank r spends r+1 seconds in r+1 calls and tests r+1 wells.
    PPT::reset();
    auto& e = PPT::entries()[PPT::WellTesting];
    e.seconds = rank + 1.0;
    e.calls = rank + 1;
    e.count = rank + 1;

    const auto r = PPT::reduce(c);
    BOOST_CHECK_EQUAL(r.max[PPT::WellTesting], static_cast<double>(size));
    BOOST_CHECK_EQUAL(r.min[PPT::WellTesting], 1.0);
    BOOST_CHECK_CLOSE(r.mean[PPT::WellTesting], (size + 1) / 2.0, 1.0e-12);
    BOOST_CHECK_EQUAL(r.calls[PPT::WellTesting], static_cast<double>(size));
    BOOST_CHECK_EQUAL(r.count[PPT::WellTesting], size * (size + 1) / 2.0);

    for (int i = 0; i < PPT::NumItems; ++i) {
        if (i == PPT::WellTesting) {
            continue;
        }
        BOOST_CHECK_EQUAL(r.max[i], 0.0);
        BOOST_CHECK_EQUAL(r.mean[i], 0.0);
        BOOST_CHECK_EQUAL(r.min[i], 0.0);
        BOOST_CHECK_EQUAL(r.count[i], 0.0);
        BOOST_CHECK_EQUAL(r.calls[i], 0.0);
    }

    // Every rank gets the same report.
    const auto out = PPT::format(r);
    BOOST_CHECK(contains(out, "Well testing:"));
    BOOST_CHECK(contains(out, fmt::format("({} calls, {} wells tested)",
                                          size, size * (size + 1) / 2)));
    PPT::reset();
}

BOOST_AUTO_TEST_CASE(TimeOnOneRankIsReported)
{
    // An item with time on rank 0 only is reported with min zero.
    const auto c = comm();
    PPT::reset();
    if (c.rank() == 0) {
        PPT::entries()[PPT::ActPython].seconds = 4.0;
        PPT::entries()[PPT::ActPython].calls = 2;
    }

    const auto r = PPT::reduce(c);
    BOOST_CHECK_EQUAL(r.max[PPT::ActPython], 4.0);
    BOOST_CHECK_EQUAL(r.min[PPT::ActPython], c.size() == 1 ? 4.0 : 0.0);
    BOOST_CHECK_CLOSE(r.mean[PPT::ActPython], 4.0 / c.size(), 1.0e-12);
    BOOST_CHECK(contains(PPT::format(r), "PYACTION run (+schedule):"));
    PPT::reset();
}

BOOST_AUTO_TEST_CASE(ZeroItemsAreSkipped)
{
    PPT::Reduced r;
    r.max[PPT::SummaryEval] = 1.5;
    r.mean[PPT::SummaryEval] = 1.0;
    r.min[PPT::SummaryEval] = 0.5;
    r.calls[PPT::SummaryEval] = 10;
    // Calls without measurable time are not reported.
    r.calls[PPT::Actions] = 10;

    const auto out = PPT::format(r);
    BOOST_CHECK(contains(out, "Summary evaluation:"));
    BOOST_CHECK(contains(out, "1.50      1.00      0.50 s  (10 calls)"));
    BOOST_CHECK(!contains(out, "Actions"));
    BOOST_CHECK(!contains(out, "Well testing:"));
    BOOST_CHECK(!contains(out, "Well potentials"));

    // The header and one line.
    BOOST_CHECK_EQUAL(std::count(out.begin(), out.end(), '\n'), 2);
}
