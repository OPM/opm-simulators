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
#ifndef OPM_PRE_POST_TIMINGS_HPP
#define OPM_PRE_POST_TIMINGS_HPP

#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <fmt/format.h>

#include <array>
#include <chrono>
#include <string>
#include <vector>

/// Breakdown of the "Pre/post step" time (beginTimeStep/endTimeStep) for the
/// performance report, accumulated per process and reported as the max, mean
/// and min over the ranks, so that work and waiting can be told apart.
namespace Opm::PrePostTimings {

enum Item {
    BeginTimeStep,
    WellBeginStep,
    WellTesting,
    EndTimeStep,
    WellEndStep,
    SummaryEval,
    SumWellData,
    SumWBP,
    SumGroupNetwork,
    SumCellData,
    SumCollect,
    SumInplace,
    SumEval,
    SumEvalSummary,
    SumEvalUDQ,
    SumEvalBcast,
    Actions,
    ActWellPI,
    ActPython,
    ActApply,
    WellPotentials,
    NumItems
};

struct Entry
{
    double seconds = 0.0;
    long calls = 0;
    long count = 0;   ///< Item-specific count, e.g. wells tested.
};

inline std::array<Entry, NumItems>& entries()
{
    static std::array<Entry, NumItems> e{};
    return e;
}

inline void addCount(const Item item, const long n = 1)
{
    entries()[item].count += n;
}

/// Adds the time between construction and destruction to an item.
class Scope
{
public:
    explicit Scope(const Item item)
        : item_(item), start_(std::chrono::steady_clock::now())
    {}
    ~Scope()
    {
        auto& e = entries()[item_];
        e.seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count();
        ++e.calls;
    }
    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;

private:
    Item item_;
    std::chrono::steady_clock::time_point start_;
};

/// Collective: every rank must call it. Returns the report on every rank.
inline std::string report(const Parallel::Communication& comm)
{
    const auto& e = entries();
    std::vector<double> mx(NumItems), mn(NumItems), sum(NumItems), cnt(NumItems), calls(NumItems);
    for (int i = 0; i < NumItems; ++i) {
        mx[i] = mn[i] = sum[i] = e[i].seconds;
        cnt[i] = static_cast<double>(e[i].count);
        calls[i] = static_cast<double>(e[i].calls);
    }
    comm.max(mx.data(), NumItems);
    comm.min(mn.data(), NumItems);
    comm.sum(sum.data(), NumItems);
    comm.sum(cnt.data(), NumItems);
    comm.max(calls.data(), NumItems);

    struct Line { Item item; const char* label; };
    constexpr std::array<Line, NumItems> lines{{
        {BeginTimeStep,  "  Begin time step:"},
        {WellBeginStep,  "    Well model:"},
        {WellTesting,    "      Well testing:"},
        {EndTimeStep,    "  End time step:"},
        {WellEndStep,    "    Well model:"},
        {SummaryEval,    "    Summary evaluation:"},
        {SumWellData,    "      Well data:"},
        {SumWBP,         "      Well block avg. pressures:"},
        {SumGroupNetwork, "      Group/network/aquifer:"},
        {SumCellData,    "      Local cell data:"},
        {SumCollect,     "      Collect on I/O rank:"},
        {SumInplace,     "      In place (FIP):"},
        {SumEval,        "      Summary::eval (+UDQ):"},
        {SumEvalSummary, "        Summary::eval (I/O rank):"},
        {SumEvalUDQ,     "        UDQ eval (I/O rank):"},
        {SumEvalBcast,   "        Summary state bcast:"},
        {Actions,        "    Actions (ACTIONX/PYACTION):"},
        {ActWellPI,      "      Well PI for actions:"},
        {ActPython,      "      PYACTION run (+schedule):"},
        {ActApply,       "      Apply simulator update:"},
        {WellPotentials, "  Well potentials (in both):"},
    }};
    const double n = static_cast<double>(comm.size());
    std::string out = fmt::format("{:<34}{:>9} {:>9} {:>9}\n",
                                  "Pre/post step breakdown:", "max", "mean", "min");
    for (const auto& [item, label] : lines) {
        if (!(mx[item] > 0.0)) {
            continue;
        }
        out += fmt::format("{:<34}{:9.2f} {:9.2f} {:9.2f} s  ({:.0f} calls", label,
                           mx[item], sum[item] / n, mn[item], calls[item]);
        if (item == WellTesting) {
            out += fmt::format(", {:.0f} wells tested", cnt[item]);
        }
        out += ")\n";
    }
    return out;
}

} // namespace Opm::PrePostTimings

#endif // OPM_PRE_POST_TIMINGS_HPP
