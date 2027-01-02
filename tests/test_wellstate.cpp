/*
  Copyright 2018 Equinor ASA.

  This file is part of the Open Porous Media Project (OPM).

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

#define BOOST_TEST_MODULE WellStateFIBOTest

#include <boost/test/unit_test.hpp>

#include "MpiFixture.hpp"

#include <opm/common/ErrorMacros.hpp>
#include <opm/common/utility/TimeService.hpp>

#include <opm/input/eclipse/EclipseState/EclipseState.hpp>

#include <opm/input/eclipse/Python/Python.hpp>

#include <opm/input/eclipse/Schedule/Group/Group.hpp>
#include <opm/input/eclipse/Schedule/Group/GuideRate.hpp>
#include <opm/input/eclipse/Schedule/MSW/WellSegments.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/SummaryState.hpp>
#include <opm/input/eclipse/Schedule/UDQ/UDQConfig.hpp>
#include <opm/input/eclipse/Schedule/UDQ/UDQParams.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Schedule/Well/WellConnections.hpp>

#include <opm/material/fluidsystems/PhaseUsageInfo.hpp>
#include <opm/material/fluidsystems/BlackOilDefaultFluidSystemIndices.hpp>

#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <opm/simulators/wells/GlobalWellInfo.hpp>
#include <opm/simulators/wells/GroupState.hpp>
#include <opm/simulators/wells/GroupStateHelper.hpp>
#include <opm/simulators/wells/ParallelWellInfo.hpp>
#include <opm/simulators/wells/PerfData.hpp>
#include <opm/simulators/wells/PerforationData.hpp>
#include <opm/simulators/wells/SegmentState.hpp>
#include <opm/simulators/wells/SingleWellState.hpp>
#include <opm/simulators/wells/WellContainer.hpp>
#include <opm/simulators/wells/WellState.hpp>

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/grid/GridHelpers.hpp>
#include <opm/grid/GridManager.hpp>

#include <dune/common/parallel/mpihelper.hh>

#include <opm/input/eclipse/Deck/Deck.hpp>

#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Parser/ParseContext.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <ctime>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

BOOST_GLOBAL_FIXTURE(MPIFixture);

struct Setup
{
    using IndexTraits = Opm::BlackOilDefaultFluidSystemIndices;

    Setup(const std::string& filename)
        : Setup(Opm::Parser{}.parseFile(filename))
    {}

    Setup(const Opm::Deck& deck)
        : es   (deck)
        , pu   ()
        , grid (es.getInputGrid())
        , sched(deck, es, std::make_shared<Opm::Python>())
        , st   { sched.getStartTime(),
                 es.runspec().udqParams().undefinedValue() }
    {
        pu.initFromState(es);
        initWellPerfData();
    }

    void initWellPerfData()
    {
        const auto& wells = sched.getWells(0);
        const auto& cartDims = Opm::UgGridHelpers::cartDims(*grid.c_grid());
        const int* compressed_to_cartesian = Opm::UgGridHelpers::globalCell(*grid.c_grid());
        std::vector<int> cartesian_to_compressed(cartDims[0] * cartDims[1] * cartDims[2], -1);
        for (int ii = 0; ii < Opm::UgGridHelpers::numCells(*grid.c_grid()); ++ii) {
            cartesian_to_compressed[compressed_to_cartesian[ii]] = ii;
        }
        well_perf_data.resize(wells.size());
        int well_index = 0;
        for (const auto& well : wells) {
            well_perf_data[well_index].clear();
            well_perf_data[well_index].reserve(well.getConnections().size());
            for (const auto& completion : well.getConnections()) {
                if (completion.state() == Opm::Connection::State::OPEN) {
                    const int i = completion.getI();
                    const int j = completion.getJ();
                    const int k = completion.getK();
                    const int cart_grid_indx = i + cartDims[0] * (j + cartDims[1] * k);
                    const int active_index = cartesian_to_compressed[cart_grid_indx];
                    if (active_index < 0) {
                        const std::string msg
                            = ("Cell with i,j,k indices " + std::to_string(i) + " " + std::to_string(j) + " "
                               + std::to_string(k) + " not found in grid (well = " + well.name() + ").");
                        OPM_THROW(std::runtime_error, msg);
                    } else {
                        Opm::PerforationData<double> pd;
                        pd.cell_index = active_index;
                        pd.connection_transmissibility_factor = completion.CF();
                        pd.connection_d_factor = completion.dFactor();
                        pd.satnum_id = completion.satTableId();
                        well_perf_data[well_index].push_back(pd);
                    }
                } else {
                    if (completion.state() != Opm::Connection::State::SHUT) {
                        OPM_THROW(std::runtime_error,
                                  "Completion state: " +
                                  Opm::Connection::State2String(completion.state()) +
                                  " not handled");
                    }
                }
            }
            ++well_index;
        }
    }

    Opm::EclipseState es;
    Opm::PhaseUsageInfo<IndexTraits>   pu;
    Opm::GridManager  grid;
    std::shared_ptr<Opm::Python> python;
    Opm::Schedule     sched;
    Opm::SummaryState st;
    std::vector<std::vector<Opm::PerforationData<double>>> well_perf_data;
};

namespace {
    using IndexTraits = Opm::BlackOilDefaultFluidSystemIndices;
    using WellState = Opm::WellState<double, IndexTraits>;
    using PhaseUsage = Opm::PhaseUsageInfo<IndexTraits>;

    Opm::WellState<double, IndexTraits>
    buildWellState(const Setup& setup, const std::size_t timeStep,
                   std::vector<Opm::ParallelWellInfo<double>>& pinfos,
                   const WellState* prevState = nullptr)
    {
        auto state  = WellState{setup.pu};

        const auto cpress =
            std::vector<double>(setup.grid.c_grid()->number_of_cells,
                                100.0*Opm::unit::barsa);

        const auto& unit_sytem = setup.es.getDeckUnitSystem();
        const double temp = unit_sytem.to_si(Opm::UnitSystem::measure::temperature, 25);
        const auto ctemp =
            std::vector<double>(setup.grid.c_grid()->number_of_cells,
                                temp);

        auto wells = setup.sched.getWells(timeStep);
        pinfos.resize(wells.size());
        std::vector<std::reference_wrapper<Opm::ParallelWellInfo<double>>> ppinfos;
        auto pw = pinfos.begin();

        for (const auto& well : wells)
        {
            *pw = Opm::ParallelWellInfo<double>{well.name()};
            ppinfos.push_back(std::ref(*pw));
            pw->communicateFirstPerforation(true);
            ++pw;
        }

        state.init(cpress, ctemp, setup.sched,
                   wells, ppinfos,
                   timeStep, prevState, setup.well_perf_data, setup.st,
                   false /*enableDistributedWells*/);

        state.initWellStateMSWell(setup.sched.getWells(timeStep),
                                  nullptr, false /*thermal*/);

        return state;
    }

    Opm::Deck makeOilWaterRsconstWellDeck()
    {
        return Opm::Parser{}.parseString(R"(
RUNSPEC
OIL
WATER
METRIC
DIMENS
    2 1 1 /

START
  1 JAN 2000 /

GRID
DXV
  2*100 /
DYV
  1*100 /
DZV
  1*10 /
DEPTHZ
  6*1000 /
PORO
  2*0.20 /
PERMX
  2*100 /
PERMY
  2*100 /
PERMZ
  2*20 /

SCHEDULE
WELSPECS
  'PROD' 'G' 1 1 1000 'OIL' /
  'INJ'  'G' 2 1 1000 'WATER' /
/
COMPDAT
  'PROD' 1 1 1 1 'OPEN' 1* 100 0.1 /
  'INJ'  2 1 1 1 'OPEN' 1* 100 0.1 /
/
WCONPROD
  'PROD' 'OPEN' 'ORAT' 100 4* 100 /
/
WCONINJE
  'INJ' 'WATER' 'OPEN' 'RATE' 100 1* 200 /
/

END
)");
    }


    // One producer in a two-cell grid with the given phases (RUNSPEC
    // keywords, one per line) and preferred phase.
    Opm::Deck makeProducerDeck(const std::string& phases, const std::string& preferredPhase)
    {
        return Opm::Parser{}.parseString(std::string{R"(
RUNSPEC
)"} + phases + R"(
METRIC
DIMENS
    2 1 1 /

START
  1 JAN 2000 /

GRID
DXV
  2*100 /
DYV
  1*100 /
DZV
  1*10 /
DEPTHZ
  6*1000 /
PORO
  2*0.20 /
PERMX
  2*100 /
PERMY
  2*100 /
PERMZ
  2*20 /

SCHEDULE
WELSPECS
  'PROD' 'G' 1 1 1000 ')" + preferredPhase + R"(' /
/
COMPDAT
  'PROD' 1 1 1 1 'OPEN' 1* 100 0.1 /
/
WCONPROD
  'PROD' 'OPEN' 'BHP' 5* 100 /
/

END
)");
    }

    // Reports the rates of the producer after letting 'setState' set the
    // surface rates, representative ratios and solvent rate of the well.
    template <class SetState>
    Opm::data::Rates reportProducerRates(const std::string& phases,
                                         const std::string& preferredPhase,
                                         SetState&& setState)
    {
        const auto setup = Setup { makeProducerDeck(phases, preferredPhase) };
        auto pinfos = std::vector<Opm::ParallelWellInfo<double>>{};
        auto wstate = buildWellState(setup, 0, pinfos);

        setState(wstate.well("PROD"), setup.pu);

        return wstate
            .report(setup.grid.c_grid()->global_cell, [](const int) { return false; })
            .at("PROD").rates;
    }

    Opm::Deck makeRetainedThpLimitDeck()
    {
        return Opm::Parser{}.parseString(R"(
RUNSPEC
OIL
WATER
GAS
METRIC
DIMENS
    2 1 1 /

START
  1 JAN 2000 /

GRID
DXV
  2*100 /
DYV
  1*100 /
DZV
  1*10 /
DEPTHZ
  6*1000 /
PORO
  2*0.20 /
PERMX
  2*100 /
PERMY
  2*100 /
PERMZ
  2*20 /

SCHEDULE
VFPPROD
-- table, datum, flo, wfr, gfr, pressure, alq, unit, table_vals
  1 1000.0 LIQ WCT GOR THP ' ' METRIC BHP /
  1.0 /
  0.0 1.0 /
  0.0 /
  0.0 /
  0.0 /
  1 1 1 1 0.0 /
  2 1 1 1 1.0 /

WELSPECS
  'PROD' 'G' 1 1 1000 'OIL' /
/
COMPDAT
  'PROD' 1 1 1 1 'OPEN' 1* 100 0.1 /
/
WCONPROD
  'PROD' 'OPEN' 'ORAT' 100 4* 100 25.0 1 /
/

DATES     -- 1: nothing is re-specified
  1 FEB 2000 /
/

DATES     -- 2
  1 MAR 2000 /
/
WELTARG   -- a target that is neither the THP limit nor the VFP table
  'PROD' ORAT 90 /
/

DATES     -- 3
  1 APR 2000 /
/
WELTARG   -- re-specifies the THP limit
  'PROD' THP 30 /
/

DATES     -- 4
  1 MAY 2000 /
/

END
)");
    }


    void setSegPress(const std::vector<Opm::Well>& wells,
                     WellState&                    wstate)
    {
        const auto nWell = wells.size();

        for (auto wellID = 0*nWell; wellID < nWell; ++wellID) {
            const auto& well     = wells[wellID];
            if (! well.isMultiSegment()) {
                continue;
            }

            const auto  pressTop = 100.0 * wellID;
            auto& ws = wstate.well(wellID);
            auto& segments = ws.segments;
            segments.pressure[0] = pressTop;

            const auto& segSet = well.getSegments();
            const auto  nSeg   = segSet.size();

            for (auto segID = 0*nSeg + 1; segID < nSeg; ++segID) {
                // One-based numbering scheme for segments.
                const auto segNo = segSet[segID].segmentNumber();
                segments.pressure[segNo - 1] = pressTop + 1.0*(segNo - 1);
            }
        }
    }


    void setSegRates(const std::vector<Opm::Well>& wells,
                     const PhaseUsage&             pu,
                     WellState&                    wstate)
    {
        const auto wat = pu.phaseIsActive(IndexTraits::waterPhaseIdx);
        const auto iw  = wat ? pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx) : -1;

        const auto oil = pu.phaseIsActive(IndexTraits::oilPhaseIdx);
        const auto io  = oil ? pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx) : -1;

        const auto gas = pu.phaseIsActive(IndexTraits::gasPhaseIdx);
        const auto ig  = gas ? pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx) : -1;

        const auto np = wstate.numPhases();

        const auto nWell = wells.size();

        for (auto wellID = 0*nWell; wellID < nWell; ++wellID) {
            const auto& well     = wells[wellID];
            if (! well.isMultiSegment()) {
                continue;
            }

            const auto  rateTop  = 1000.0 * wellID;
            auto& ws = wstate.well(wellID);
            auto& segments = ws.segments;
            auto& segRates = segments.rates;

            if (wat) { segRates[iw] = rateTop; }
            if (oil) { segRates[io] = rateTop; }
            if (gas) { segRates[ig] = rateTop; }

            const auto& segSet = well.getSegments();
            const auto  nSeg   = segSet.size();

            for (auto segID = 0*nSeg + 1; segID < nSeg; ++segID) {
                // One-based numbering scheme for segments.
                const auto segNo = segSet[segID].segmentNumber();

                auto* rates = &segRates[(segNo - 1) * np];

                if (wat) { rates[iw] = rateTop + 100.0*(segNo - 1); }
                if (oil) { rates[io] = rateTop + 200.0*(segNo - 1); }
                if (gas) { rates[ig] = rateTop + 400.0*(segNo - 1); }
            }
        }
    }
} // Anonymous

BOOST_AUTO_TEST_SUITE(State_Operations)

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(Linearisation)
{
    const Setup setup{ "msw.data" };
    const auto tstep = std::size_t{0};

    std::vector<Opm::ParallelWellInfo<double>> pinfos;
    const auto wstate = buildWellState(setup, tstep, pinfos);
    const auto& ws = wstate.well("PROD01");

    BOOST_CHECK_EQUAL(ws.segments.size(), 6);

    const auto& wells = setup.sched.getWellsatEnd();
    BOOST_CHECK_EQUAL(wells.size(), 2);
}

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(Pressure)
{
    const Setup setup{ "msw.data" };
    const auto tstep = std::size_t{0};

    std::vector<Opm::ParallelWellInfo<double>> pinfos;
    auto wstate = buildWellState(setup, tstep, pinfos);

    const auto& wells = setup.sched.getWells(tstep);
    const auto prod01_first = wells[0].name() == "PROD01";

    setSegPress(wells, wstate);

    const auto rpt = wstate.report(setup.grid.c_grid()->global_cell, [](const int){return false;});

    {
        const auto expect_nSeg = 6;
        const auto& xw = rpt.at("PROD01");

        BOOST_CHECK_EQUAL(xw.segments.size(), expect_nSeg);

        const auto pressTop = prod01_first ? 0.0 : 100.0;

        for (auto segID = 0; segID < expect_nSeg; ++segID) {
            const auto& xseg = xw.segments.at(segID + 1);

            BOOST_CHECK_EQUAL(xseg.segNumber, segID + 1);
            const auto pres_idx = Opm::data::SegmentPressures::Value::Pressure;
            BOOST_CHECK_CLOSE(xseg.pressures[pres_idx], pressTop + 1.0*segID, 1.0e-10);
        }
    }

    const auto& ws = wstate.well("PROD01");
    const auto& perf_data = ws.perf_data;
    (void) perf_data;
}

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(Rates)
{
    const Setup setup{ "msw.data" };
    const auto tstep = std::size_t{0};

    std::vector<Opm::ParallelWellInfo<double>> pinfos;
    auto wstate = buildWellState(setup, tstep, pinfos);

    const auto wells = setup.sched.getWells(tstep);
    const auto prod01_first = wells[0].name() == "PROD01";

    const auto& pu = setup.pu;

    setSegRates(wells, pu,  wstate);

    const auto rpt = wstate.report(setup.grid.c_grid()->global_cell, [](const int){return false;});

    const auto wat = pu.phaseIsActive(IndexTraits::waterPhaseIdx);
    const auto oil = pu.phaseIsActive(IndexTraits::oilPhaseIdx);
    const auto gas = pu.phaseIsActive(IndexTraits::gasPhaseIdx);

    BOOST_CHECK(wat && oil && gas);

    {
        const auto expect_nSeg = 6;
        const auto& xw = rpt.at("PROD01");

        BOOST_CHECK_EQUAL(xw.segments.size(), expect_nSeg);

        const auto rateTop = prod01_first ? 0.0 : 1000.0;

        for (auto segNum = 1; segNum <= expect_nSeg; ++segNum) {
            const auto& xseg = xw.segments.at(segNum);

            BOOST_CHECK_EQUAL(xseg.segNumber, segNum);

            BOOST_CHECK_CLOSE(xseg.rates.get(Opm::data::Rates::opt::wat),
                              rateTop + 100.0*(segNum - 1), 1.0e-10);

            BOOST_CHECK_CLOSE(xseg.rates.get(Opm::data::Rates::opt::oil),
                              rateTop + 200.0*(segNum - 1), 1.0e-10);

            BOOST_CHECK_CLOSE(xseg.rates.get(Opm::data::Rates::opt::gas),
                              rateTop + 400.0*(segNum - 1), 1.0e-10);
        }
    }
}

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(STOP_well)
{
    /*
      This test verifies that the perforation pressures is correctly initialized
      also for wells in the STOP state.
    */
    const Setup setup{ "wells_manager_data_wellSTOP.data" };

    std::vector<Opm::ParallelWellInfo<double>> pinfos;
    auto wstate = buildWellState(setup, 0, pinfos);
    for (std::size_t well_index = 0; well_index < setup.sched.numWells(0); well_index++) {
        const auto& ws = wstate.well(well_index);
        const auto& perf_data = ws.perf_data;
        for (const auto& p : perf_data.pressure)
            BOOST_CHECK(p > 0);
    }
}

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(RSCONST_ProducerGasSynthesizedFromOilRate)
{
    const auto setup = Setup { makeOilWaterRsconstWellDeck() };
    auto pinfos = std::vector<Opm::ParallelWellInfo<double>>{};

    const auto wstate = [&setup, &pinfos]() {
        const auto tstep = std::size_t{0};
        auto ws = buildWellState(setup, tstep, pinfos);

        const auto oilPos = setup.pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx);
        ws.well("PROD").surface_rates[oilPos] = 10.0;

        return ws;
    }();

    const auto rpt = wstate
        .report(setup.grid.c_grid()->global_cell, [](const int) { return false; },
                Opm::WellState<double, IndexTraits>::RsConstInfo { true, 0.37 });

    const auto& rates = rpt.at("PROD").rates;
    BOOST_CHECK_CLOSE(rates.get(Opm::data::Rates::opt::oil), 10.0, 1e-12);
    BOOST_CHECK_CLOSE(rates.get(Opm::data::Rates::opt::gas), 3.7, 1e-12);
    BOOST_CHECK_CLOSE(rates.get(Opm::data::Rates::opt::dissolved_gas), 3.7, 1e-12);
}

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(RSCONST_InjectionWellDoesNotSynthesizeGas)
{
    const auto setup = Setup { makeOilWaterRsconstWellDeck() };
    auto pinfos = std::vector<Opm::ParallelWellInfo<double>>{};

    const auto wstate = [&setup, &pinfos]() {
        const auto tstep = std::size_t{0};
        return buildWellState(setup, tstep, pinfos);
    }();

    const auto rpt = wstate
        .report(setup.grid.c_grid()->global_cell, [](const int) { return false; },
                Opm::WellState<double, IndexTraits>::RsConstInfo { true, 0.37 });

    const auto& rates = rpt.at("INJ").rates;
    BOOST_CHECK(!rates.has(Opm::data::Rates::opt::gas));
    BOOST_CHECK(!rates.has(Opm::data::Rates::opt::dissolved_gas));
}

// ---------------------------------------------------------------------

// ---------------------------------------------------------------------
// Free/dissolved split of the total surface rates in the well report. The
// producer rates are negative. The dissolved gas and vaporized oil rates are
// reported; the free rates are the total rates minus these.

namespace {
    struct SplitInput
    {
        double qo{0.0};
        double qg{0.0};
        double qw{0.0};
        double rs{0.0};
        double rv{0.0};
        double rsw{0.0};
        double rvw{0.0};
        double solvent{0.0};
    };

    Opm::data::Rates reportSplit(const std::string& phases,
                                 const std::string& preferredPhase,
                                 const SplitInput& in)
    {
        return reportProducerRates(phases, preferredPhase,
                                   [&in](auto& ws, const auto& pu)
        {
            if (pu.phaseIsActive(IndexTraits::oilPhaseIdx)) {
                ws.surface_rates[pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx)] = in.qo;
            }
            if (pu.phaseIsActive(IndexTraits::gasPhaseIdx)) {
                ws.surface_rates[pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx)] = in.qg;
            }
            if (pu.phaseIsActive(IndexTraits::waterPhaseIdx)) {
                ws.surface_rates[pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx)] = in.qw;
            }
            ws.rs_rep = in.rs;
            ws.rv_rep = in.rv;
            ws.rsw_rep = in.rsw;
            ws.rvw_rep = in.rvw;
            ws.perf_data.solvent_rates.assign(ws.perf_data.solvent_rates.size(), in.solvent);
        });
    }

    using Opt = Opm::data::Rates::opt;
}

BOOST_AUTO_TEST_CASE(DissolvedVaporized_OilGas)
{
    // Free oil 100, free gas 10000, Rs 100, Rv 1e-4:
    // oil = 100 + 1e-4*10000 = 101, gas = 10000 + 100*100 = 20000.
    SplitInput in;
    in.qo = -101.0;
    in.qg = -20000.0;
    in.rs = 100.0;
    in.rv = 1.0e-4;

    const auto rates = reportSplit("OIL\nGAS", "OIL", in);
    BOOST_CHECK_CLOSE(rates.get(Opt::dissolved_gas), -10000.0, 1.0e-9);
    BOOST_CHECK_CLOSE(rates.get(Opt::vaporized_oil), -1.0, 1.0e-9);
    // Free + solution equals the total.
    BOOST_CHECK_CLOSE(rates.get(Opt::oil) - rates.get(Opt::vaporized_oil), -100.0, 1.0e-9);
    BOOST_CHECK_CLOSE(rates.get(Opt::gas) - rates.get(Opt::dissolved_gas), -10000.0, 1.0e-9);
}

BOOST_AUTO_TEST_CASE(DissolvedVaporized_GasWater)
{
    // Free water 1000, free gas 500, Rsw 0.2, Rvw 1e-3:
    // water = 1000 + 1e-3*500 = 1000.5, gas = 500 + 0.2*1000 = 700.
    SplitInput in;
    in.qw = -1000.5;
    in.qg = -700.0;
    in.rsw = 0.2;
    in.rvw = 1.0e-3;

    const auto rates = reportSplit("WATER\nGAS", "GAS", in);
    BOOST_CHECK_CLOSE(rates.get(Opt::dissolved_gas), -200.0, 1.0e-9);
    BOOST_CHECK_CLOSE(rates.get(Opt::vaporized_water), -0.5, 1.0e-9);
    BOOST_CHECK_EQUAL(rates.get(Opt::vaporized_oil), 0.0);
}

BOOST_AUTO_TEST_CASE(DissolvedVaporized_VaporizedWaterInThreePhase)
{
    // The vaporized water is carried by the free gas: Rvw * free gas.
    // Free gas is 10000 in the oil-gas example above.
    SplitInput in;
    in.qo = -101.0;
    in.qg = -20000.0;
    in.qw = -50.0;
    in.rs = 100.0;
    in.rv = 1.0e-4;
    in.rvw = 1.0e-3;

    const auto rates = reportSplit("OIL\nWATER\nGAS", "OIL", in);
    BOOST_CHECK_CLOSE(rates.get(Opt::vaporized_water), -10.0, 1.0e-9);
    BOOST_CHECK_CLOSE(rates.get(Opt::dissolved_gas), -10000.0, 1.0e-9);
}

BOOST_AUTO_TEST_CASE(DissolvedVaporized_ZeroOilRateGivesNoVaporizedOil)
{
    // A zero total oil rate must give zero vaporized oil: otherwise the free
    // oil rate (total - vaporized) would have the wrong sign.
    SplitInput in;
    in.qo = 0.0;
    in.qg = -1.0;
    in.rv = 1.0e-4;

    const auto rates = reportSplit("OIL\nGAS", "OIL", in);
    BOOST_CHECK_EQUAL(rates.get(Opt::vaporized_oil), 0.0);
    BOOST_CHECK_EQUAL(rates.get(Opt::dissolved_gas), 0.0);
}

BOOST_AUTO_TEST_CASE(DissolvedVaporized_PartsKeepTheSignOfTheTotal)
{
    // The free oil implied by the ratios (1.0101) exceeds the total oil rate;
    // the vaporized oil is then zero, not of the opposite sign.
    SplitInput in;
    in.qo = -1.0;
    in.qg = 0.0;
    in.rs = 100.0;
    in.rv = 1.0e-4;

    const auto rates = reportSplit("OIL\nGAS", "OIL", in);
    BOOST_CHECK_EQUAL(rates.get(Opt::vaporized_oil), 0.0);
    BOOST_CHECK_EQUAL(rates.get(Opt::dissolved_gas), 0.0);
    BOOST_CHECK_CLOSE(rates.get(Opt::oil) - rates.get(Opt::vaporized_oil), -1.0, 1.0e-9);
}

BOOST_AUTO_TEST_CASE(DissolvedVaporized_IllDefinedRatiosGiveNoDissolution)
{
    // Rs * Rv >= 1 cannot be a physical mixture: report no dissolution.
    SplitInput in;
    in.qo = -101.0;
    in.qg = -20000.0;
    in.rs = 2.0e4;
    in.rv = 1.0e-4;

    const auto rates = reportSplit("OIL\nGAS", "OIL", in);
    BOOST_CHECK_EQUAL(rates.get(Opt::dissolved_gas), 0.0);
    BOOST_CHECK_EQUAL(rates.get(Opt::vaporized_oil), 0.0);
}

BOOST_AUTO_TEST_CASE(DissolvedVaporized_SolventIsNotHydrocarbonGas)
{
    // As above (free oil 100, free hydrocarbon gas 10000, Rs 100, Rv 1e-4) with
    // 50000 of solvent in the gas rate of the well.
    SplitInput in;
    in.qo = -101.0;
    in.qg = -70000.0;
    in.rs = 100.0;
    in.rv = 1.0e-4;
    in.solvent = -50000.0;

    const auto rates = reportSplit("OIL\nWATER\nGAS\nSOLVENT", "OIL", in);
    BOOST_CHECK_CLOSE(rates.get(Opt::dissolved_gas), -10000.0, 1.0e-9);
    BOOST_CHECK_CLOSE(rates.get(Opt::vaporized_oil), -1.0, 1.0e-9);
    // The solvent stays in the free gas.
    BOOST_CHECK_CLOSE(rates.get(Opt::gas) - rates.get(Opt::dissolved_gas), -60000.0, 1.0e-9);
}

BOOST_AUTO_TEST_CASE(DissolvedVaporized_SolventRatesIgnoredWithoutSolventModel)
{
    // Without the solvent model the gas rate is all hydrocarbon gas, whatever
    // is stored in the connection solvent rates (the zfraction model keeps
    // its solvent rates differently).
    SplitInput in;
    in.qo = -101.0;
    in.qg = -70000.0;
    in.rs = 100.0;
    in.rv = 1.0e-4;
    in.solvent = -50000.0;

    const auto rates = reportSplit("OIL\nWATER\nGAS", "OIL", in);
    // d = 1 - 100*1e-4 = 0.99, free gas = (70000 - 100*101)/0.99.
    const auto free_gas = (70000.0 - 100.0*101.0) / 0.99;
    BOOST_CHECK_CLOSE(rates.get(Opt::dissolved_gas), -(70000.0 - free_gas), 1.0e-9);
}

// ---------------------------------------------------------------------

// A network-imposed THP limit is retained in the well state so that it stays
// in force after the well leaves the network, where nothing recomputes it.
// It is dropped only when the schedule re-specifies the THP limit or the VFP
// table, which is the sole way a deck can get rid of it again.
BOOST_AUTO_TEST_CASE(RetainedNetworkThpLimit)
{
    const auto setup = Setup { makeRetainedThpLimitDeck() };
    const auto limit = 50.0*Opm::unit::barsa;

    auto pinfos = std::vector<std::vector<Opm::ParallelWellInfo<double>>>(4);

    // The network imposed a THP limit on the well at the first step.
    auto imposed = buildWellState(setup, 0, pinfos[0]);
    imposed.well("PROD").network_thp_limit = limit;

    // Nothing is re-specified, the limit stays in force.
    const auto kept = buildWellState(setup, 1, pinfos[1], &imposed);
    BOOST_REQUIRE(kept.well("PROD").network_thp_limit.has_value());
    BOOST_CHECK_CLOSE(*kept.well("PROD").network_thp_limit, limit, 1.0e-10);

    // A target that is neither the THP limit nor the VFP table leaves it alone.
    const auto other_target = buildWellState(setup, 2, pinfos[2], &kept);
    BOOST_REQUIRE(other_target.well("PROD").network_thp_limit.has_value());
    BOOST_CHECK_CLOSE(*other_target.well("PROD").network_thp_limit, limit, 1.0e-10);

    // Re-specifying the THP limit drops it, the well reverts to the deck limit.
    const auto respecified = buildWellState(setup, 3, pinfos[3], &other_target);
    BOOST_CHECK(!respecified.well("PROD").network_thp_limit.has_value());
}

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(ReportConnections_LgrGridField_NonLgrWells)
{
    // data::Connection::lgr_grid is the numeric LGR level (0 == global
    // grid, > 0 == refined grid in declaration order).  Wells declared
    // via WELSPECS (i.e., not WELSPECL) live in the global grid, so
    // every reported connection must have lgr_grid == 0.
    //
    // The companion case where WELSPECL connections receive a non-zero
    // lgr_grid is covered end-to-end by the spe1case1_carfin test
    // (see compareECLFiles.cmake) -- its restart-file diff catches
    // regressions in the populated path.
    const auto setup  = Setup { makeOilWaterRsconstWellDeck() };
    auto       pinfos = std::vector<Opm::ParallelWellInfo<double>>{};

    const auto wstate = [&setup, &pinfos]()
    {
        const auto tstep = std::size_t{0};
        return buildWellState(setup, tstep, pinfos);
    }();

    const auto rpt = wstate
        .report(setup.grid.c_grid()->global_cell,
                [](const int) { return false; });

    BOOST_REQUIRE(!rpt.empty());

    for (const auto& [name, well] : rpt) {
        BOOST_TEST_CONTEXT("well " << name) {
            for (const auto& c : well.connections) {
                // Non-LGR well: lgr_grid must be 0.  When lgr_grid == 0
                // WellState::reportConnections selects c.index from the
                // globalCellIdxMap path (rather than from
                // perf_data.global_index, which is the LGR-local
                // Cartesian path); the spe1case1_carfin regression
                // exercises the lgr_grid != 0 branch end-to-end.
                BOOST_CHECK_EQUAL(c.lgr_grid, 0);
            }
        }
    }
}

// ---------------------------------------------------------------------
// Routing of the fracture-routed injection rate (SingleWellState::sum_fracture_rate()
// and ConnFractureData::injected_rate) to the summary slot of the injected
// phase: wat_frac, oil_frac or gas_frac.

namespace {
    // One injector in a two-cell grid with the given phases (RUNSPEC
    // keywords, one per line) injecting the given phase.
    Opm::Deck makeInjectorDeck(const std::string& phases, const std::string& injPhase)
    {
        return Opm::Parser{}.parseString(std::string{R"(
RUNSPEC
)"} + phases + R"(
METRIC
DIMENS
    2 1 1 /

START
  1 JAN 2000 /

GRID
DXV
  2*100 /
DYV
  1*100 /
DZV
  1*10 /
DEPTHZ
  6*1000 /
PORO
  2*0.20 /
PERMX
  2*100 /
PERMY
  2*100 /
PERMZ
  2*20 /

SCHEDULE
WELSPECS
  'INJ' 'G' 1 1 1000 ')" + injPhase + R"(' /
/
COMPDAT
  'INJ' 1 1 1 1 'OPEN' 1* 100 0.1 /
/
WCONINJE
  'INJ' ')" + injPhase + R"(' 'OPEN' 'RATE' 100 1* 400 /
/

END
)");
    }

    struct FractureRateReport
    {
        PhaseUsage pu{};
        Opm::data::Rates well{};
        Opm::data::Rates connection{};
    };

    // Reports the injector after storing a fracture split as
    // updateWellFractureFlowSplit() does: the injected canonical phase
    // (-1: not yet determined) and the fracture-routed rate of each
    // connection.  The well total is the sum over its (single) connection.
    FractureRateReport reportFractureRates(const std::string& phases,
                                           const std::string& injPhase,
                                           const int injectedPhase,
                                           const double connRate)
    {
        const auto setup = Setup { makeInjectorDeck(phases, injPhase) };
        auto pinfos = std::vector<Opm::ParallelWellInfo<double>>{};
        auto wstate = buildWellState(setup, 0, pinfos);

        auto& ws = wstate.well("INJ");
        auto& fracture_data = ws.perf_data.fracture_data;
        fracture_data.resize(ws.perf_data.size());
        fracture_data.injected_phase = injectedPhase;
        std::fill(fracture_data.injected_rate.begin(),
                  fracture_data.injected_rate.end(), connRate);

        const auto rpt = wstate.report(setup.grid.c_grid()->global_cell,
                                       [](const int) { return false; });

        const auto& xw = rpt.at("INJ");
        BOOST_REQUIRE_EQUAL(xw.connections.size(), std::size_t{1});

        return { setup.pu, xw.rates, xw.connections.front().rates };
    }

    // The expected slot carries the rates.  At well level the fracture
    // slots of the other active phases are reported as zero, inactive
    // phases have none; at connection level only the expected slot is set.
    void checkFractureRateSlot(const FractureRateReport& rpt,
                               const Opm::data::Rates::opt expected,
                               const double wellRate,
                               const double connRate)
    {
        const auto slots = std::array {
            std::pair { Opt::wat_frac, IndexTraits::waterPhaseIdx },
            std::pair { Opt::oil_frac, IndexTraits::oilPhaseIdx },
            std::pair { Opt::gas_frac, IndexTraits::gasPhaseIdx },
        };

        for (const auto& [opt, phase] : slots) {
            BOOST_TEST_CONTEXT("canonical phase " << phase) {
                if (opt == expected) {
                    BOOST_CHECK_CLOSE(rpt.well.get(opt), wellRate, 1.0e-12);
                    BOOST_CHECK_CLOSE(rpt.connection.get(opt), connRate, 1.0e-12);
                }
                else {
                    if (rpt.pu.phaseIsActive(phase)) {
                        BOOST_CHECK_EQUAL(rpt.well.get(opt), 0.0);
                    }
                    else {
                        BOOST_CHECK(!rpt.well.has(opt));
                    }
                    BOOST_CHECK(!rpt.connection.has(opt));
                }
            }
        }
    }
} // Anonymous namespace

BOOST_AUTO_TEST_CASE(FractureRate_WaterInjector)
{
    const auto rpt = reportFractureRates("OIL\nWATER\nGAS", "WATER",
                                         IndexTraits::waterPhaseIdx, 2.5);
    checkFractureRateSlot(rpt, Opm::data::Rates::opt::wat_frac, 2.5, 2.5);
}

BOOST_AUTO_TEST_CASE(FractureRate_OilInjector)
{
    const auto rpt = reportFractureRates("OIL\nWATER\nGAS", "OIL",
                                         IndexTraits::oilPhaseIdx, 3.5);
    checkFractureRateSlot(rpt, Opm::data::Rates::opt::oil_frac, 3.5, 3.5);
}

BOOST_AUTO_TEST_CASE(FractureRate_GasInjector)
{
    const auto rpt = reportFractureRates("OIL\nWATER\nGAS", "GAS",
                                         IndexTraits::gasPhaseIdx, 4.5e3);
    checkFractureRateSlot(rpt, Opm::data::Rates::opt::gas_frac, 4.5e3, 4.5e3);
}

BOOST_AUTO_TEST_CASE(FractureRate_UndeterminedPhaseReportsWater)
{
    // No split computed yet (injected_phase == -1): the historical water slot.
    const auto rpt = reportFractureRates("OIL\nWATER\nGAS", "GAS", -1, 5.5);
    checkFractureRateSlot(rpt, Opm::data::Rates::opt::wat_frac, 5.5, 5.5);
}

BOOST_AUTO_TEST_CASE(FractureRate_GasInjector_GasWater)
{
    // Gas is active phase 1 here, not its canonical index 2.
    const auto rpt = reportFractureRates("WATER\nGAS", "GAS",
                                         IndexTraits::gasPhaseIdx, 6.5e3);
    checkFractureRateSlot(rpt, Opm::data::Rates::opt::gas_frac, 6.5e3, 6.5e3);
}

BOOST_AUTO_TEST_CASE(FractureRate_WaterInjector_GasWater)
{
    const auto rpt = reportFractureRates("WATER\nGAS", "WATER",
                                         IndexTraits::waterPhaseIdx, 7.5);
    checkFractureRateSlot(rpt, Opm::data::Rates::opt::wat_frac, 7.5, 7.5);
}

// ---------------------------------------------------------------------
// The worst offending well of a group LRAT limit (WELL action of GCONPROD)
// in a run without oil, where the liquid rate is the water rate.

BOOST_AUTO_TEST_CASE(WorstOffendingWell_LRAT_GasWater)
{
    const auto setup = Setup { Opm::Parser{}.parseString(R"(
RUNSPEC
WATER
GAS
METRIC
DIMENS
    2 1 1 /

START
  1 JAN 2000 /

GRID
DXV
  2*100 /
DYV
  1*100 /
DZV
  1*10 /
DEPTHZ
  6*1000 /
PORO
  2*0.20 /
PERMX
  2*100 /
PERMY
  2*100 /
PERMZ
  2*20 /

SCHEDULE
WELSPECS
  'P1' 'G' 1 1 1000 'GAS' /
  'P2' 'G' 2 1 1000 'GAS' /
/
COMPDAT
  'P1' 1 1 1 1 'OPEN' 1* 100 0.1 /
  'P2' 2 1 1 1 'OPEN' 1* 100 0.1 /
/
WCONPROD
  'P1' 'OPEN' 'GRAT' 2* 1000 /
  'P2' 'OPEN' 'GRAT' 2* 1000 /
/

END
)") };

    auto pinfos = std::vector<Opm::ParallelWellInfo<double>>{};
    auto wstate = buildWellState(setup, 0, pinfos);

    const auto iw = setup.pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx);
    const auto ig = setup.pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx);

    // Production rates are negative.  Water/gas: P1 0.1, P2 0.3.
    for (const auto& [name, water] : { std::pair { "P1", -100.0 },
                                       std::pair { "P2", -300.0 } })
    {
        auto& rates = wstate.well(name).surface_rates;
        rates[iw] = water;
        rates[ig] = -1000.0;
    }

    auto group_state = Opm::GroupState<double>{ wstate.numPhases() };
    const auto guide_rate = Opm::GuideRate { setup.sched };
    const Opm::Parallel::Communication comm = Dune::MPIHelper::getCommunication();
    const auto helper = Opm::GroupStateHelper<double, IndexTraits> {
        wstate, group_state, setup.sched, setup.st, guide_rate, setup.pu,
        comm, /*terminal_output=*/false
    };

    const auto [well, fraction] = helper
        .worstOffendingWell(setup.sched.getGroup("G", 0), Opm::Group::ProductionCMode::LRAT);

    BOOST_REQUIRE(well.has_value());
    BOOST_CHECK_EQUAL(*well, "P2");
    BOOST_CHECK_CLOSE(fraction, 0.3, 1.0e-10);
}

// ---------------------------------------------------------------------

//BOOST_AUTO_TEST_CASE(GlobalWellInfo_TEST) {
//    const Setup setup{ "msw.data" };
//    std::vector<Opm::Well> local_wells = { setup.sched.getWell("PROD01", 1) };
//    Opm::GlobalWellInfo gwi(setup.sched, 1, local_wells);
//    Opm::WellContainer<Opm::Well::Status> status({{"PROD01", Opm::Well::Status::OPEN}});
//
//    BOOST_CHECK(!gwi.in_injecting_group("INJE01"));
//    BOOST_CHECK(!gwi.in_injecting_group("PROD01"));
//    BOOST_CHECK(!gwi.in_producing_group("INJE01"));
//    BOOST_CHECK(!gwi.in_producing_group("PROD01"));
//
//    BOOST_CHECK_EQUAL( gwi.well_name(0), "INJE01");
//    BOOST_CHECK_EQUAL( gwi.well_name(1), "PROD01");
//    BOOST_CHECK_EQUAL( gwi.well_index("PROD01"), 1);
//
//    BOOST_CHECK_THROW( gwi.update_group( {}, {}, {} ), std::exception);
//
//
//    Opm::WellContainer<Opm::Well::InjectorCMode> inj_cmode({{"PROD01", Opm::Well::InjectorCMode::CMODE_UNDEFINED}});
//    {
//        Opm::WellContainer<Opm::Well::ProducerCMode> prod_cmode({{"PROD01", Opm::Well::ProducerCMode::GRUP}});
//        gwi.update_group(status, inj_cmode, prod_cmode);
//    }
//    BOOST_CHECK(!gwi.in_producing_group("INJE01"));
//    BOOST_CHECK(gwi.in_producing_group("PROD01"));
//
//    {
//        Opm::WellContainer<Opm::Well::ProducerCMode> prod_cmode(
//            {{"PROD01", Opm::Well::ProducerCMode::CMODE_UNDEFINED}});
//        gwi.update_group(status, inj_cmode, prod_cmode);
//    }
//
//    {
//        Opm::WellContainer<Opm::Well::ProducerCMode> prod_cmode({{"PROD01", Opm::Well::ProducerCMode::GRUP}});
//        gwi.update_group(status, inj_cmode, prod_cmode);
//    }
//    BOOST_CHECK(!gwi.in_producing_group("INJE01"));
//    BOOST_CHECK(gwi.in_producing_group("PROD01"));
//
//    {
//        Opm::WellContainer<Opm::Well::ProducerCMode> prod_cmode({{"PROD01", Opm::Well::ProducerCMode::NONE}});
//        gwi.update_group(status, inj_cmode, prod_cmode);
//    }
//    BOOST_CHECK(!gwi.in_producing_group("INJE01"));
//    BOOST_CHECK(!gwi.in_producing_group("PROD01"));
//}

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(TESTWellContainer) {
    Opm::WellContainer<int> wc;
    BOOST_CHECK_EQUAL(wc.size(), 0);

    wc.add("W1", 1);
    wc.add("W2", 2);

    BOOST_CHECK_EQUAL(wc.size(), 2);

    BOOST_CHECK_THROW(wc.add("W1", 1), std::exception);

    BOOST_CHECK_THROW(wc[10], std::exception);
    BOOST_CHECK_EQUAL(wc[0], 1);
    BOOST_CHECK_EQUAL(wc[1], 2);

    BOOST_CHECK_THROW(wc["INVALID_WELL"], std::exception);
    BOOST_CHECK_EQUAL(wc["W1"], 1);
    BOOST_CHECK_EQUAL(wc["W2"], 2);
    BOOST_CHECK_EQUAL(wc.well_name(0), "W1");
    BOOST_CHECK_EQUAL(wc.well_name(1), "W2");
    BOOST_CHECK_THROW(wc.well_name(10), std::exception);

    const auto& wells = wc.wells();
    std::vector<std::string> expected = {"W1", "W2"};
    BOOST_CHECK( std::is_permutation( wells.begin(), wells.end(), expected.begin(), expected.end()) );

    Opm::WellContainer<int> wc2;
    wc2.copy_welldata(wc);
    BOOST_CHECK_EQUAL(wc2.size() , 0);

    wc2.add("W1", 100);
    BOOST_CHECK_EQUAL(wc2["W1"], 100);
    wc2.copy_welldata(wc);
    BOOST_CHECK_EQUAL(wc2["W1"], 1);

    Opm::WellContainer<int> wc3;
    wc3.add("W2", 100);
    wc3.copy_welldata(wc);
    BOOST_CHECK_EQUAL(wc3["W2"], 2);
    BOOST_CHECK_EQUAL(wc3[0], 2);

    wc3["W2"] = 200;
    wc3.add("W3", 300);
    wc3.copy_welldata(wc);
    BOOST_CHECK_EQUAL(wc3["W2"], 2);
    BOOST_CHECK_EQUAL(wc3[0], 2);
    BOOST_CHECK_EQUAL(wc3["W3"], 300);
    BOOST_CHECK_EQUAL(wc3[1], 300);

    BOOST_CHECK_THROW(wc3.copy_welldata(wc, "W1"), std::exception);
    BOOST_CHECK_THROW(wc3.copy_welldata(wc, "W3"), std::exception);

    wc.clear();
    BOOST_CHECK_EQUAL(wc.size(), 0);


    BOOST_CHECK(wc3.has("W2"));
    BOOST_CHECK(!wc3.has("NO_SUCH_WELL"));


    std::vector<int> vec_copy(wc3.begin(), wc3.end());
    BOOST_CHECK_EQUAL(vec_copy.size(), wc3.size());
    for (std::size_t i = 0; i < wc3.size(); i++)
        BOOST_CHECK_EQUAL(vec_copy[i], wc3[i]);


    Opm::WellContainer<int> wci({{"W1", 1}, {"W2", 2}, {"W3", 3}});
    BOOST_CHECK_EQUAL(wci.size(), 3);
    BOOST_CHECK(wci.has("W1"));
    BOOST_CHECK_EQUAL(wci[1], 2);
    BOOST_CHECK_EQUAL(wci["W3"], 3);

    auto w3 = wci.well_index("W3");
    BOOST_CHECK(w3.has_value());
    BOOST_CHECK_EQUAL(w3.value(), 2);

    auto wx = wci.well_index("WX");
    BOOST_CHECK(!wx.has_value());
}

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(TESTSegmentState) {
    const Setup setup{ "msw.data" };
    const auto& well = setup.sched.getWell("PROD01", 0);
    const auto& segments = well.getSegments();
    Opm::SegmentState<double> ss1(3, segments);
    Opm::SegmentState<double> ss2;


    ss1.pressure_drop_hydrostatic[0] = 1;
    ss1.pressure_drop_friction[0] = 2;
    ss1.pressure_drop_accel[0] = 3;

    BOOST_CHECK_EQUAL(ss1.pressure_drop(0), 6);
}

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(TESTSegmentState2) {
    const Setup setup{ "msw.data" };
    std::vector<Opm::ParallelWellInfo<double>> pinfo;
    const auto wstate = buildWellState(setup, 0, pinfo);
    const auto& well = setup.sched.getWell("PROD01", 0);
    const auto& ws = wstate.well("PROD01");

    auto segments = ws.segments;
    BOOST_CHECK_EQUAL(segments.pressure.size(), well.getSegments().size());

    segments.pressure_drop_friction[0] = 1;
    segments.pressure_drop_accel[0] = 2;
    segments.pressure_drop_hydrostatic[0] = 4;

    BOOST_CHECK_EQUAL(segments.pressure_drop(0), 7);


    for (std::size_t i=0; i < segments.pressure.size(); i++)
        segments.pressure[i] = (i + 1);

    const double bhp = 2.0;
    segments.scale_pressure(bhp);

    for (std::size_t i=0; i < segments.pressure.size(); i++)
        BOOST_CHECK_EQUAL(segments.pressure[i], 1.+(i+1));

    BOOST_CHECK_EQUAL( segments.size(), well.getSegments().size() );
}

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(SingleWellStateRestoreIfDiverged)
{
    // The state of a well is rolled back to a snapshot from before an inner well solve when the solve threw,
    // or when the state is not finite after the solve. A solve that did not converge but left a finite state
    // keeps its progress.
    const Setup setup{ "msw.data" };
    std::vector<Opm::ParallelWellInfo<double>> pinfo;
    auto wstate = buildWellState(setup, 0, pinfo);
    auto snapshot = wstate.well("PROD01");
    snapshot.primaryvar.assign(4 * snapshot.segments.size(), 1.0);
    snapshot.production_cmode = Opm::Well::ProducerCMode::ORAT;
    BOOST_REQUIRE(!snapshot.surface_rates.empty());
    BOOST_REQUIRE(!snapshot.segments.rates.empty());
    BOOST_REQUIRE(!snapshot.segments.pressure.empty());

    // The state after the solve: the iterations changed the control, rates, pressures and primary variables.
    const auto iterate = [&snapshot]()
    {
        auto ws = snapshot;
        ws.production_cmode = Opm::Well::ProducerCMode::BHP;
        ws.bhp += 1.0e5;
        ws.thp += 1.0e5;
        for (auto& rate : ws.surface_rates) { rate -= 1.0; }
        for (auto& rate : ws.segments.rates) { rate -= 1.0; }
        for (auto& pressure : ws.segments.pressure) { pressure += 1.0e5; }
        for (auto& value : ws.primaryvar) { value += 0.5; }
        return ws;
    };

    // an unconverged solve with a finite state keeps its progress
    {
        auto ws = iterate();
        const auto progress = ws;
        BOOST_REQUIRE(!(progress == snapshot));
        BOOST_CHECK(!ws.restoreIfDiverged(snapshot, /*solve_threw=*/false));
        BOOST_CHECK(ws == progress);
        BOOST_CHECK(ws.production_cmode == Opm::Well::ProducerCMode::BHP);
    }

    // so does a state with huge, but finite, values
    {
        auto ws = iterate();
        ws.bhp = 1.0e30;
        ws.segments.rates[0] = -1.0e30;
        ws.primaryvar[0] = 1.0e30;
        const auto huge = ws;
        BOOST_CHECK(!ws.restoreIfDiverged(snapshot, false));
        BOOST_CHECK(ws == huge);
    }

    // an unchanged state is not restored
    {
        auto ws = snapshot;
        BOOST_CHECK(!ws.restoreIfDiverged(snapshot, false));
        BOOST_CHECK(ws == snapshot);
    }

    // a solve that threw restores the complete state, also if the state is finite
    {
        auto ws = iterate();
        BOOST_CHECK(ws.restoreIfDiverged(snapshot, /*solve_threw=*/true));
        BOOST_CHECK(ws == snapshot);
        BOOST_CHECK(ws.production_cmode == Opm::Well::ProducerCMode::ORAT);
    }

    // a state that is not finite is restored completely, also when the solve did not throw
    // (for instance if it was reported as converged)
    const auto check_restored = [&](const auto& poison)
    {
        for (const double bad : {std::numeric_limits<double>::quiet_NaN(),
                                 std::numeric_limits<double>::infinity(),
                                 -std::numeric_limits<double>::infinity()}) {
            auto ws = iterate();
            poison(ws, bad);
            BOOST_CHECK(ws.restoreIfDiverged(snapshot, /*solve_threw=*/false));
            BOOST_CHECK(ws == snapshot);
        }
    };
    check_restored([](auto& ws, const double v) { ws.bhp = v; });
    check_restored([](auto& ws, const double v) { ws.thp = v; });
    check_restored([](auto& ws, const double v) { ws.surface_rates.back() = v; });
    check_restored([](auto& ws, const double v) { ws.segments.rates.back() = v; });
    check_restored([](auto& ws, const double v) { ws.segments.pressure.back() = v; });
    check_restored([](auto& ws, const double v) { ws.primaryvar.back() = v; });
}

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(SingleWellStateRestoreIfDivergedNonFiniteSnapshot)
{
    // If the snapshot from before the solve is itself not finite, the rollback restores that state
    // and reports a restore. The restored state is then still not finite, so anything that follows
    // the rollback (e.g. updating the primary variables from the BHP, which throws NumericalProblem
    // for a non-finite BHP) has to cope with it. WellInterface::iterateWellEquations guards for this.
    const Setup setup{ "msw.data" };
    std::vector<Opm::ParallelWellInfo<double>> pinfo;
    auto wstate = buildWellState(setup, 0, pinfo);
    auto snapshot = wstate.well("PROD01");
    snapshot.primaryvar.assign(4 * snapshot.segments.size(), 1.0);
    snapshot.bhp = std::numeric_limits<double>::quiet_NaN();

    // a solve that threw
    {
        auto ws = wstate.well("PROD01");
        ws.primaryvar.assign(4 * ws.segments.size(), 1.0);
        BOOST_CHECK(ws.restoreIfDiverged(snapshot, /*solve_threw=*/true));
        BOOST_CHECK(std::isnan(ws.bhp));
    }

    // a non-finite state after a solve that did not throw
    {
        auto ws = snapshot;
        ws.bhp = std::numeric_limits<double>::infinity();
        BOOST_CHECK(ws.restoreIfDiverged(snapshot, /*solve_threw=*/false));
        BOOST_CHECK(std::isnan(ws.bhp));
    }
}

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(TESTPerfData) {
    Opm::PerfData<double> pd1(3, true, 3);
    Opm::PerfData<double> pd2(3, true, 3);
    Opm::PerfData<double> pd3(2, true, 3);
    Opm::PerfData<double> pd4(3, false, 3);


    for (std::size_t i = 0; i < 3; i++) {
        pd1.pressure[i] = i+1;
        pd2.pressure[i] = 10*(i+1);
    }

    BOOST_CHECK(pd1.try_assign(pd2));
    for (std::size_t i = 0; i < 3; i++) {
        BOOST_CHECK(pd2.pressure[i] == 10*(i+1));
        BOOST_CHECK(pd1.pressure[i] == 10*(i+1));
    }

    BOOST_CHECK(!pd1.try_assign(pd3));
    for (std::size_t i = 0; i < 3; i++) {
        BOOST_CHECK(pd1.pressure[i] == 10*(i+1));
    }

    BOOST_CHECK(!pd1.try_assign(pd4));
}

// ---------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(TestSingleWellState) {
    Opm::ParallelWellInfo<double> pinfo;
    std::vector<Opm::PerforationData<double>> connections = {{0,1,1,0,0},{1,1,1,0,1},{2,1,1,0,2}};
    using SingleWellState = Opm::SingleWellState<double, Opm::BlackOilDefaultFluidSystemIndices>;
    using IndexTraits = Opm::BlackOilDefaultFluidSystemIndices;
    using PhaseUsage = Opm::PhaseUsageInfo<IndexTraits>;

    PhaseUsage pu;
    pu.initFromPhases({Opm::Phases{true, true, true}});

    SingleWellState ws1("W1", pinfo, pu, true,  100.0, connections, 1.0);
    SingleWellState ws2("W2", pinfo, pu, true,  100.0, connections, 2.0);
    SingleWellState ws3("W3", pinfo, pu, false, 100.0, connections, 3.0);

    ws1.bhp = 100;
    ws1.thp = 200;

    ws2.init_timestep(ws1);
    BOOST_CHECK_EQUAL(ws2.bhp, ws1.bhp);
    BOOST_CHECK_EQUAL(ws2.thp, ws1.thp);

    ws3.bhp = ws1.bhp * 2;
    ws3.thp = ws1.thp * 2;
    ws3.init_timestep(ws1);
    BOOST_CHECK(ws3.bhp != ws1.bhp);
    BOOST_CHECK(ws3.thp != ws1.thp);
}

BOOST_AUTO_TEST_SUITE_END()
