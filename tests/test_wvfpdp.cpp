/*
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
 * \brief The well head pressure of a well with a pressure loss from WVFPDP.
 */
#define BOOST_TEST_MODULE Wvfpdp
#include "SimulatorFixture.hpp"

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Schedule/SummaryState.hpp>
#include <opm/input/eclipse/Schedule/VFPProdTable.hpp>
#include <opm/input/eclipse/Schedule/Well/WVFPDP.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/material/densead/Evaluation.hpp>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>
#include <opm/simulators/wells/StandardWell.hpp>
#include <opm/simulators/wells/VFPProperties.hpp>
#include <opm/simulators/wells/WellBhpThpCalculator.hpp>
#include <opm/simulators/wells/WellInterface.hpp>
#include <opm/simulators/wells/WellState.hpp>

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <vector>

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

namespace {

using TypeTag = Opm::Properties::TTag::TestTypeTag;
using FluidSystem = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>;
using IndexTraits = typename FluidSystem::IndexTraitsType;
using Eval = Opm::DenseAd::Evaluation<double, 3>;

// Gives access to the input data of the well.
struct WellAccess : public Opm::StandardWell<TypeTag>
{
    static constexpr auto ecl = &WellAccess::well_ecl_;
};

std::shared_ptr<Opm::WVFPDP> pressureLoss()
{
    const auto deck = Opm::Parser{}.parseString("WVFPDP\n 'B-1H' 5.0 2.0 /\n/\n");
    auto loss = std::make_shared<Opm::WVFPDP>();
    loss->update(deck["WVFPDP"].back().getRecord(0));
    return loss;
}

Opm::VFPProdTable tableWithData(const Opm::VFPProdTable& table, const std::vector<double>& data)
{
    return {table.getTableNum(), table.getDatumDepth(),
            table.getFloType(), table.getWFRType(), table.getGFRType(), table.getALQType(),
            table.getFloAxis(), table.getTHPAxis(), table.getWFRAxis(), table.getGFRAxis(), table.getALQAxis(),
            data};
}

// The table with a bottom hole pressure that hardly depends on the lowest well head pressures.
Opm::VFPProdTable tableWithFlatStart(const Opm::VFPProdTable& table)
{
    auto data = table.getTable();
    const auto& thp = table.getTHPAxis();
    const std::size_t values_per_thp = data.size() / thp.size();
    for (std::size_t i = 0; i < values_per_thp; ++i) {
        data[i] = data[i + values_per_thp] - 0.3 * (thp[1] - thp[0]);
    }
    return tableWithData(table, data);
}

constexpr double cubicMetrePerDay = Opm::unit::cubic(Opm::unit::meter) / Opm::unit::day;

// GLIFT1.DATA, report step 5: B-1H has a VFP table and a THP limit of 30 bar.
// Its pressure loss is given by WVFPDP.
class Producer
{
public:
    explicit Producer(const bool flat_start = false)
        : simulator_(Opm::initSimulator<TypeTag>("GLIFT1.DATA", "test_wvfpdp"))
        , loss_(pressureLoss())
    {
        const int report_step = 5;
        simulator_->model().applyInitialSolution();
        simulator_->setEpisodeIndex(-1);
        simulator_->setEpisodeLength(0.0);
        simulator_->startNextEpisode(/*episodeStartTime=*/0.0, /*episodeLength=*/1e30);
        simulator_->setTimeStepSize(43200);
        simulator_->problem().resetIterationForNewTimestep();
        simulator_->setEpisodeIndex(report_step);
        wellModel().beginReportStep(report_step);
        wellModel().beginTimeStep();
        auto logger_guard = wellModel().groupStateHelper().pushLogger();
        wellModel().calculateExplicitQuantities();

        const auto& wells = wellModel().localNonshutWells();
        const auto pos = std::ranges::find_if(wells, [](const auto& w) { return w->name() == "B-1H"; });
        BOOST_REQUIRE(pos != wells.end());
        well_ = pos->get();

        const auto number = well_->wellEcl().productionControls(summaryState()).vfp_table_number;
        table_ = well_->vfpProperties()->getProd()->getTable(number);
        if (flat_start) {
            table_ = tableWithFlatStart(table_);
        }
        const std::vector<std::reference_wrapper<const Opm::VFPInjTable>> no_tables{};
        plain_ = std::make_unique<VFPProperties>(
            no_tables, std::vector{std::cref(table_)}, wellState());
    }

    void lossFromKeyword()
    {
        (well_->*WellAccess::ecl).updateWVFPDP(loss_);
        well_->setVFPProperties(plain_.get());
    }

    // The well head pressure of the well under rate control.
    double thp(const std::vector<double>& rates, const double bhp)
    {
        auto& ws = wellState().well("B-1H");
        ws.production_cmode = Opm::Well::ProducerCMode::ORAT;
        ws.bhp = bhp;
        for (int phase = 0; phase < 3; ++phase) {
            ws.surface_rates[well_->phaseUsage().canonicalToActivePhaseIdx(phase)] = rates[phase];
        }
        auto logger_guard = wellModel().groupStateHelper().pushLogger();
        calculator().updateThp(/*rho=*/800.0, [this]() { return well_->getALQ(wellState()); },
                               wellState(), summaryState(),
                               wellModel().groupStateHelper().deferredLogger());
        return ws.thp;
    }

    // The bottom hole pressure at the THP limit, with its derivatives.
    Eval bhp(const std::vector<double>& rates)
    {
        std::vector<Eval> eval_rates;
        for (int phase = 0; phase < 3; ++phase) {
            eval_rates.push_back(Eval::createVariable(rates[phase], phase));
        }
        auto logger_guard = wellModel().groupStateHelper().pushLogger();
        return calculator().calculateBhpFromThp(wellState(), eval_rates, well_->wellEcl(), summaryState(),
                                                /*rho=*/800.0, wellModel().groupStateHelper().deferredLogger());
    }

private:
    using VFPProperties = Opm::VFPProperties<double, IndexTraits>;

    Opm::WellBhpThpCalculator<double, IndexTraits> calculator() const
    { return Opm::WellBhpThpCalculator<double, IndexTraits>(*well_); }

    Opm::BlackoilWellModel<TypeTag>& wellModel() { return simulator_->problem().wellModel(); }
    Opm::WellState<double, IndexTraits>& wellState() { return wellModel().wellState(); }
    const Opm::SummaryState& summaryState() const { return simulator_->vanguard().summaryState(); }

    std::unique_ptr<Opm::GetPropType<TypeTag, Opm::Properties::Simulator>> simulator_;
    std::shared_ptr<Opm::WVFPDP> loss_;
    Opm::WellInterface<TypeTag>* well_{nullptr};
    Opm::VFPProdTable table_;
    std::unique_ptr<VFPProperties> plain_;
};

// Rates of a producer with 20 % water and a gas-oil ratio of 120.
std::vector<double> production(const double liquid)
{
    std::vector<double> rates(3);
    rates[IndexTraits::waterPhaseIdx] = -0.2 * liquid * cubicMetrePerDay;
    rates[IndexTraits::oilPhaseIdx] = -0.8 * liquid * cubicMetrePerDay;
    rates[IndexTraits::gasPhaseIdx] = -0.8 * 120.0 * liquid * cubicMetrePerDay;
    return rates;
}

constexpr std::array liquidRates {300.0, 700.0, 1200.0, 3000.0, 7000.0};

} // Anonymous namespace

// The well head pressure that belongs to the bottom hole pressure at the THP limit is the limit.
BOOST_AUTO_TEST_CASE(ThpFromBhp)
{
    for (const bool flat_start : {false, true}) {
        Producer producer(flat_start);
        producer.lossFromKeyword();
        for (const double liquid : liquidRates) {
            const auto rates = production(liquid);
            const double thp = producer.thp(rates, producer.bhp(rates).value());
            BOOST_TEST_CONTEXT("liquid rate " << liquid << ", flat start " << flat_start)
            {
                BOOST_CHECK_CLOSE(thp, 30.0 * Opm::unit::barsa, 1e-3);
            }
        }
    }
}
