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
/*!
 * \file
 * \brief The pressure loss of WVFPDP must act as the same loss inside the lift table.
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
#include <opm/simulators/wells/VFPHelpers.hpp>
#include <opm/simulators/wells/VFPProperties.hpp>
#include <opm/simulators/wells/WellBhpThpCalculator.hpp>
#include <opm/simulators/wells/WellInterface.hpp>
#include <opm/simulators/wells/WellState.hpp>

#include <boost/test/unit_test.hpp>

#include <algorithm>
#include <array>
#include <cmath>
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

// The table with the pressure loss added to each of its values.
Opm::VFPProdTable tableWithLoss(const Opm::VFPProdTable& table, const Opm::WVFPDP& loss)
{
    auto data = table.getTable();
    const auto& thp = table.getTHPAxis();
    const std::size_t values_per_thp = data.size() / thp.size();
    for (std::size_t i = 0; i < data.size(); ++i) {
        data[i] += loss.getPressureLoss(data[i], thp[i / values_per_thp]);
    }
    return tableWithData(table, data);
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
// Its pressure loss is given by WVFPDP or is part of the table.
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
        table_with_loss_ = tableWithLoss(table_, *loss_);
        const std::vector<std::reference_wrapper<const Opm::VFPInjTable>> no_tables{};
        plain_ = std::make_unique<VFPProperties>(
            no_tables, std::vector{std::cref(table_)}, wellState());
        with_loss_ = std::make_unique<VFPProperties>(
            no_tables, std::vector{std::cref(table_with_loss_)}, wellState());
    }

    void lossFromKeyword()
    {
        (well_->*WellAccess::ecl).updateWVFPDP(loss_);
        well_->setVFPProperties(plain_.get());
    }

    void lossInTable()
    {
        (well_->*WellAccess::ecl).updateWVFPDP(std::make_shared<Opm::WVFPDP>());
        well_->setVFPProperties(with_loss_.get());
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
                               wellState(), wellModel().groupStateHelper().deferredLogger());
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

    // The slope of the lift curve without the pressure loss of WVFPDP.
    double slope(const std::vector<double>& rates)
    {
        return Opm::VFPHelpers<double>::bhp(table_,
                                            rates[IndexTraits::waterPhaseIdx],
                                            rates[IndexTraits::oilPhaseIdx],
                                            rates[IndexTraits::gasPhaseIdx],
                                            well_->getTHPConstraint(summaryState()),
                                            well_->getALQ(wellState()),
                                            0.0, 0.0, false).dflo;
    }

    // Whether the well is stable with an inflow that falls by productivity * dbhp.
    bool isStable(const std::vector<double>& rates, const double productivity)
    {
        auto& ipr_b = wellState().well("B-1H").implicit_ipr_b;
        std::ranges::fill(ipr_b, 0.0);
        ipr_b[well_->phaseUsage().canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx)] = productivity;
        return calculator().isStableSolution(wellState(), well_->wellEcl(), rates, summaryState());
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
    Opm::VFPProdTable table_with_loss_;
    std::unique_ptr<VFPProperties> plain_;
    std::unique_ptr<VFPProperties> with_loss_;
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

// WVFPDP gives the same bottom hole pressure and derivatives as a lift table whose values contain the
// same pressure loss. The expected values are those of this table.
BOOST_AUTO_TEST_CASE(BhpAndDerivatives)
{
    Producer producer;
    for (const double liquid : liquidRates) {
        producer.lossFromKeyword();
        const auto bhp_keyword = producer.bhp(production(liquid));
        producer.lossInTable();
        const auto bhp_table = producer.bhp(production(liquid));
        BOOST_TEST_CONTEXT("liquid rate " << liquid)
        {
            BOOST_CHECK_CLOSE(bhp_keyword.value(), bhp_table.value(), 1e-8);
            for (int phase = 0; phase < 3; ++phase) {
                BOOST_CHECK_CLOSE(bhp_keyword.derivative(phase), bhp_table.derivative(phase), 1e-6);
            }
        }
    }
}

// WVFPDP changes the slope of the lift curve, and with it the inflow for which the well is stable. The
// expected answer is that of the lift table whose values contain the same pressure loss.
BOOST_AUTO_TEST_CASE(StablePartOfLiftCurve)
{
    Producer producer;
    int num_falling = 0;
    for (const double liquid : liquidRates) {
        const auto rates = production(liquid);
        const double slope = producer.slope(rates);
        if (slope >= 0.0) {
            continue;
        }
        ++num_falling;
        // WVFPDP doubles the slope. The inflow has to be steeper than that.
        for (const double factor : {1.5, 2.5}) {
            const double productivity = 1.0 / (factor * std::abs(slope));
            producer.lossFromKeyword();
            const bool stable_keyword = producer.isStable(rates, productivity);
            producer.lossInTable();
            const bool stable_table = producer.isStable(rates, productivity);
            BOOST_CHECK_EQUAL(stable_keyword, stable_table);
            BOOST_CHECK_EQUAL(stable_table, factor > 2.0);
        }
    }
    BOOST_CHECK_GT(num_falling, 0);
}
