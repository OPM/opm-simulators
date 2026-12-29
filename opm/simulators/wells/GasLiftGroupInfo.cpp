/*
  Copyright 2021 Equinor ASA.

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
#include <opm/simulators/wells/GasLiftGroupInfo.hpp>

#include <opm/material/fluidsystems/BlackOilDefaultFluidSystemIndices.hpp>

#include <opm/input/eclipse/Schedule/GasLiftOpt.hpp>
#include <opm/input/eclipse/Schedule/Group/GSatProd.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/ScheduleState.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>

#include <opm/simulators/wells/GroupStateHelper.hpp>
#include <opm/simulators/wells/WellInterfaceGeneric.hpp>
#include <opm/simulators/wells/WellState.hpp>

#include <fmt/format.h>

#include <stdexcept>
#include <tuple>

namespace Opm {

template<typename Scalar, typename IndexTraits>
GasLiftGroupInfo<Scalar, IndexTraits>::
GasLiftGroupInfo(GLiftEclWells& ecl_wells,
                 const Schedule& schedule,
                 const SummaryState& summary_state,
                 const int report_step_idx,
                 const NewtonIterationContext& iterCtx,
                 DeferredLogger& deferred_logger,
                 WellState<Scalar, IndexTraits>& well_state,
                 const GroupState<Scalar>& group_state,
                 const Communication& comm,
                 bool glift_debug,
                 const GroupStateHelper<Scalar, IndexTraits>& group_state_helper)
    : GasLiftCommon<Scalar, IndexTraits>(well_state, group_state, deferred_logger, comm, glift_debug)
    , ecl_wells_{ecl_wells}
    , schedule_{schedule}
    , summary_state_{summary_state}
    , report_step_idx_{report_step_idx}
    , iterCtx_{iterCtx}
    , phase_usage_{well_state.phaseUsageInfo()}
    , glo_{schedule_.glo(report_step_idx_)}
    , group_state_helper_{group_state_helper}
{}

/****************************************
 * Public methods in alphabetical order
 ****************************************/

template<typename Scalar, typename IndexTraits>
Scalar
GasLiftGroupInfo<Scalar, IndexTraits>::
alqRate(const std::string& group_name)
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    return group_rate.alq();
}

template<typename Scalar, typename IndexTraits>
int GasLiftGroupInfo<Scalar, IndexTraits>::
getGroupIdx(const std::string& group_name)
{
    return this->group_idx_.at(group_name);
}

template<typename Scalar, typename IndexTraits>
Scalar
GasLiftGroupInfo<Scalar, IndexTraits>::
gasRate(const std::string& group_name) const
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    return group_rate.gasRate();
}

template<typename Scalar, typename IndexTraits>
Scalar
GasLiftGroupInfo<Scalar, IndexTraits>::
gasPotential(const std::string& group_name) const
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    return group_rate.gasPotential();
}

template<typename Scalar, typename IndexTraits>
Scalar
GasLiftGroupInfo<Scalar, IndexTraits>::
waterPotential(const std::string& group_name) const
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    return group_rate.waterPotential();
}

template<typename Scalar, typename IndexTraits>
Scalar
GasLiftGroupInfo<Scalar, IndexTraits>::
oilPotential(const std::string& group_name) const
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    return group_rate.oilPotential();
}

template<typename Scalar, typename IndexTraits>
std::optional<Scalar>
GasLiftGroupInfo<Scalar, IndexTraits>::
gasTarget(const std::string& group_name) const
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    return group_rate.gasTarget();
}

template<typename Scalar, typename IndexTraits>
Scalar
GasLiftGroupInfo<Scalar, IndexTraits>::
getRate(Rate rate_type, const std::string& group_name) const
{
    switch (rate_type) {
    case Rate::oil:
        return oilRate(group_name);
    case Rate::gas:
        return gasRate(group_name);
    case Rate::water:
        return waterRate(group_name);
    case Rate::liquid:
        return oilRate(group_name) + waterRate(group_name);
    default:
        // Need this to avoid compiler warning : control reaches end of non-void function
        throw std::runtime_error("This should not happen");
    }
}

template<typename Scalar, typename IndexTraits>
Scalar
GasLiftGroupInfo<Scalar, IndexTraits>::
getPotential(Rate rate_type, const std::string& group_name) const
{
    switch (rate_type) {
    case Rate::oil:
        return oilPotential(group_name);
    case Rate::gas:
        return gasPotential(group_name);
    case Rate::water:
        return waterPotential(group_name);
    case Rate::liquid:
        return oilPotential(group_name) + waterPotential(group_name);
    default:
        // Need this to avoid compiler warning : control reaches end of non-void function
        throw std::runtime_error("This should not happen");
    }
}

template<typename Scalar, typename IndexTraits>
std::tuple<Scalar, Scalar, Scalar, Scalar>
GasLiftGroupInfo<Scalar, IndexTraits>::
getRates(const int group_idx) const
{
    const auto& group_name = groupIdxToName(group_idx);
    auto& rates = this->group_rate_map_.at(group_name);
    return std::make_tuple(rates.oilRate(), rates.gasRate(), rates.waterRate(), rates.alq());
}

template<typename Scalar, typename IndexTraits>
std::optional<Scalar>
GasLiftGroupInfo<Scalar, IndexTraits>::
getTarget(Rate rate_type, const std::string& group_name) const
{
    switch (rate_type) {
    case Rate::oil:
        return oilTarget(group_name);
    case Rate::gas:
        return gasTarget(group_name);
    case Rate::water:
        return waterTarget(group_name);
    case Rate::liquid:
        return liquidTarget(group_name);
    default:
        // Need this to avoid compiler warning : control reaches end of non-void function
        throw std::runtime_error("This should not happen");
    }
}

template<typename Scalar, typename IndexTraits>
std::vector<std::pair<std::string,Scalar>>&
GasLiftGroupInfo<Scalar, IndexTraits>::
getWellGroups(const std::string& well_name)
{
    assert(this->well_group_map_.count(well_name) == 1);
    return this->well_group_map_[well_name];
}

template<typename Scalar, typename IndexTraits>
const std::string&
GasLiftGroupInfo<Scalar, IndexTraits>::
groupIdxToName(int group_idx) const
{
    const std::string* group_name = nullptr;
    // TODO:  An alternative to the below loop is to set up a reverse map from idx ->
    //   string, then we could in theory do faster lookup here..
    for (const auto& [key, value] : this->group_idx_) {
        if (value == group_idx) {
            // NOTE: it is assumed that the mapping from name->idx is one-to-one
            //   so there can only be one idx with a given group name.
            group_name = &key;
            break;
        }
    }
    // the caller is responsible for providing a valid idx, so group_name
    //   cannot be nullptr here..
    assert(group_name);
    return *group_name;
}

template<typename Scalar, typename IndexTraits>
bool GasLiftGroupInfo<Scalar, IndexTraits>::
hasAnyTarget(const std::string& group_name) const
{
    return oilTarget(group_name)   || gasTarget(group_name)
        || waterTarget(group_name) || liquidTarget(group_name);
}

template<typename Scalar, typename IndexTraits>
bool GasLiftGroupInfo<Scalar, IndexTraits>::
hasGroup(const std::string& group_name) const
{
    return this->group_rate_map_.count(group_name) == 1;
}

template<typename Scalar, typename IndexTraits>
bool GasLiftGroupInfo<Scalar, IndexTraits>::
hasWell(const std::string& well_name)
{
    return this->well_group_map_.count(well_name) == 1;
}

template<typename Scalar, typename IndexTraits>
void GasLiftGroupInfo<Scalar, IndexTraits>::
initialize()
{
    const auto& group = this->schedule_.getGroup("FIELD", this->report_step_idx_);
    initializeGroupRatesRecursive_(group);
    std::vector<std::string> group_names;
    std::vector<Scalar> group_efficiency;
    initializeWell2GroupMapRecursive_(
        group, group_names, group_efficiency, /*current efficiency=*/1.0);
}

template<typename Scalar, typename IndexTraits>
bool GasLiftGroupInfo<Scalar, IndexTraits>::
liftGasLimitExceeded(const std::string& well_name)
{
    return std::ranges::any_of(getWellGroups(well_name), [this](const auto& group) {
        const auto& group_name = group.first;
        const auto max_alq = maxAlq(group_name);
        const auto max_total_gas = maxTotalGasRate(group_name);
        const Scalar alq = alqRate(group_name);
        return (max_alq && alq > *max_alq) ||
               (max_total_gas && alq + gasRate(group_name) > *max_total_gas);
    });
}

template<typename Scalar, typename IndexTraits>
std::optional<Scalar>
GasLiftGroupInfo<Scalar, IndexTraits>::
liquidTarget(const std::string& group_name) const
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    return group_rate.liquidTarget();
}

template<typename Scalar, typename IndexTraits>
std::optional<Scalar>
GasLiftGroupInfo<Scalar, IndexTraits>::
maxAlq(const std::string& group_name)
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    return group_rate.maxAlq();
}

template<typename Scalar, typename IndexTraits>
std::optional<Scalar>
GasLiftGroupInfo<Scalar, IndexTraits>::
maxTotalGasRate(const std::string& group_name)
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    return group_rate.maxTotalGasRate();
}

template<typename Scalar, typename IndexTraits>
Scalar
GasLiftGroupInfo<Scalar, IndexTraits>::
oilRate(const std::string& group_name) const
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    return group_rate.oilRate();
}

template<typename Scalar, typename IndexTraits>
std::optional<Scalar>
GasLiftGroupInfo<Scalar, IndexTraits>::
oilTarget(const std::string& group_name) const
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    return group_rate.oilTarget();
}

template<typename Scalar, typename IndexTraits>
const std::string
GasLiftGroupInfo<Scalar, IndexTraits>::
rateToString(Rate rate) {
    switch (rate) {
    case Rate::oil:
        return "oil";
    case Rate::gas:
        return "gas";
    case Rate::water:
        return "water";
    case Rate::liquid:
        return "liquid";
    default:
        throw std::runtime_error("This should not happen");
    }
}

template<typename Scalar, typename IndexTraits>
Scalar
GasLiftGroupInfo<Scalar, IndexTraits>::
waterRate(const std::string& group_name) const
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    return group_rate.waterRate();
}

template<typename Scalar, typename IndexTraits>
std::optional<Scalar>
GasLiftGroupInfo<Scalar, IndexTraits>::
waterTarget(const std::string& group_name) const
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    return group_rate.waterTarget();
}

template<typename Scalar, typename IndexTraits>
void GasLiftGroupInfo<Scalar, IndexTraits>::
update(const std::string& group_name,
        Scalar delta_oil,
        Scalar delta_gas,
        Scalar delta_water,
        Scalar delta_alq)
{
    auto& group_rate = this->group_rate_map_.at(group_name);
    group_rate.update(delta_oil, delta_gas, delta_water, delta_alq);
}

template<typename Scalar, typename IndexTraits>
void GasLiftGroupInfo<Scalar, IndexTraits>::
updateRate(int idx,
           Scalar oil_rate,
           Scalar gas_rate,
           Scalar water_rate,
           Scalar alq)
{
    const auto& group_name = groupIdxToName(idx);
    auto& rates = this->group_rate_map_.at(group_name);
    rates.assign(oil_rate, gas_rate, water_rate, alq);
}

/****************************************
 * Protected methods in alphabetical order
 ****************************************/

template<typename Scalar, typename IndexTraits>
bool GasLiftGroupInfo<Scalar, IndexTraits>::
checkDoGasLiftOptimization_(const std::string& well_name)
{
    auto itr = this->ecl_wells_.find(well_name);
    if (itr == this->ecl_wells_.end()) {
        // well_name is not present in the well_model's well container
        //displayDebugMessage_("Could not find well in ecl_wells. Skipping.", well_name);
        return false;
    }

    // A stopped well needs more lift gas to flow, also after an oscillation
    if (this->well_state_.well(well_name).alq_state.oscillation() &&
        !this->stopped_wells_.contains(well_name))
    {
        displayDebugMessage_(
             "further optimization skipped due to oscillation in ALQ", well_name);
        return false;
    }

    const Well *well = (itr->second).first;
    //assert(well); // Should never be nullptr
    if (well->isInjector()) {
        displayDebugMessage_("Injector well. Skipping", well_name);
        return false;
    }
    if (this->optimize_only_thp_wells_) {
        const int well_index = (itr->second).second;
        const auto& ws = this->well_state_.well(well_index);
        const Well::ProducerCMode& control_mode = ws.production_cmode;
        if (control_mode != Well::ProducerCMode::THP ) {
            displayDebugMessage_("Not THP control. Skipping.", well_name);
            return false;
        }
    }
    if (!checkNewtonIterationIdxOk_(well_name)) {
        return false;
    }
    if (!this->glo_.has_well(well_name)) {
        displayDebugMessage_(
             "Gas Lift not activated: WLIFTOPT is probably missing. Skipping.", well_name);
        return false;
    }
    auto increment = this->glo_.gaslift_increment();
    // NOTE: According to the manual: LIFTOPT, item 1, :
    //   "Increment size for lift gas injection rate. Lift gas is
    //   allocated to individual wells in whole numbers of the increment
    //   size.  If gas lift optimization is no longer required, it can be
    //   turned off by entering a zero or negative number."
    if (increment <= 0) {
        if (this->debug) {
            const std::string msg = fmt::format(
                "Gas Lift switched off in LIFTOPT item 1 due to non-positive "
                "value: {}", increment);
                displayDebugMessage_(msg, well_name);
        }
        return false;
    }
    else {
        return true;
    }
}

template<typename Scalar, typename IndexTraits>
bool GasLiftGroupInfo<Scalar, IndexTraits>::
checkNewtonIterationIdxOk_(const std::string& well_name)
{
    if (this->glo_.all_newton()) {
        const int nupcol = this->schedule_[this->report_step_idx_].nupcol();
        // A well stopped after the last optimization would otherwise be closed without lift gas
        const bool optimize = this->iterCtx_.withinNupcol(nupcol)
            || this->stopped_wells_.contains(well_name);
        if (this->debug) {
            const std::string msg = fmt::format(
                "LIFTOPT item4 == YES, it = {}, nupcol = {} -->  GLIFT optimize = {}",
                this->iterCtx_.iteration(),
                nupcol,
                (optimize ? "TRUE" : "FALSE"));
            displayDebugMessage_(msg, well_name);
        }
        return optimize;
    }
    else {
        const bool optimize = this->iterCtx_.iteration() == 1;
        if (this->debug) {
            const std::string msg = fmt::format(
                    "LIFTOPT item4 == NO, it = {} --> GLIFT optimize = {}",
                    this->iterCtx_.iteration(),
                    (optimize ? "TRUE" : "FALSE"));
            displayDebugMessage_(msg, well_name);
        }
        return optimize;
    }
}

// This is called by each rank, but the value of "well_name" should be unique
// across ranks
template<typename Scalar, typename IndexTraits>
void GasLiftGroupInfo<Scalar, IndexTraits>::
debugDisplayWellContribution_(const std::string& gr_name,
                              const std::string& well_name,
                              Scalar eff_factor,
                              Scalar well_oil_rate,
                              Scalar well_gas_rate,
                              Scalar well_water_rate,
                              Scalar well_alq,
                              Scalar oil_rate,
                              Scalar gas_rate,
                              Scalar water_rate,
                              Scalar alq) const
{
    const std::string msg = fmt::format("Group rate for {} : Well {} : "
        "eff_factor = {}, oil_rate = {}, gas_rate = {}, water_rate = {}, "
        "alq = {}, New group rates:  oil = {}, gas = {}, water = {}, alq = {}",
        gr_name, well_name, eff_factor, well_oil_rate, well_gas_rate,
        well_water_rate, well_alq, oil_rate, gas_rate, water_rate, alq);
    displayDebugMessage_(msg);
}

template<typename Scalar, typename IndexTraits>
void GasLiftGroupInfo<Scalar, IndexTraits>::
debugDisplayUpdatedGroupRates(const std::string& name,
                              Scalar oil_rate,
                              Scalar gas_rate,
                              Scalar water_rate,
                              Scalar alq) const
{
    const std::string msg = fmt::format("Updated group info for {} : "
        "oil_rate = {}, gas_rate = {}, water_rate = {}, alq = {}",
        name, oil_rate, gas_rate, water_rate, alq);
    this->displayDebugMessageOnRank0_(msg);
}

template<typename Scalar, typename IndexTraits>
void GasLiftGroupInfo<Scalar, IndexTraits>::
debugEndInitializeGroup(const std::string& name) const
{
    const std::string msg = fmt::format("Finished with group {} ...", name);
    this->displayDebugMessageOnRank0_(msg);
}

template<typename Scalar, typename IndexTraits>
void GasLiftGroupInfo<Scalar, IndexTraits>::
debugStartInitializeGroup(const std::string& name) const
{
    const std::string msg = fmt::format("Initializing group {} ...", name);
    this->displayDebugMessageOnRank0_(msg);
}

template<typename Scalar, typename IndexTraits>
void GasLiftGroupInfo<Scalar, IndexTraits>::
displayDebugMessage_(const std::string& msg) const
{
    if (this->debug) {
        const std::string message = fmt::format("Init group info : {}", msg);
        this->logMessage_(/*prefix=*/"GLIFT", message);
    }
}

template<typename Scalar, typename IndexTraits>
void GasLiftGroupInfo<Scalar, IndexTraits>::
displayDebugMessage_(const std::string& msg, const std::string& well_name)
{
    if (this->debug) {
        const std::string message = fmt::format("Well {} : {}", well_name, msg);
        displayDebugMessage_(message);
    }
}

template<typename Scalar, typename IndexTraits>
std::tuple<Scalar, Scalar, Scalar, Scalar, Scalar, Scalar>
GasLiftGroupInfo<Scalar, IndexTraits>::
getProducerWellRates_(const Well* well, int well_index)
{
    const auto& ws= this->well_state_.well(well_index);
    const auto& wrate = ws.well_potentials;
    const auto& pu = this->phase_usage_;

    const auto oil_pot = pu.phaseIsActive(IndexTraits::oilPhaseIdx)
        ? wrate[pu.canonicalToActivePhaseIdx(IndexTraits::oilPhaseIdx)]
        : 0.0;

    const auto gas_pot = pu.phaseIsActive(IndexTraits::gasPhaseIdx)
        ? wrate[pu.canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx)]
        : 0.0;

    const auto water_pot = pu.phaseIsActive(IndexTraits::waterPhaseIdx)
        ? wrate[pu.canonicalToActivePhaseIdx(IndexTraits::waterPhaseIdx)]
        : 0.0;

    // The drawdown limit is a rate target like the others applied below, so
    // the rates this well contributes to its group must respect it too.
    auto controls = well->productionControls(this->summary_state_);
    WellInterfaceGeneric<Scalar, IndexTraits>::
        applyWeldrawRateLimit(*well, ws.weldraw_max_rate, controls);

    Scalar oil_rate = oil_pot;
    Scalar water_rate = water_pot;
    Scalar gas_rate = gas_pot;

    // The well rates are potentially limited by the targets
    // The other phases are scaled accordingly. i.e. we assume the phase fractions are the same
    // This is not 100% true but the best we can do without solving the well equation
    if (controls.hasControl(Well::ProducerCMode::ORAT) && oil_rate > static_cast<Scalar>(controls.oil_rate)) {
        water_rate *= (static_cast<Scalar>(controls.oil_rate) / oil_rate);
        gas_rate *= (static_cast<Scalar>(controls.oil_rate) / oil_rate);
        oil_rate = static_cast<Scalar>(controls.oil_rate);
    }

    if (controls.hasControl(Well::ProducerCMode::GRAT) && gas_rate > static_cast<Scalar>(controls.gas_rate)) {
        water_rate *= (static_cast<Scalar>(controls.gas_rate) / gas_rate);
        oil_rate *= (static_cast<Scalar>(controls.gas_rate) / gas_rate);
        gas_rate = static_cast<Scalar>(controls.gas_rate);
    }

    if (controls.hasControl(Well::ProducerCMode::WRAT) && water_rate > static_cast<Scalar>(controls.water_rate)) {
        oil_rate *= (static_cast<Scalar>(controls.water_rate) / water_rate);
        gas_rate *= (static_cast<Scalar>(controls.water_rate) / water_rate);
        water_rate = static_cast<Scalar>(controls.water_rate);
    }
    if (controls.hasControl(Well::ProducerCMode::LRAT)) {
        Scalar liquid_rate = oil_rate + water_rate;
        Scalar liquid_rate_lim = static_cast<Scalar>(controls.liquid_rate);
        if (liquid_rate > liquid_rate_lim) {
            water_rate = water_rate / liquid_rate * liquid_rate_lim;
            oil_rate = oil_rate / liquid_rate * liquid_rate_lim;
            gas_rate = gas_rate / liquid_rate * liquid_rate_lim;
        }
    }

    return {oil_rate, gas_rate, water_rate, oil_pot, gas_pot, water_pot};
}

template<typename Scalar, typename IndexTraits>
void
GasLiftGroupInfo<Scalar, IndexTraits>::
addSlaveRatesOfMasterGroup_([[maybe_unused]] const Group& group,
                            [[maybe_unused]] std::array<Scalar, 7>& rates) const
{
#ifdef RESERVOIR_COUPLING_ENABLED
    if (!this->group_state_helper_.isReservoirCouplingMaster()
        || !this->group_state_helper_.isReservoirCouplingMasterGroup(group))
    {
        return;
    }
    // A master group has no wells here: its rates are those of the slave group, as
    // last reported by the slave.  They are the same on all ranks, so they are added
    // after the communication of the rates of the wells.  With them, the master's own
    // gas lift wells see what the slaves produce and use in the groups they share.
    auto& [oil_rate, water_rate, gas_rate, oil_potential, water_potential, gas_potential, alq] = rates;
    using RcPhase = ReservoirCoupling::Phase;
    using RateKind = ReservoirCoupling::RateKind;
    const auto& master = this->group_state_helper_.reservoirCouplingMaster();
    const auto& name = group.name();
    oil_rate += master.getMasterGroupRate(name, RcPhase::Oil, RateKind::ProductionSurface);
    gas_rate += master.getMasterGroupRate(name, RcPhase::Gas, RateKind::ProductionSurface);
    water_rate += master.getMasterGroupRate(name, RcPhase::Water, RateKind::ProductionSurface);
    const auto& potentials = master.getSlaveGroupPotentials(name);
    oil_potential += potentials[RcPhase::Oil];
    gas_potential += potentials[RcPhase::Gas];
    water_potential += potentials[RcPhase::Water];
    alq += master.getMasterGroupGasLiftRate(name, /*network=*/false);
#endif
}

template<typename Scalar, typename IndexTraits>
std::tuple<Scalar, Scalar, Scalar, Scalar, Scalar, Scalar, Scalar>
GasLiftGroupInfo<Scalar, IndexTraits>::
initializeGroupRatesRecursive_(const Group& group)
{
    std::array<Scalar,7> rates{};
    if (this->debug) debugStartInitializeGroup(group.name());
    auto& [oil_rate, water_rate, gas_rate, oil_potential, water_potential, gas_potential, alq] = rates;

    if (group.hasSatelliteProduction()) {
        using RateProp = GSatProd::Rate;

        const auto gsat_prod = this->schedule_[this->report_step_idx_]
            .satelliteProduction(group.name())
            .getRates(this->summary_state_);

        // Note: We don't support reservoir production rates for satellite
        // groups.

        oil_rate        += gsat_prod[RateProp::Oil];
        water_rate      += gsat_prod[RateProp::Water];
        gas_rate        += gsat_prod[RateProp::Gas];

        oil_potential   += gsat_prod[RateProp::Oil];
        water_potential += gsat_prod[RateProp::Water];
        gas_potential   += gsat_prod[RateProp::Gas];

        alq             += gsat_prod[RateProp::GLift];
    }

    if (group.wellgroup()) {
        for (const std::string& well_name : group.wells()) {
            // NOTE: we cannot simply use:
            //
            //  const auto &well =
            //    this->schedule_.getWell(well_name, this->report_step_idx_);
            //
            // since the well may not be active (present in the well container)
            auto itr = this->ecl_wells_.find(well_name);
            if (itr != this->ecl_wells_.end()) {
                const Well *well = (itr->second).first;
                assert(well); // Should never be nullptr
                const int index = (itr->second).second;
                if (well->isProducer()) {
                    auto [sw_oil_rate, sw_gas_rate, sw_water_rate, sw_oil_pot, sw_gas_pot, sw_water_pot] = getProducerWellRates_(well, index);
                    auto sw_alq = this->well_state_.well(well_name).alq_state.get();
                    const Scalar factor = well->getEfficiencyFactor() *
                                          this->well_state_.getGlobalEfficiencyScalingFactor(well_name);
                    oil_rate += (factor * sw_oil_rate);
                    gas_rate += (factor * sw_gas_rate);
                    water_rate += (factor * sw_water_rate);
                    oil_potential += (factor * sw_oil_pot);
                    gas_potential += (factor * sw_gas_pot);
                    water_potential += (factor * sw_water_pot);

                    alq += (factor * sw_alq);
                    if (this->debug) {
                        debugDisplayWellContribution_(
                            group.name(), well_name, factor,
                            sw_oil_pot, sw_gas_pot, sw_water_pot, sw_alq,
                            oil_rate, gas_rate, water_rate, alq
                        );
                    }
                }
            }
        }
        this->comm_.sum(rates.data(), rates.size());
        // A reservoir coupling master group is a leaf group: no child groups
        this->addSlaveRatesOfMasterGroup_(group, rates);
    }
    else {
        for (const std::string& group_name : group.groups()) {
            if (!this->schedule_.back().groups.has(group_name))
                continue;
            const Group& sub_group = this->schedule_.getGroup(
                group_name, this->report_step_idx_);
            auto [sg_oil_rate, sg_gas_rate, sg_water_rate,
                  sg_oil_pot, sg_gas_pot, sg_water_pot, sg_alq]
                = initializeGroupRatesRecursive_(sub_group);
            const auto gefac = sub_group.getGroupEfficiencyFactor();
            oil_rate += (gefac * sg_oil_rate);
            gas_rate += (gefac * sg_gas_rate);
            water_rate += (gefac * sg_water_rate);
            oil_potential += (gefac * sg_oil_pot);
            gas_potential += (gefac * sg_gas_pot);
            water_potential += (gefac * sg_water_pot);
            alq += (gefac * sg_alq);
        }
    }
    if (this->debug) debugEndInitializeGroup(group.name());
    std::optional<Scalar> oil_target, gas_target, water_target, liquid_target, max_total_gas, max_alq;
    const auto& helper = this->group_state_helper_;
    liquid_target = helper.getProductionGroupRateLimit(group, Group::ProductionCMode::LRAT);
    oil_target = helper.getProductionGroupRateLimit(group, Group::ProductionCMode::ORAT);
    gas_target = helper.getProductionGroupRateLimit(group, Group::ProductionCMode::GRAT);
    water_target = helper.getProductionGroupRateLimit(group, Group::ProductionCMode::WRAT);
    // GLIFTOPT and GLIFTLIM, combined with the limits a reservoir coupling master imposes
    std::tie(max_alq, max_total_gas) = helper.getGasLiftGroupLimits(group);
    if (oil_target || liquid_target || water_target || gas_target || max_total_gas || max_alq) {
        updateGroupIdxMap_(group.name());
        this->group_rate_map_.try_emplace(group.name(),
            oil_rate, gas_rate, water_rate, alq,
            oil_potential, gas_potential, water_potential,
            oil_target, gas_target, water_target, liquid_target, max_total_gas, max_alq);
        if (this->debug) {
            debugDisplayUpdatedGroupRates(
                group.name(), oil_rate, gas_rate, water_rate, alq);
        }

        // The group rates are potentially limited by the group targets
        // The other phases are scaled accordingly. i.e. we assume the phase fractions are the same
        // This is not 100% true but the best we can do without solving the well equation
        if (oil_target && oil_rate > *oil_target)  {
            water_rate *= (*oil_target/oil_rate);
            gas_rate *= (*oil_target/oil_rate);
            oil_rate = *oil_target;
        }
        if (gas_target && gas_rate > *gas_target) {
            water_rate *= (*gas_target/gas_rate);
            oil_rate *= (*gas_target/gas_rate);
            gas_rate = *gas_target;
        }
        if (water_target && water_rate > *water_target) {
            oil_rate *= (*water_target/water_rate);
            gas_rate *= (*water_target/water_rate);
            water_rate = *water_target;
        }
        if (liquid_target) {
            Scalar liquid_rate = oil_rate + water_rate;
            Scalar liquid_rate_limited = *liquid_target;
            if (liquid_rate > liquid_rate_limited) {
                oil_rate = oil_rate / liquid_rate * liquid_rate_limited;
                water_rate = water_rate / liquid_rate * liquid_rate_limited;
                gas_rate = gas_rate / liquid_rate * liquid_rate_limited;
            }
        }
    }
    return std::make_tuple(oil_rate, gas_rate, water_rate, oil_potential, gas_potential, water_potential, alq);
}

template<typename Scalar, typename IndexTraits>
void GasLiftGroupInfo<Scalar, IndexTraits>::
initializeWell2GroupMapRecursive_(const Group& group,
                                  std::vector<std::string>& group_names,
                                  std::vector<Scalar>& group_efficiency,
                                  Scalar cur_efficiency)
{
    Scalar gfac = group.getGroupEfficiencyFactor();
    cur_efficiency = gfac * cur_efficiency;
    std::ranges::transform(group_efficiency, group_efficiency.begin(),
                           [gfac](const auto& item) { return item * gfac; });
    if (this->group_rate_map_.count(group.name()) == 1) {
        // extract the subset of groups that has limits or targets that can affect
        //   gas lift optimization.
        group_names.push_back(group.name());
        group_efficiency.push_back(gfac);
    }
    if (group.wellgroup()) {
        for (const std::string& well_name : group.wells()) {
            // TODO: can the same well be memember of two different groups
            //  (on the same recursion level) ?
            assert(this->well_group_map_.count(well_name) == 0);
            bool checkDoGasLift = checkDoGasLiftOptimization_(well_name);
            checkDoGasLift = this->comm_.max(checkDoGasLift);
            if (checkDoGasLift) {
                const auto &well = this->schedule_.getWell(
                    well_name, this->report_step_idx_);
                const Scalar wfac = well.getEfficiencyFactor() *
                                    this->well_state_.getGlobalEfficiencyScalingFactor(well_name);
                auto [itr, success] = this->well_group_map_.insert(
                      {well_name, /*empty vector*/ {}});
                assert(success);
                auto& vec = itr->second;
                assert(group_names.size() == group_efficiency.size());
                auto iter2 = group_efficiency.begin();
                for (auto iter1 = group_names.begin();
                     iter1 != group_names.end(); ++iter1)
                {
                    Scalar efficiency = (*iter2) * wfac;
                    vec.emplace_back(/*group_name=*/*iter1, efficiency);
                    ++iter2;
                }
            }
        }
    }
    else {
        for (const std::string& group_name : group.groups()) {
            if (!this->schedule_.back().groups.has(group_name))
                continue;
            const Group& sub_group = this->schedule_.getGroup(
                group_name, this->report_step_idx_);
            initializeWell2GroupMapRecursive_(
                sub_group, group_names, group_efficiency, cur_efficiency);
        }
    }
    if (this->group_rate_map_.count(group.name()) == 1) {
        group_names.pop_back();
        group_efficiency.pop_back();
    }
}

// TODO: It would be more efficient if the group idx map was build once
//  per time step (or better: once per report step) and saved e.g. in
//  the well state object, instead of rebuilding here for each of
//  NUPCOL well iteration for each time step.
template<typename Scalar, typename IndexTraits>
void GasLiftGroupInfo<Scalar, IndexTraits>::
updateGroupIdxMap_(const std::string& group_name)
{
    if (this->group_idx_.count(group_name) == 0) {
        //auto [itr, success] =
        this->group_idx_.try_emplace(group_name, this->next_group_idx_);
        this->next_group_idx_++;
    }
}

template class GasLiftGroupInfo<double, BlackOilDefaultFluidSystemIndices>;

#if FLOW_INSTANTIATE_FLOAT
template class GasLiftGroupInfo<float, BlackOilDefaultFluidSystemIndices>;
#endif

} // namespace Opm
