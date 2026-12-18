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

#include <opm/simulators/utils/satfunc/HysteresisConsistencyChecks.hpp>

#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/EclipseState/Phase.hpp>
#include <opm/input/eclipse/EclipseState/Runspec.hpp>

#include <opm/simulators/utils/satfunc/ScaledSatfuncCheckPoint.hpp>
#include <opm/simulators/utils/satfunc/UnscaledSatfuncCheckPoint.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <cmath>

namespace {

    /// Tolerance for comparing end-point saturations.
    template <typename Scalar>
    constexpr Scalar saturationTolerance = Scalar{1.0e-6};

    template <typename Scalar>
    bool allFinite(std::initializer_list<Scalar> values)
    {
        return std::ranges::all_of(values, [](const Scalar v) { return std::isfinite(v); });
    }

} // Anonymous namespace

// ---------------------------------------------------------------------------

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::Hysteresis::CriticalGasGO<Scalar>::
testImpl(const EclEpsScalingPointsInfo<Scalar>& imbibition)
{
    this->swl_ = this->drainage().Swl;
    this->sgcr_ = this->drainage().Sgcr;
    this->iswl_ = imbibition.Swl;
    this->isgcr_ = imbibition.Sgcr;

    // These are the critical non-wetting saturations Sncrd and Sncri of
    // the gas-oil system in EclHysteresisTwoPhaseLawParams.
    if (! allFinite({this->swl_, this->sgcr_, this->iswl_, this->isgcr_}) ||
        (this->isgcr_ + this->iswl_ < this->sgcr_ + this->swl_ - saturationTolerance<Scalar>))
    {
        this->setViolated();
        this->setCritical();
    }
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::Hysteresis::CriticalOilOW<Scalar>::
testImpl(const EclEpsScalingPointsInfo<Scalar>& imbibition)
{
    this->sowcr_ = this->drainage().Sowcr;
    this->isowcr_ = imbibition.Sowcr;

    if (! allFinite({this->sowcr_, this->isowcr_}) ||
        (this->isowcr_ < this->sowcr_ - saturationTolerance<Scalar>))
    {
        this->setViolated();
        this->setCritical();
    }
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::Hysteresis::CriticalGasGW<Scalar>::
testImpl(const EclEpsScalingPointsInfo<Scalar>& imbibition)
{
    this->sgcr_ = this->drainage().Sgcr;
    this->isgcr_ = imbibition.Sgcr;

    if (! allFinite({this->sgcr_, this->isgcr_}) ||
        (this->isgcr_ < this->sgcr_ - saturationTolerance<Scalar>))
    {
        this->setViolated();
        this->setCritical();
    }
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::Hysteresis::ConnateWater<Scalar>::
testImpl(const EclEpsScalingPointsInfo<Scalar>& imbibition)
{
    this->swl_ = this->drainage().Swl;
    this->iswl_ = imbibition.Swl;

    if (! allFinite({this->swl_, this->iswl_}) ||
        (std::abs(this->iswl_ - this->swl_) > saturationTolerance<Scalar>))
    {
        this->setViolated();
    }
}

// ---------------------------------------------------------------------------

template <typename Scalar>
bool Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
isApplicable(const EclipseState& eclipseState)
{
    // Same condition as for using Sncrt in EclHysteresisTwoPhaseLawParams.
    const auto& hyst = eclipseState.runspec().hysterPar();
    if (! hyst.active()) {
        return false;
    }

    const auto krModel = hyst.krHysteresisModel();

    return (krModel == 2) || (krModel == 3) || (krModel == 4)
        || (hyst.pcHysteresisModel() == 0);
}

template <typename Scalar>
Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
HysteresisConsistencyCheckManager(const std::size_t    numSamplePoints,
                                  const EclipseState&  eclipseState,
                                  const LocalToGlobal& localToGlobal)
    : localToGlobal_ { localToGlobal }
    , drainage_      { std::make_shared<EclEpsScalingPointsInfo<Scalar>>() }
    , checks_        { "Grid Block", numSamplePoints }
{
    const auto& rspec = eclipseState.runspec();
    const auto& phases = rspec.phases();

    this->rtep_ = satfunc::getRawTableEndpoints
        (eclipseState.getTableManager(), phases,
         rspec.saturationFunctionControls().minimumRelpermMobilityThreshold());

    this->rfunc_ = satfunc::getRawFunctionValues
        (eclipseState.getTableManager(), phases, this->rtep_);

    const auto& fp = eclipseState.fieldProps();
    const auto* satnum = &fp.get_int("SATNUM");
    const auto* imbnum = fp.has_int("IMBNUM") ? &fp.get_int("IMBNUM") : satnum;

    using UEP = typename UnscaledSatfuncCheckPoint<Scalar>::UnscaledEndPoints;
    const auto regIdxOffset = 1; // Region indices are one-based.
    const auto unscaledEndPoints = UEP { &this->rtep_, &this->rfunc_ };

    auto drainageUnscaled = std::make_unique<UnscaledSatfuncCheckPoint<Scalar>>
        (satnum, regIdxOffset, unscaledEndPoints);
    auto imbibitionUnscaled = std::make_unique<UnscaledSatfuncCheckPoint<Scalar>>
        (imbnum, regIdxOffset, unscaledEndPoints);

    if (rspec.endpointScaling()) {
        this->drainageProps_ = std::make_unique<EclEpsGridProperties>(eclipseState, false);
        this->imbibitionProps_ = std::make_unique<EclEpsGridProperties>(eclipseState, true);

        this->drainagePoint_ = std::make_unique<ScaledSatfuncCheckPoint<Scalar>>
            (*drainageUnscaled, &eclipseState, this->drainageProps_.get(), localToGlobal);
        this->imbibitionPoint_ = std::make_unique<ScaledSatfuncCheckPoint<Scalar>>
            (*imbibitionUnscaled, &eclipseState, this->imbibitionProps_.get(), localToGlobal);
    }
    else {
        this->drainagePoint_ = std::move(drainageUnscaled);
        this->imbibitionPoint_ = std::move(imbibitionUnscaled);
    }

    const auto oil = phases.active(Phase::OIL);
    const auto gas = phases.active(Phase::GAS);
    const auto water = phases.active(Phase::WATER);

    namespace HChecks = Hysteresis;
    std::shared_ptr<const EclEpsScalingPointsInfo<Scalar>> drainage = this->drainage_;

    this->checks_.resetCheckSet();
    if (oil && gas) {
        this->checks_.addCheck(std::make_unique<HChecks::CriticalGasGO<Scalar>>(drainage));
    }
    if (oil && water) {
        this->checks_.addCheck(std::make_unique<HChecks::CriticalOilOW<Scalar>>(drainage));
    }
    if (gas && water && ! oil) {
        this->checks_.addCheck(std::make_unique<HChecks::CriticalGasGW<Scalar>>(drainage));
    }
    if (oil && water) {
        this->checks_.addCheck(std::make_unique<HChecks::ConnateWater<Scalar>>(drainage));
    }
    this->checks_.finaliseCheckSet();

    const auto& gdims = eclipseState.gridDims();
    const auto nchar = std::max({
            fmt::formatted_size("{}", gdims.getNX()),
            fmt::formatted_size("{}", gdims.getNY()),
            fmt::formatted_size("{}", gdims.getNZ()),
        });

    this->checks_.setPointIDFormatCallback([nchar, gdims](const std::size_t globalCell)
    {
        const auto ijk = gdims.getIJK(globalCell);

        return fmt::format("({1:>{0}}, {2:>{0}}, {3:>{0}})", nchar,
                           ijk[0] + 1, ijk[1] + 1, ijk[2] + 1);
    });
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
reportFailures(const ViolationLevel      level,
               const ReportRecordOutput& emitReportRecord) const
{
    if (! this->isRoot_) {
        return;
    }

    this->checks_.reportFailures(level, emitReportRecord);
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
runCellChecks(const int cellIdx)
{
    this->drainagePoint_->populateCheckPoint(cellIdx, *this->drainage_);

    auto imbibition = EclEpsScalingPointsInfo<Scalar>{};
    this->imbibitionPoint_->populateCheckPoint(cellIdx, imbibition);

    this->checks_.checkEndpoints(this->localToGlobal_(cellIdx), imbibition);
}

// ===========================================================================
// Explicit Specialisations
//
// No other code below this separator
// ===========================================================================

template class Opm::Satfunc::PhaseChecks::Hysteresis::CriticalGasGO<float>;
template class Opm::Satfunc::PhaseChecks::Hysteresis::CriticalGasGO<double>;

template class Opm::Satfunc::PhaseChecks::Hysteresis::CriticalOilOW<float>;
template class Opm::Satfunc::PhaseChecks::Hysteresis::CriticalOilOW<double>;

template class Opm::Satfunc::PhaseChecks::Hysteresis::CriticalGasGW<float>;
template class Opm::Satfunc::PhaseChecks::Hysteresis::CriticalGasGW<double>;

template class Opm::Satfunc::PhaseChecks::Hysteresis::ConnateWater<float>;
template class Opm::Satfunc::PhaseChecks::Hysteresis::ConnateWater<double>;

template class Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<float>;
template class Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<double>;
