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
#include <array>
#include <cmath>
#include <initializer_list>
#include <vector>

namespace {

    /// Regularisation of Land's constant in EclHysteresisTwoPhaseLawParams
    /// (saturationEpsilon_): C = 1/(Sncri - Sncrd + eps) - 1/(Snmaxd - Sncrd)
    /// is negative if and only if Sncri - Sncrd < -eps.
    template <typename Scalar>
    constexpr Scalar landEpsilon = Scalar{1.0e-12};

    /// Tolerance for the connate water warning.
    template <typename Scalar>
    constexpr Scalar connateTolerance = Scalar{1.0e-6};

    /// Properties of the end-points, for selecting the suggested
    /// corrections.  The first three are corrections which resolve a
    /// critical violation.
    enum Flag : unsigned {
        FixConnateWater = 1u << 0,  //!< Copy SWL (SWCR, SGU) to ISWL (...)
        FixCriticalGas = 1u << 1,   //!< Copy SGCR to ISGCR
        FixCriticalOil = 1u << 2,   //!< Copy SOWCR to ISOWCR
        GasOilIswlBelow = 1u << 3,  //!< ISWL < SWL in the gas-oil system
        GasOilIsgcrBelow = 1u << 4, //!< ISGCR < SGCR in the gas-oil system
    };

    constexpr auto allFlags = std::array {
        FixConnateWater, FixCriticalGas, FixCriticalOil, GasOilIswlBelow, GasOilIsgcrBelow
    };

    template <typename Scalar>
    bool allFinite(std::initializer_list<Scalar> values)
    {
        return std::ranges::all_of(values, [](const Scalar v) { return std::isfinite(v); });
    }

    template <typename Scalar>
    bool below(const Scalar imbibition, const Scalar drainage)
    {
        return imbibition - drainage < -landEpsilon<Scalar>;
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
        below(this->isgcr_ + this->iswl_, this->sgcr_ + this->swl_))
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
        below(this->isowcr_, this->sowcr_))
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
        below(this->isgcr_, this->sgcr_))
    {
        this->setViolated();
        this->setCritical();
    }
}

// ---------------------------------------------------------------------------

template <typename Scalar>
bool Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
isApplicable(const EclipseState& eclipseState)
{
    const auto& phases = eclipseState.runspec().phases();
    if (phases.active(Phase::OIL) + phases.active(Phase::GAS) + phases.active(Phase::WATER) < 2) {
        return false;
    }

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
    , gridDims_      { eclipseState.gridDims() }
    , drainage_      { std::make_shared<EclEpsScalingPointsInfo<Scalar>>() }
    , checks_        { "Grid Block", numSamplePoints }
{
    const auto& rspec = eclipseState.runspec();
    const auto& phases = rspec.phases();

    const auto oil = phases.active(Phase::OIL);
    const auto gas = phases.active(Phase::GAS);
    const auto water = phases.active(Phase::WATER);
    this->gasOil_ = oil && gas;
    this->oilWater_ = oil && water;
    this->gasWater_ = gas && water && ! oil;

    this->rtep_ = satfunc::getRawTableEndpoints
        (eclipseState.getTableManager(), phases,
         rspec.saturationFunctionControls().minimumRelpermMobilityThreshold());

    this->rfunc_ = satfunc::getRawFunctionValues
        (eclipseState.getTableManager(), phases, this->rtep_);

    // IMBNUM is read unconditionally, which gives its default (1) if it is
    // not in the deck, like for the imbibition end-points of the material
    // law (EclEpsGridProperties).
    const auto& fp = eclipseState.fieldProps();
    const auto* satnum = &fp.get_int("SATNUM");
    const auto* imbnum = &fp.get_int("IMBNUM");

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

    namespace HChecks = Hysteresis;
    const std::shared_ptr<const EclEpsScalingPointsInfo<Scalar>> drainage = this->drainage_;

    this->checks_.resetCheckSet();
    if (this->gasOil_) {
        this->checks_.addCheck(std::make_unique<HChecks::CriticalGasGO<Scalar>>(drainage));
    }
    if (this->oilWater_) {
        this->checks_.addCheck(std::make_unique<HChecks::CriticalOilOW<Scalar>>(drainage));
    }
    if (this->gasWater_) {
        this->checks_.addCheck(std::make_unique<HChecks::CriticalGasGW<Scalar>>(drainage));
    }
    this->checks_.finaliseCheckSet();

    this->checks_.setPointIDFormatCallback([this](const std::size_t globalCell)
    { return this->formatCell(globalCell); });
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
reportFailures(const ReportRecordOutput& emitReportRecord) const
{
    if (! this->isRoot_) {
        return;
    }

    this->checks_.reportFailures(SatfuncConsistencyChecks<Scalar>::ViolationLevel::Critical,
                                 emitReportRecord);
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
reportWarnings(const ReportRecordOutput& emitReportRecord) const
{
    if (! this->isRoot_ || (this->connateCount_ == 0)) {
        return;
    }

    auto message = fmt::format("Killough hysteresis: the imbibition connate water "
                               "saturation differs from the drainage one in cell {} "
                               "(SWL = {:.6g}, ISWL = {:.6g})",
                               this->formatCell(this->connateFirst_),
                               this->connateSwl_, this->connateIswl_);

    if (const auto others = this->connateCount_ - 1; others > 0) {
        message += fmt::format(" and in {} further cell{}",
                               others, (others == 1) ? "" : "s");
    }

    emitReportRecord(message + '.');
}

template <typename Scalar>
std::string Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
suggestedFix() const
{
    auto fixes = this->flags_ & (FixConnateWater | FixCriticalGas | FixCriticalOil);
    if (this->anyWarnings()) {
        fixes |= FixConnateWater;
    }

    if (fixes == 0) {
        return {};
    }

    // The copies apply to all cells.  In the gas-oil system, copying SWL
    // only leaves cells with ISGCR < SGCR inconsistent, and copying SGCR
    // only leaves cells with ISWL < SWL inconsistent, so include the other
    // copy as well in these cases.
    if (this->gasOil_) {
        for (bool changed = true; changed; ) {
            const auto before = fixes;
            if (((fixes & FixConnateWater) != 0) && ((this->flags_ & GasOilIsgcrBelow) != 0)) {
                fixes |= FixCriticalGas;
            }
            if (((fixes & FixCriticalGas) != 0) && ((this->flags_ & GasOilIswlBelow) != 0)) {
                fixes |= FixConnateWater;
            }
            changed = (fixes != before);
        }
    }

    std::string copies;
    if ((fixes & FixConnateWater) != 0) {
        // SWCR and SGU are usually scaled together with SWL.
        copies += "      SWL ISWL /\n      SWCR ISWCR /\n";
        if (this->gasOil_) {
            copies += "      SGU ISGU /\n";
        }
    }
    if ((fixes & FixCriticalGas) != 0) {
        copies += "      SGCR ISGCR /\n";
    }
    if ((fixes & FixCriticalOil) != 0) {
        copies += "      SOWCR ISOWCR /\n";
    }

    auto msg = fmt::format("Consider imbibition end-points consistent with the drainage "
                           "end-points, for example in the PROPS section:\n"
                           "    COPY\n{}    /\n", copies);

    if ((fixes & (FixCriticalGas | FixCriticalOil)) != 0) {
        msg += "or imbibition critical saturations above the drainage ones, to model trapping.\n";
    }

    msg += "The imbibition curves are scaled by the imbibition end-point keywords "
           "(ISWL, ISGCR, ...) only, and keep the end-points of the IMBNUM tables "
           "where these are not given.";

    return msg;
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
runCellChecks(const int cellIdx)
{
    const auto pointID = this->localToGlobal_(cellIdx);

    auto imbibition = EclEpsScalingPointsInfo<Scalar>{};
    this->drainagePoint_->populateCheckPoint(cellIdx, *this->drainage_);
    this->imbibitionPoint_->populateCheckPoint(cellIdx, imbibition);

    this->checks_.checkEndpoints(pointID, imbibition);

    const auto& drainage = *this->drainage_;

    if (this->gasOil_) {
        const auto iswlBelow = below(imbibition.Swl, drainage.Swl);
        const auto isgcrBelow = below(imbibition.Sgcr, drainage.Sgcr);
        if (iswlBelow) {
            this->flags_ |= GasOilIswlBelow;
        }
        if (isgcrBelow) {
            this->flags_ |= GasOilIsgcrBelow;
        }
        if (below(imbibition.Sgcr + imbibition.Swl, drainage.Sgcr + drainage.Swl)) {
            // At least one of the two terms is below.
            if (imbibition.Swl < drainage.Swl) {
                this->flags_ |= FixConnateWater;
            }
            if (imbibition.Sgcr < drainage.Sgcr) {
                this->flags_ |= FixCriticalGas;
            }
        }
    }

    if (this->oilWater_ && below(imbibition.Sowcr, drainage.Sowcr)) {
        this->flags_ |= FixCriticalOil;
    }

    if (this->gasWater_ && below(imbibition.Sgcr, drainage.Sgcr)) {
        this->flags_ |= FixCriticalGas;
    }

    if (this->oilWater_) {
        if (! allFinite({drainage.Swl, imbibition.Swl}) ||
            (std::abs(imbibition.Swl - drainage.Swl) > connateTolerance<Scalar>))
        {
            ++this->connateCount_;
            if (pointID < this->connateFirst_) {
                this->connateFirst_ = pointID;
                this->connateSwl_ = drainage.Swl;
                this->connateIswl_ = imbibition.Swl;
            }
        }
    }
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
collectFailures(const Parallel::Communication& comm)
{
    this->checks_.collectFailures(this->root_, comm);

    // Union of the flags over all ranks.
    auto hasFlag = std::array<int, allFlags.size()>{};
    for (std::size_t i = 0; i < allFlags.size(); ++i) {
        hasFlag[i] = (this->flags_ & allFlags[i]) != 0;
    }
    comm.max(hasFlag.data(), static_cast<int>(hasFlag.size()));
    for (std::size_t i = 0; i < allFlags.size(); ++i) {
        if (hasFlag[i] != 0) {
            this->flags_ |= allFlags[i];
        }
    }

    // Connate water warnings: total count on all ranks, first cell on the
    // root.  The point IDs are gathered as such, so that the sentinel of
    // ranks without warnings compares as the largest ID.
    comm.sum(&this->connateCount_, 1);

    const auto size = static_cast<std::size_t>(comm.size());
    auto firstIDs = std::vector<std::size_t>(this->isRoot_ ? size : 0);
    comm.gather(&this->connateFirst_, firstIDs.data(), 1, this->root_);

    const auto values = std::array {
        static_cast<double>(this->connateSwl_), static_cast<double>(this->connateIswl_)
    };
    auto allValues = std::vector<double>(this->isRoot_ ? values.size() * size : 0);
    comm.gather(values.data(), allValues.data(), static_cast<int>(values.size()), this->root_);

    if (! this->isRoot_) {
        return;
    }

    for (std::size_t r = 0; r < size; ++r) {
        if (firstIDs[r] < this->connateFirst_) {
            this->connateFirst_ = firstIDs[r];
            this->connateSwl_ = static_cast<Scalar>(allValues[2*r + 0]);
            this->connateIswl_ = static_cast<Scalar>(allValues[2*r + 1]);
        }
    }
}

template <typename Scalar>
std::string Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
formatCell(const std::size_t globalCell) const
{
    const auto ijk = this->gridDims_.getIJK(globalCell);
    const auto nchar = std::max({
            fmt::formatted_size("{}", this->gridDims_.getNX()),
            fmt::formatted_size("{}", this->gridDims_.getNY()),
            fmt::formatted_size("{}", this->gridDims_.getNZ()),
        });

    return fmt::format("({1:>{0}}, {2:>{0}}, {3:>{0}})", nchar,
                       ijk[0] + 1, ijk[1] + 1, ijk[2] + 1);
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

template class Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<float>;
template class Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<double>;
