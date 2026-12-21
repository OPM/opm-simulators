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

namespace {

    /// Regularisation of Land's constant in EclHysteresisTwoPhaseLawParams
    /// (saturationEpsilon_): C = 1/(Sncri - Sncrd + eps) - 1/(Snmaxd - Sncrd)
    /// is negative if and only if Sncri - Sncrd < -eps.
    template <typename Scalar>
    constexpr Scalar landEpsilon = Scalar{1.0e-12};

    template <typename Scalar>
    bool allFinite(std::initializer_list<Scalar> values)
    {
        return std::ranges::all_of(values, [](const Scalar v) { return std::isfinite(v); });
    }

} // Anonymous namespace

// ---------------------------------------------------------------------------

template <typename Scalar>
std::string Opm::Satfunc::PhaseChecks::Hysteresis::CriticalGasGO<Scalar>::
description() const
{
    return fmt::format("Killough hysteresis, gas-oil, {}: imbibition critical gas "
                       "saturation not below drainage (both including connate water)",
                       this->regions());
}

template <typename Scalar>
unsigned Opm::Satfunc::PhaseChecks::Hysteresis::CriticalGasGO<Scalar>::
fixes() const
{
    auto result = unsigned{Fix::None};
    if (this->iswl_ < this->swl_) {
        result |= Fix::ConnateWater;
    }
    if (this->isgcr_ < this->sgcr_) {
        result |= Fix::CriticalGas;
    }
    return result;
}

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
        ((this->isgcr_ + this->iswl_) - (this->sgcr_ + this->swl_) < -landEpsilon<Scalar>))
    {
        this->setViolated();
        this->setCritical();
    }
}

template <typename Scalar>
std::string Opm::Satfunc::PhaseChecks::Hysteresis::CriticalOilOW<Scalar>::
description() const
{
    return fmt::format("Killough hysteresis, oil-water, {}: imbibition critical oil "
                       "saturation not below drainage", this->regions());
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::Hysteresis::CriticalOilOW<Scalar>::
testImpl(const EclEpsScalingPointsInfo<Scalar>& imbibition)
{
    this->sowcr_ = this->drainage().Sowcr;
    this->isowcr_ = imbibition.Sowcr;

    if (! allFinite({this->sowcr_, this->isowcr_}) ||
        (this->isowcr_ - this->sowcr_ < -landEpsilon<Scalar>))
    {
        this->setViolated();
        this->setCritical();
    }
}

template <typename Scalar>
std::string Opm::Satfunc::PhaseChecks::Hysteresis::CriticalGasGW<Scalar>::
description() const
{
    return fmt::format("Killough hysteresis, gas-water, {}: imbibition critical gas "
                       "saturation not below drainage", this->regions());
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::Hysteresis::CriticalGasGW<Scalar>::
testImpl(const EclEpsScalingPointsInfo<Scalar>& imbibition)
{
    this->sgcr_ = this->drainage().Sgcr;
    this->isgcr_ = imbibition.Sgcr;

    if (! allFinite({this->sgcr_, this->isgcr_}) ||
        (this->isgcr_ - this->sgcr_ < -landEpsilon<Scalar>))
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
RegionPair::RegionPair(std::string regionsArg,
                       std::unique_ptr<SatfuncCheckPointInterface<Scalar>> drainageArg,
                       std::unique_ptr<SatfuncCheckPointInterface<Scalar>> imbibitionArg,
                       const std::size_t numSamplePoints)
    : regions         { std::move(regionsArg) }
    , drainagePoint   { std::move(drainageArg) }
    , imbibitionPoint { std::move(imbibitionArg) }
    , checks          { "Grid Block", numSamplePoints }
{}

template <typename Scalar>
Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
HysteresisConsistencyCheckManager(const std::size_t    numSamplePoints,
                                  const EclipseState&  eclipseState,
                                  const LocalToGlobal& localToGlobal)
    : localToGlobal_ { localToGlobal }
    , gridDims_      { eclipseState.gridDims() }
    , drainage_      { std::make_shared<EclEpsScalingPointsInfo<Scalar>>() }
{
    const auto& rspec = eclipseState.runspec();
    const auto& phases = rspec.phases();

    this->checkConnateWater_ = phases.active(Phase::OIL) && phases.active(Phase::WATER);
    this->gasOil_ = phases.active(Phase::OIL) && phases.active(Phase::GAS);

    this->rtep_ = satfunc::getRawTableEndpoints
        (eclipseState.getTableManager(), phases,
         rspec.saturationFunctionControls().minimumRelpermMobilityThreshold());

    this->rfunc_ = satfunc::getRawFunctionValues
        (eclipseState.getTableManager(), phases, this->rtep_);

    if (rspec.endpointScaling()) {
        this->drainageProps_ = std::make_unique<EclEpsGridProperties>(eclipseState, false);
        this->imbibitionProps_ = std::make_unique<EclEpsGridProperties>(eclipseState, true);
    }

    // IMBNUM is read unconditionally, which gives its default (1) if it is
    // not in the deck, like for the imbibition end-points and the material
    // law (EclEpsGridProperties).
    const auto& fp = eclipseState.fieldProps();
    const auto* satnum = &fp.get_int("SATNUM");
    const auto* imbnum = &fp.get_int("IMBNUM");

    this->addRegionPair(eclipseState, "SATNUM/IMBNUM", satnum, imbnum, numSamplePoints);

    // Directional relative permeabilities: the drainage region of direction
    // d is KRNUMd, or SATNUM if not given, and the imbibition region is
    // IMBNUMd, or IMBNUM if not given (EclMaterialLaw::InitParams).
    // Directions without any of them coincide with SATNUM/IMBNUM.
    for (const auto* dir : {"X", "Y", "Z"}) {
        const auto krnum = fmt::format("KRNUM{}", dir);
        const auto imbnumDir = fmt::format("IMBNUM{}", dir);
        const auto hasKrnum = fp.has_int(krnum);
        const auto hasImbnum = fp.has_int(imbnumDir);
        if (! hasKrnum && ! hasImbnum) {
            continue;
        }

        this->addRegionPair(eclipseState,
                            fmt::format("{}/{}",
                                        hasKrnum ? krnum : "SATNUM",
                                        hasImbnum ? imbnumDir : "IMBNUM"),
                            hasKrnum ? &fp.get_int(krnum) : satnum,
                            hasImbnum ? &fp.get_int(imbnumDir) : imbnum,
                            numSamplePoints);
    }
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
addRegionPair(const EclipseState&     eclipseState,
              std::string             regions,
              const std::vector<int>* drainageRegion,
              const std::vector<int>* imbibitionRegion,
              const std::size_t       numSamplePoints)
{
    using UEP = typename UnscaledSatfuncCheckPoint<Scalar>::UnscaledEndPoints;
    const auto regIdxOffset = 1; // Region indices are one-based.
    const auto unscaledEndPoints = UEP { &this->rtep_, &this->rfunc_ };

    auto drainageUnscaled = std::make_unique<UnscaledSatfuncCheckPoint<Scalar>>
        (drainageRegion, regIdxOffset, unscaledEndPoints);
    auto imbibitionUnscaled = std::make_unique<UnscaledSatfuncCheckPoint<Scalar>>
        (imbibitionRegion, regIdxOffset, unscaledEndPoints);

    std::unique_ptr<SatfuncCheckPointInterface<Scalar>> drainagePoint{};
    std::unique_ptr<SatfuncCheckPointInterface<Scalar>> imbibitionPoint{};
    if (this->drainageProps_ != nullptr) {
        drainagePoint = std::make_unique<ScaledSatfuncCheckPoint<Scalar>>
            (*drainageUnscaled, &eclipseState, this->drainageProps_.get(), this->localToGlobal_);
        imbibitionPoint = std::make_unique<ScaledSatfuncCheckPoint<Scalar>>
            (*imbibitionUnscaled, &eclipseState, this->imbibitionProps_.get(), this->localToGlobal_);
    }
    else {
        drainagePoint = std::move(drainageUnscaled);
        imbibitionPoint = std::move(imbibitionUnscaled);
    }

    auto& pair = this->pairs_.emplace_back(std::move(regions),
                                           std::move(drainagePoint),
                                           std::move(imbibitionPoint),
                                           numSamplePoints);

    const auto& phases = eclipseState.runspec().phases();
    const auto oil = phases.active(Phase::OIL);
    const auto gas = phases.active(Phase::GAS);
    const auto water = phases.active(Phase::WATER);

    namespace HChecks = Hysteresis;

    auto addCheck = [&pair](std::unique_ptr<HChecks::DrainageImbibitionCheckBase<Scalar>> check)
    {
        pair.checkPtrs.push_back(check.get());
        pair.checks.addCheck(std::move(check));
    };

    const std::shared_ptr<const EclEpsScalingPointsInfo<Scalar>> drainage = this->drainage_;

    pair.checks.resetCheckSet();
    if (oil && gas) {
        addCheck(std::make_unique<HChecks::CriticalGasGO<Scalar>>(drainage, pair.regions));
    }
    if (oil && water) {
        addCheck(std::make_unique<HChecks::CriticalOilOW<Scalar>>(drainage, pair.regions));
    }
    if (gas && water && ! oil) {
        addCheck(std::make_unique<HChecks::CriticalGasGW<Scalar>>(drainage, pair.regions));
    }
    pair.checks.finaliseCheckSet();

    pair.checks.setPointIDFormatCallback([this](const std::size_t globalCell)
    { return this->formatCell(globalCell); });
}

template <typename Scalar>
bool Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
anyFailedCriticalChecks() const
{
    return std::ranges::any_of(this->pairs_, [](const auto& pair)
                               { return pair.checks.anyFailedCriticalChecks(); });
}

template <typename Scalar>
bool Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
anyWarnings() const
{
    return std::ranges::any_of(this->pairs_, [](const auto& pair)
                               { return pair.connateCount > 0; });
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
reportFailures(const ReportRecordOutput& emitReportRecord) const
{
    if (! this->isRoot_) {
        return;
    }

    for (const auto& pair : this->pairs_) {
        pair.checks.reportFailures(SatfuncConsistencyChecks<Scalar>::ViolationLevel::Critical,
                                   emitReportRecord);
    }
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
reportWarnings(const ReportRecordOutput& emitReportRecord) const
{
    if (! this->isRoot_) {
        return;
    }

    for (const auto& pair : this->pairs_) {
        if (pair.connateCount == 0) {
            continue;
        }

        auto message = fmt::format("Killough hysteresis, {}: the imbibition connate water "
                                   "saturation differs from the drainage one in cell {} "
                                   "(SWL = {:.6g}, ISWL = {:.6g})",
                                   pair.regions, this->formatCell(pair.connateFirst),
                                   pair.connateSwl, pair.connateIswl);

        if (const auto others = pair.connateCount - 1; others > 0) {
            message += fmt::format(" and in {} further cell{}",
                                   others, (others == 1) ? "" : "s");
        }

        emitReportRecord(message + '.');
    }
}

template <typename Scalar>
std::string Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
suggestedFix() const
{
    namespace HChecks = Hysteresis;

    auto fixes = this->fixes_;
    if (this->anyWarnings()) {
        fixes |= HChecks::Fix::ConnateWater;
    }

    if (fixes == HChecks::Fix::None) {
        return {};
    }

    std::string copies;
    if ((fixes & HChecks::Fix::ConnateWater) != 0) {
        // SWCR and SGU are usually scaled together with SWL.
        copies += "      SWL ISWL /\n      SWCR ISWCR /\n";
        if (this->gasOil_) {
            copies += "      SGU ISGU /\n";
        }
    }
    if ((fixes & HChecks::Fix::CriticalGas) != 0) {
        copies += "      SGCR ISGCR /\n";
    }
    if ((fixes & HChecks::Fix::CriticalOil) != 0) {
        copies += "      SOWCR ISOWCR /\n";
    }

    auto msg = fmt::format("Consider imbibition end-points consistent with the drainage "
                           "end-points, for example in the PROPS section:\n"
                           "    COPY\n{}    /\n", copies);

    if ((fixes & (HChecks::Fix::CriticalGas | HChecks::Fix::CriticalOil)) != 0) {
        msg += "or imbibition critical saturations above the drainage ones, to model trapping.\n";
    }

    msg += "The imbibition curves are scaled by the imbibition end-point keywords "
           "(ISWL, ISGCR, ...) only, and keep the end-points of the imbibition tables "
           "(IMBNUM, IMBNUMX, ...) where these are not given.";

    return msg;
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
runCellChecks(const int cellIdx)
{
    const auto pointID = this->localToGlobal_(cellIdx);

    auto imbibition = EclEpsScalingPointsInfo<Scalar>{};
    for (auto& pair : this->pairs_) {
        pair.drainagePoint->populateCheckPoint(cellIdx, *this->drainage_);
        pair.imbibitionPoint->populateCheckPoint(cellIdx, imbibition);

        pair.checks.checkEndpoints(pointID, imbibition);

        for (const auto* check : pair.checkPtrs) {
            if (check->isViolated()) {
                this->fixes_ |= check->fixes();
            }
        }

        if (! this->checkConnateWater_) {
            continue;
        }

        const auto swl = this->drainage_->Swl;
        const auto iswl = imbibition.Swl;
        constexpr auto tolerance = Scalar{1.0e-6};
        if (! allFinite({swl, iswl}) || (std::abs(iswl - swl) > tolerance)) {
            ++pair.connateCount;
            if (pointID < pair.connateFirst) {
                pair.connateFirst = pointID;
                pair.connateSwl = swl;
                pair.connateIswl = iswl;
            }
        }
    }
}

template <typename Scalar>
void Opm::Satfunc::PhaseChecks::HysteresisConsistencyCheckManager<Scalar>::
collectFailures(const Parallel::Communication& comm)
{
    namespace HChecks = Hysteresis;

    for (auto& pair : this->pairs_) {
        pair.checks.collectFailures(this->root_, comm);
    }

    // Union of the fixes over all ranks.
    constexpr auto allFixes = std::array {
        HChecks::Fix::ConnateWater, HChecks::Fix::CriticalGas, HChecks::Fix::CriticalOil
    };
    auto hasFix = std::array<int, allFixes.size()>{};
    for (std::size_t i = 0; i < allFixes.size(); ++i) {
        hasFix[i] = (this->fixes_ & allFixes[i]) != 0;
    }
    comm.max(hasFix.data(), static_cast<int>(hasFix.size()));
    for (std::size_t i = 0; i < allFixes.size(); ++i) {
        if (hasFix[i] != 0) {
            this->fixes_ |= allFixes[i];
        }
    }

    // Connate water warnings: total count on all ranks, first cell on the
    // root.
    for (auto& pair : this->pairs_) {
        comm.sum(&pair.connateCount, 1);

        const auto send = std::array {
            static_cast<double>(pair.connateFirst),
            static_cast<double>(pair.connateSwl),
            static_cast<double>(pair.connateIswl),
        };
        auto recv = std::vector<double>(this->isRoot_ ? send.size() * comm.size() : 0);
        comm.gather(send.data(), recv.data(), static_cast<int>(send.size()), this->root_);

        if (! this->isRoot_) {
            continue;
        }

        for (std::size_t r = 0; r < recv.size(); r += send.size()) {
            const auto first = static_cast<std::size_t>(recv[r]);
            if (recv[r] < static_cast<double>(pair.connateFirst)) {
                pair.connateFirst = first;
                pair.connateSwl = static_cast<Scalar>(recv[r + 1]);
                pair.connateIswl = static_cast<Scalar>(recv[r + 2]);
            }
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
