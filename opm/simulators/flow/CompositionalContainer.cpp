// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 2 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/

#include <config.h>
#include <opm/simulators/flow/CompositionalContainer.hpp>

#include <opm/material/constraintsolvers/SaturationPressure.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/output/data/Solution.hpp>

#include <algorithm>
#include <optional>
#include <tuple>

#include <fmt/format.h>

namespace Opm {

template<class FluidSystem>
void CompositionalContainer<FluidSystem>::
allocate(const unsigned bufferSize,
         std::map<std::string, int>& rstKeywords,
         const RestartOutput restartOutput)
{
    if (auto& zmf = rstKeywords["ZMF"]; zmf > 0) {
        this->allocated_ = true;
        zmf = 0;
        for (int i = 0; i < numComponents; ++i) {
            moleFractions_[i].resize(bufferSize, 0.0);
        }
    }

    // The composition of the liquid phase, which with GASWAT is the aqueous
    // phase that AMF also names.
    writeXmf_ = false;
    writeAmf_ = false;
    if (auto& xmf = rstKeywords["XMF"]; xmf > 0 && FluidSystem::phaseIsActive(oilPhaseIdx)) {
        writeXmf_ = true;
        xmf = 0;
    }
    if (FluidSystem::isGasWat()) {
        if (auto& amf = rstKeywords["AMF"]; amf > 0) {
            writeAmf_ = true;
            amf = 0;
        }
    }
    if (writeXmf_ || writeAmf_) {
        this->allocated_ = true;
        for (int i = 0; i < numComponents; ++i) {
            phaseMoleFractions_[oilPhaseIdx][i].resize(bufferSize, 0.0);
        }
    }

    if (auto& ymf = rstKeywords["YMF"]; ymf > 0 && FluidSystem::phaseIsActive(gasPhaseIdx)) {
        this->allocated_ = true;
        ymf = 0;
        for (int i = 0; i < numComponents; ++i) {
            phaseMoleFractions_[gasPhaseIdx][i].resize(bufferSize, 0.0);
        }
    }

    if (auto& poil = rstKeywords[std::string{liquidPressureName_()}];
        poil > 0 && FluidSystem::phaseIsActive(oilPhaseIdx))
    {
        this->allocated_ = true;
        poil = 0;
        oilPressure_.resize(bufferSize, 0.0);
    }

    if (auto& pgas = rstKeywords["PGAS"]; pgas > 0 && FluidSystem::phaseIsActive(gasPhaseIdx)) {
        this->allocated_ = true;
        pgas = 0;
        gasPressure_.resize(bufferSize, 0.0);
    }

    // A pass without restart output must not retain a PSAT buffer from the
    // previous pass: its presence enables a nonlinear solve in every cell.
    saturationPressure_.clear();
    saturationPressureRequested_ = false;
    if (auto& psat = rstKeywords["PSAT"]; psat > 0 && restartOutput == RestartOutput::Enabled) {
        saturationPressureRequested_ = true;
        psat = 0;
        this->allocated_ = true;
        saturationPressure_.resize(bufferSize, 0.0);
    }

    if (auto& vmf = rstKeywords["VMF"]; vmf > 0) {
        this->allocated_ = true;
        vmf = 0;
        vaporFraction_.resize(bufferSize, 0.0);
    }
}

template<class FluidSystem>
void CompositionalContainer<FluidSystem>::
assignGasFractions(const unsigned globalDofIdx,
                   const AssignFunction& fractions)
{
    if (phaseMoleFractions_[gasPhaseIdx][0].empty()) {
        return;
    }

    std::ranges::for_each(phaseMoleFractions_[gasPhaseIdx],
                          [globalDofIdx, &fractions, c = 0](auto& comp) mutable
                          { comp[globalDofIdx] = fractions(c++); });
}

template<class FluidSystem>
void CompositionalContainer<FluidSystem>::
assignMoleFractions(const unsigned globalDofIdx,
                    const AssignFunction& fractions)
{
    // moleFractions_ has a fixed number of component slots; check whether its
    // per-component buffers have been allocated.
    if (moleFractions_[0].empty()) {
        return;
    }

    std::ranges::for_each(moleFractions_,
                          [&fractions, globalDofIdx, c = 0](auto& comp) mutable
                          { comp[globalDofIdx] = fractions(c++); });
}

template<class FluidSystem>
void CompositionalContainer<FluidSystem>::
assignOilFractions(const unsigned globalDofIdx,
                   const AssignFunction& fractions)
{
    if (phaseMoleFractions_[oilPhaseIdx][0].empty()) {
        return;
    }

    std::ranges::for_each(phaseMoleFractions_[oilPhaseIdx],
                          [globalDofIdx, &fractions, c = 0](auto& comp) mutable
                          { comp[globalDofIdx] = fractions(c++); });
}

template<class FluidSystem>
void CompositionalContainer<FluidSystem>::
assignPhasePressures(const unsigned globalDofIdx,
                     const Scalar oilPressure,
                     const Scalar gasPressure)
{
    if (!oilPressure_.empty()) {
        oilPressure_[globalDofIdx] = oilPressure;
    }
    if (!gasPressure_.empty()) {
        gasPressure_[globalDofIdx] = gasPressure;
    }
}

template<class FluidSystem>
void CompositionalContainer<FluidSystem>::
assignSaturationPressure(const unsigned globalDofIdx,
                         const Scalar psat)
{
    if (!saturationPressure_.empty()) {
        saturationPressure_[globalDofIdx] = psat;
    }
}

template<class FluidSystem>
void CompositionalContainer<FluidSystem>::
assignVaporFraction(const unsigned globalDofIdx,
                    const Scalar vmf)
{
    if (!vaporFraction_.empty()) {
        vaporFraction_[globalDofIdx] = vmf;
    }
}

template<class FluidSystem>
void CompositionalContainer<FluidSystem>::
outputRestart(data::Solution& sol,
              ScalarBuffer& liquid_saturation)
{
    using DataEntry =
        std::tuple<std::string, UnitSystem::measure, std::vector<Scalar>&>;

    auto doInsert = [&sol](DataEntry&       entry,
                           const data::TargetType target)
    {
        if (std::get<2>(entry).empty()) {
            return;
        }

        sol.insert(std::get<std::string>(entry),
                   std::get<UnitSystem::measure>(entry),
                   std::move(std::get<2>(entry)),
                   target);
    };

    auto entries = std::vector<DataEntry>{};

    // ZMF
    if (!moleFractions_[0].empty()) {
        for (int i = 0; i < numComponents; ++i) {
            const auto name = fmt::format("ZMF{}", i + 1);  // Generate ZMF1, ZMF2, ...
            entries.emplace_back(name, UnitSystem::measure::identity, moleFractions_[i]);
        }
    }

    // XMF, and AMF with GASWAT, both from the liquid phase
    if (!phaseMoleFractions_[oilPhaseIdx][0].empty()) {
        for (int i = 0; i < numComponents; ++i) {
            auto& fractions = phaseMoleFractions_[oilPhaseIdx][i];
            if (writeXmf_ && writeAmf_) {
                sol.insert(fmt::format("AMF{}", i + 1), UnitSystem::measure::identity,
                           ScalarBuffer(fractions), data::TargetType::RESTART_SOLUTION);
            }
            // Generate XMF1, XMF2, ..., or AMF1, AMF2, ...
            const auto name = fmt::format("{}{}", writeXmf_ ? "XMF" : "AMF", i + 1);
            entries.emplace_back(name, UnitSystem::measure::identity, fractions);
        }
    }

    // YMF
    if (!phaseMoleFractions_[gasPhaseIdx][0].empty()) {
        for (int i = 0; i < numComponents; ++i) {
            const auto name = fmt::format("YMF{}", i + 1);  // Generate YMF1, YMF2, ...
            entries.emplace_back(name, UnitSystem::measure::identity,
                                 phaseMoleFractions_[gasPhaseIdx][i]);
        }
    }

    // With GASWAT, the liquid phase is the aqueous phase.
    if (!liquid_saturation.empty()) {
        entries.emplace_back(FluidSystem::isGasWat() ? "SWAT" : "SOIL",
                             UnitSystem::measure::identity, liquid_saturation);
    }

    entries.emplace_back(liquidPressureName_(), UnitSystem::measure::pressure, oilPressure_);
    entries.emplace_back("PGAS", UnitSystem::measure::pressure, gasPressure_);
    entries.emplace_back("PSAT", UnitSystem::measure::pressure, saturationPressure_);
    entries.emplace_back("VMF", UnitSystem::measure::identity, vaporFraction_);

    std::ranges::for_each(entries,
                          [&doInsert](auto& array)
                          { doInsert(array, data::TargetType::RESTART_SOLUTION); });

    this->allocated_ = false;
}

template<class FluidSystem>
auto CompositionalContainer<FluidSystem>::
cellSaturationPressure(const Scalar liquidFraction,
                       const Scalar oilPressure,
                       const std::array<Scalar, numComponents>& moleFractions,
                       const Scalar temperature,
                       const unsigned eosRegionIdx) -> std::optional<Scalar>
{
    // Compare against the flash's exact single-phase labels. Round-off can put
    // a two-phase Rachford-Rice result slightly outside the interval [0, 1].
    const bool liquidOnly = liquidFraction == Scalar{1};
    const bool vapourOnly = liquidFraction == Scalar{0};
    if (!liquidOnly && !vapourOnly) {
        return oilPressure;
    }

    // The zero-component instantiation exists only to register
    // ForceDisableFluidInPlaceOutput and has no equation of state to solve.
    if constexpr (numComponents > 0) {
        using Solver = SaturationPressure<Scalar, FluidSystem>;
        typename Solver::CompVec incipient{};
        Scalar psat{};
        // With GASWAT, a gas can have two dew points, and the cell pressure
        // selects the one on the gas's side of the envelope.
        const bool found = liquidOnly
            ? Solver::bubblePressure(moleFractions, temperature, eosRegionIdx, psat, incipient)
            : Solver::dewPressure(moleFractions, temperature, eosRegionIdx, psat, incipient,
                                  oilPressure);
        if (found) {
            return psat;
        }
    }
    return std::nullopt;
}

#define INSTANTIATE_COMP_THREEPHASE(NUM) \
    template<class T> using FS##NUM = GenericOilGasWaterFluidSystem<T, NUM, true>; \
    template class CompositionalContainer<FS##NUM<double>>;

#define INSTANTIATE_COMP_TWOPHASE(NUM) \
    template<class T> using GFS##NUM = GenericOilGasWaterFluidSystem<T, NUM, false>; \
    template class CompositionalContainer<GFS##NUM<double>>;

#define INSTANTIATE_COMP(NUM) \
    INSTANTIATE_COMP_THREEPHASE(NUM) \
    INSTANTIATE_COMP_TWOPHASE(NUM)

INSTANTIATE_COMP_THREEPHASE(0)  // \Note: to register the parameter ForceDisableFluidInPlaceOutput
INSTANTIATE_COMP(2)
INSTANTIATE_COMP(3)
INSTANTIATE_COMP(4)
INSTANTIATE_COMP(5)
INSTANTIATE_COMP(6)
INSTANTIATE_COMP(7)
INSTANTIATE_COMP(8)
INSTANTIATE_COMP(9)
INSTANTIATE_COMP(10)

} // namespace Opm
