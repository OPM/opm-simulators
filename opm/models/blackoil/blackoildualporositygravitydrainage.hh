// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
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
 *
 * \brief Gravity drainage between a matrix cell and its fracture twin in the
 *        dual-porosity models.
 *
 * Each continuum holds, per cell, a fraction of its height filled with mobile
 * water and a fraction filled with mobile gas, estimated from the saturation
 * with a vertical equilibrium picture.  The difference of these fractions
 * between a matrix cell and its fracture twin, times the matrix block height
 * and the density difference of the two phases, is a gravity head that joins
 * the matrix-fracture flow of each phase.
 */
#ifndef OPM_BLACKOIL_DUAL_POROSITY_GRAVITY_DRAINAGE_HH
#define OPM_BLACKOIL_DUAL_POROSITY_GRAVITY_DRAINAGE_HH

#include <opm/common/utility/gpuDecorators.hpp>

#include <opm/material/common/MathToolbox.hpp>

#include <vector>

namespace Opm {

namespace DualPorosityFractions {

//! Saturation end points that bound the mobile water fraction, from the
//! scaled end points of the cell.
template <class Scalar>
struct WaterFractionEndPoints
{
    Scalar swco;    //!< connate water saturation, Swl
    Scalar swcr;    //!< critical water saturation, Swcr
    Scalar scohy;   //!< connate hydrocarbon saturation, 1 - Swu
    Scalar scrhy;   //!< critical hydrocarbon saturation, Sowcr + Sgl
};

//! Saturation end points that bound the mobile gas fraction, from the
//! scaled end points of the cell.
template <class Scalar>
struct GasFractionEndPoints
{
    Scalar sgco;    //!< connate gas saturation, Sgl
    Scalar sgcr;    //!< critical gas saturation, Sgcr
    Scalar slco;    //!< connate liquid saturation, 1 - Sgu
    Scalar slcr;    //!< critical liquid saturation, Sogcr + Swl
};

//! Clamp to [0, 1].  The current-fraction functions are templated on the
//! saturation type, so automatic-differentiation types flow through them.
template <class Value>
constexpr Value clampFraction(const Value& x) noexcept
{
    if (x < 0.0) {
        return Value(0.0);
    }
    if (x > 1.0) {
        return Value(1.0);
    }
    return x;
}

//! End points of the mobile water fraction from the scaled end points of a
//! cell.  The rising water level leaves the critical oil saturation behind,
//! with the gas at its connate saturation, so that its mobile range is
//! 1 - Swl - Sowcr - Sgl: Coats (1989, SPE 18427), Eq. 49 and 51, for water
//! and oil.  The falling level spans the critical water and the connate
//! hydrocarbon saturations.
template <class Scalar, class EpsInfo>
constexpr WaterFractionEndPoints<Scalar> waterFractionEndPoints(const EpsInfo& eps) noexcept
{
    return { eps.Swl, eps.Swcr,
             clampFraction(Scalar{1} - eps.Swu), clampFraction(eps.Sowcr + eps.Sgl) };
}

//! End points of the mobile gas fraction from the scaled end points of a
//! cell.  The rising gas level leaves the critical oil saturation behind,
//! with the water at its connate saturation, so that its mobile range is
//! 1 - Sgl - Sogcr - Swl: Coats (1989, SPE 18427), Eq. 31, for zero capillary
//! pressure.  The falling level spans the critical gas and the connate liquid
//! saturations.
template <class Scalar, class EpsInfo>
constexpr GasFractionEndPoints<Scalar> gasFractionEndPoints(const EpsInfo& eps) noexcept
{
    return { eps.Sgl, eps.Sgcr,
             clampFraction(Scalar{1} - eps.Sgu), clampFraction(eps.Sogcr + eps.Swl) };
}

//! Fraction of the cell initially below the water contact.
template <class Scalar>
constexpr Scalar initialWaterFraction(const Scalar swi,
                                      const WaterFractionEndPoints<Scalar>& ep) noexcept
{
    const Scalar denom = Scalar{1} - ep.scohy - ep.swco;
    if (denom <= 0.0) {
        return Scalar{0};
    }
    return clampFraction((swi - ep.swco) / denom);
}

//! Current fraction of the cell filled with mobile water.  The water level
//! rises from the initial contact between the connate water and the critical
//! hydrocarbon saturations, and falls between the critical water and the
//! connate hydrocarbon saturations.  Both branches give the initial fraction
//! at the initial saturation, but with different denominators, so the slope
//! of the fraction jumps there: the kink is deliberate.
template <class Value, class Scalar>
constexpr Value waterFraction(const Value& sw,
                              const Scalar swi,
                              const Scalar xwi,
                              const WaterFractionEndPoints<Scalar>& ep) noexcept
{
    const Scalar denom = (sw >= swi)
        ? Scalar{1} - ep.scrhy - ep.swco
        : Scalar{1} - ep.scohy - ep.swcr;
    if (denom <= 0.0) {
        return Value(xwi);
    }
    const Scalar offset = (sw >= swi)
        ? xwi * (ep.scrhy - ep.scohy)
        : xwi * (ep.swcr - ep.swco);
    return clampFraction(Value((sw - offset - ep.swco) / denom));
}

//! Fraction of the cell initially above the gas contact.
template <class Scalar>
constexpr Scalar initialGasFraction(const Scalar sgi,
                                    const GasFractionEndPoints<Scalar>& ep) noexcept
{
    const Scalar denom = Scalar{1} - ep.slco - ep.sgco;
    if (denom <= 0.0) {
        return Scalar{0};
    }
    return clampFraction((sgi - ep.sgco) / denom);
}

//! Current fraction of the cell filled with mobile gas, as waterFraction()
//! for the gas level, with the same deliberate kink at the initial saturation.
template <class Value, class Scalar>
constexpr Value gasFraction(const Value& sg,
                            const Scalar sgi,
                            const Scalar xgi,
                            const GasFractionEndPoints<Scalar>& ep) noexcept
{
    const Scalar denom = (sg >= sgi)
        ? Scalar{1} - ep.slcr - ep.sgco
        : Scalar{1} - ep.slco - ep.sgcr;
    if (denom <= 0.0) {
        return Value(xgi);
    }
    const Scalar offset = (sg >= sgi)
        ? xgi * (ep.slcr - ep.slco)
        : xgi * (ep.sgcr - ep.sgco);
    return clampFraction(Value((sg - offset - ep.sgco) / denom));
}

//! Gas-oil gravity head [Pa] between two cells: positive when cell a holds
//! the larger mobile gas fraction.
template <class Value, class Scalar>
constexpr Value gasOilGravityHead(const Scalar gravity,
                                  const Scalar dzMatrix,
                                  const Value& rhoOil,
                                  const Value& rhoGas,
                                  const Value& xgA,
                                  const Value& xgB) noexcept
{
    return gravity * dzMatrix * (rhoOil - rhoGas) * (xgA - xgB);
}

//! Water-oil gravity head [Pa] between two cells: positive when cell a holds
//! the larger mobile water fraction.
template <class Value, class Scalar>
constexpr Value waterOilGravityHead(const Scalar gravity,
                                    const Scalar dzMatrix,
                                    const Value& rhoWater,
                                    const Value& rhoOil,
                                    const Value& xwA,
                                    const Value& xwB) noexcept
{
    return gravity * dzMatrix * (rhoWater - rhoOil) * (xwA - xwB);
}

//! Gravity head of each phase.
template <class Value>
struct PhaseGravityHeads
{
    Value oil;
    Value gas;
    Value water;
};

//! Share the two pair heads among the phases: each pair head is shared half
//! and half between its two phases, and the oil phase takes part in both.
template <class Value>
constexpr PhaseGravityHeads<Value> phaseGravityHeads(const Value& gasOilHead,
                                                     const Value& waterOilHead) noexcept
{
    return { -(gasOilHead + waterOilHead) / 2,
             gasOilHead / 2,
             waterOilHead / 2 };
}

} // namespace DualPorosityFractions

/*!
 * \brief Per-cell data of the dual-porosity gravity drainage: the end points
 *        of the mobile fractions, the initial saturations and fractions, the
 *        matrix block height and the twin of the cell.
 *
 * Filled on the host when the run selects a gravity drainage model, over the
 * elements of the process; empty otherwise.
 */
template<class Scalar>
struct DualPorosityGravityDrainageParam
{
    struct CellData
    {
        DualPorosityFractions::WaterFractionEndPoints<Scalar> water{};
        DualPorosityFractions::GasFractionEndPoints<Scalar> gas{};
        Scalar swi = 0.0;       //!< initial water saturation
        Scalar sgi = 0.0;       //!< initial gas saturation
        Scalar xwi = 0.0;       //!< initial mobile water fraction
        Scalar xgi = 0.0;       //!< initial mobile gas fraction
        Scalar dzMatrix = 0.0;  //!< matrix block height (DZMTRXV) of a matrix cell
        int twin = -1;          //!< element index of the twin in the other continuum, -1 if none
        bool isMatrix = false;  //!< whether the cell is in the matrix continuum
    };

    Scalar gravity = 0.0;
    std::vector<CellData> cell;
};

//! The module parameters of problems without dual-porosity gravity drainage
//! (and of the device copies of the problems) carry no data for it.
struct NoDualPorosityGravityDrainageParam
{};

/*!
 * \brief Pressure [Pa] that the dual-porosity gravity drainage adds to the
 *        exterior pressure of a phase, on a connection between a matrix cell
 *        and its fracture twin.
 *
 * The water-oil head g h (rho_w - rho_o) (xw_ex - xw_in) and the gas-oil head
 * g h (rho_o - rho_g) (xg_ex - xg_in), with h the matrix block height and the
 * densities averaged over the two cells, are shared half and half between the
 * two phases of each pair, and oil takes part in both.  A head is positive
 * when the exterior cell holds the larger mobile fraction, so it drives that
 * phase from the exterior cell to the interior one.  Zero on every other
 * connection, and in runs without gravity drainage, whose per-cell data is
 * empty.  Host only: the device copies of the problems carry no per-cell data.
 */
template <class FluidSystem, class Evaluation, class IntensiveQuantities, class Scalar>
OPM_HOST_DEVICE Evaluation
gravityDrainagePressure([[maybe_unused]] const IntensiveQuantities& intQuantsIn,
                        [[maybe_unused]] const IntensiveQuantities& intQuantsEx,
                        [[maybe_unused]] const unsigned phaseIdx,
                        [[maybe_unused]] const unsigned globalIndexIn,
                        [[maybe_unused]] const unsigned globalIndexEx,
                        [[maybe_unused]] const DualPorosityGravityDrainageParam<Scalar>& param)
{
#if !OPM_IS_INSIDE_DEVICE_FUNCTION
    if (param.cell.empty() || param.cell[globalIndexIn].twin != static_cast<int>(globalIndexEx)) {
        return Evaluation(0.0);
    }

    constexpr unsigned oilPhaseIdx = FluidSystem::oilPhaseIdx;
    constexpr unsigned gasPhaseIdx = FluidSystem::gasPhaseIdx;
    constexpr unsigned waterPhaseIdx = FluidSystem::waterPhaseIdx;
    if (!FluidSystem::phaseIsActive(oilPhaseIdx)) {
        return Evaluation(0.0);
    }

    using namespace DualPorosityFractions;
    using Toolbox = MathToolbox<Evaluation>;
    const auto& cellIn = param.cell[globalIndexIn];
    const auto& cellEx = param.cell[globalIndexEx];
    const Scalar dzMatrix = cellIn.isMatrix ? cellIn.dzMatrix : cellEx.dzMatrix;
    const auto& fsIn = intQuantsIn.fluidState();
    const auto& fsEx = intQuantsEx.fluidState();
    const auto rhoAvg = [&fsIn, &fsEx](const unsigned densityPhaseIdx)
    {
        return Evaluation((fsIn.density(densityPhaseIdx) + Toolbox::value(fsEx.density(densityPhaseIdx))) / 2);
    };

    // Water takes part in the water-oil pair only, gas in the gas-oil pair
    // only, and oil in both.
    Evaluation waterOilHead(0.0);
    if (FluidSystem::phaseIsActive(waterPhaseIdx) && phaseIdx != gasPhaseIdx) {
        const Evaluation xwIn = waterFraction(Evaluation(fsIn.saturation(waterPhaseIdx)),
                                              cellIn.swi, cellIn.xwi, cellIn.water);
        const Evaluation xwEx = waterFraction(Evaluation(Toolbox::value(fsEx.saturation(waterPhaseIdx))),
                                              cellEx.swi, cellEx.xwi, cellEx.water);
        waterOilHead = waterOilGravityHead(param.gravity, dzMatrix,
                                           rhoAvg(waterPhaseIdx), rhoAvg(oilPhaseIdx), xwEx, xwIn);
    }
    Evaluation gasOilHead(0.0);
    if (FluidSystem::phaseIsActive(gasPhaseIdx) && phaseIdx != waterPhaseIdx) {
        const Evaluation xgIn = gasFraction(Evaluation(fsIn.saturation(gasPhaseIdx)),
                                            cellIn.sgi, cellIn.xgi, cellIn.gas);
        const Evaluation xgEx = gasFraction(Evaluation(Toolbox::value(fsEx.saturation(gasPhaseIdx))),
                                            cellEx.sgi, cellEx.xgi, cellEx.gas);
        gasOilHead = gasOilGravityHead(param.gravity, dzMatrix,
                                       rhoAvg(oilPhaseIdx), rhoAvg(gasPhaseIdx), xgEx, xgIn);
    }

    const auto shares = phaseGravityHeads(gasOilHead, waterOilHead);
    if (phaseIdx == oilPhaseIdx) {
        return shares.oil;
    }
    if (phaseIdx == gasPhaseIdx) {
        return shares.gas;
    }
    return shares.water;
#else
    return Evaluation(0.0);
#endif // !OPM_IS_INSIDE_DEVICE_FUNCTION
}

//! No gravity drainage pressure in problems without gravity drainage data.
template <class FluidSystem, class Evaluation, class IntensiveQuantities>
OPM_HOST_DEVICE Evaluation
gravityDrainagePressure(const IntensiveQuantities&,
                        const IntensiveQuantities&,
                        const unsigned,
                        const unsigned,
                        const unsigned,
                        const NoDualPorosityGravityDrainageParam&)
{
    return Evaluation(0.0);
}

} // namespace Opm

#endif // OPM_BLACKOIL_DUAL_POROSITY_GRAVITY_DRAINAGE_HH
