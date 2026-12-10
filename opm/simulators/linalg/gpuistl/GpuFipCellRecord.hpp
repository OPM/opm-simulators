// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 Equinor ASA

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.
*/
/*!
 * \file
 *
 * \brief Typed owner for the GPU property-evaluation to TPFA-assembly handoff.
 */
// Compact gas-water values needed by CPU FIP and regional-density calculations.
#ifndef OPM_GPU_FIP_CELL_RECORD_HPP
#define OPM_GPU_FIP_CELL_RECORD_HPP

namespace Opm::gpuistl {

template <class Scalar>
struct GpuFipCellRecord {
    Scalar porosityScalar{};
    Scalar referencePorosityScalar{};
    Scalar saltConcentration{};
    Scalar rsw{}, rvw{};
    Scalar gasRelativePermeability{};
    // The current bridge has water (canonical phase 0) and gas (phase 2).
    // Slot 0 is water and slot 1 is gas; the inactive oil phase is zero.
    Scalar saturation[2]{};
    Scalar invB[2]{};
    Scalar pressure[2]{};
    Scalar density[2]{};
    unsigned pvtRegionIndex{};

    static Scalar phaseValue(const Scalar (&values)[2], unsigned phase)
    {
        return phase == 1 ? Scalar{} : values[phase == 2 ? 1 : 0];
    }

    struct Value {
        Scalar scalar;
        Scalar value() const { return scalar; }
    };

    struct FluidState {
        const GpuFipCellRecord& cell;
        Scalar saturation(unsigned phase) const { return GpuFipCellRecord::phaseValue(cell.saturation, phase); }
        Scalar invB(unsigned phase) const { return GpuFipCellRecord::phaseValue(cell.invB, phase); }
        Scalar pressure(unsigned phase) const { return GpuFipCellRecord::phaseValue(cell.pressure, phase); }
        Scalar density(unsigned phase) const { return GpuFipCellRecord::phaseValue(cell.density, phase); }
        Scalar Rs() const { return Scalar{}; }
        Scalar Rv() const { return Scalar{}; }
        Scalar Rsw() const { return cell.rsw; }
        Scalar Rvw() const { return cell.rvw; }
        Value saltConcentration() const { return {cell.saltConcentration}; }
        unsigned pvtRegionIndex() const { return cell.pvtRegionIndex; }
    };

    FluidState fluidState() const { return {*this}; }
    Value porosity() const { return {porosityScalar}; }
    Scalar referencePorosity() const { return referencePorosityScalar; }
    Scalar relativePermeability(unsigned) const { return gasRelativePermeability; }
};

// Scalar-only view for three-phase no-hysteresis report output. Phase arrays
// use the canonical phase indices of the dispatcher.
template <class Scalar>
struct GpuBlackoilReportCell {
    Scalar poreFraction, referencePoreFraction;
    Scalar phaseSat[3], phaseInvB[3], phasePressure[3], phaseDensity[3];
    Scalar rs, rv, rsw, rvw, salt, gasRelperm;
    unsigned region;

    struct Value {
        Scalar scalar;
        Scalar value() const { return scalar; }
    };

    const auto& fluidState() const { return *this; }
    Value porosity() const { return {poreFraction}; }
    Scalar referencePorosity() const { return referencePoreFraction; }
    Scalar saturation(unsigned phase) const { return phaseSat[phase]; }
    Scalar invB(unsigned phase) const { return phaseInvB[phase]; }
    Scalar pressure(unsigned phase) const { return phasePressure[phase]; }
    Scalar density(unsigned phase) const { return phaseDensity[phase]; }
    Scalar Rs() const { return rs; }
    Scalar Rv() const { return rv; }
    Scalar Rsw() const { return rsw; }
    Scalar Rvw() const { return rvw; }
    Value saltConcentration() const { return {salt}; }
    unsigned pvtRegionIndex() const { return region; }
    Scalar relativePermeability(unsigned) const { return gasRelperm; }
};

// Dry-gas three-phase reports use the host grid's PVT region and reference
// porosity. Oil/gas density is retained for the standard in-place inventory.
template <class Scalar>
struct GpuBlackoilDryReportCell {
    Scalar poreFraction, phaseSat[3], phaseInvB[3], oilPressure, rs, oilDensity, gasDensity;
};

} // namespace Opm::gpuistl

#endif
