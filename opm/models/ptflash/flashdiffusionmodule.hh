// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 NORCE.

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

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/
/*!
 * \file
 *
 * \brief Molecular diffusion in the hydrocarbon phases of the PT-flash model.
 */
#ifndef OPM_PTFLASH_DIFFUSION_MODULE_HH
#define OPM_PTFLASH_DIFFUSION_MODULE_HH

#include <opm/material/common/MathToolbox.hpp>

#include <opm/models/common/multiphasebaseproperties.hh>
#include <opm/models/discretization/common/fvbaseproperties.hh>
#include <opm/models/utils/propertysystem.hh>

#include <array>

namespace Opm {

/*!
 * \ingroup FlashModel
 *
 * \brief Diffusive component fluxes of the PT-flash model.
 *
 * Each component diffuses within the oil and gas phases, driven by the
 * difference of its mole fraction in the phase between two cells. For
 * component i in phase p across the face between cells I and J, the molar
 * flux is
 *
 *   F_ip = T_D * D_ip * (S_p * rho_p)_up * (x_ip,I - x_ip,J),
 *
 * where T_D is the face diffusivity (the harmonic two-point average of
 * porosity times area over distance), D_ip the diffusion coefficient of the
 * component in the phase, S_p the saturation, rho_p the molar density and
 * x_ip the mole fraction. The product S_p * rho_p is taken from the upstream
 * cell, the one with the larger mole fraction, and is the mean of the two
 * cells at equal mole fractions. A phase diffuses across a face only if it is
 * present in both cells. The component equations balance mass, so the flux is
 * multiplied by the molar mass of the component. Water does not diffuse.
 */
template <class TypeTag, bool enableDiffusion>
class FlashDiffusionModule;

/*!
 * \copydoc Opm::FlashDiffusionModule
 */
template <class TypeTag>
class FlashDiffusionModule<TypeTag, /*enableDiffusion=*/false>
{
    using RateVector = GetPropType<TypeTag, Properties::RateVector>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

public:
    static void registerParameters()
    {}

    template <class Context>
    static void addDiffusiveFlux(RateVector&, const Context&, unsigned, unsigned)
    {}

    template <class IntensiveQuantities, class RateVectorT>
    static void addDiffusiveFlux(RateVectorT&,
                                 const IntensiveQuantities&,
                                 const IntensiveQuantities&,
                                 Scalar)
    {}
}; // class FlashDiffusionModule<TypeTag, false>

/*!
 * \copydoc Opm::FlashDiffusionModule
 */
template <class TypeTag>
class FlashDiffusionModule<TypeTag, /*enableDiffusion=*/true>
{
    using Evaluation = GetPropType<TypeTag, Properties::Evaluation>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using Indices = GetPropType<TypeTag, Properties::Indices>;
    using RateVector = GetPropType<TypeTag, Properties::RateVector>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

    static constexpr unsigned numComponents = getPropValue<TypeTag, Properties::NumComponents>();
    static constexpr unsigned conti0EqIdx = Indices::conti0EqIdx;

    using Toolbox = MathToolbox<Evaluation>;

public:
    static void registerParameters()
    {}

    /*!
     * \brief Add the diffusive flux over a face of an element context, per
     *        unit face area.
     */
    template <class Context>
    static void addDiffusiveFlux(RateVector& flux,
                                 const Context& context,
                                 unsigned scvfIdx,
                                 unsigned timeIdx)
    {
        // Only with DIFFUSE in the deck
        if (!FluidSystem::enableDiffusion()) {
            return;
        }

        const auto& face = context.stencil(timeIdx).interiorFace(scvfIdx);
        const auto& inIq = context.intensiveQuantities(face.interiorIndex(), timeIdx);
        const auto& exIq = context.intensiveQuantities(face.exteriorIndex(), timeIdx);
        const Scalar diffusivity =
            context.problem().diffusivity(context, face.interiorIndex(), face.exteriorIndex());
        addDiffusiveFlux(flux, inIq, exIq, diffusivity / face.area());
    }

    /*!
     * \brief Add the diffusive flux from the inside to the outside cell, per
     *        unit face area.
     *
     * \p diffusivityPerArea is the face diffusivity divided by the face area.
     * Derivatives are taken with respect to the inside cell only.
     */
    template <class IntensiveQuantities, class RateVectorT>
    static void addDiffusiveFlux(RateVectorT& flux,
                                 const IntensiveQuantities& inIq,
                                 const IntensiveQuantities& exIq,
                                 const Scalar diffusivityPerArea)
    {
        const auto& inFs = inIq.fluidState();
        const auto& exFs = exIq.fluidState();

        for (const unsigned phaseIdx : {static_cast<unsigned>(FluidSystem::oilPhaseIdx),
                                        static_cast<unsigned>(FluidSystem::gasPhaseIdx)})
        {
            if (!inIq.phaseIsPresent(phaseIdx) || !exIq.phaseIsPresent(phaseIdx)) {
                continue;
            }

            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                // Arithmetic mean of the coefficients of the two cells
                const Scalar diffCoeff = 0.5 * (inIq.diffusionCoefficient(phaseIdx, compIdx) +
                                                exIq.diffusionCoefficient(phaseIdx, compIdx));
                if (diffCoeff == 0.0) {
                    continue;
                }

                const Evaluation moleFractionDiff =
                    inFs.moleFraction(phaseIdx, compIdx) -
                    Toolbox::value(exFs.moleFraction(phaseIdx, compIdx));

                // Saturation times molar density of the upstream cell. At equal
                // mole fractions the mean of both cells is used, so that the
                // face has the same derivatives seen from either cell.
                const Evaluation inMoles = inFs.saturation(phaseIdx) * inFs.molarDensity(phaseIdx);
                const Scalar exMoles = Toolbox::value(exFs.saturation(phaseIdx)) *
                                       Toolbox::value(exFs.molarDensity(phaseIdx));
                const Scalar diff = Toolbox::value(moleFractionDiff);
                const Evaluation upstreamMoles = diff > 0.0 ? inMoles
                    : diff < 0.0 ? Evaluation(exMoles)
                    : 0.5 * (inMoles + exMoles);

                flux[conti0EqIdx + compIdx] += FluidSystem::molarMass(compIdx) * diffCoeff *
                                               diffusivityPerArea * upstreamMoles *
                                               moleFractionDiff;
            }
        }
    }
};  // class FlashDiffusionModule<TypeTag, true>

/*!
 * \ingroup FlashModel
 *
 * \brief Diffusion coefficients of a cell of the PT-flash model.
 *
 * The coefficients come from the fluid system. They are constant, so they
 * are kept without derivatives.
 */
template <class TypeTag, bool enableDiffusion>
class FlashDiffusionIntensiveQuantities;

/*!
 * \copydoc Opm::FlashDiffusionIntensiveQuantities
 */
template <class TypeTag>
class FlashDiffusionIntensiveQuantities<TypeTag, /*enableDiffusion=*/false>
{
protected:
    template <class FluidState, class ParameterCache>
    void update_(const FluidState&, ParameterCache&)
    {}
}; // class FlashDiffusionIntensiveQuantities<TypeTag, false>

/*!
 * \copydoc Opm::FlashDiffusionIntensiveQuantities
 */
template <class TypeTag>
class FlashDiffusionIntensiveQuantities<TypeTag, /*enableDiffusion=*/true>
{
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

    static constexpr unsigned numPhases = getPropValue<TypeTag, Properties::NumPhases>();
    static constexpr unsigned numComponents = getPropValue<TypeTag, Properties::NumComponents>();

public:
    /*!
     * \brief The molecular diffusion coefficient [m^2/s] of a component in a
     *        phase.
     */
    Scalar diffusionCoefficient(unsigned phaseIdx, unsigned compIdx) const
    { return diffusionCoefficient_[phaseIdx][compIdx]; }

    /*!
     * \brief The tortuosity of a phase, which is not modelled: one.
     */
    Scalar tortuosity(unsigned /*phaseIdx*/) const
    { return 1.0; }

    /*!
     * \brief The effective diffusion coefficient of a component in a phase,
     *        which is the diffusion coefficient as there is no tortuosity.
     */
    Scalar effectiveDiffusionCoefficient(unsigned phaseIdx, unsigned compIdx) const
    { return diffusionCoefficient(phaseIdx, compIdx); }

protected:
    /*!
     * \brief Take the diffusion coefficients of the cell from the fluid
     *        system.
     */
    template <class FluidState, class ParameterCache>
    void update_(const FluidState& fluidState, ParameterCache& paramCache)
    {
        // Only with DIFFUSE in the deck
        if (!FluidSystem::enableDiffusion()) {
            return;
        }

        for (unsigned phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
            if (!FluidSystem::phaseIsActive(phaseIdx)) {
                continue;
            }
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                diffusionCoefficient_[phaseIdx][compIdx] =
                    FluidSystem::template diffusionCoefficient<FluidState, Scalar>(
                        fluidState, paramCache, phaseIdx, compIdx);
            }
        }
    }

private:
    std::array<std::array<Scalar, numComponents>, numPhases> diffusionCoefficient_{};
}; // class FlashDiffusionIntensiveQuantities<TypeTag, true>

} // namespace Opm

#endif // OPM_PTFLASH_DIFFUSION_MODULE_HH
