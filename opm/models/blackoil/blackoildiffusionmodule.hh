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
/*!
 * \file
 *
 * \brief Classes required for molecular diffusion.
 */
#ifndef OPM_BLACKOIL_DIFFUSION_MODULE_HH
#define OPM_BLACKOIL_DIFFUSION_MODULE_HH

#include <dune/common/fvector.hh>

#include <opm/common/utility/gpuDecorators.hpp>

#include <opm/input/eclipse/EclipseState/EclipseState.hpp>

#include <opm/material/common/MathToolbox.hpp>
#include <opm/material/common/Valgrind.hpp>

#include <opm/models/blackoil/blackoildiffusionflux.hh>
#include <opm/models/blackoil/blackoilmodules.hpp>
#include <opm/models/blackoil/blackoilproperties.hh>
#include <opm/models/common/multiphasebaseproperties.hh>
#include <opm/models/discretization/common/fvbaseproperties.hh>

#include <array>
#include <stdexcept>

namespace Opm {

/*!
 * \ingroup Diffusion
 * \class Opm::BlackOilDiffusionModule
 * \brief Provides the auxiliary methods required for consideration of the
 * diffusion equation.
 */
template <class TypeTag>
class BlackOilDiffusionModule<TypeTag, /*enableDiffusion=*/true>
{
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Evaluation = GetPropType<TypeTag, Properties::Evaluation>;
    using RateVector = GetPropType<TypeTag, Properties::RateVector>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using Indices = GetPropType<TypeTag, Properties::Indices>;
    using IntensiveQuantities = GetPropType<TypeTag, Properties::IntensiveQuantities>;

    static constexpr bool enableBioeffects = getPropValue<TypeTag, Properties::EnableBioeffects>();
    using BioeffectsModule = BlackOilBioeffectsModule<TypeTag, enableBioeffects>;

    enum { numPhases = FluidSystem::numPhases };
    enum { conti0EqIdx = Indices::conti0EqIdx };

    enum { enableMICP = Indices::enableMICP };

    static constexpr unsigned contiMicrobialEqIdx = Indices::contiMicrobialEqIdx;
    static constexpr unsigned contiOxygenEqIdx = Indices::contiOxygenEqIdx;
    static constexpr unsigned waterPhaseIdx = FluidSystem::waterPhaseIdx;
    static constexpr unsigned contiUreaEqIdx = Indices::contiUreaEqIdx;

    using Toolbox = MathToolbox<Evaluation>;

public:
    using ExtensiveQuantities = BlackOilDiffusionExtensiveQuantities<TypeTag,true>;

    /*!
     * \brief Initialize all internal data structures needed by the diffusion module
     */
    static void initFromState(const EclipseState& eclState)
    {
        // TODO: support use_mole_fraction_ on GPUs
        #if OPM_IS_INSIDE_HOST_FUNCTION
        use_mole_fraction_ = eclState.getTableManager().diffMoleFraction();
        #else
        OPM_THROW(std::runtime_error, "Diffusion module: Calling initFromState not expected on GPU.");
        #endif
    }

    /*!
     * \brief Register all run-time parameters for the diffusion module.
     */
    static void registerParameters()
    {}

    /*!
     * \brief Adds the diffusive component fluxes in surface-volume units.
     *
     * Let \f$R\f$ be the solute/solvent surface-volume ratio
     * (\f$R_s, R_{sw}, R_v\f$ or \f$R_{vw}\f$) and \f$r\f$ the solvent/solute
     * reference density ratio. The solute fraction is \f$X = R/(r+R)\f$.
     * For mole fractions, use reference molar densities.
     *
     * Form \f$q = R/r\f$ in each cell using its own PVT region. Linearizing
     * \f$X = q/(1+q)\f$ at the face average gives the solvent surface-volume
     * flux \f$-\overline{b S} D T_D \Delta q/(1+\bar q)\f$, where
     * \f$\Delta q = q_{\mathrm{in}}-q_{\mathrm{ex}}\f$ and \f$T_D\f$ includes
     * porosity and face geometry. For equal diffusion coefficients the solute
     * flux is \f$-r_{\mathrm{face}}\f$ times the solvent flux, using the ratio
     * of the face-averaged reference densities.
     */
    template <class Context>
    OPM_HOST_DEVICE static void addDiffusiveFlux(RateVector& flux, const Context& context,
                                                 unsigned spaceIdx, unsigned timeIdx)
    {
        // Only work if diffusion is enabled run-time by DIFFUSE in the deck
        if (!FluidSystem::enableDiffusion()) {
            return;
        }

        const auto& extQuants = context.extensiveQuantities(spaceIdx, timeIdx);
        const auto& inIq = context.intensiveQuantities(extQuants.interiorIndex(), timeIdx);
        const auto& exIq = context.intensiveQuantities(extQuants.exteriorIndex(), timeIdx);
        const auto& diffusivity = extQuants.diffusivity();
        const auto& effectiveDiffusionCoefficient = extQuants.effectiveDiffusionCoefficient();
        addDiffusiveFlux(flux, inIq, exIq, diffusivity, effectiveDiffusionCoefficient);
        if constexpr (enableBioeffects) {
            const auto& effectiveBioDiffCoefficient = extQuants.effectiveBioDiffCoefficient();
            addBioDiffFlux(flux, inIq, exIq, diffusivity, effectiveBioDiffCoefficient);
        }
    }

    template<class IntensiveQuantities,class EvaluationArray, class RateVectorT>
    OPM_HOST_DEVICE static void addDiffusiveFlux(RateVectorT& flux,
                                                 const IntensiveQuantities& inIq,
                                                 const IntensiveQuantities& exIq,
                                                 const Evaluation& diffusivity,
                                                 const EvaluationArray& effectiveDiffusionCoefficient)
    {
        for (unsigned phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
            addPhaseDiffusiveFlux(flux, inIq, exIq, phaseIdx, diffusivity,
                                  effectiveDiffusionCoefficient);
        }
    }

    /*!
     * \brief Adds the diffusive component fluxes in a single phase.
     */
    template<class IntensiveQuantities, class EvaluationArray, class RateVectorT>
    OPM_HOST_DEVICE static void
    addPhaseDiffusiveFlux(RateVectorT& flux,
                          const IntensiveQuantities& inIq,
                          const IntensiveQuantities& exIq,
                          const unsigned phaseIdx,
                          const Evaluation& diffusivity,
                          const EvaluationArray& effectiveDiffusionCoefficient)
    {
        const FluidSystem& fsys = inIq.getFluidSystem();

        const auto& inFs = inIq.fluidState();
        const auto& exFs = exIq.fluidState();

        if (!fsys.phaseIsActive(phaseIdx)) {
            return;
        }

        // No diffusion in the gas phase in a water + gas system.
        if (fsys.gasPhaseIdx == phaseIdx && !fsys.phaseIsActive(fsys.oilPhaseIdx)) {
            return;
        }

        // Arithmetic mean of the phase's b factor weighted by saturation.
        Evaluation bSAvg = inFs.saturation(phaseIdx) * inFs.invB(phaseIdx);
        bSAvg += Toolbox::value(exFs.saturation(phaseIdx)) * Toolbox::value(exFs.invB(phaseIdx));
        bSAvg /= 2;

        // phase not present, skip
        if (bSAvg < 1.0e-6) {
            return;
        }

        Evaluation rIn;
        Scalar rEx;
        unsigned solutePhaseIdx;
        if (phaseIdx == fsys.waterPhaseIdx && fsys.enableDissolvedGasInWater()) {
            rIn = inFs.Rsw();
            rEx = Toolbox::value(exFs.Rsw());
            solutePhaseIdx = fsys.gasPhaseIdx;
        }
        else if (phaseIdx == fsys.oilPhaseIdx && fsys.enableDissolvedGas()
                 && fsys.phaseIsActive(fsys.gasPhaseIdx)) {
            rIn = inFs.Rs();
            rEx = Toolbox::value(exFs.Rs());
            solutePhaseIdx = fsys.gasPhaseIdx;
        }
        else if (phaseIdx == fsys.gasPhaseIdx && fsys.enableVaporizedWater()) {
            rIn = inFs.Rvw();
            rEx = Toolbox::value(exFs.Rvw());
            solutePhaseIdx = fsys.waterPhaseIdx;
        }
        else if (phaseIdx == fsys.gasPhaseIdx && fsys.enableVaporizedOil()) {
            rIn = inFs.Rv();
            rEx = Toolbox::value(exFs.Rv());
            solutePhaseIdx = fsys.oilPhaseIdx;
        }
        else {
            return;
        }

        const unsigned solventCompIdx = fsys.solventComponentIndex(phaseIdx);
        const unsigned soluteCompIdx = fsys.soluteComponentIndex(phaseIdx);
        const auto ratios = BlackOil::diffusionDensityRatios<Scalar>(
            fsys, phaseIdx, solutePhaseIdx, inFs.pvtRegionIndex(), exFs.pvtRegionIndex(),
            use_mole_fraction_);

        const Evaluation factor = ratios.fluxFactor(bSAvg * diffusivity, rIn, rEx);
        flux[conti0EqIdx + fsys.canonicalToActiveCompIdx(solventCompIdx)] -=
            factor * effectiveDiffusionCoefficient[phaseIdx][solventCompIdx];
        flux[conti0EqIdx + fsys.canonicalToActiveCompIdx(soluteCompIdx)] +=
            ratios.face * factor * effectiveDiffusionCoefficient[phaseIdx][soluteCompIdx];
    }

    template<class IntensiveQuantities,class EvaluationArray>
    OPM_HOST_DEVICE static void addBioDiffFlux(RateVector& flux,
                                               const IntensiveQuantities& inIq,
                                               const IntensiveQuantities& exIq,
                                               const Evaluation& diffusivity,
                                               const EvaluationArray& effectiveBioDiffCoefficient)
    {
        if constexpr (enableBioeffects) {
            using BioeffectsParams = BlackOilBioeffectsParams<Scalar>;
            const auto& inFs = inIq.fluidState();
            const auto& exFs = exIq.fluidState();
            Evaluation diffR = 0.0;

            // The diffusion coefficients are given for mass concentrations
            Evaluation bAvg = (inFs.saturation(waterPhaseIdx) * inFs.invB(waterPhaseIdx) +
                Toolbox::value(exFs.saturation(waterPhaseIdx)) * Toolbox::value(exFs.invB(waterPhaseIdx))) / 2;
            diffR = inIq.microbialConcentration() - Toolbox::value(exIq.microbialConcentration());
            flux[contiMicrobialEqIdx] +=
                bAvg *
                diffR *
                diffusivity *
                effectiveBioDiffCoefficient[BioeffectsParams::micrDiffIdx];
            if constexpr(enableMICP) {
                diffR = inIq.oxygenConcentration() - Toolbox::value(exIq.oxygenConcentration());
                flux[contiOxygenEqIdx] +=
                    bAvg *
                    diffR *
                    diffusivity *
                    effectiveBioDiffCoefficient[BioeffectsParams::oxygDiffIdx];
                diffR = inIq.ureaConcentration() - Toolbox::value(exIq.ureaConcentration());
                flux[contiUreaEqIdx] +=
                    bAvg *
                    diffR *
                    diffusivity *
                    effectiveBioDiffCoefficient[BioeffectsParams::ureaDiffIdx];
            }
        }
    }

private:
    #if OPM_IS_INSIDE_DEVICE_FUNCTION
    constexpr static bool use_mole_fraction_ = false; // Only mass fractions are supported on GPU.
    #else
    static bool use_mole_fraction_;
    #endif
};

#if OPM_IS_INSIDE_HOST_FUNCTION
template <typename TypeTag>
bool
BlackOilDiffusionModule<TypeTag, true>::use_mole_fraction_;
#endif

/*!
 * \ingroup Diffusion
 * \class Opm::BlackOilDiffusionIntensiveQuantities
 *
 * \brief Provides the volumetric quantities required for the
 *        calculation of molecular diffusive fluxes.
 */
template <class TypeTag>
class BlackOilDiffusionIntensiveQuantities<TypeTag, /*enableDiffusion=*/true>
{
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Evaluation = GetPropType<TypeTag, Properties::Evaluation>;
    using ElementContext = GetPropType<TypeTag, Properties::ElementContext>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using IntensiveQuantities = GetPropType<TypeTag, Properties::IntensiveQuantities>;
    using Indices = GetPropType<TypeTag, Properties::Indices>;
    static constexpr bool enableBioeffects = getPropValue<TypeTag, Properties::EnableBioeffects>();
    static constexpr bool enableSolvent = getPropValue<TypeTag, Properties::EnableSolvent>();
    using BioeffectsModule = BlackOilBioeffectsModule<TypeTag, enableBioeffects>;

    enum { numPhases = FluidSystem::numPhases };
    enum { numComponents = FluidSystem::numComponents };
    enum { enableMICP = Indices::enableMICP };
    enum { numBioInWat = Indices::numBioInWat };

    static constexpr unsigned waterPhaseIdx = FluidSystem::waterPhaseIdx;

public:
    BlackOilDiffusionIntensiveQuantities() = default;
    BlackOilDiffusionIntensiveQuantities(BlackOilDiffusionIntensiveQuantities&&) noexcept = default;
    BlackOilDiffusionIntensiveQuantities(const BlackOilDiffusionIntensiveQuantities&) = default;

    BlackOilDiffusionIntensiveQuantities& operator=(BlackOilDiffusionIntensiveQuantities&&) noexcept = default;

    BlackOilDiffusionIntensiveQuantities(const std::array<Evaluation, numPhases>& tortuosity,
                                         const std::array<std::array<Evaluation, numComponents>, numPhases>& diffusionCoefficient)
        : tortuosity_(tortuosity)
        , diffusionCoefficient_(diffusionCoefficient)
    {}

    template <class OtherTypeTag>
    BlackOilDiffusionIntensiveQuantities(const BlackOilDiffusionIntensiveQuantities<OtherTypeTag, true>& other)
        : tortuosity_(other.tortuosity())
        , diffusionCoefficient_(other.diffusionCoefficients())
    {}

    BlackOilDiffusionIntensiveQuantities&
    operator=(const BlackOilDiffusionIntensiveQuantities& rhs)
    {
        if (this == &rhs) {
            return *this;
        }

        if (FluidSystem::enableDiffusion()) {
            tortuosity_ = rhs.tortuosity_;
            diffusionCoefficient_ = rhs.diffusionCoefficient_;
        }
        return *this;
    }

    /*!
     * \brief Returns the molecular diffusion coefficient for a
     *        component in a phase.
     */
    OPM_HOST_DEVICE Evaluation diffusionCoefficient(unsigned phaseIdx, unsigned compIdx) const
    { return diffusionCoefficient_[phaseIdx][compIdx]; }

    /*!
     * \brief Returns all the diffusion coefficients
     */
    OPM_HOST_DEVICE const std::array<std::array<Evaluation, numComponents>, numPhases>& diffusionCoefficients() const
    { return diffusionCoefficient_; }

    /*!
     * \brief Returns the tortuousity of the sub-domain of a fluid
     *        phase in the porous medium.
     */
    OPM_HOST_DEVICE Evaluation tortuosity(unsigned phaseIdx) const
    { return tortuosity_[phaseIdx]; }

    /*!
     * \brief Returns all the tortuosities
     */
    OPM_HOST_DEVICE const std::array<Evaluation, numPhases>& tortuosities() const
    { return tortuosity_; }

    /*!
     * \brief Returns the effective molecular diffusion coefficient of
     *        the porous medium for a component in a phase.
     */
    OPM_HOST_DEVICE Evaluation effectiveDiffusionCoefficient(unsigned phaseIdx, unsigned compIdx) const
    {
        // For the blackoil model tortuosity is disabled.
        // TODO add a run-time parameter to enable tortuosity
        static constexpr bool enableTortuosity = false;
        if constexpr (enableTortuosity) {
            return tortuosity_[phaseIdx] * diffusionCoefficient_[phaseIdx][compIdx];
        } else {
            return diffusionCoefficient_[phaseIdx][compIdx];
        }
    }

    /*!
     * \brief Returns the molecular diffusion coefficient for a
     *        biocomponent in the water phase.
     */
    OPM_HOST_DEVICE Evaluation bioDiffCoefficient(unsigned compIdx) const
    { return bioDiffCoefficient_[compIdx]; }

    /*!
     * \brief Returns the effective molecular diffusion coefficient of
     *        the porous medium for a biocomponent in the water phase.
     */
    OPM_HOST_DEVICE Evaluation effectiveBioDiffCoefficient(unsigned compIdx) const
    {
        // TODO add a run-time parameter to enable tortuosity
        static bool enableTortuosity = false;
        if (enableTortuosity)
            return tortuosity_[waterPhaseIdx] * bioDiffCoefficient_[compIdx];

        return bioDiffCoefficient_[compIdx];
    }

protected:
    /*!
     * \brief Update the quantities required to calculate diffusive
     *        mass fluxes.
     */
    template <class FluidState>
    void update_(FluidState& fluidState,
                 const unsigned regionIdx,
                 const ElementContext& elemCtx,
                 unsigned dofIdx,
                 unsigned timeIdx)
    {
        // Only work if diffusion is enabled run-time by DIFFUSE in the deck
        if (!FluidSystem::enableDiffusion()) {
            return;
        }

        const auto& intQuants = elemCtx.intensiveQuantities(dofIdx, timeIdx);
        update_(fluidState, regionIdx, intQuants);
    }

    template<class FluidState>
    void update_(FluidState& fluidState,
                 const unsigned regionIdx,
                 const IntensiveQuantities& intQuants)
    {
        using Toolbox = MathToolbox<Evaluation>;

        for (unsigned phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
            if (!FluidSystem::phaseIsActive(phaseIdx)) {
                continue;
            }

            // no diffusion in water for blackoil models
            if (!FluidSystem::enableDissolvedGasInWater() && FluidSystem::waterPhaseIdx == phaseIdx) {
                continue;
            }

            // Gas + water + solvent: the solvent module computes the diffusion in the
            // gaseous phase, so do not ask the gas PVT model for coefficients.
            if constexpr (enableSolvent) {
                if (FluidSystem::gasPhaseIdx == phaseIdx &&
                    !FluidSystem::phaseIsActive(FluidSystem::oilPhaseIdx))
                {
                    tortuosity_[phaseIdx] = 0.0;
                    diffusionCoefficient_[phaseIdx].fill(0.0);
                    continue;
                }
            }

            // Based on Millington, R. J., & Quirk, J. P. (1961).
            // \Note: it is possible to use NumericalConstants later
            //  constexpr auto& numconst = GetPropValue<TypeTag, Properties::NumericalConstants>;
            constexpr double myeps = 0.0001; //numconst.blackoildiffusionmoduleeps;
            const Evaluation& base =
                Toolbox::max(myeps, //0.0001,
                             intQuants.porosity() *
                             intQuants.fluidState().saturation(phaseIdx));
            tortuosity_[phaseIdx] =
                1.0 / (intQuants.porosity() * intQuants.porosity()) *
                Toolbox::pow(base, 10.0 / 3.0);

            using PCache = typename FluidSystem::template ParameterCache<Scalar>;
            PCache pcache(regionIdx);
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                diffusionCoefficient_[phaseIdx][compIdx] =
                    FluidSystem::diffusionCoefficient(fluidState,
                                                      pcache,
                                                      phaseIdx,
                                                      compIdx);
            }
        }

        if constexpr (enableBioeffects) {
            unsigned pvtRegionIndex = intQuants.pvtRegionIndex();
            for (unsigned compIdx = 0; compIdx < numBioInWat; ++compIdx) {
                bioDiffCoefficient_[compIdx] =
                    BioeffectsModule::bioDiffCoefficient(pvtRegionIndex, compIdx);
            }
        }
    }

private:
    std::array<Evaluation, numPhases> tortuosity_{};
    std::array<std::array<Evaluation, numComponents>, numPhases> diffusionCoefficient_{};
    std::array<Evaluation, numBioInWat> bioDiffCoefficient_{};
};

/*!
 * \ingroup Diffusion
 * \class Opm::BlackOilDiffusionExtensiveQuantities
 *
 * \brief Provides the quantities required to calculate diffusive mass fluxes.
 */
template <class TypeTag>
class BlackOilDiffusionExtensiveQuantities<TypeTag, /*enableDiffusion=*/true>
{
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Evaluation = GetPropType<TypeTag, Properties::Evaluation>;
    using ElementContext = GetPropType<TypeTag, Properties::ElementContext>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using IntensiveQuantities = GetPropType<TypeTag, Properties::IntensiveQuantities>;
    using Indices = GetPropType<TypeTag, Properties::Indices>;

    enum { numPhases = getPropValue<TypeTag, Properties::NumPhases>() };
    enum { numComponents = getPropValue<TypeTag, Properties::NumComponents>() };
    static constexpr bool enableBioeffects = getPropValue<TypeTag, Properties::EnableBioeffects>();
    enum { enableMICP = Indices::enableMICP };
    enum { numBioInWat = Indices::numBioInWat };

public:
    using EvaluationArray = std::array<std::array<Evaluation, numComponents>, numPhases>;

protected:
    /*!
     * \brief Update the quantities required to calculate
     *        the diffusive mass fluxes.
     */
    void update_(const ElementContext& elemCtx, unsigned faceIdx, unsigned timeIdx)
    {
        // Only work if diffusion is enabled run-time by DIFFUSE in the deck
        if (!FluidSystem::enableDiffusion()) {
            return;
        }

        const auto& stencil = elemCtx.stencil(timeIdx);
        const auto& face = stencil.interiorFace(faceIdx);
        const auto& extQuants = elemCtx.extensiveQuantities(faceIdx, timeIdx);
        const auto& intQuantsInside = elemCtx.intensiveQuantities(extQuants.interiorIndex(), timeIdx);
        const auto& intQuantsOutside = elemCtx.intensiveQuantities(extQuants.exteriorIndex(), timeIdx);

        const Scalar diff = elemCtx.problem().diffusivity(elemCtx, face.interiorIndex(), face.exteriorIndex());
        const Scalar faceArea = face.area();
        diffusivity_ = diff / faceArea;
        update(effectiveDiffusionCoefficient_, intQuantsInside, intQuantsOutside);
        Valgrind::CheckDefined(diffusivity_);
        if constexpr (enableBioeffects) {
            updateBio(effectiveBioDiffCoefficient_, intQuantsInside, intQuantsOutside);
        }
    }

public:
    OPM_HOST_DEVICE static void update(EvaluationArray& effectiveDiffusionCoefficient,
                                       const IntensiveQuantities& intQuantsInside,
                                       const IntensiveQuantities& intQuantsOutside)
    {
        const FluidSystem& fsys = intQuantsInside.getFluidSystem();

        // opm-models expects per area flux
        // use the arithmetic average for the effective
        // diffusion coefficients.
        for (unsigned phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
            if (!fsys.phaseIsActive(phaseIdx)) {
                continue;
            }
            // no diffusion in water for blackoil models
            if (!fsys.enableDissolvedGasInWater() && fsys.waterPhaseIdx == phaseIdx) {
                continue;
            }
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                effectiveDiffusionCoefficient[phaseIdx][compIdx] =
                    0.5 * (intQuantsInside.effectiveDiffusionCoefficient(phaseIdx, compIdx) +
                           intQuantsOutside.effectiveDiffusionCoefficient(phaseIdx, compIdx));
                Valgrind::CheckDefined(effectiveDiffusionCoefficient[phaseIdx][compIdx]);
            }
        }
    }

    static void updateBio(std::array<Evaluation, numBioInWat>& effectiveBioDiffCoefficient,
                          const IntensiveQuantities& intQuantsInside,
                          const IntensiveQuantities& intQuantsOutside) {

        for (unsigned compIdx = 0; compIdx < numBioInWat; ++compIdx) {
            effectiveBioDiffCoefficient[compIdx] =
                0.5 * (intQuantsInside.effectiveBioDiffCoefficient(compIdx) +
                       intQuantsOutside.effectiveBioDiffCoefficient(compIdx));
            Valgrind::CheckDefined(effectiveBioDiffCoefficient[compIdx]);
        }
    }

protected:
    template <class Context, class FluidState>
    void updateBoundary_(const Context&,
                         unsigned,
                         unsigned,
                         const FluidState&)
    {
        throw std::runtime_error("Not implemented: Diffusion across boundary not implemented for blackoil");
    }

public:
    /*!
     * \brief The diffusivity of the face.
     *
     * \copydoc Doxygen::phaseIdxParam
     * \copydoc Doxygen::compIdxParam
     */
    OPM_HOST_DEVICE Scalar diffusivity() const
    { return diffusivity_; }

    /*!
     * \brief The effective diffusion coefficient of a component in a
     *        fluid phase at the face's integration point
     *
     * \copydoc Doxygen::phaseIdxParam
     * \copydoc Doxygen::compIdxParam
     */
    OPM_HOST_DEVICE const Evaluation& effectiveDiffusionCoefficient(unsigned phaseIdx, unsigned compIdx) const
    { return effectiveDiffusionCoefficient_[phaseIdx][compIdx]; }

    OPM_HOST_DEVICE const auto& effectiveDiffusionCoefficient() const
    { return effectiveDiffusionCoefficient_; }

    OPM_HOST_DEVICE const Evaluation& effectiveBioDiffCoefficient(unsigned compIdx) const
    { return effectiveBioDiffCoefficient_[compIdx]; }

    OPM_HOST_DEVICE const auto& effectiveBioDiffCoefficient() const{
        return effectiveBioDiffCoefficient_;
    }

private:
    Scalar diffusivity_;
    EvaluationArray effectiveDiffusionCoefficient_;
    std::array<Evaluation, numBioInWat> effectiveBioDiffCoefficient_;
};

} // namespace Opm

#endif
