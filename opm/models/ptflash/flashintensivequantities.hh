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
 * \copydoc Opm::FlashIntensiveQuantities
 */
#ifndef OPM_FLASH_INTENSIVE_QUANTITIES_HH
#define OPM_FLASH_INTENSIVE_QUANTITIES_HH

#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>

#include <opm/common/OpmLog/OpmLog.hpp>

#include <opm/input/eclipse/EclipseState/Grid/FaceDir.hpp>

#include <opm/material/Constants.hpp>
#include <opm/material/common/MathToolbox.hpp>
#include <opm/material/common/Valgrind.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>

#include <opm/models/common/energymodule.hh>
#include <opm/models/common/diffusionmodule.hh>

#include <opm/models/flash/flashproperties.hh>

#include <opm/models/ptflash/flashindices.hh>
#include <opm/models/ptflash/flashparameters.hh>

#include <fmt/format.h>

#include <array>
#include <iterator>
#include <string>

namespace Opm {

/*!
 * \ingroup FlashModel
 * \ingroup IntensiveQuantities
 *
 * \brief Contains the intensive quantities of the ptflash-based compositional multi-phase model
 */
template <class TypeTag>
class FlashIntensiveQuantities
    : public GetPropType<TypeTag, Properties::DiscIntensiveQuantities>
    , public DiffusionIntensiveQuantities<TypeTag, getPropValue<TypeTag, Properties::EnableDiffusion>() >
    , public EnergyIntensiveQuantities<TypeTag, getPropValue<TypeTag, Properties::EnableEnergy>() >
    , public GetPropType<TypeTag, Properties::FluxModule>::FluxIntensiveQuantities
{
    using ParentType = GetPropType<TypeTag, Properties::DiscIntensiveQuantities>;

    using ElementContext = GetPropType<TypeTag, Properties::ElementContext>;
    using MaterialLaw = GetPropType<TypeTag, Properties::MaterialLaw>;
    using MaterialLawParams = GetPropType<TypeTag, Properties::MaterialLawParams>;
    using Indices = GetPropType<TypeTag, Properties::Indices>;
    using FluxModule = GetPropType<TypeTag, Properties::FluxModule>;
    using GridView = GetPropType<TypeTag, Properties::GridView>;
    using ThreadManager = GetPropType<TypeTag, Properties::ThreadManager>;

    // primary variable indices
    enum { z0Idx = Indices::z0Idx };
    enum { numPhases = getPropValue<TypeTag, Properties::NumPhases>() };
    enum { numComponents = getPropValue<TypeTag, Properties::NumComponents>() };
    static constexpr bool enableDiffusion = getPropValue<TypeTag, Properties::EnableDiffusion>();
    static constexpr bool enableEnergy = getPropValue<TypeTag, Properties::EnableEnergy>();
    enum { dimWorld = GridView::dimensionworld };
    enum { pressure0Idx = Indices::pressure0Idx };
    enum { water0Idx = Indices::water0Idx};

    static constexpr bool waterEnabled = Indices::waterEnabled;

    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

    using Evaluation = GetPropType<TypeTag, Properties::Evaluation>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using FlashSolver = GetPropType<TypeTag, Properties::FlashSolver>;
    using ParameterCache = typename FluidSystem::template ParameterCache<Evaluation>;
    using Toolbox = MathToolbox<Evaluation>;

    using ComponentVector = Dune::FieldVector<Evaluation, numComponents>;
    using DimMatrix = Dune::FieldMatrix<Scalar, dimWorld, dimWorld>;

    using DiffusionIntensiveQuantities = ::Opm::DiffusionIntensiveQuantities<TypeTag, enableDiffusion>;
    using EnergyIntensiveQuantities = ::Opm::EnergyIntensiveQuantities<TypeTag, enableEnergy>;
    using FluxIntensiveQuantities = typename FluxModule::FluxIntensiveQuantities;

public:
    //! The type of the object returned by the fluidState() method
    using FluidState = CompositionalFluidState<Evaluation, FluidSystem, enableEnergy>;
    //! Fluid state without derivatives, e.g. for boundary conditions
    using ScalarFluidState = CompositionalFluidState<Scalar, FluidSystem, enableEnergy>;

    /// Minimum overall mole fraction of a component; the flash needs every
    /// component present.
    static constexpr Scalar compositionFloor = 1.0e-8;

    /// Minimum hydrocarbon share of the pore space, including cells that would
    /// otherwise hold water alone. Component-storage derivatives scale with this
    /// share, so it cannot vanish. The value matches the composition floor.
    static constexpr Scalar hydrocarbonFloor = compositionFloor;

    FlashIntensiveQuantities() = default;

    FlashIntensiveQuantities(const FlashIntensiveQuantities& other) = default;

    FlashIntensiveQuantities& operator=(const FlashIntensiveQuantities& other) = default;

    //! The run-time parameters of the flash
    struct FlashSettings
    {
        Scalar tolerance;
        int verbosity;
        PTFlashMethod method;
        //! a one-root single phase keeps its label inside a time step's Newton loop
        bool keepSinglePhaseLabel = false;

        static FlashSettings fromParameters()
        {
            return {Parameters::Get<Parameters::FlashTolerance<Scalar>>(),
                    Parameters::Get<Parameters::FlashVerbosity>(),
                    ptFlashMethodFromString(Parameters::Get<Parameters::FlashTwoPhaseMethod>()),
                    Parameters::Get<Parameters::FlashKeepSinglePhaseLabel>()};
        }
    };

    /*!
     * \copydoc IntensiveQuantities::update
     */
    void update(const ElementContext& elemCtx, unsigned dofIdx, unsigned timeIdx)
    {
        ParentType::update(elemCtx, dofIdx, timeIdx);
        EnergyIntensiveQuantities::updateTemperatures_(fluidState_, elemCtx, dofIdx, timeIdx);

        const auto& priVars = elemCtx.primaryVars(dofIdx, timeIdx);
        const auto& problem = elemCtx.problem();
        const unsigned globalIdx = elemCtx.globalSpaceIndex(dofIdx, timeIdx);

        // Get initial K and L from storage initially (if enabled), else from the
        // previous time step
        const auto* hint = elemCtx.thermodynamicHint(dofIdx, timeIdx);
        if (!hint && timeIdx == 0) {
            hint = elemCtx.thermodynamicHint(dofIdx, 1);
        }

        ParameterCache paramCache(problem.eosRegionIndex(globalIdx));
        updatePhaseProperties_(problem, priVars, globalIdx, timeIdx,
                               hint, problem.pvtRegionIndex(elemCtx, dofIdx, timeIdx),
                               problem.materialLawParams(elemCtx, dofIdx, timeIdx), paramCache,
                               FlashSettings::fromParameters());

        const Scalar rockCompressibility = problem.rockCompressibility(elemCtx, dofIdx, timeIdx);
        updatePorosity_(priVars, timeIdx, problem.porosity(elemCtx, dofIdx, timeIdx),
                        rockCompressibility,
                        rockCompressibility > 0.0
                            ? problem.rockReferencePressure(elemCtx, dofIdx, timeIdx) : 0.0);

        // intrinsic permeability
        intrinsicPerm_ = problem.intrinsicPermeability(elemCtx, dofIdx, timeIdx);

        // update the quantities specific for the velocity model
        FluxIntensiveQuantities::update_(elemCtx, dofIdx, timeIdx);

        // energy related quantities
        EnergyIntensiveQuantities::update_(fluidState_, paramCache, elemCtx, dofIdx, timeIdx);

        // update the diffusion specific quantities of the intensive quantities
        DiffusionIntensiveQuantities::update_(fluidState_, paramCache, elemCtx, dofIdx, timeIdx);
    }

    /*!
     * \brief Update the quantities of a cell from its primary variables, without
     *        an element context.
     *
     * With warmStartFlash, the flash starts from the result of the previous
     * update of this object if that was two-phase.
     */
    template <class Problem, class PrimaryVariables>
    void update(const Problem& problem,
                const PrimaryVariables& priVars,
                unsigned globalIdx,
                unsigned timeIdx,
                const FlashSettings& flashSettings,
                bool warmStartFlash = false)
    {
        // the energy and diffusion modules need an element context
        static_assert(!enableEnergy);
        static_assert(!enableDiffusion);

        this->extrusionFactor_ = problem.extrusionFactor();
        const Scalar T = problem.temperature(globalIdx, timeIdx);
        fluidState_.setTemperature(Toolbox::createConstant(T));

        // Reuse the previous flash only if it was two-phase: from a single-phase
        // result the stability test would start with K-values that can be
        // trivial. Otherwise there is no hint: the cache entry of this cell has
        // just been invalidated, so the flash starts from Wilson K-values.
        const Scalar previousL = warmStartFlash ? getValue(fluidState_.L()) : Scalar{-1};
        const FlashIntensiveQuantities* hint = previousL > 0 && previousL < 1 ? this : nullptr;
        if (hint) {
            // The flash leaves the K-values it started from in the fluid state, so
            // take the converged ones from its phase compositions.
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                fluidState_.setKvalue(
                    compIdx,
                    fluidState_.moleFraction(FluidSystem::gasPhaseIdx, compIdx)
                        / fluidState_.moleFraction(FluidSystem::oilPhaseIdx, compIdx));
            }
        }

        // With keepSinglePhaseLabel, after the first Newton iteration of a time step, a
        // single phase keeps the label of the cell's previous iterate where its equation
        // of state has one root.
        const bool singlePhaseBefore = previousL == 0 || previousL == 1;
        const Scalar keptLabel = flashSettings.keepSinglePhaseLabel && singlePhaseBefore
                && !problem.iterationContext().isFirstGlobalIteration()
            ? previousL : Scalar{-1};

        ParameterCache paramCache(problem.eosRegionIndex(globalIdx));
        updatePhaseProperties_(problem, priVars, globalIdx, timeIdx, hint,
                               problem.pvtRegionIndex(globalIdx),
                               problem.materialLawParams(globalIdx), paramCache, flashSettings,
                               keptLabel);

        const Scalar rockCompressibility = problem.rockCompressibility(globalIdx);
        updatePorosity_(priVars, timeIdx, problem.porosity(globalIdx, timeIdx), rockCompressibility,
                        rockCompressibility > 0.0 ? problem.rockReferencePressure(globalIdx) : 0.0);

        intrinsicPerm_ = problem.intrinsicPermeability(globalIdx);
    }

private:
    // The flash and the phase properties, shared by both update() overloads
    template <class Problem, class PrimaryVariables>
    void updatePhaseProperties_(const Problem& problem,
                                const PrimaryVariables& priVars,
                                unsigned globalIdx,
                                unsigned timeIdx,
                                const FlashIntensiveQuantities* hint,
                                unsigned pvtRegionIdx,
                                const MaterialLawParams& materialParams,
                                ParameterCache& paramCache,
                                const FlashSettings& flashSettings,
                                const Scalar keptLabel = -1)
    {
        fluidState_.setEosRegionIndex(problem.eosRegionIndex(globalIdx));
        const Scalar flashTolerance = flashSettings.tolerance;
        const int flashVerbosity = flashSettings.verbosity;
        const PTFlashMethod ptFlashMethod = flashSettings.method;
        // Extract the overall component mole fractions; the last fraction is dependent.
        ComponentVector z(0.);
        {
            Evaluation lastZ = 1.0;
            for (unsigned compIdx = 0; compIdx < numComponents - 1; ++compIdx) {
                z[compIdx] = priVars.makeEvaluation(z0Idx + compIdx, timeIdx);
                lastZ -= z[compIdx];
            }
            z[numComponents - 1] = lastZ;

            Evaluation sumz = 0.0;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                // Clamp only the value; preserve derivatives. Replacing the Evaluation with
                // max() when the bound applies removes composition derivatives from a
                // vanished component's conservation equation and makes the cell Jacobian
                // block singular.
                if (z[compIdx] < compositionFloor) {
                    z[compIdx].setValue(compositionFloor);
                }
                sumz += z[compIdx];
            }
            z /= sumz;
        }

        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            fluidState_.setMoleFraction(compIdx, z[compIdx]);
        }

        Evaluation p = priVars.makeEvaluation(pressure0Idx, timeIdx);
        for (int phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
            fluidState_.setPressure(phaseIdx, p);
        }

        if (hint) {
             for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                 const Evaluation& Ktmp = hint->fluidState().K(compIdx);
                 fluidState_.setKvalue(compIdx, Ktmp);
             }
             const Evaluation& Ltmp = hint->fluidState().L();
             fluidState_.setLvalue(Ltmp);
        }
        else {
             for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                 const Evaluation Ktmp = fluidState_.wilsonK_(compIdx);
                 fluidState_.setKvalue(compIdx, Ktmp);
             }
             const Evaluation& Ltmp = -1.0;
             fluidState_.setLvalue(Ltmp);
         }

        /////////////
        // Compute the phase compositions and densities
        /////////////
        if (flashVerbosity >= 1) {
            OpmLog::debug(fmt::format("Updating the intensive quantities for cell {}",
                                      globalIdx));
        }
        FlashSolver::solve(fluidState_, ptFlashMethod, flashTolerance, flashVerbosity);

        if (flashVerbosity >= 5) {
            std::string phaseCompositions;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                fmt::format_to(
                    std::back_inserter(phaseCompositions),
                    "  component {}: x = {}, y = {}\n",
                    compIdx,
                    getValue(fluidState_.moleFraction(FluidSystem::oilPhaseIdx, compIdx)),
                    getValue(fluidState_.moleFraction(FluidSystem::gasPhaseIdx, compIdx)));
            }
            OpmLog::debug(fmt::format("After the flash for cell {}: liquid fraction = {}\n{}",
                                      globalIdx,
                                      getValue(fluidState_.L()),
                                      phaseCompositions));
        }

        // Update phases
        // the water properties of the cell's PVT region
        paramCache.setPvtRegionIndex(pvtRegionIdx);
        paramCache.updatePhase(fluidState_, FluidSystem::oilPhaseIdx);
        paramCache.updatePhase(fluidState_, FluidSystem::gasPhaseIdx);

        // A single phase whose equation of state has one root has the same molar
        // volume and composition under either label; the label only decides the
        // phase it flows in. Near Li's pseudo-critical temperature the label can
        // change with steps of round-off size, and with gravity the two labels give
        // different face fluxes, so that Newton alternates between them. Such a
        // phase keeps the label it was given (keptLabel, 0 or 1).
        if (keptLabel == 0 || keptLabel == 1) {
            const Scalar label = getValue(fluidState_.L());
            const bool oneRoot = getValue(paramCache.molarVolume(FluidSystem::oilPhaseIdx))
                == getValue(paramCache.molarVolume(FluidSystem::gasPhaseIdx));
            if ((label == 0 || label == 1) && label != keptLabel && oneRoot) {
                fluidState_.setLvalue(Evaluation{keptLabel});
            }
        }

        // Update saturation
        Evaluation Sw = 0.0;
        if constexpr (waterEnabled) {
            Sw = priVars.makeEvaluation(water0Idx, timeIdx);
        }
        const Evaluation L = fluidState_.L();
        const Evaluation Vm_L = paramCache.correctedMolarVolume(FluidSystem::oilPhaseIdx);
        const Evaluation Vm_V = paramCache.correctedMolarVolume(FluidSystem::gasPhaseIdx);

        // Every component storage term is proportional to the pore-space share
        // occupied by hydrocarbons. If a cell holds only water, a zero share
        // removes the composition from the residual: the component equations
        // then depend on no composition variable, and the cell's diagonal
        // Jacobian block is singular. Every equilibrated cell below the
        // water-oil contact starts in that state. Floor the value while retaining
        // its derivatives, as for the composition above.
        Evaluation hydrocarbon = 1 - Sw;
        // Remember physical presence before regularization. A positive share,
        // even below the floor, still represents hydrocarbon in the cell.
        hasHydrocarbon_ = getValue(hydrocarbon) > Scalar{0};
        if (hydrocarbon < hydrocarbonFloor) {
            hydrocarbon.setValue(hydrocarbonFloor);
        }
        Evaluation So = max(hydrocarbon * (L * Vm_L / ( L * Vm_L + (1 - L) * Vm_V)), 0.0);
        Evaluation Sg = max(hydrocarbon - So, 0.0);
        const Scalar sumS = getValue(So) + getValue(Sg) + getValue(Sw);
        So /= sumS;
        Sg /= sumS;

        fluidState_.setSaturation(FluidSystem::oilPhaseIdx, So);
        fluidState_.setSaturation(FluidSystem::gasPhaseIdx, Sg);
        if constexpr (waterEnabled) {
            Sw /= sumS;
            fluidState_.setSaturation(FluidSystem::waterPhaseIdx, Sw);
        }

        // The compressibility factor comes from the unshifted EOS root, unlike
        // the saturations above.
        const Scalar R = Opm::Constants<Scalar>::R;
        const Evaluation Z_L = (paramCache.molarVolume(FluidSystem::oilPhaseIdx) *
                                fluidState_.pressure(FluidSystem::oilPhaseIdx)) /
                               (R * fluidState_.temperature(FluidSystem::oilPhaseIdx));
        const Evaluation Z_V = (paramCache.molarVolume(FluidSystem::gasPhaseIdx) *
                                fluidState_.pressure(FluidSystem::gasPhaseIdx)) /
                               (R * fluidState_.temperature(FluidSystem::gasPhaseIdx));
        fluidState_.setCompressFactor(FluidSystem::oilPhaseIdx, Z_L);
        fluidState_.setCompressFactor(FluidSystem::gasPhaseIdx, Z_V);

        if (flashVerbosity >= 5) {
            OpmLog::debug(fmt::format("Flash phase properties for cell {}: "
                                      "oil saturation = {}, gas saturation = {}, "
                                      "oil molar volume = {}, gas molar volume = {}",
                                      globalIdx,
                                      getValue(So),
                                      getValue(Sg),
                                      getValue(Vm_L),
                                      getValue(Vm_V)));
        }

        /////////////
        // Compute rel. perm and viscosity and densities
        /////////////

        // calculate relative permeability
        MaterialLaw::relativePermeabilities(relativePermeability_,
                                            materialParams, fluidState_);
        Valgrind::CheckDefined(relativePermeability_);

        // set the phase viscosity and density
        for (unsigned phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
            if (phaseIdx == static_cast<unsigned int>(FluidSystem::oilPhaseIdx) ||
                phaseIdx == static_cast<unsigned int>(FluidSystem::gasPhaseIdx))
            {
                paramCache.updatePhase(fluidState_, phaseIdx);
            }

            const Evaluation& mu = FluidSystem::viscosity(fluidState_, paramCache, phaseIdx);

            fluidState_.setViscosity(phaseIdx, mu);

            mobility_[phaseIdx] = relativePermeability_[phaseIdx] / mu;
            Valgrind::CheckDefined(mobility_[phaseIdx]);

            const Evaluation& rho = FluidSystem::density(fluidState_, paramCache, phaseIdx);
            fluidState_.setDensity(phaseIdx, rho);
        }
    }

    // porosity, scaled with the pressure by the rock compressibility of the
    // cell's region as in the black-oil model
    template <class PrimaryVariables>
    void updatePorosity_(const PrimaryVariables& priVars,
                         unsigned timeIdx,
                         const Evaluation& referencePorosity,
                         Scalar rockCompressibility,
                         Scalar rockRefPressure)
    {
        porosity_ = referencePorosity;
        if (rockCompressibility > 0.0) {
            const Evaluation p = priVars.makeEvaluation(pressure0Idx, timeIdx);
            const Evaluation x = rockCompressibility * (p - rockRefPressure);
            porosity_ *= 1.0 + x + 0.5 * x * x;
        }
        Valgrind::CheckDefined(porosity_);
    }

public:

    /*!
     * \copydoc ImmiscibleIntensiveQuantities::fluidState
     */
    const FluidState& fluidState() const
    { return fluidState_; }

    /// Whether the primary variables leave any pore space for hydrocarbons,
    /// before the numerical floor is applied. Recomputed on every update.
    bool hasHydrocarbon() const
    { return hasHydrocarbon_; }

    /// Saturation for reporting. The solver keeps the regularized saturations
    /// in fluidState(); a cell with no hydrocarbon reports water alone.
    Scalar saturationForOutput(unsigned phaseIdx) const
    {
        if (!FluidSystem::phaseIsActive(phaseIdx)) {
            return Scalar{0};
        }
        if (!hasHydrocarbon_) {
            return phaseIdx == FluidSystem::waterPhaseIdx ? Scalar{1} : Scalar{0};
        }
        return getValue(fluidState_.saturation(phaseIdx));
    }

    /// Presence for reporting, independent of the numerical hydrocarbon floor.
    bool phaseIsPresent(unsigned phaseIdx) const
    { return saturationForOutput(phaseIdx) > Scalar{0}; }

    /*!
     * \copydoc ImmiscibleIntensiveQuantities::intrinsicPermeability
     */
    const DimMatrix& intrinsicPermeability() const
    { return intrinsicPerm_; }

    /*!
     * \copydoc ImmiscibleIntensiveQuantities::relativePermeability
     */
    const Evaluation& relativePermeability(unsigned phaseIdx) const
    { return relativePermeability_[phaseIdx]; }

    /*!
     * \copydoc ImmiscibleIntensiveQuantities::mobility
     */
    const Evaluation& mobility(unsigned phaseIdx) const
    { return mobility_[phaseIdx]; }

    /*!
     * \brief Mobility across a face. Directional relative permeabilities are
     *        not supported, so the face direction is not used.
     */
    const Evaluation& mobility(unsigned phaseIdx, FaceDir::DirEnum) const
    { return mobility_[phaseIdx]; }

    /*!
     * \brief Transmissibility multiplier from rock compaction. Compositional runs
     *        reject ROCKCOMP, so it is one.
     */
    Scalar rockCompTransMultiplier() const
    { return 1.0; }

    /*!
     * \copydoc ImmiscibleIntensiveQuantities::porosity
     */
    const Evaluation& porosity() const
    { return porosity_; }

private:
    bool hasHydrocarbon_{true};
    DimMatrix intrinsicPerm_;
    FluidState fluidState_;
    Evaluation porosity_;
    std::array<Evaluation,numPhases> relativePermeability_;
    std::array<Evaluation,numPhases> mobility_;
};

} // namespace Opm

#endif
