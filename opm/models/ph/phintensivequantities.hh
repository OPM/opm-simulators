// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 NORCE Research AS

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
*/
/*!
 * \file
 * \brief Intensive quantities of the generic compositional pressure-enthalpy model.
 *
 * (p, h, s) are the primary variables (s: the overall mole fractions of the first N - 1 components). The flash turns them into the
 * temperature, the saturations of the phases, the phase properties and the compositions,
 * with correct derivatives wrt (p, h, s).
 */
#ifndef OPM_PH_INTENSIVE_QUANTITIES_HH
#define OPM_PH_INTENSIVE_QUANTITIES_HH

#include <dune/common/fmatrix.hh>

#include <opm/input/eclipse/EclipseState/Grid/FaceDir.hpp>

#include <opm/material/common/Valgrind.hpp>
#include <opm/material/fluidstates/SimpleModularFluidState.hpp>

#include <opm/models/ph/phflash.hh>
#include <opm/models/ph/phindices.hh>

#include <array>

namespace Opm {

template <class TypeTag>
class PhIntensiveQuantities
    : public GetPropType<TypeTag, Properties::DiscIntensiveQuantities>
    , public GetPropType<TypeTag, Properties::FluxModule>::FluxIntensiveQuantities
{
    using ParentType = GetPropType<TypeTag, Properties::DiscIntensiveQuantities>;

    using ElementContext = GetPropType<TypeTag, Properties::ElementContext>;
    using MaterialLaw = GetPropType<TypeTag, Properties::MaterialLaw>;
    using MaterialLawParams = GetPropType<TypeTag, Properties::MaterialLawParams>;
    using Indices = GetPropType<TypeTag, Properties::Indices>;
    using FluxModule = GetPropType<TypeTag, Properties::FluxModule>;
    using GridView = GetPropType<TypeTag, Properties::GridView>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Evaluation = GetPropType<TypeTag, Properties::Evaluation>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using SolidEnergyLaw = GetPropType<TypeTag, Properties::SolidEnergyLaw>;
    using ThermalConductionLaw = GetPropType<TypeTag, Properties::ThermalConductionLaw>;
    using FluxIntensiveQuantities = typename FluxModule::FluxIntensiveQuantities;
    using Flash = GetPropType<TypeTag, Properties::PhFlash>;

    enum { numPhases = getPropValue<TypeTag, Properties::NumPhases>() };
    enum { numComponents = Flash::numComponents };
    enum { dimWorld = GridView::dimensionworld };
    enum { referencePhaseIdx = Flash::referencePhaseIdx };

    using DimMatrix = Dune::FieldMatrix<Scalar, dimWorld, dimWorld>;

public:
    // pressure, temperature, saturation, density, viscosity and enthalpy per phase. The mass
    // fractions of the components are kept separately. The thermal laws ask the state for the fluid system.
    class FluidState
        : public SimpleModularFluidState<Evaluation, numPhases, numComponents, FluidSystem,
                                         /*storePressure=*/true,
                                         /*storeTemperature=*/true,
                                         /*storeComposition=*/false,
                                         /*storeFugacity=*/false,
                                         /*storeSaturation=*/true,
                                         /*storeDensity=*/true,
                                         /*storeViscosity=*/true,
                                         /*storeEnthalpy=*/true>
    {
    public:
        const FluidSystem& fluidSystem() const
        {
            static const FluidSystem fluidSystem;
            return fluidSystem;
        }
    };

    PhIntensiveQuantities() = default;
    PhIntensiveQuantities(const PhIntensiveQuantities&) = default;
    PhIntensiveQuantities& operator=(const PhIntensiveQuantities&) = default;

    void update(const ElementContext& elemCtx, unsigned dofIdx, unsigned timeIdx)
    {
        ParentType::update(elemCtx, dofIdx, timeIdx);

        const auto& priVars = elemCtx.primaryVars(dofIdx, timeIdx);
        const auto& problem = elemCtx.problem();

        const Evaluation p = priVars.makeEvaluation(Indices::pressure0Idx, timeIdx);
        const Evaluation h = priVars.makeEvaluation(Indices::enthalpy0Idx, timeIdx);
        typename Flash::template SwitchVector<Evaluation> s{};
        std::array<Scalar, Flash::numSwitchVariables> sValues{};
        for (int k = 0; k < Flash::numSwitchVariables; ++k) {
            s[k] = priVars.makeEvaluation(Indices::switchIdx + k, timeIdx);
            sValues[k] = getValue(s[k]);
        }

        // p-h flash: temperature, saturations, phase properties and compositions
        // a flash that starts from the previous solution of the cell: the intensive quantities of the last evaluation are still in the
        // cache (marked invalid while the new ones are computed), which is only a starting point
        const auto st = [&]() {
            if constexpr (Flash::hasHint) {
                const typename Flash::Hint* hint = nullptr;
                if (timeIdx == 0) {
                    const unsigned globalIdx = elemCtx.globalSpaceIndex(dofIdx, timeIdx);
                    // the state of the cell is that of the last Newton update: its flash has been solved by the update limiter
                    const auto* seed = elemCtx.model().newtonMethod().seed(globalIdx);
                    if (seed && seed->matches(getValue(p), getValue(h), sValues)) {
                        hint = &seed->hint;
                    }
                    else {
                        const auto& cache = elemCtx.model().intensiveQuantityCache();
                        if (!cache.empty() && globalIdx < cache[0].size()) {
                            hint = &cache[0][globalIdx].hint();
                        }
                    }
                }
                return Flash::solve(p, h, s, priVars.meaning(), hint);
            }
            else {
                return Flash::solve(p, h, s, priVars.meaning());
            }
        }();
        if constexpr (Flash::hasHint) {
            hint_ = st.hint();
        }
        regionId_ = st.regionId();

        for (unsigned phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
            fluidState_.setSaturation(phaseIdx, st.saturation(phaseIdx));
            fluidState_.setPressure(phaseIdx, p);
            fluidState_.setTemperature(phaseIdx, st.temperature());
            if constexpr (numComponents > 1) {
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    massFraction_[phaseIdx][compIdx] = st.massFraction(phaseIdx, compIdx);
                }
            }
        }

        // capillary pressure: the primary pressure is the pressure of the reference phase of the flash (oil, or the liquid water)
        const MaterialLawParams& materialParams = problem.materialLawParams(elemCtx, dofIdx, timeIdx);
        // (a system of two phases has no capillary pressure: all phases are at the primary pressure)
        if constexpr (numPhases > 2) {
            std::array<Evaluation, numPhases> pC{};
            MaterialLaw::capillaryPressures(pC, materialParams, fluidState_);
            for (unsigned phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
                if (FluidSystem::phaseIsActive(phaseIdx)) {
                    fluidState_.setPressure(phaseIdx, p + (pC[phaseIdx] - pC[referencePhaseIdx]));
                }
            }
        }

        // phase properties
        for (unsigned phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
            fluidState_.setDensity(phaseIdx, st.density(phaseIdx));
            fluidState_.setEnthalpy(phaseIdx, st.enthalpy(phaseIdx));
            fluidState_.setViscosity(phaseIdx, st.viscosity(phaseIdx));
            if constexpr (Flash::molarBasis) {
                basisDensity_[phaseIdx] = st.basisDensity(phaseIdx);
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    basisFraction_[phaseIdx][compIdx] = st.basisFraction(phaseIdx, compIdx);
                }
            }
        }

        // relative permeabilities and mobilities
        MaterialLaw::relativePermeabilities(relativePermeability_, materialParams, fluidState_);
        for (unsigned phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
            mobility_[phaseIdx] = FluidSystem::phaseIsActive(phaseIdx)
                ? relativePermeability_[phaseIdx] / st.viscosity(phaseIdx)
                : Evaluation(0.0);
        }

        // porosity, scaled with pressure by the rock compressibility
        porosity_ = problem.porosity(elemCtx, dofIdx, timeIdx);
        const Scalar rockCompressibility = problem.rockCompressibility(elemCtx, dofIdx, timeIdx);
        if (rockCompressibility > 0.0) {
            const Scalar rockRefPressure = problem.rockReferencePressure(elemCtx, dofIdx, timeIdx);
            const Evaluation x = rockCompressibility * (p - rockRefPressure);
            porosity_ *= 1.0 + x + 0.5 * x * x;
        }

        intrinsicPerm_ = problem.intrinsicPermeability(elemCtx, dofIdx, timeIdx);

        FluxIntensiveQuantities::update_(elemCtx, dofIdx, timeIdx);

        // rock energy and thermal conductivity
        const auto& solidEnergyParams = problem.solidEnergyLawParams(elemCtx, dofIdx, timeIdx);
        rockInternalEnergy_ = SolidEnergyLaw::solidInternalEnergy(solidEnergyParams, fluidState_);
        const auto& thermalCondParams = problem.thermalConductionLawParams(elemCtx, dofIdx, timeIdx);
        totalThermalConductivity_ = ThermalConductionLaw::thermalConductivity(thermalCondParams, fluidState_);
        rockFraction_ = problem.rockFraction(elemCtx.globalSpaceIndex(dofIdx, timeIdx), timeIdx);
    }

    const FluidState& fluidState() const { return fluidState_; }

    //! mass fraction of a component in a phase (always one for a single component)
    const Evaluation& massFraction(unsigned phaseIdx, unsigned compIdx) const
    {
        if constexpr (numComponents > 1) {
            return massFraction_[phaseIdx][compIdx];
        }
        else {
            static const Evaluation one(1.0);
            return one;
        }
    }

    //! density of a phase in the basis of the component equations (kg/m3, or mol/m3 for a molar flash)
    const Evaluation& basisDensity(unsigned phaseIdx) const
    {
        if constexpr (Flash::molarBasis) {
            return basisDensity_[phaseIdx];
        }
        else {
            return fluidState_.density(phaseIdx);
        }
    }

    //! fraction of a component in a phase in that basis (mass fraction, or mole fraction for a molar flash)
    const Evaluation& basisFraction(unsigned phaseIdx, unsigned compIdx) const
    {
        if constexpr (Flash::molarBasis) {
            return basisFraction_[phaseIdx][compIdx];
        }
        else {
            return massFraction(phaseIdx, compIdx);
        }
    }

    //! the starting values of the flash for the next evaluation of this cell
    const typename Flash::Hint& hint() const { return hint_; }

    //! id of the phase region of the flash
    int regionId() const { return regionId_; }

    const DimMatrix& intrinsicPermeability() const { return intrinsicPerm_; }
    const Evaluation& relativePermeability(unsigned phaseIdx) const { return relativePermeability_[phaseIdx]; }
    const Evaluation& mobility(unsigned phaseIdx) const { return mobility_[phaseIdx]; }
    const Evaluation& mobility(unsigned phaseIdx, FaceDir::DirEnum) const { return mobility_[phaseIdx]; }
    Scalar rockCompTransMultiplier() const { return 1.0; }
    const Evaluation& porosity() const { return porosity_; }

    const Evaluation& rockInternalEnergy() const { return rockInternalEnergy_; }
    const Evaluation& totalThermalConductivity() const { return totalThermalConductivity_; }
    Scalar rockFraction() const { return rockFraction_; }

    bool phaseIsPresent(unsigned phaseIdx) const
    { return saturationForOutput(phaseIdx) > Scalar{0}; }

    //! saturation for reporting
    Scalar saturationForOutput(unsigned phaseIdx) const
    { return FluidSystem::phaseIsActive(phaseIdx) ? getValue(fluidState_.saturation(phaseIdx)) : Scalar{0}; }

private:
    int regionId_{0};
    typename Flash::Hint hint_{};
    DimMatrix intrinsicPerm_;
    FluidState fluidState_;
    Evaluation porosity_;
    Evaluation rockInternalEnergy_;
    Evaluation totalThermalConductivity_;
    Scalar rockFraction_{0};
    std::array<Evaluation, numPhases> relativePermeability_;
    std::array<Evaluation, numPhases> mobility_;
    std::array<std::array<Evaluation, (numComponents > 1 ? numComponents : 0)>, numPhases> massFraction_;
    // only for a molar flash
    std::array<Evaluation, Flash::molarBasis ? numPhases : 0> basisDensity_;
    std::array<std::array<Evaluation, Flash::molarBasis ? numComponents : 0>, Flash::molarBasis ? numPhases : 0> basisFraction_;
};

} // namespace Opm

#endif
