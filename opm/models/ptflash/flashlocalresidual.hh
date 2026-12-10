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
 * \copydoc Opm::FlashLocalResidual
 */
#ifndef OPM_PTFLASH_LOCAL_RESIDUAL_HH
#define OPM_PTFLASH_LOCAL_RESIDUAL_HH

#include <opm/material/common/MathToolbox.hpp>
#include <opm/material/common/Valgrind.hpp>

#include <opm/models/common/energymodule.hh>

#include <opm/models/ptflash/flashdiffusionmodule.hh>

namespace Opm {

/*!
 * \ingroup FlashModel
 *
 * \brief Calculates the local residual of the compositional multi-phase
 *        model based on PTFlash calculations.
 */
template <class TypeTag>
class FlashLocalResidual: public GetPropType<TypeTag, Properties::DiscLocalResidual>
{
    using Evaluation = GetPropType<TypeTag, Properties::Evaluation>;
    using EqVector = GetPropType<TypeTag, Properties::EqVector>;
    using RateVector = GetPropType<TypeTag, Properties::RateVector>;
    using Indices = GetPropType<TypeTag, Properties::Indices>;
    using IntensiveQuantities = GetPropType<TypeTag, Properties::IntensiveQuantities>;
    using ElementContext = GetPropType<TypeTag, Properties::ElementContext>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;

    enum { numEq = getPropValue<TypeTag, Properties::NumEq>() };
    enum { numPhases = getPropValue<TypeTag, Properties::NumPhases>() };
    enum { numComponents = getPropValue<TypeTag, Properties::NumComponents>() };
    enum { water0Idx = Indices::water0Idx };
    enum { conti0EqIdx = Indices::conti0EqIdx };

    enum { waterPhaseIdx = FluidSystem::waterPhaseIdx };

    static constexpr bool enableDiffusion = getPropValue<TypeTag, Properties::EnableDiffusion>();
    using DiffusionModule = FlashDiffusionModule<TypeTag, enableDiffusion>;

    static constexpr bool enableEnergy = getPropValue<TypeTag, Properties::EnableEnergy>();
    using EnergyModule = ::Opm::EnergyModule<TypeTag, enableEnergy>;

    static constexpr bool waterEnabled = Indices::waterEnabled;

    using Toolbox = MathToolbox<Evaluation>;

public:
    /*!
     * \copydoc ImmiscibleLocalResidual::addPhaseStorage
     */
    template <class LhsEval>
    void addPhaseStorage(Dune::FieldVector<LhsEval, numEq>& storage,
                         const ElementContext& elemCtx,
                         unsigned dofIdx,
                         unsigned timeIdx,
                         unsigned phaseIdx) const
    {
        addPhaseStorage<LhsEval>(storage, elemCtx.intensiveQuantities(dofIdx, timeIdx), phaseIdx);
    }

    //! Add the storage term of one phase in a single cell, per unit bulk volume.
    template <class LhsEval>
    static void addPhaseStorage(Dune::FieldVector<LhsEval, numEq>& storage,
                                const IntensiveQuantities& intQuants,
                                unsigned phaseIdx)
    {
        const auto& fs = intQuants.fluidState();

        // compute water storage term
        if (waterEnabled && phaseIdx == static_cast<unsigned int>(waterPhaseIdx)) {
            const unsigned eqIdx = static_cast<unsigned>(conti0EqIdx) + numComponents;
            storage[eqIdx] =
                Toolbox::template decay<LhsEval>(fs.density(phaseIdx)) *
                Toolbox::template decay<LhsEval>(fs.saturation(phaseIdx)) *
                Toolbox::template decay<LhsEval>(intQuants.porosity());
        }
        else {
            // compute storage term of all components within oil/gas phases
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                const unsigned eqIdx = conti0EqIdx + compIdx;
                storage[eqIdx] +=
                    Toolbox::template decay<LhsEval>(fs.massFraction(phaseIdx, compIdx)) *
                    Toolbox::template decay<LhsEval>(fs.density(phaseIdx)) *
                    Toolbox::template decay<LhsEval>(fs.saturation(phaseIdx)) *
                    Toolbox::template decay<LhsEval>(intQuants.porosity());
            }
        }

        EnergyModule::addPhaseStorage(storage, intQuants, phaseIdx);
    }

    /*!
     * \copydoc FvBaseLocalResidual::computeStorage
     */
    template <class LhsEval>
    void computeStorage(Dune::FieldVector<LhsEval, numEq>& storage,
                        const ElementContext& elemCtx,
                        unsigned dofIdx,
                        unsigned timeIdx) const
    {
        computeStorage<LhsEval>(storage, elemCtx.intensiveQuantities(dofIdx, timeIdx));
    }

    //! Compute the storage term of a single cell, per unit bulk volume.
    template <class LhsEval>
    static void computeStorage(Dune::FieldVector<LhsEval, numEq>& storage,
                               const IntensiveQuantities& intQuants)
    {
        storage = 0;
        for (unsigned phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
            addPhaseStorage<LhsEval>(storage, intQuants, phaseIdx);
        }

        EnergyModule::addSolidEnergyStorage(storage, intQuants);
    }

    /*!
     * \copydoc FvBaseLocalResidual::computeFlux
     */
    void computeFlux(RateVector& flux,
                     const ElementContext& elemCtx,
                     unsigned scvfIdx,
                     unsigned timeIdx) const
    {
        flux = 0.0;
        addAdvectiveFlux(flux, elemCtx, scvfIdx, timeIdx);
        Valgrind::CheckDefined(flux);

        addDiffusiveFlux(flux, elemCtx, scvfIdx, timeIdx);
        Valgrind::CheckDefined(flux);
    }

    /*!
     * \copydoc ImmiscibleLocalResidual::addAdvectiveFlux
     */
    void addAdvectiveFlux(RateVector& flux,
                          const ElementContext& elemCtx,
                          unsigned scvfIdx,
                          unsigned timeIdx) const
    {
        const auto& extQuants = elemCtx.extensiveQuantities(scvfIdx, timeIdx);

        const unsigned focusDofIdx = elemCtx.focusDofIndex();
        for (unsigned phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
            // data attached to upstream and the finite volume of the current phase
            const auto upIdx = static_cast<unsigned>(extQuants.upstreamIndex(phaseIdx));
            const IntensiveQuantities& up = elemCtx.intensiveQuantities(upIdx, timeIdx);

            // this is a bit hacky because it is specific to the element-centered
            // finite volume scheme. (N.B. that if finite differences are used to
            // linearize the system of equations, it does not matter.)
            if (upIdx == focusDofIdx) {
                const Evaluation tmp =
                    up.fluidState().density(phaseIdx) *
                    extQuants.volumeFlux(phaseIdx);

                if (waterEnabled && phaseIdx == static_cast<unsigned int>(waterPhaseIdx)) {
                    const unsigned eqIdx = static_cast<unsigned>(conti0EqIdx) + numComponents;
                    flux[eqIdx] = tmp;
                }
                else {
                    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                        flux[conti0EqIdx + compIdx] +=
                            tmp * up.fluidState().massFraction(phaseIdx, compIdx);
                    }
                }
            }
            else {
                const Evaluation tmp =
                    Toolbox::value(up.fluidState().density(phaseIdx)) *
                     extQuants.volumeFlux(phaseIdx);

                if (waterEnabled && phaseIdx == static_cast<unsigned int>(waterPhaseIdx)) {
                    const unsigned eqIdx = static_cast<unsigned>(conti0EqIdx) + numComponents;
                    flux[eqIdx] = tmp;
                }
                else {
                    for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                        flux[conti0EqIdx + compIdx] +=
                            tmp * Toolbox::value(up.fluidState().massFraction(phaseIdx, compIdx));
                    }
                }
            }
        }

        EnergyModule::addAdvectiveFlux(flux, elemCtx, scvfIdx, timeIdx);
    }

    /*!
     * \copydoc ImmiscibleLocalResidual::addDiffusiveFlux
     */
    void addDiffusiveFlux(RateVector& flux,
                          const ElementContext& elemCtx,
                          unsigned scvfIdx,
                          unsigned timeIdx) const
    {
        DiffusionModule::addDiffusiveFlux(flux, elemCtx, scvfIdx, timeIdx);
        EnergyModule::addDiffusiveFlux(flux, elemCtx, scvfIdx, timeIdx);
    }

    /*!
     * \copydoc ImmiscibleLocalResidual::computeSource
     */
    void computeSource(RateVector& source,
                       const ElementContext& elemCtx,
                       unsigned dofIdx,
                       unsigned timeIdx) const
    {
        Valgrind::SetUndefined(source);
        elemCtx.problem().source(source, elemCtx, dofIdx, timeIdx);
        Valgrind::CheckDefined(source);
    }
};

} // namespace Opm

#endif
