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
 * \brief The flash of the generic compositional pressure-enthalpy model (Opm::PhModel).
 *
 * The model has the primary variables (p, h, s_1, ..., s_{N-1}) and the equations of the N components and of
 * the energy. Everything that depends on the fluid is behind the "flash" class selected by the property
 * PhFlashKind:
 *
 *   PhFlashType::Cubic                  oil and gas of N >= 2 components, a cubic EOS flash (property PhNumComponents)
 *
 * A flash class F provides (see CubicFlash):
 *   F::FluidSystem, F::numComponents, F::numSwitchVariables (= N - 1)
 *   F::minPressure(), maxPressure(), minEnthalpy(p), maxEnthalpy(p), maxEnthalpyStep(p)
 *   F::SwitchVector<T>            std::array<T, numSwitchVariables>: the switched variables s, in the order of the primary variables
 *                                 (for the cubic flash the overall mole fractions of the first N - 1 components)
 *   F::solve(p, h, s, meaning)    (s a SwitchVector) state with saturation(phase), density(phase), enthalpy(phase), viscosity(phase),
 *                                 temperature(), regionId() and, if N > 1, massFraction(phase, comp)
 *   F::limitUpdate(...)           the Newton update limiter (range, size, phase boundaries, variable switching)
 *   F::initialVariables(p, T, init, h, s, meaning)   primary variables of the initial state of the deck; init is an array of
 *                                 F::numInitialValues values read from the keyword F::saturationKeyword (value k of cell i is
 *                                 at k * numCells + i, as for ZMF)
 *   F::componentSourceIndex(name), F::componentSourceNames(), F::componentEnthalpy(...)   sources by component name
 *   F::componentPartialEnthalpy(comp, phase, iq)   the enthalpy [J/kg] that a component takes with it from a phase (the energy of
 *                                 a negative source of that component); the enthalpy of the phase for one component
 *   F::checkDeck(...)             what the deck must have for this flash
 *   F::molarBasis, F::componentWeight(comp), F::newtonTolerance   the basis of the component equations (below)
 *   F::referencePhaseIdx          the phase whose pressure is the primary pressure p (oil for oil and gas)
 *   F::hasHint, F::Hint           a flash that starts from the previous solution of the cell: State::hint is what the next call of solve() gets
 *                                 (solve(p, h, s, meaning, const Hint*), limitUpdate(..., const Hint*)); a flash without one has Hint = PhNoHint
 *
 * Basis. The component equations are written per unit of the basis of the flash: mass (kg, mass density and mass
 * fractions) or moles (a cubic EOS flash: molar density and mole fractions, as in the
 * ptflash model of flow_comp). The State has the mass density, enthalpy and viscosity of every phase in any case (they
 * enter the Darcy flux with gravity, the energy equation and the output) and the component mass fractions if there is
 * more than one component. A molar flash additionally gives basisDensity(phase) [mol/m3] and basisFraction(phase, comp)
 * [mole fractions]. The primary variable h and the range functions (minEnthalpy, ...) are in units of the basis (J/kg or
 * J/mol). Rates of sources and wells are per mass, and are divided by componentWeight(comp) [kg per unit of basis amount]
 * on their way into the component equations; the energy equation is the same for both bases.
 */
#ifndef OPM_PH_FLASH_HH
#define OPM_PH_FLASH_HH

#include <opm/models/utils/propertysystem.hh>

namespace Opm {

enum class PhFlashType { Cubic };

//! The hint of a flash without one (see F::hasHint)
struct PhNoHint {};

//! The flash class of a flash type; the specialisation is in cubicflash.hh
//! (the number of components is used by the cubic flash only)
template <PhFlashType kind, class Scalar, int numComponents>
struct PhFlashSelector;

} // namespace Opm

namespace Opm::Properties {

//! The kind of flash (a value of Opm::PhFlashType)
template <class TypeTag, class MyTypeTag>
struct PhFlashKind { using type = UndefinedProperty; };

//! The number of components of the cubic flash (a binary sets it; the others have a fixed number)
template <class TypeTag, class MyTypeTag>
struct PhNumComponents { using type = UndefinedProperty; };

//! The flash class (the default follows from PhFlashKind)
template <class TypeTag, class MyTypeTag>
struct PhFlash { using type = UndefinedProperty; };

} // namespace Opm::Properties

#endif
