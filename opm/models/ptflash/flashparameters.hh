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
 * \ingroup FlashModel
 *
 * \brief Declares the parameters for the compositional
 *        multi-phase model based on flash calculations.
 */
#ifndef EWOMS_PTFLASH_PARAMETERS_HH
#define EWOMS_PTFLASH_PARAMETERS_HH

#include <opm/models/flash/flashparameters.hh>

namespace Opm::Parameters {

//! Two-phase flash method
struct FlashTwoPhaseMethod { static constexpr auto value = "ssi+newton"; };

//! The verbosity level of the flash solver
struct FlashVerbosity { static constexpr int value = 0; };

//! After the first Newton iteration of a time step, a single phase whose equation
//! of state has one root keeps the phase label of the cell's previous iterate
struct FlashKeepSinglePhaseLabel { static constexpr bool value = false; };

} // namespace Opm::Parameters

#endif
