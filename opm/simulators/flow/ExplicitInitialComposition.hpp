/*
  Copyright 2026, SINTEF Digital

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

#ifndef OPM_EXPLICIT_INITIAL_COMPOSITION_HPP
#define OPM_EXPLICIT_INITIAL_COMPOSITION_HPP

#include <span>

namespace Opm
{

/// Normalize an explicitly given overall composition, such as the ZMF of one
/// cell, in place. The mole fractions must be finite and nonnegative, and
/// their sum within 0.1 of unity. Returns the absolute deviation of that sum
/// from unity, or zero when the deviation is within input rounding.
double normalizeExplicitComposition(std::span<double> moleFractions);

} // namespace Opm

#endif // OPM_EXPLICIT_INITIAL_COMPOSITION_HPP
