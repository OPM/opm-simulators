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

#include <config.h>
#include <opm/simulators/flow/ExplicitInitialComposition.hpp>

#include <fmt/format.h>

#include <cmath>
#include <stdexcept>

namespace Opm
{

double normalizeExplicitComposition(std::span<double> moleFractions)
{
    // Closure errors from rounded input are not reported as a deviation.
    constexpr double inputTolerance = 1.0e-6;
    constexpr double normalizationTolerance = 0.1;

    double sum = 0.0;
    for (const double fraction : moleFractions) {
        if (!std::isfinite(fraction) || fraction < 0.0) {
            throw std::invalid_argument(
                fmt::format("Mole fractions must be finite and nonnegative, got {}", fraction));
        }
        sum += fraction;
    }
    // Compare with the bounds rather than |sum - 1|, so that decimal input
    // summing to exactly 0.9 or 1.1 is treated alike.
    if (sum < 1.0 - normalizationTolerance || sum > 1.0 + normalizationTolerance) {
        throw std::invalid_argument(fmt::format(
            "Mole fractions sum to {:.10g}, more than {} from 1", sum, normalizationTolerance));
    }
    for (double& fraction : moleFractions) {
        fraction /= sum;
    }
    const double deviation = std::abs(sum - 1.0);
    return deviation > inputTolerance ? deviation : 0.0;
}

} // namespace Opm
