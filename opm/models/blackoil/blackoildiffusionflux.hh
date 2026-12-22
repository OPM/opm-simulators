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
*/
#ifndef OPM_BLACKOIL_DIFFUSION_FLUX_HH
#define OPM_BLACKOIL_DIFFUSION_FLUX_HH

#include <opm/common/utility/gpuDecorators.hpp>

namespace Opm::BlackOil {

// Diffusion and dispersion must use the same conversion from either side of
// a face. Average the reference densities before taking their ratio so that
// exchanging solvent and solute gives the reciprocal conversion.
template<class FluidSystem>
OPM_HOST_DEVICE auto faceDensityRatio(const FluidSystem& fsys,
                                      unsigned solventPhase, unsigned solutePhase,
                                      unsigned regionIn, unsigned regionEx,
                                      bool useMoleFraction)
{
    const auto density = [&](unsigned phase, unsigned region) {
        const auto rho = fsys.referenceDensity(phase, region);
        return useMoleFraction ? rho / fsys.molarMass(fsys.solventComponentIndex(phase), region)
                               : rho;
    };

    auto solvent = density(solventPhase, regionIn);
    auto solute = density(solutePhase, regionIn);
    if (regionIn != regionEx) {
        // The factors of 1/2 in the two arithmetic means cancel.
        solvent += density(solventPhase, regionEx);
        solute += density(solutePhase, regionEx);
    }
    return solvent / solute;
}

} // namespace Opm::BlackOil

#endif
