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

template<class Scalar>
struct DiffusionDensityRatios
{
    Scalar inside;
    Scalar outside;
    Scalar face;

    // The solute/solvent mass or mole ratio q = R/r determines the fraction
    // X = q/(1+q). Linearize X at the mean q, using each cell's own r.
    template<class Evaluation>
    OPM_HOST_DEVICE Evaluation fluxFactor(const Evaluation& scale,
                                          const Evaluation& rIn, Scalar rEx) const
    {
        if (inside == outside) {
            // Cancel the common ratio to preserve the single-region calculation.
            return scale * (rIn - rEx) / (inside + (rIn + rEx) / 2);
        }

        const Evaluation qIn = rIn / inside;
        const Scalar qEx = rEx / outside;
        return scale * (qIn - qEx) / (1 + (qIn + qEx) / 2);
    }
};

template<class Scalar, class FluidSystem>
OPM_HOST_DEVICE DiffusionDensityRatios<Scalar>
diffusionDensityRatios(const FluidSystem& fsys,
                       unsigned solventPhase, unsigned solutePhase,
                       unsigned regionIn, unsigned regionEx,
                       bool useMoleFraction)
{
    const auto density = [&](unsigned phase, unsigned region) {
        const auto rho = fsys.referenceDensity(phase, region);
        return useMoleFraction ? rho / fsys.molarMass(fsys.solventComponentIndex(phase), region)
                               : rho;
    };

    const Scalar solventIn = density(solventPhase, regionIn);
    const Scalar soluteIn = density(solutePhase, regionIn);
    const Scalar ratioIn = solventIn / soluteIn;
    if (regionIn == regionEx) {
        return {ratioIn, ratioIn, ratioIn};
    }

    // Convert the two component fluxes with the same face ratio in both
    // directions. The factors of 1/2 in the arithmetic means cancel.
    const Scalar solventEx = density(solventPhase, regionEx);
    const Scalar soluteEx = density(solutePhase, regionEx);
    return {ratioIn, solventEx / soluteEx, (solventIn + solventEx) / (soluteIn + soluteEx)};
}

} // namespace Opm::BlackOil

#endif
