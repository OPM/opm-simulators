/*
  Copyright 2024 Equinor ASA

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

#ifndef OPM_TEST_TRANSMISSIBILITY_HPP
#define OPM_TEST_TRANSMISSIBILITY_HPP

#include <opm/simulators/flow/Transmissibility.hpp>

#include <array>
#include <functional>

// Class extending Transmissibility, such that we can access the protected member trans_ to check its contents
template<class Grid, class GridView, class ElementMapper, class CartesianIndexMapper, class Scalar>
class TestTransmissibility : public Opm::Transmissibility<Grid,GridView,ElementMapper,CartesianIndexMapper,Scalar>
{
    using ParentType = Opm::Transmissibility<Grid,GridView,ElementMapper,CartesianIndexMapper,Scalar>;
public:
    TestTransmissibility(const Opm::EclipseState& eclState,
                         const GridView& gridView,
                         const CartesianIndexMapper& cartMapper,
                         const Grid& grid,
                         std::function<std::array<double,Grid::dimensionworld>(int)> centroids,
                         bool enableEnergy,
                         bool enableDiffusivity,
                         bool enableDispersivity)
        : ParentType(eclState,gridView,cartMapper,grid,centroids,
                     enableEnergy,enableDiffusivity,enableDispersivity) {}

    auto getTransmissibilitymap() {
        return this->trans_;
    }
};

#endif // OPM_TEST_TRANSMISSIBILITY_HPP
