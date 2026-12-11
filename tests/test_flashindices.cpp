/*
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

#define BOOST_TEST_MODULE FlashIndices
#include <boost/test/unit_test.hpp>

#include <opm/models/ptflash/flashindices.hh>

#include <algorithm>
#include <cstddef>
#include <vector>

namespace Opm::Properties {
namespace TTag {
template<int numComponents, bool enableEnergy, bool enableWater>
struct FlashIndicesTest {};
} // namespace TTag

template<class TypeTag, int N, bool E, bool W>
struct NumComponents<TypeTag, TTag::FlashIndicesTest<N, E, W>>
{ static constexpr int value = N; };

template<class TypeTag, int N, bool E, bool W>
struct EnableEnergy<TypeTag, TTag::FlashIndicesTest<N, E, W>>
{ static constexpr bool value = E; };

template<class TypeTag, int N, bool E, bool W>
struct EnableWater<TypeTag, TTag::FlashIndicesTest<N, E, W>>
{ static constexpr bool value = W; };
} // namespace Opm::Properties

namespace {

// Every primary variable has its own index in [0, numEq), and the energy
// equation has its own row after the component and water equations.
template<int numComponents, bool enableEnergy, bool enableWater>
void checkIndices()
{
    using Indices = Opm::FlashIndices<
        Opm::Properties::TTag::FlashIndicesTest<numComponents, enableEnergy, enableWater>, 0>;

    std::vector<int> variables{Indices::pressure0Idx};
    for (int compIdx = 0; compIdx < numComponents - 1; ++compIdx) {
        variables.push_back(Indices::z0Idx + compIdx);
    }
    if (enableWater) {
        variables.push_back(Indices::water0Idx);
    }
    if (enableEnergy) {
        variables.push_back(static_cast<int>(Indices::temperatureIdx));
    }
    BOOST_CHECK_EQUAL(variables.size(), static_cast<std::size_t>(Indices::numEq));

    std::ranges::sort(variables);
    for (std::size_t i = 0; i < variables.size(); ++i) {
        BOOST_CHECK_EQUAL(variables[i], static_cast<int>(i));
    }

    if (enableEnergy) {
        // the component equations, then water, then energy
        BOOST_CHECK_EQUAL(static_cast<int>(Indices::energyEqIdx),
                          Indices::conti0EqIdx + numComponents + (enableWater ? 1 : 0));
    }
}

} // namespace

BOOST_AUTO_TEST_CASE(EveryPrimaryVariableHasItsOwnIndex)
{
    checkIndices<2, false, false>();
    checkIndices<2, false, true>();
    checkIndices<2, true, false>();
    checkIndices<2, true, true>();
    checkIndices<3, true, true>();
    checkIndices<6, true, true>();
}
