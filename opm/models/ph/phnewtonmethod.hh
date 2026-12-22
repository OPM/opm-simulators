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
 * \brief Newton method of the generic pressure-enthalpy model: the update of the primary variables is limited by
 *        the flash (range, size, cut at phase boundaries and, for flashes with a switched variable, the switch of its
 *        meaning), see Opm::CubicFlash::limitUpdate.
 */
#ifndef OPM_PH_NEWTON_METHOD_HH
#define OPM_PH_NEWTON_METHOD_HH

#include <opm/common/OpmLog/OpmLog.hpp>

#include <opm/models/nonlinear/newtonmethod.hh>
#include <opm/models/ph/phflash.hh>

#include <fmt/format.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace Opm::Properties {

template <class TypeTag, class MyTypeTag>
struct DiscNewtonMethod;

} // namespace Opm::Properties

namespace Opm {

template <class TypeTag>
class PhNewtonMethod : public GetPropType<TypeTag, Properties::DiscNewtonMethod>
{
    using ParentType = GetPropType<TypeTag, Properties::DiscNewtonMethod>;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using EqVector = GetPropType<TypeTag, Properties::EqVector>;
    using Simulator = GetPropType<TypeTag, Properties::Simulator>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Indices = GetPropType<TypeTag, Properties::Indices>;
    using Flash = GetPropType<TypeTag, Properties::PhFlash>;

public:
    explicit PhNewtonMethod(Simulator& simulator) : ParentType(simulator) {}

    //! The state that the update of a cell landed on and the starting values of the flash found for it (the flash of the update
    //! limiter has solved it): the next evaluation of the cell at that state starts from it.
    struct Seed
    {
        bool valid = false;
        Scalar p = 0.0, h = 0.0;
        std::array<Scalar, Flash::numSwitchVariables> s{};
        typename Flash::Hint hint{};

        //! whether the seed belongs to the state (p, h, s)
        bool matches(Scalar pp, Scalar hh, const std::array<Scalar, Flash::numSwitchVariables>& ss) const
        {
            const auto close = [](Scalar a, Scalar b) { return std::abs(a - b) <= 1e-9 * (1.0 + std::abs(a) + std::abs(b)); };
            if (!(valid && close(p, pp) && close(h, hh))) {
                return false;
            }
            for (int k = 0; k < Flash::numSwitchVariables; ++k) {
                if (!close(s[k], ss[k])) {
                    return false;
                }
            }
            return true;
        }
    };

    //! the seed of a cell, or nullptr
    const Seed* seed(unsigned globalDofIdx) const
    { return globalDofIdx < seeds_.size() ? &seeds_[globalDofIdx] : nullptr; }

protected:
    friend ParentType;
    friend NewtonMethod<TypeTag>;

    void updatePrimaryVariables_(unsigned globalDofIdx,
                                 PrimaryVariables& nextValue,
                                 const PrimaryVariables& currentValue,
                                 const EqVector& update,
                                 const EqVector& /* currentResidual */)
    {
        const PrimaryVariables old = currentValue;
        nextValue = old;
        nextValue -= update;

        Scalar p = nextValue[Indices::pressure0Idx];
        Scalar h = nextValue[Indices::enthalpy0Idx];
        std::array<Scalar, Flash::numSwitchVariables> s0{}, s{};
        for (int k = 0; k < Flash::numSwitchVariables; ++k) {
            s0[k] = old[Indices::switchIdx + k];
            s[k] = nextValue[Indices::switchIdx + k];
        }
        int meaning = old.meaning();
        if constexpr (Flash::hasHint) {
            // the starting values of the flash: the intensive quantities of the last evaluation of the cell
            const typename Flash::Hint* hint = nullptr;
            const auto& cache = this->model().intensiveQuantityCache();
            if (!cache.empty() && globalDofIdx < cache[0].size()) {
                hint = &cache[0][globalDofIdx].hint();
            }
            typename Flash::Hint resultHint{};
            Flash::limitUpdate(old[Indices::pressure0Idx], old[Indices::enthalpy0Idx], s0, old.meaning(),
                               p, h, s, meaning, hint, &resultHint);
            // the loop over the cells is serial
            const std::size_t numDof = this->model().numGridDof();
            if (seeds_.size() != numDof) {
                seeds_.assign(numDof, Seed{});
            }
            seeds_[globalDofIdx] = Seed{resultHint.valid, p, h, s, resultHint};
            if (meaning != old.meaning()) {
                // the update changed the region of the cell (the number of phases): a candidate for oscillations of the iteration
                OpmLog::debug(fmt::format("Newton update of cell {}: region {} -> {} (p = {:.6g} Pa, h = {:.6g})",
                                          globalDofIdx, old.meaning(), meaning, p, h));
            }
        }
        else {
            Flash::limitUpdate(old[Indices::pressure0Idx], old[Indices::enthalpy0Idx], s0, old.meaning(), p, h, s, meaning);
        }
        for (int k = 0; k < Flash::numSwitchVariables; ++k) {
            nextValue[Indices::switchIdx + k] = s[k];
        }
        if constexpr (Flash::numSwitchVariables > 0) {
            nextValue.setMeaning(meaning);
        }
        nextValue[Indices::pressure0Idx] = p;
        nextValue[Indices::enthalpy0Idx] = h;
    }

private:
    std::vector<Seed> seeds_;
};

} // namespace Opm

#endif
