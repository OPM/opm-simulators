/*
  Copyright 2026 Equinor ASA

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

#ifndef OPM_SLAVE_INJECTION_TARGET_HPP
#define OPM_SLAVE_INJECTION_TARGET_HPP

#include <opm/input/eclipse/Schedule/ResCoup/GrupSlav.hpp>

#include <optional>

namespace Opm::GroupStateHelpers {

/// Where the injection target of a group for one phase comes from.
enum class InjectionTargetSource {
    Own,      ///< the group's own limit
    Master,   ///< the reservoir coupling master's target
    MinOfBoth ///< the smaller of the two
};

/// Which injection target applies to a group for one phase.
///
/// @param master_target_filter Set when the group is a reservoir coupling slave group with a
///   target from the master for the phase: the GRUPSLAV flag for that phase.
/// @param has_own_control The group has a limit of its own in its control mode: a GCONINJE
///   item for the mode, or, in SALE, a sales target (GCONSALE). Without one, the master's
///   target is used also under BOTH.
inline InjectionTargetSource injectionTargetSource(
    const std::optional<ReservoirCoupling::GrupSlav::FilterFlag> master_target_filter,
    const bool has_own_control)
{
    using FilterFlag = ReservoirCoupling::GrupSlav::FilterFlag;
    if (!master_target_filter.has_value()) {
        return InjectionTargetSource::Own;
    }
    switch (*master_target_filter) {
    case FilterFlag::MAST:
        return InjectionTargetSource::Master;
    case FilterFlag::BOTH:
        return has_own_control ? InjectionTargetSource::MinOfBoth
                               : InjectionTargetSource::Master;
    case FilterFlag::SLAV:
        break;
    }
    return InjectionTargetSource::Own;
}

} // namespace Opm::GroupStateHelpers

#endif // OPM_SLAVE_INJECTION_TARGET_HPP
