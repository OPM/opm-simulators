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

#include <config.h>

#define BOOST_TEST_MODULE SlaveInjectionTargetTests

#include <opm/simulators/wells/SlaveInjectionTarget.hpp>

#include <optional>

#include <opm/common/utility/platform_dependent/disable_warnings.h>
#include <boost/test/unit_test.hpp>
#include <opm/common/utility/platform_dependent/reenable_warnings.h>

using Opm::GroupStateHelpers::injectionTargetSource;
using Opm::GroupStateHelpers::InjectionTargetSource;
using FilterFlag = Opm::ReservoirCoupling::GrupSlav::FilterFlag;

// A group without a target from a master uses its own limit.
BOOST_AUTO_TEST_CASE(no_master_target_uses_own_limit)
{
    BOOST_CHECK(injectionTargetSource(std::nullopt, /*has_own_control=*/true)
                == InjectionTargetSource::Own);
}

// Under MAST the master's target applies, whatever the group's own limits, so the
// sales check of a GCONSALE group must not switch it to SALE.
BOOST_AUTO_TEST_CASE(mast_uses_master_target)
{
    for (const bool has_own_control : {false, true}) {
        BOOST_CHECK(injectionTargetSource(FilterFlag::MAST, has_own_control)
                    == InjectionTargetSource::Master);
    }
}

// Under BOTH the smaller target applies when the group has a limit of its own in its
// mode, such as the sales target in SALE; otherwise the master's.
BOOST_AUTO_TEST_CASE(both_uses_smaller_target_with_own_control)
{
    BOOST_CHECK(injectionTargetSource(FilterFlag::BOTH, /*has_own_control=*/true)
                == InjectionTargetSource::MinOfBoth);
    BOOST_CHECK(injectionTargetSource(FilterFlag::BOTH, /*has_own_control=*/false)
                == InjectionTargetSource::Master);
}

// Under SLAV the group's own limit applies.
BOOST_AUTO_TEST_CASE(slav_uses_own_limit)
{
    BOOST_CHECK(injectionTargetSource(FilterFlag::SLAV, /*has_own_control=*/true)
                == InjectionTargetSource::Own);
}
