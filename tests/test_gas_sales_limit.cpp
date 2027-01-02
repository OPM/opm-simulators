// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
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

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/
/*!
 * \file
 * \brief Test that a group keeps its highest gas sales rate (GCONSALE) in every time step
 *
 * GAS_SALES_LIMIT.DATA is run to its end, in time steps of one day. The group can
 * sell at most 52000 sm3/day. On day 3 its gas limit in GCONPROD is raised, so that
 * the producer reaches its own limit, and on day 6 its gas injector is shut. The
 * expected production is the sales target, 50000 sm3/day, plus the injected gas.
 */
#include <config.h>

#define BOOST_TEST_MODULE GasSalesLimit
#include <boost/test/unit_test.hpp>

#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/models/blackoil/blackoilconvectivemixingmodule.hh>
#include <opm/models/blackoil/blackoillocalresidualtpfa.hh>
#include <opm/models/discretization/common/tpfalinearizer.hh>

#include <opm/simulators/flow/FlowMain.hpp>
#include <opm/simulators/flow/Main.hpp>
#include <opm/simulators/flow/python/PyMain.hpp>

#include <cstdlib>
#include <string>
#include <tuple>
#include <vector>

namespace Opm::Properties {

namespace TTag {
struct GasSalesLimitTypeTag { using InheritsFrom = std::tuple<FlowProblem>; };
}

template<class TypeTag>
struct Linearizer<TypeTag, TTag::GasSalesLimitTypeTag>
{ using type = TpfaLinearizer<TypeTag>; };

template<class TypeTag>
struct LocalResidual<TypeTag, TTag::GasSalesLimitTypeTag>
{ using type = BlackOilLocalResidualTPFA<TypeTag>; };

template<class TypeTag>
struct EnableDiffusion<TypeTag, TTag::GasSalesLimitTypeTag>
{ static constexpr bool value = false; };

template<class TypeTag>
struct AvoidElementContext<TypeTag, TTag::GasSalesLimitTypeTag>
{ static constexpr bool value = true; };

} // namespace Opm::Properties

BOOST_AUTO_TEST_CASE(SalesStayBelowTheHighestRate)
{
    using TypeTag = Opm::Properties::TTag::GasSalesLimitTypeTag;
    using IndexTraits = Opm::GetPropType<TypeTag, Opm::Properties::FluidSystem>::IndexTraitsType;

    Opm::PyMain<TypeTag> main("GAS_SALES_LIMIT.DATA");
    // The simulator keeps pointers to these strings
    const std::vector<std::string> arguments {
        "--enable-ecl-output=false", "--output-mode=none", "--output-dir=."
    };
    main.setArguments(arguments);
    int exit_code = EXIT_SUCCESS;
    const auto flow = main.initFlowBlackoil(exit_code);
    BOOST_REQUIRE(flow);
    BOOST_REQUIRE_EQUAL(flow->executeInitStep(), EXIT_SUCCESS);

    const auto& well_model = flow->getSimulatorPtr()->problem().wellModel();
    const auto gas_rate = [&well_model](const std::string& well)
    {
        const auto gas = well_model.phaseUsage().canonicalToActivePhaseIdx(IndexTraits::gasPhaseIdx);
        return well_model.wellState().well(well).surface_rates[gas] * Opm::unit::day;
    };

    constexpr double sales_target = 50000.0;
    constexpr double highest_sales = 52000.0;
    for (int day = 1; !flow->getSimTimer()->done(); ++day) {
        BOOST_REQUIRE(flow->executeStep());
        const double produced = -gas_rate("PROD");
        const double injected = day <= 6 ? gas_rate("GINJ") : 0.0;
        BOOST_TEST_CONTEXT("Day " << day << ", produced " << produced << ", injected " << injected) {
            BOOST_CHECK_LE(produced - injected, highest_sales);
            // The limit does not take more than needed from the production and the injection.
            BOOST_CHECK_CLOSE(injected, day <= 6 ? 30000.0 : 0.0, 0.1);
            BOOST_CHECK_CLOSE(produced, sales_target + injected, 0.1);
        }
    }
    flow->executeStepsCleanup();
}
