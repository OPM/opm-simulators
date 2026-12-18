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
 * \brief Tests of the p-h flash of pure water of the generic p-h model (Opm::SteamFlash), raw and tabulated: the initial
 *        state and the flash agree, the enthalpy of a source follows the saturation temperature, the update of a Newton
 *        iteration is cut at the phase boundary.
 */
#include "config.h"

#define BOOST_TEST_MODULE SteamFlash
#include <boost/mpl/list.hpp>
#include <boost/test/unit_test.hpp>

#include <opm/material/constraintsolvers/SteamPressureEnthalpyProvider.hpp>
#include <opm/material/constraintsolvers/TabulatedSteamPressureEnthalpyProvider.hpp>
#include <opm/material/constraintsolvers/WaterPHFlash.hpp>
#include <opm/material/densead/Evaluation.hpp>

#include <opm/models/ph/steamflash.hh>

#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>

using Scalar = double;
using Eval = Opm::DenseAd::Evaluation<Scalar, 2>;

using Flashes = boost::mpl::list<Opm::SteamFlash<Scalar, Opm::SteamPressureEnthalpyProvider<Scalar>>,
                                 Opm::SteamFlash<Scalar, Opm::TabulatedSteamPressureEnthalpyProvider<Scalar>>>;

static_assert(std::is_same_v<Opm::PhFlashSelector<Opm::PhFlashType::Steam, Scalar, 1>::type,
                             Opm::SteamFlash<Scalar, Opm::TabulatedSteamPressureEnthalpyProvider<Scalar>>>);

BOOST_AUTO_TEST_CASE_TEMPLATE(InitialStateIsSolvedBack, Flash, Flashes)
{
    const Scalar p = 30.0e5;
    typename Flash::template SwitchVector<Scalar> s{};
    int meaning = 0;

    // liquid at 220 C (SGAS = 0)
    Scalar h = 0.0;
    Flash::initialVariables(p, 493.15, {0.0}, h, s, meaning);
    const auto liquid = Flash::solve(Eval::createVariable(p, 0), Eval::createVariable(h, 1), typename Flash::template SwitchVector<Eval>{});
    BOOST_CHECK_SMALL(liquid.temperature().value() - 493.15, 1.0e-2);
    BOOST_CHECK_CLOSE(liquid.saturation(Flash::FluidSystem::gasPhaseIdx).value() + 1.0, 1.0, 1e-10);

    // two phases with a gas saturation of 0.3
    Flash::initialVariables(p, 0.0, {0.3}, h, s, meaning);
    const auto two = Flash::solve(Eval::createVariable(p, 0), Eval::createVariable(h, 1), typename Flash::template SwitchVector<Eval>{});
    BOOST_CHECK_CLOSE(two.saturation(Flash::FluidSystem::gasPhaseIdx).value(), 0.3, 1.0e-3);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(SourceEnthalpyFollowsTheSaturationTemperature, Flash, Flashes)
{
    const Scalar p = 30.0e5;
    const Scalar tSat = Opm::WaterPHFlash<Scalar>::saturationTemperature(p);
    const Scalar hLiquid = Opm::WaterPHFlash<Scalar>::saturatedLiquidEnthalpy(p);
    const Scalar hSteam = Opm::WaterPHFlash<Scalar>::saturatedVaporEnthalpy(p);

    const Scalar below = Flash::template componentEnthalpy<Scalar>(0, p, tSat - 50.0);
    const Scalar above = Flash::template componentEnthalpy<Scalar>(0, p, tSat + 50.0);
    BOOST_CHECK_LT(below, hLiquid);
    BOOST_CHECK_GT(above, hSteam);
    // continuous across the saturation temperature
    BOOST_CHECK_CLOSE(Flash::template componentEnthalpy<Scalar>(0, p, tSat - 1.0e-6), hLiquid, 1.0e-3);
    BOOST_CHECK_CLOSE(Flash::template componentEnthalpy<Scalar>(0, p, tSat + 1.0e-6), hSteam, 1.0e-3);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(SourceComponents, Flash, Flashes)
{
    BOOST_CHECK(Flash::componentSourceIndex("WATER") == std::optional<unsigned>{0});
    BOOST_CHECK(!Flash::componentSourceIndex("GAS"));
    BOOST_CHECK(!Flash::componentSourceIndex("OIL"));
}

BOOST_AUTO_TEST_CASE_TEMPLATE(UpdateIsCutAtThePhaseBoundary, Flash, Flashes)
{
    // liquid at 30 bar, an update that would go far into steam: the step ends just beyond the boiling point (in the two phase region)
    const Scalar p0 = 30.0e5;
    typename Flash::template SwitchVector<Scalar> s{};
    int meaning = 0;
    Scalar h0 = 0.0;
    Flash::initialVariables(p0, 493.15, {0.0}, h0, s, meaning);
    const Scalar hLiquid = Opm::WaterPHFlash<Scalar>::saturatedLiquidEnthalpy(p0);
    const Scalar hSteam = Opm::WaterPHFlash<Scalar>::saturatedVaporEnthalpy(p0);

    Scalar p = p0;
    Scalar h = hSteam + 0.5 * (hSteam - hLiquid);
    Flash::limitUpdate(p0, h0, s, meaning, p, h, s, meaning);
    BOOST_CHECK_GT(h, hLiquid);
    BOOST_CHECK_LT(h, hSteam);
}

BOOST_AUTO_TEST_CASE_TEMPLATE(InitialStateErrorsHaveNoSourceLocation, Flash, Flashes)
{
    const Scalar p = 30.0e5;
    const Scalar tSat = Opm::WaterPHFlash<Scalar>::saturationTemperature(p);
    typename Flash::template SwitchVector<Scalar> s{};
    int meaning = 0;
    Scalar h = 0.0;

    // the messages are those of the deck (the problem adds the keyword and the cell): no "[file:line]" prefix
    const auto message = [&](Scalar pp, Scalar T, Scalar sg) {
        try {
            Flash::initialVariables(pp, T, {sg}, h, s, meaning);
        }
        catch (const std::invalid_argument& e) {
            return std::string{e.what()};
        }
        return std::string{};
    };
    for (const auto& text : {message(p, tSat + 20.0, 0.0),     // liquid above the saturation temperature
                             message(p, tSat - 20.0, 1.0),     // steam below it
                             message(2.0e7, 450.0, 0.0)}) {    // above the range of the tables
        BOOST_CHECK(!text.empty());
        BOOST_CHECK(text.front() != '[');
    }
    BOOST_CHECK(message(p, tSat + 20.0, 1.0).empty());
    BOOST_CHECK(message(p, tSat - 20.0, 0.0).empty());
    BOOST_CHECK(message(p, 0.0, 0.3).empty());
}
