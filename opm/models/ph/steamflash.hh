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
 * \brief Flash of pure water (liquid and steam) for Opm::PhModel: the IAPWS-IF97 provider of opm-common, tabulated or raw.
 *        One component and no switched variable: the primary variables are (p, h).
 */
#ifndef OPM_PH_STEAM_FLASH_HH
#define OPM_PH_STEAM_FLASH_HH


#include <opm/input/eclipse/EclipseState/EclipseState.hpp>

#include <opm/material/constraintsolvers/SteamPressureEnthalpyProvider.hpp>
#include <opm/material/constraintsolvers/TabulatedSteamPressureEnthalpyProvider.hpp>
#include <opm/material/constraintsolvers/WaterPHFlash.hpp>
#include <opm/material/fluidsystems/SteamFluidSystem.hpp>

#include <opm/models/common/enthalpynewtonlimits.hh>
#include <opm/models/ph/phflash.hh>

#include <array>
#include <optional>
#include <stdexcept>
#include <string>

namespace Opm {

/*!
 * \brief The flash class of pure water for Opm::PhModel (see phflash.hh for the contract).
 *
 * The phases are liquid water (in the water slot of the fluid system) and steam (in the gas slot); the primary pressure is
 * the pressure of the liquid. The component equation is in mass (kg), so are the phase properties.
 *
 * \tparam Scalar     floating point type
 * \tparam ProviderT  the provider of the p-h flash of water (opm-common): the raw or the tabulated IAPWS-IF97 provider
 */
template <class Scalar, class ProviderT>
struct SteamFlash
{
    using Provider = ProviderT;
    using FluidSystem = SteamFluidSystem<Scalar>;

    static constexpr int numComponents = 1;
    static constexpr int numSwitchVariables = 0;
    template <class T> using SwitchVector = std::array<T, numSwitchVariables>;
    static constexpr int numInitialValues = 1;
    static constexpr bool oilPhaseEnabled = false;

    //! the phase whose pressure is the primary pressure (the capillary pressures are relative to it)
    static constexpr unsigned referencePhaseIdx = FluidSystem::waterPhaseIdx;

    //! no starting values from the previous solution
    static constexpr bool hasHint = false;
    using Hint = PhNoHint;

    //! The component equation is in mass (kg, density in kg/m3): the molar mass is not used
    static constexpr bool molarBasis = false;
    static Scalar componentWeight(unsigned /*compIdx*/) { return 1.0; }

    //! default of the tolerance of the Newton method (the residuals are in kg/m3/s)
    static constexpr Scalar newtonTolerance = 1e-7;

    //! the initial gas saturation SGAS is optional (default: liquid)
    static constexpr const char* saturationKeyword = "SGAS";
    static constexpr bool saturationRequired = false;
    static constexpr const char* initialKeyword(int) { return "SGAS"; }
    static constexpr int initialKeywordIndex(int) { return 0; }

    static Scalar minPressure() { return Provider::minPressure(); }
    static Scalar maxPressure() { return Provider::maxPressure(); }
    static Scalar minEnthalpy(Scalar p) { return Provider::minEnthalpy(p); }
    static Scalar maxEnthalpy(Scalar p) { return Provider::maxEnthalpy(p); }
    static Scalar maxEnthalpyStep(Scalar p) { return Provider::maxEnthalpyStep(p); }

    /*!
     * \brief The state of the water at (p, h), with the derivatives of the arguments
     * \param p        pressure of the liquid [Pa]
     * \param h        specific enthalpy [J/kg]
     * \return the state of the provider: temperature, saturations and phase properties
     */
    template <class Evaluation>
    static auto solve(const Evaluation& p, const Evaluation& h, const SwitchVector<Evaluation>&, int /*meaning*/ = 0)
    { return Provider::template solve<Evaluation>(p, h); }

    /*!
     * \brief Limits the Newton update (p0, h0) -> (p, h): inside the range of the tables, in size, and cut at the phase boundaries
     * \param p0       pressure before the update [Pa]
     * \param h0       specific enthalpy before the update [J/kg]
     * \param p        pressure after the update, limited on return [Pa]
     * \param h        specific enthalpy after the update, limited on return [J/kg]
     */
    static void limitUpdate(Scalar p0, Scalar h0, const SwitchVector<Scalar>&, int /*meaning0*/,
                            Scalar& p, Scalar& h, SwitchVector<Scalar>&, int& /*meaning*/)
    { limitPressureEnthalpyStep(p0, h0, p, h, Provider{}); }

    /*!
     * \brief The primary variables of the initial state of the deck
     * \param p        PRESSURE: pressure of the liquid [Pa]
     * \param T        TEMPI: temperature [K]
     * \param init     SGAS: the gas saturation (it is used when the water is at saturation: 0 < SGAS < 1 gives a two-phase state)
     * \param h        the specific enthalpy [J/kg] on return
     * \param meaning  not used (0 on return)
     * \throws std::invalid_argument if the pressure is outside the range of the tables, or if the temperature does not fit the
     *         phase given by SGAS (the problem adds the keyword and the cell to the message)
     */
    static void initialVariables(Scalar p, Scalar T, const std::array<Scalar, numInitialValues>& init, Scalar& h,
                                 SwitchVector<Scalar>&, int& meaning)
    {
        // the checks are made here, with a message for the deck: the provider checks too, but its exceptions
        // carry the source location of the throw
        if (!(p >= minPressure() && p <= maxPressure())) {
            throw std::invalid_argument("PRESSURE " + std::to_string(p) + " Pa is outside the range of the steam tables [" +
                                        std::to_string(minPressure()) + ", " + std::to_string(maxPressure()) + "] Pa");
        }
        const Scalar sg = init[0];
        if (sg <= 0.0 || sg >= 1.0) {
            // a single phase: its temperature must be on the right side of the saturation temperature (in the two-phase
            // state the temperature is the saturation temperature and TEMPI is not used)
            const Scalar tSat = WaterPHFlash<Scalar>::saturationTemperature(p);
            if (sg >= 1.0 && T < tSat) {
                throw std::invalid_argument("SGAS=1 but TEMPI " + std::to_string(T) + " K is below the saturation temperature " +
                                            std::to_string(tSat) + " K");
            }
            if (sg <= 0.0 && T > tSat) {
                throw std::invalid_argument("SGAS=0 but TEMPI " + std::to_string(T) + " K is above the saturation temperature " +
                                            std::to_string(tSat) + " K: give SGAS=1 for steam");
            }
        }
        h = Provider::initialEnthalpy(p, T, sg);
        meaning = 0;
    }

    /*!
     * \brief The enthalpy of the water of a source at pressure p and temperature T: liquid below the saturation temperature,
     *        steam above it
     * \param compIdx  the component (0)
     * \param p        pressure [Pa]
     * \param T        temperature of the injected water [K]
     * \return specific enthalpy [J/kg]
     */
    template <class Evaluation>
    static Evaluation componentEnthalpy(unsigned /*compIdx*/, const Evaluation& p, const Evaluation& T)
    {
        const bool steam = getValue(T) > getValue(WaterPHFlash<Scalar>::saturationTemperature(p));
        return Provider::injectionEnthalpy(steam ? FluidSystem::gasPhaseIdx : FluidSystem::waterPhaseIdx, p, T);
    }

    //! the component of the SOURCE item with this (upper case) name: only WATER
    static std::optional<unsigned> componentSourceIndex(const std::string& name)
    { return name == "WATER" ? std::optional<unsigned>{0} : std::nullopt; }

    //! the names accepted by SOURCE, for the error message
    static std::string componentSourceNames() { return "WATER"; }

    /*!
     * \brief Checks that the deck is one of pure water: ENTHALPY, the phases water and gas, no components
     * \param eclState the state of the deck
     */
    static void checkDeck(const EclipseState& eclState)
    {
        const auto& runspec = eclState.runspec();
        if (!eclState.getSimulationConfig().enthalpyIsPrimaryVariable() || runspec.compositional()) {
            throw std::runtime_error("flow_ph_steam requires the ENTHALPY keyword and no COMPS in the RUNSPEC section.");
        }
        if (!runspec.phases().active(Phase::WATER) || !runspec.phases().active(Phase::GAS)) {
            throw std::runtime_error("flow_ph_steam needs the phases WATER and GAS (liquid water and steam).");
        }
        if (runspec.phases().active(Phase::OIL)) {
            throw std::runtime_error("flow_ph_steam has water and steam only (no OIL phase).");
        }
    }
};

//! pure water, tabulated IAPWS-IF97 (the default: 60 times faster than the raw flash)
template <class Scalar, int N>
struct PhFlashSelector<PhFlashType::Steam, Scalar, N>
{ using type = SteamFlash<Scalar, TabulatedSteamPressureEnthalpyProvider<Scalar>>; };

//! pure water, raw IAPWS-IF97 (the reference of the tables)
template <class Scalar, int N>
struct PhFlashSelector<PhFlashType::SteamRaw, Scalar, N>
{ using type = SteamFlash<Scalar, SteamPressureEnthalpyProvider<Scalar>>; };

} // namespace Opm

#endif
