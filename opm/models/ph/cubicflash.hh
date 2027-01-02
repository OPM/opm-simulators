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
 * \brief Flash of a mixture of N >= 2 components in an oil and a gas phase for Opm::PhModel: the isenthalpic
 *        flash of a cubic equation of state (Opm::PHFlashDerivatives of opm-common). Molar basis: the primary variables are
 *        the pressure p of the oil phase, the molar enthalpy h [J/mol] of the mixture and the overall mole fractions z_1 ... z_{N-1}
 *        of the first N - 1 components (the last one is the rest); the component equations are in moles. There is no switching: the flash handles the appearance and
 *        the disappearance of a phase, and the number of phases is the region id.
 *
 * The temperature, the phase split and the compositions follow from (p, h, z); the saturations from the molar volumes of the
 * phases (the pore volume is filled by the two phases). Phase density, enthalpy and viscosity of the State are per mass (the
 * molar quantities divided by the molar mass of the phase), basisDensity and basisFraction are molar.
 *
 * The number of components is that of the fluid system (property PhNumComponents of the binary). The enthalpy needs the ideal-gas heat capacity of every component. The
 * polynomials come from the keywords SPECHG and SPECHH (cp = A + B (T - Tref) per unit mass, Tref from STCOND) or, without them, from the component classes of opm-common by the name of the component (C1 or METHANE, C10 or DECANE, CO2,
 * N2, H2, H2O), see initialize(); a table can also be set (setHeatCapacities()). The equation of state is that of the deck.
 *
 * Sources: SOURCE gives the source of each component by its name in CNAMES.
 */
#ifndef OPM_PH_CUBIC_FLASH_HH
#define OPM_PH_CUBIC_FLASH_HH

#include <opm/common/Exceptions.hpp>
#include <opm/common/OpmLog/OpmLog.hpp>

#include <opm/input/eclipse/EclipseState/EclipseState.hpp>

#include <opm/material/components/C1.hpp>
#include <opm/material/components/C10.hpp>
#include <opm/material/components/ComponentCp.hpp>
#include <opm/material/components/H2.hpp>
#include <opm/material/components/H2O.hpp>
#include <opm/material/components/N2.hpp>
#include <opm/material/components/SimpleCO2.hpp>
#include <opm/material/constraintsolvers/MixtureEnthalpy.hpp>
#include <opm/material/constraintsolvers/PHFlash.hpp>
#include <opm/material/constraintsolvers/PHFlashDerivatives.hpp>
#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>
#include <opm/material/fluidsystems/GenericOilGasWaterFluidSystem.hpp>

#include <opm/models/ph/phflash.hh>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace Opm {

template <class Scalar, class FluidSystemT>
struct CubicFlash
{
    using FluidSystem = FluidSystemT;
    //! the components of the fluid system (hydrocarbons, CO2, N2, H2, ...)
    static constexpr int numHydrocarbons = FluidSystemT::numComponents;
    static constexpr int numPhases = FluidSystemT::numPhases;
    using Config = PHFlashConfig<Scalar, FluidSystemT::numComponents>;
    using Hydrocarbons = PHFlashDerivatives<Scalar, FluidSystemT>;
    static_assert(!FluidSystemT::waterEnabled, "the cubic flash has oil and gas only");

    static constexpr int numComponents = numHydrocarbons;
    static_assert(numHydrocarbons >= 2, "The cubic flash needs at least two hydrocarbons");
    //! the switched variables are the overall mole fractions of the first N - 1 components (the last one follows from the sum)
    static constexpr int numSwitchVariables = numComponents - 1;
    template <class T> using SwitchVector = std::array<T, numSwitchVariables>;
    //! the mole fractions of all the components
    using Fractions = std::array<Scalar, numComponents>;
    //! the initial state is given by the overall mole fractions (ZMF); a flash with more initial values (the water saturation) gives each its keyword
    static constexpr int numInitialValues = numHydrocarbons;
    //! the keyword of the initial value k, and the index of the value in the keyword (ZMF of component k of cell i is at k * numCells + i)
    static constexpr const char* initialKeyword(int) { return "ZMF"; }
    static constexpr int initialKeywordIndex(int k) { return k; }
    static constexpr bool oilPhaseEnabled = true;     // oil and gas
    static constexpr unsigned referencePhaseIdx = FluidSystem::oilPhaseIdx;
    static constexpr bool molarBasis = true;
    static Scalar componentWeight(const unsigned compIdx)
    { return FluidSystem::molarMass(compIdx); }
    static constexpr Scalar newtonTolerance = 1e-7;
    //! the lowest mole fraction of a component in a cell: the PT flash cannot take a pure component (all equilibrium ratios
    //! are one), so the Newton update and the initial state keep every component at or above it
    static constexpr Scalar compositionFloor = 1.0e-8;

    //! the initial state is given by PRESSURE, TEMPI and ZMF (the "saturation" of the problem: ZMF of component k of cell i is at k * numCells + i)
    static constexpr const char* saturationKeyword = "ZMF";
    static constexpr bool saturationRequired = true;

    // meaning of the third variable: not used
    static constexpr int bothPhases = 0;

    // ---------------------------------------------------------------- settings

    struct Settings
    {
        //! the reservoir EOS region of the fluid system whose equation of state and component data the flash uses (the model has one region)
        unsigned eosRegionIdx = 0;
        CpTable<Scalar, numHydrocarbons> cpTable{};
        EnthalpyModel model = EnthalpyModel::eos_departure;
        //! successive substitution alone does not converge within its iteration limit near the mixture critical locus
        PTFlashMethod method = PTFlashMethod::SsiNewton;
        Scalar ptTolerance = 1e-8;
        Scalar minPressure = 1.0e4;
        Scalar maxPressure = 1.0e9;
        Scalar tempMin = 200.0;
        Scalar tempMax = 700.0;
        //! the Newton update changes the temperature by about this much at most [K]
        Scalar maxTemperatureStep = 40.0;
    };

    //! the settings of the process (like the components of the fluid system, which are static too). They are written once, by
    //! initialize() and the setters before the simulation starts, and only read afterwards (also by the threads of the assembly).
    static Settings& settings()
    {
        static Settings s;
        return s;
    }

    static void setHeatCapacities(const CpTable<Scalar, numHydrocarbons>& table) { settings().cpTable = table; }

    //! the ideal-gas heat capacity polynomial of the component classes of opm-common by name (without case)
    static std::optional<ComponentCp<Scalar>> heatCapacityOf(std::string name)
    {
        for (auto& c : name) {
            c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        }
        if (name == "C1" || name == "METHANE") { return C1<Scalar>::idealGasHeatCapacityPolynomial(); }
        if (name == "C10" || name == "NC10" || name == "DECANE") { return C10<Scalar>::idealGasHeatCapacityPolynomial(); }
        if (name == "CO2") { return SimpleCO2<Scalar>::idealGasHeatCapacityPolynomial(); }
        if (name == "N2") { return N2<Scalar>::idealGasHeatCapacityPolynomial(); }
        if (name == "H2") { return H2<Scalar>::idealGasHeatCapacityPolynomial(); }
        if (name == "H2O") { return H2O<Scalar>::idealGasHeatCapacityPolynomial(); }
        return std::nullopt;
    }

    /*!
     * \brief The equation of state of the deck and the heat capacities of the components by their names (after the fluid
     *        system has been initialised from the deck).
     */
    static void initialize(const EclipseState& eclState)
    {
        auto& s = settings();
        // the equation of state and the component data come from the deck through the fluid system (EOS region 1)
        s.eosRegionIdx = 0;
        if (eclState.runspec().tabdims().getNumEosRes() > 1) {
            OpmLog::warning("The pressure-enthalpy model has one EOS region: the equation of state and the heat capacities of the "
                            "first region are used in all cells");
        }
        const auto& config = eclState.compositionalConfig();
        const auto& specificHeatGasA = config.specificHeatGasA(0);
        const auto& specificHeatGasB = config.specificHeatGasB(0);

        // with SPECHA and HEATVAP (and no SPECHG) the heat capacity of the gas is the oil heat capacity plus the latent heat, which this
        // model does not have: the heat capacity of the deck would be ignored, so it is an error, not a warning
        if (specificHeatGasA.empty() && (!config.specificHeatOilA(0).empty() || !config.heatOfVaporization(0).empty())) {
            const bool oil = !config.specificHeatOilA(0).empty();
            throw std::runtime_error(std::string{oil ? "SPECHA" : "HEATVAP"} + " is given without SPECHG: the pressure-enthalpy model takes the "
                                "ideal-gas heat capacity of the components from SPECHG (and SPECHH) and does not use SPECHA and HEATVAP");
        }

        // SPECHA, SPECHB, HEATVAP, HEATVAPE and HEATVAPS are not used (the enthalpy of the liquid and
        // the latent heat follow from the equation of state): the list of unsupported keywords of
        // Flow reports them

        // the ideal-gas heat capacity cp = A + B (T - Tref) of the keywords SPECHG (A) and SPECHH (B, zero if it is absent), per unit
        // mass, with Tref the standard temperature of STCOND: per mole with the molar mass of the component
        if (!specificHeatGasA.empty()) {
            const Scalar Tref = config.standardTemperature();
            for (int compIdx = 0; compIdx < numHydrocarbons; ++compIdx) {
                const Scalar molarMass = FluidSystem::molarMass(compIdx);   // [kg/mol]
                const Scalar A = specificHeatGasA[compIdx] * molarMass;
                const Scalar B = specificHeatGasB.empty() ? Scalar(0) : specificHeatGasB[compIdx] * molarMass;
                const auto cp = ComponentCp<Scalar>::fromSpecificHeat(A, B, Tref, s.tempMin, s.tempMax);
                // a heat capacity that is not positive in the range is a deck error (the temperature iteration needs dH/dT > 0)
                for (Scalar T = s.tempMin; T <= s.tempMax; T += 10.0) {
                    if (!(cp.heatCapacity(T) > 0.0)) {
                        throw std::runtime_error("The heat capacity of the component " +
                                            std::string{FluidSystem::componentName(compIdx)} + " is not positive at " +
                                            std::to_string(T) + " K");
                    }
                }
                s.cpTable[compIdx] = cp;
            }
            return;
        }
        if (!specificHeatGasB.empty()) {
            throw std::runtime_error("SPECHH is given without SPECHG: the heat capacity of the gas is A + B (T - Tref), with A from SPECHG");
        }

        // without the keywords: the polynomials of the component classes of opm-common, by the name of the component
        for (int compIdx = 0; compIdx < numHydrocarbons; ++compIdx) {
            const std::string name{FluidSystem::componentName(compIdx)};
            const auto cp = heatCapacityOf(name);
            if (!cp) {
                throw std::runtime_error("The heat capacity of the component " + name + " is not known: give it with the keywords SPECHG "
                                    "and SPECHH or use one of C1, C10, CO2, N2, H2 and H2O, which have the ideal-gas heat "
                                    "capacities of the code");
            }
            s.cpTable[compIdx] = *cp;
        }
    }

    // ---------------------------------------------------------------- state

    //! the mole fractions of all the components from the switched variables: the first N - 1 and the rest
    template <class T>
    static std::array<T, numComponents> moleFractions_(const SwitchVector<T>& s)
    {
        std::array<T, numComponents> z{};
        T sum = 0.0;
        for (int k = 0; k < numSwitchVariables; ++k) {
            z[k] = s[k];
            sum += s[k];
        }
        z[numComponents - 1] = 1.0 - sum;
        // a pure component (or an absent one) is kept at the floor of the Newton update: the PT flash cannot take exact zeros
        bool floored = false;
        for (auto& zk : z) {
            if (zk < compositionFloor) {
                zk = T(compositionFloor);
                floored = true;
            }
        }
        if (floored) {
            T total = 0.0;
            for (const auto& zk : z) {
                total += zk;
            }
            for (auto& zk : z) {
                zk /= total;
            }
        }
        return z;
    }

    //! What the next solution of the same cell starts from: the temperature and the split of the previous one
    struct Hint
    {
        bool valid = false;
        Scalar temperature = 0.0;
        bool hasSplit = false;                       //!< K and L are those of a two-phase state
        std::array<Scalar, numHydrocarbons> K{};
        Scalar L = -1.0;
    };
    static constexpr bool hasHint = true;

    template <class Evaluation>
    class State
    {
    public:
        const Evaluation& saturation(unsigned phaseIdx) const { return saturation_[phaseIdx]; }
        const Evaluation& density(unsigned phaseIdx) const { return density_[phaseIdx]; }          //!< [kg/m3]
        const Evaluation& enthalpy(unsigned phaseIdx) const { return enthalpy_[phaseIdx]; }        //!< [J/kg]
        const Evaluation& viscosity(unsigned phaseIdx) const { return viscosity_[phaseIdx]; }
        const Evaluation& massFraction(unsigned phaseIdx, unsigned compIdx) const { return massFraction_[phaseIdx][compIdx]; }
        const Evaluation& basisDensity(unsigned phaseIdx) const { return basisDensity_[phaseIdx]; }  //!< [mol/m3]
        const Evaluation& basisFraction(unsigned phaseIdx, unsigned compIdx) const { return moleFraction_[phaseIdx][compIdx]; }
        const Evaluation& temperature() const { return temperature_; }
        //! 0: liquid only, 1: two phases, 2: gas only
        int regionId() const { return regionId_; }
        //! the start of the next solution of the cell
        const Hint& hint() const { return hint_; }

        std::array<Evaluation, numPhases> saturation_, density_, enthalpy_, viscosity_, basisDensity_;
        std::array<std::array<Evaluation, numComponents>, numPhases> massFraction_, moleFraction_;
        Evaluation temperature_;
        int regionId_{1};
        Hint hint_;
    };

    static Config phConfig_()
    {
        const auto& s = settings();
        Config cfg;
        cfg.cpTable = s.cpTable;
        cfg.model = s.model;
        cfg.tempMin = s.tempMin;
        cfg.tempMax = s.tempMax;
        return cfg;
    }

    //! sets the K values and L of the state from the hint of the previous solution of the cell and gives its temperature; true if
    //! the hint has a split to start from
    template <class FluidState>
    static bool seed_(FluidState& fs, const Hint* hint, Scalar& temperatureGuess)
    {
        using Evaluation = typename FluidState::ValueType;
        if (!(hint && hint->valid)) {
            return false;
        }
        temperatureGuess = hint->temperature;
        if (!hint->hasSplit) {
            return false;
        }
        for (int compIdx = 0; compIdx < numHydrocarbons; ++compIdx) {
            fs.setKvalue(compIdx, Evaluation(hint->K[compIdx]));
        }
        fs.setLvalue(Evaluation(hint->L));
        return true;
    }

    //! the solution of a solve without derivatives: the temperature and the split
    struct ValueSolution
    {
        Scalar temperature = 0.0;
        Scalar L = -1.0;                 //!< liquid fraction (1: liquid, 0: gas)
        bool hasSplit = false;
        std::array<Scalar, numHydrocarbons> K{};
    };

    //! the temperature and the split of (p, h, z) without derivatives. The state fs has the pressure, the mole fractions z and the seeds.
    template <class FluidState>
    static std::optional<ValueSolution> solveValues_(const FluidState& fs, const Scalar h, const bool useSeed, const Scalar temperatureGuess)
    {
        const auto& set = settings();
        const auto sol = Hydrocarbons::solveValues(fs, h, phConfig_(), set.method, set.ptTolerance, useSeed, temperatureGuess);
        if (!sol) {
            return std::nullopt;
        }
        ValueSolution v;
        v.temperature = sol->temperature;
        v.L = sol->L;
        v.hasSplit = sol->hasSplit;
        v.K = sol->K;
        return v;
    }

    //! the number of phase regions: 0 liquid, 1 two phases, 2 gas
    static constexpr int numRegions = 3;
    static int regionOf_(const Scalar L)
    { return L >= 1.0 ? 0 : (L <= 0.0 ? 2 : 1); }

    //! The region of the state at (p, h, z) and the hint for its next solution: what solve() gives for them, without the state and
    //! without derivatives (cheaper: for the update limiter). Nothing where there is no solution.
    struct Probe
    {
        int region = 1;
        Hint hint;
    };

    static std::optional<Probe> probe(Scalar p, Scalar h, const Fractions& z, const Hint* hint = nullptr)
    {
        using Eval1 = DenseAd::Evaluation<Scalar, 1>;
        CompositionalFluidState<Eval1, FluidSystem> fs;
        fs.setEosRegionIndex(settings().eosRegionIdx);
        fs.setPressure(FluidSystem::oilPhaseIdx, Eval1(p));
        fs.setPressure(FluidSystem::gasPhaseIdx, Eval1(p));
        for (int c = 0; c < numHydrocarbons; ++c) {
            fs.setMoleFraction(c, Eval1(z[c]));
        }
        fs.setTemperature(Eval1(300.0));
        Scalar temperatureGuess = -1.0;
        const bool useSeed = seed_(fs, hint, temperatureGuess);
        const auto sol = solveValues_(fs, h, useSeed, temperatureGuess);
        if (!sol) {
            return std::nullopt;
        }
        Probe result;
        result.region = regionOf_(sol->L);
        result.hint.valid = true;
        result.hint.temperature = sol->temperature;
        result.hint.hasSplit = sol->hasSplit;
        result.hint.K = sol->K;
        result.hint.L = sol->L;
        return result;
    }

    /*!
     * \brief The p-h flash of (p, h, z) with derivatives wrt the variables of the arguments. Throws Opm::NumericalProblem
     *        if there is no solution.
     */
    template <class Evaluation>
    static State<Evaluation> solve(const Evaluation& p, const Evaluation& h, const SwitchVector<Evaluation>& s, int /*meaning*/ = 0,
                                   const Hint* hint = nullptr)
    {
        const auto& set = settings();
        using FluidState = CompositionalFluidState<Evaluation, FluidSystem>;
        FluidState fs;
        fs.setEosRegionIndex(settings().eosRegionIdx);
        fs.setPressure(FluidSystem::oilPhaseIdx, p);
        fs.setPressure(FluidSystem::gasPhaseIdx, p);
        const auto z = moleFractions_<Evaluation>(s);
        for (int c = 0; c < numHydrocarbons; ++c) {
            fs.setMoleFraction(c, z[c]);
        }
        fs.setTemperature(Evaluation(300.0));

        // start from the previous solution of the cell, if there is one
        Scalar temperatureGuess = -1.0;
        const bool useSeed = seed_(fs, hint, temperatureGuess);

        const Config cfg = phConfig_();
        const bool solved = Hydrocarbons::solve(fs, h, cfg, set.method, set.ptTolerance, useSeed, temperatureGuess);
        if (!solved) {
            throw NumericalProblem("The p-h flash of the cubic EOS has no solution (p = " + std::to_string(getValue(p)) +
                                   " Pa, h = " + std::to_string(getValue(h)) + " J/mol, z = " + fractionsToString_(z) + ")");
        }

        constexpr unsigned oil = FluidSystem::oilPhaseIdx;
        constexpr unsigned gas = FluidSystem::gasPhaseIdx;

        typename FluidSystem::template ParameterCache<Evaluation> paramCache(set.eosRegionIdx);
        paramCache.updatePhase(fs, oil);
        paramCache.updatePhase(fs, gas);

        State<Evaluation> st;
        st.temperature_ = fs.temperature(oil);
        const Evaluation L = fs.L();
        const Scalar Lv = getValue(L);
        st.regionId_ = regionOf_(Lv);
        st.hint_.valid = true;
        st.hint_.temperature = getValue(st.temperature_);
        st.hint_.hasSplit = Lv > 0.0 && Lv < 1.0;
        if (st.hint_.hasSplit) {
            st.hint_.L = Lv;
            for (int compIdx = 0; compIdx < numHydrocarbons; ++compIdx) {
                // (K() of a flashed state is the seed of the flash: the ratios are those of the converged compositions;
                // a component that is absent from both phases has no K, and a split without it is no seed)
                const Scalar x = getValue(fs.moleFraction(oil, compIdx));
                const Scalar y = getValue(fs.moleFraction(gas, compIdx));
                if (!(x > 0.0 && y > 0.0)) {
                    st.hint_.hasSplit = false;
                    break;
                }
                st.hint_.K[compIdx] = y / x;
            }
        }

        // the saturations: the pore volume is filled by the two phases
        const Evaluation vL = paramCache.correctedMolarVolume(oil);
        const Evaluation vV = paramCache.correctedMolarVolume(gas);
        const Evaluation Lc = max(min(L, Evaluation(1.0)), Evaluation(0.0));
        const Evaluation volumeOil = Lc * vL;
        const Evaluation volumeGas = (1.0 - Lc) * vV;
        const Evaluation total = volumeOil + volumeGas;
        st.saturation_[oil] = volumeOil / total;
        st.saturation_[gas] = volumeGas / total;

        for (const unsigned phaseIdx : {oil, gas}) {
            Evaluation molarMass = 0.0;
            for (int compIdx = 0; compIdx < numHydrocarbons; ++compIdx) {
                molarMass += fs.moleFraction(phaseIdx, compIdx) * FluidSystem::molarMass(compIdx);
            }
            for (int compIdx = 0; compIdx < numComponents; ++compIdx) {
                st.moleFraction_[phaseIdx][compIdx] = fs.moleFraction(phaseIdx, compIdx);
                st.massFraction_[phaseIdx][compIdx] = st.moleFraction_[phaseIdx][compIdx] * FluidSystem::molarMass(compIdx) / molarMass;
            }
            const Evaluation rho = FluidSystem::density(fs, paramCache, phaseIdx);
            st.density_[phaseIdx] = rho;
            st.basisDensity_[phaseIdx] = rho / molarMass;
            st.viscosity_[phaseIdx] = FluidSystem::viscosity(fs, paramCache, phaseIdx);
            st.enthalpy_[phaseIdx] = Hydrocarbons::phaseEnthalpy(fs, phaseIdx, cfg) / molarMass;
        }
        return st;
    }

    template <class T>
    static std::string fractionsToString_(const std::array<T, numComponents>& z)
    {
        std::string text = "(";
        for (int c = 0; c < numComponents; ++c) {
            text += (c ? ", " : "") + std::to_string(getValue(z[c]));
        }
        return text + ")";
    }

    // ---------------------------------------------------------------- ranges, limits

    static Scalar minPressure() { return settings().minPressure; }
    static Scalar maxPressure() { return settings().maxPressure; }
    static Scalar minEnthalpy(Scalar) { return -std::numeric_limits<Scalar>::max(); }
    static Scalar maxEnthalpy(Scalar) { return std::numeric_limits<Scalar>::max(); }

    //! largest change of the molar enthalpy in a Newton step: a temperature step times the largest heat capacity [J/mol]
    static Scalar maxEnthalpyStep(Scalar)
    {
        const auto& s = settings();
        Scalar cpMax = 0.0;
        for (const auto& cp : s.cpTable) {
            cpMax = std::max(cpMax, cp.heatCapacity(Scalar(0.5 * (cp.minTemperature + cp.maxTemperature))));
        }
        return s.maxTemperatureStep * cpMax;
    }

    /*!
     * \brief Limits the Newton update (p0, h0, s0) -> (p, h, s): the size and the range of the update, a state that exists, and a
     *        cut at the phase boundaries (a step that changes the number of phases lands just beyond the boundary).
     *
     * The region (0 liquid, 1 two-phase, 2 gas) of the state is kept in `meaning`, which the flash does not otherwise use: the
     * region of the old state is then known without a flash, and the one flash of the new state serves as the test that the
     * state exists and as its region. meaning0 outside 0..2 means that the region of the old state is not known.
     */
    static void limitUpdate(Scalar p0, Scalar h0, const SwitchVector<Scalar>& s0, int meaning0,
                            Scalar& p, Scalar& h, SwitchVector<Scalar>& s, int& meaning, const Hint* hint = nullptr,
                            Hint* resultHint = nullptr)
    {
        constexpr Scalar maxRelPressureChange = 0.2;
        constexpr Scalar margin = 1.0e-3;
        p = std::clamp(p, p0 * (1.0 - maxRelPressureChange), p0 * (1.0 + maxRelPressureChange));
        p = std::clamp(p, minPressure() * (1.0 + margin), maxPressure() * (1.0 - margin));

        const Scalar maxStep = maxEnthalpyStep(p);
        h = std::clamp(h, h0 - maxStep, h0 + maxStep);

        // the mole fractions change by 0.2 at most each and stay positive, also that of the last component
        constexpr Scalar maxCompositionChange = 0.2;
        constexpr Scalar zFloor = compositionFloor;
        Scalar sum = 0.0;
        for (int k = 0; k < numSwitchVariables; ++k) {
            s[k] = std::clamp(s[k], std::max(zFloor, s0[k] - maxCompositionChange), std::min(1.0 - zFloor, s0[k] + maxCompositionChange));
            sum += s[k];
        }
        if (sum > 1.0 - zFloor) {
            for (int k = 0; k < numSwitchVariables; ++k) {
                s[k] *= (1.0 - zFloor) / sum;
            }
        }

        // the state at the fraction a of the step
        const auto switchAt = [&](Scalar a) {
            SwitchVector<Scalar> sa{};
            for (int k = 0; k < numSwitchVariables; ++k) {
                sa[k] = s0[k] + a * (s[k] - s0[k]);
            }
            return sa;
        };
        // the region of the state at the fraction a of the step (-1 if it does not exist) and its hint
        const auto stateAt = [&](Scalar a, Hint* out) {
            const auto probed = probe(p0 + a * (p - p0), h0 + a * (h - h0), moleFractions_<Scalar>(switchAt(a)), hint);
            if (!probed) {
                return -1;
            }
            if (out) {
                *out = probed->hint;
            }
            return probed->region;
        };
        const auto regionAt = [&](Scalar a) { return stateAt(a, nullptr); };

        // the region of the new state, which has to exist: otherwise take a part of the step
        Hint finalHint;
        Scalar scale = 1.0;
        int region = stateAt(scale, &finalHint);
        for (int i = 0; i < 12 && region < 0; ++i) {
            scale *= 0.5;
            region = stateAt(scale, &finalHint);
        }
        if (scale < 1.0) {
            p = p0 + scale * (p - p0);
            h = h0 + scale * (h - h0);
            s = switchAt(scale);
        }

        // a step that changes the number of phases is cut to land just beyond the boundary
        const int region0 = (meaning0 >= 0 && meaning0 < numRegions) ? meaning0 : regionAt(0.0);
        if (region0 >= 0 && region >= 0 && region != region0) {
            constexpr int numSamples = 20;
            Scalar lo = 0.0, hi = 1.0;
            for (int i = 1; i <= numSamples; ++i) {
                const Scalar a = static_cast<Scalar>(i) / numSamples;
                if (regionAt(a) != region0) { hi = a; break; }
                lo = a;
            }
            for (int it = 0; it < 30; ++it) {
                const Scalar mid = 0.5 * (lo + hi);
                (regionAt(mid) == region0 ? lo : hi) = mid;
            }
            // A small overshoot: a step that lands deeper in the new region than necessary makes the next iteration cross the phase
            // boundary back (a cell at its bubble point then flips between the regions): 63 wasted Newton iterations with 0.1 and
            // 21 with 0.01 or less on the wellbore deck; 0.5 is worse than 0.1.
            constexpr Scalar overshoot = 0.01;
            const Scalar a = hi + overshoot * (1.0 - hi);
            Hint beyondHint;
            const int regionBeyond = stateAt(a, &beyondHint);
            if (regionBeyond >= 0) {
                finalHint = beyondHint;
                const Scalar pn = p0 + a * (p - p0), hn = h0 + a * (h - h0);
                const auto sn = switchAt(a);
                p = pn; h = hn; s = sn;
                region = regionBeyond;
            }
        }
        meaning = region >= 0 ? region : region0;
        // the state that the update lands on has been solved: its solution is the start of the next evaluation of the cell
        if (resultHint) {
            *resultHint = region >= 0 ? finalHint : Hint{};
        }
    }

    // ---------------------------------------------------------------- initial state, sources

    //! primary variables of the initial state from PRESSURE, TEMPI and ZMF (the mole fractions of the components)
    static void initialVariables(Scalar p, Scalar T, const std::array<Scalar, numInitialValues>& init, Scalar& h,
                                 SwitchVector<Scalar>& s, int& meaning)
    {
        Fractions z{};
        Scalar sum = 0.0;
        for (int k = 0; k < numHydrocarbons; ++k) {
            if (!(init[k] >= 0.0)) {
                throw std::invalid_argument("negative mole fraction in ZMF");
            }
            z[k] = init[k];
            sum += init[k];
        }
        if (std::abs(sum - 1.0) > 1.0e-6) {
            throw std::invalid_argument("the mole fractions ZMF add up to " + std::to_string(sum) + ", not 1");
        }
        for (auto& zk : z) {
            zk /= sum;
        }
        equilibriumState(p, T, z, h, s, meaning);
    }

    /*!
     * \brief The primary variables of the fluid at rest at (p, T) with the overall mole fractions z: the molar enthalpy of the
     *        mixture, the switched variables and the region. The mixture is in equilibrium (an isothermal flash).
     */
    static void equilibriumState(Scalar p, Scalar T, const Fractions& zIn, Scalar& h, SwitchVector<Scalar>& s, int& meaning)
    {
        using Eval = DenseAd::Evaluation<Scalar, numHydrocarbons + 1>;
        const auto& set = settings();
        Fractions z = zIn;
        Scalar sum = 0.0;
        for (const auto zi : z) {
            if (!(zi >= 0.0)) {
                throw std::invalid_argument("negative mole fraction");
            }
            sum += zi;
        }
        if (std::abs(sum - 1.0) > 1.0e-6) {
            throw std::invalid_argument("the mole fractions add up to " + std::to_string(sum) + ", not 1");
        }
        // a pure component (or a component that is absent) is kept at the floor of the Newton update, so that the initial
        // state is the same as the state that the first update would reach
        Scalar floored = 0.0;
        for (auto& zi : z) {
            zi = std::max(zi / sum, compositionFloor);
            floored += zi;
        }
        for (auto& zi : z) {
            zi /= floored;
        }
        CompositionalFluidState<Eval, FluidSystem> fs;
        fs.setEosRegionIndex(settings().eosRegionIdx);
        fs.setPressure(FluidSystem::oilPhaseIdx, Eval(p));
        fs.setPressure(FluidSystem::gasPhaseIdx, Eval(p));
        for (int c = 0; c < numHydrocarbons; ++c) {
            fs.setMoleFraction(c, Eval(z[c]));
        }
        fs.setTemperature(Eval(T));
        for (int compIdx = 0; compIdx < numHydrocarbons; ++compIdx) {
            fs.setKvalue(compIdx, fs.wilsonK_(compIdx));
        }
        fs.setLvalue(Eval(-1.0));
        PTFlash<Scalar, FluidSystem, true>::solve(fs, set.method, set.ptTolerance);
        const Scalar L = getValue(fs.L());
        const Scalar hydrocarbons = getValue(Hydrocarbons::phaseEnthalpy(fs, FluidSystem::oilPhaseIdx, phConfig_())) * L
            + getValue(Hydrocarbons::phaseEnthalpy(fs, FluidSystem::gasPhaseIdx, phConfig_())) * (1.0 - L);
        h = hydrocarbons;
        for (int k = 0; k < numSwitchVariables; ++k) {
            s[k] = z[k];
        }
        // the region of the state, see limitUpdate
        meaning = L >= 1.0 ? 0 : (L <= 0.0 ? 2 : 1);
    }

    //! enthalpy [J/kg] of the pure component compIdx at pressure p and temperature T (the stable root of the EOS)
    template <class Evaluation>
    static Evaluation componentEnthalpy(unsigned compIdx, const Evaluation& p, const Evaluation& T)
    {
        const auto& set = settings();
        CompositionalFluidState<Evaluation, FluidSystem> fs;
        fs.setEosRegionIndex(settings().eosRegionIdx);
        fs.setPressure(FluidSystem::oilPhaseIdx, p);
        fs.setPressure(FluidSystem::gasPhaseIdx, p);
        for (int c = 0; c < numHydrocarbons; ++c) {
            fs.setMoleFraction(c, Evaluation(c == static_cast<int>(compIdx) ? 1.0 : 0.0));
        }
        fs.setTemperature(T);
        // a pure component: a single phase, on the stable root of the equation of state (the isothermal flash of PTFlash can fail for it below
        // the critical temperature)
        std::array<Scalar, numHydrocarbons> pure{};
        pure[compIdx] = 1.0;
        const bool liquid = Hydrocarbons::stableRootPhase(getValue(T), getValue(p), pure, set.eosRegionIdx) == static_cast<unsigned>(FluidSystem::oilPhaseIdx);
        for (const unsigned phaseIdx : {static_cast<unsigned>(FluidSystem::oilPhaseIdx), static_cast<unsigned>(FluidSystem::gasPhaseIdx)}) {
            for (int c = 0; c < numHydrocarbons; ++c) {
                fs.setMoleFraction(phaseIdx, c, Evaluation(c == static_cast<int>(compIdx) ? 1.0 : 0.0));
            }
        }
        for (int c = 0; c < numHydrocarbons; ++c) {
            fs.setKvalue(c, Evaluation(1.0));
        }
        fs.setLvalue(Evaluation(liquid ? 1.0 : 0.0));
        const Evaluation L = fs.L();
        const auto cfg = phConfig_();
        const Evaluation h = L * PHFlashDerivatives<Scalar, FluidSystem>::phaseEnthalpy(fs, FluidSystem::oilPhaseIdx, cfg)
            + (1.0 - L) * PHFlashDerivatives<Scalar, FluidSystem>::phaseEnthalpy(fs, FluidSystem::gasPhaseIdx, cfg);
        return h / FluidSystem::molarMass(compIdx);
    }

    /*!
     * \brief The enthalpy [J/kg] that the component compIdx takes with it when it is removed from the phase phaseIdx of a cell:
     *        the partial specific enthalpy of the component in the phase (MixtureEnthalpy::partialMolarEnthalpies).
     *
     * The enthalpy of a phase is not the enthalpy of one of its components: with it, the energy that a source of one component
     * removes would depend on the datum of the other components. The value is that of the state of the cell. It has the
     * derivative of the temperature of the cell and not those of the pressure and the composition of the phase (a source is
     * a small term of the Jacobian, and the residual is exact). The root of the cubic is that of the phase in a two-phase
     * state and the stable one in a single-phase state.
     *
     * \param compIdx The component.
     * \param phaseIdx The phase.
     * \param iq The intensive quantities of the cell: the temperature and the pressure of the phase, the mole fractions of the
     *           phases and which phases are present.
     * \return The partial specific enthalpy of the component in the phase [J/kg].
     */
    template <class IntensiveQuantities>
    static auto componentPartialEnthalpy(const unsigned compIdx, const unsigned phaseIdx, const IntensiveQuantities& iq)
    {
        const auto& fs = iq.fluidState();
        using Eval = std::decay_t<decltype(fs.temperature(phaseIdx))>;
        const Scalar T0 = getValue(fs.temperature(phaseIdx));
        const Scalar p0 = getValue(fs.pressure(phaseIdx));
        std::array<Scalar, numHydrocarbons> x{};
        for (int c = 0; c < numHydrocarbons; ++c) {
            x[c] = getValue(iq.basisFraction(phaseIdx, c));
        }
        const unsigned otherIdx = phaseIdx == static_cast<unsigned>(FluidSystem::oilPhaseIdx)
            ? static_cast<unsigned>(FluidSystem::gasPhaseIdx) : static_cast<unsigned>(FluidSystem::oilPhaseIdx);
        const bool twoPhase = iq.phaseIsPresent(otherIdx);

        const auto& set = settings();
        const auto partial = [&](const Scalar T) {
            if (set.model != EnthalpyModel::eos_departure) {
                return set.cpTable[compIdx].enthalpyIntegral(T);
            }
            CompositionalFluidState<Scalar, FluidSystem> state;
            state.setEosRegionIndex(set.eosRegionIdx);
            state.setTemperature(T);
            state.setPressure(FluidSystem::oilPhaseIdx, p0);
            state.setPressure(FluidSystem::gasPhaseIdx, p0);
            for (int c = 0; c < numHydrocarbons; ++c) {
                state.setMoleFraction(phaseIdx, c, x[c]);
            }
            const unsigned rootIdx = twoPhase ? phaseIdx : Hydrocarbons::stableRootPhase(T, p0, x, set.eosRegionIdx);
            return MixtureEnthalpy<Scalar, FluidSystem>::partialMolarEnthalpies(state, phaseIdx, rootIdx, set.cpTable)[compIdx];
        };
        // the derivative of the temperature by central differences
        const Scalar dT = 1.0e-3 * T0;
        const Scalar slope = (partial(T0 + dT) - partial(T0 - dT)) / (2.0 * dT);
        const Eval T = fs.temperature(phaseIdx);
        return (partial(T0) + slope * (T - T0)) / FluidSystem::molarMass(compIdx);
    }

    //! the component of the SOURCE item with this (upper case) name: a component of the deck
    static std::optional<unsigned> componentSourceIndex(const std::string& name)
    {
        for (int c = 0; c < numHydrocarbons; ++c) {
            std::string cname{FluidSystem::componentName(c)};
            std::transform(cname.begin(), cname.end(), cname.begin(), [](unsigned char ch) { return std::toupper(ch); });
            if (cname == name) {
                return static_cast<unsigned>(c);
            }
        }
        return std::nullopt;
    }

    //! the names accepted by SOURCE, for the error message
    static std::string componentSourceNames()
    {
        std::string names;
        for (int c = 0; c < numHydrocarbons; ++c) {
            names += std::string{FluidSystem::componentName(c)} + " ";
        }
        return names;
    }

    static void checkDeck(const EclipseState& eclState)
    {
        const auto& runspec = eclState.runspec();
        if (!eclState.getSimulationConfig().enthalpyIsPrimaryVariable() || !runspec.compositional()) {
            throw std::runtime_error("flow_ph_cubic requires the ENTHALPY and COMPS keywords in the RUNSPEC section.");
        }
        if (runspec.numComps() != static_cast<std::size_t>(numHydrocarbons)) {
            throw std::runtime_error("The deck has " + std::to_string(runspec.numComps()) + " components (COMPS), this flash has " +
                                std::to_string(numHydrocarbons) + ": use the binary for that number of components");
        }
        if (runspec.phases().active(Phase::WATER)) {
            throw std::runtime_error("flow_ph_cubic has oil and gas only (no WATER phase).");
        }
    }
};

//! oil and gas of the number of components of the binary (property PhNumComponents)
template <class Scalar, int N>
struct PhFlashSelector<PhFlashType::Cubic, Scalar, N>
{ using type = CubicFlash<Scalar, GenericOilGasWaterFluidSystem<Scalar, N, false>>; };

} // namespace Opm

#endif
