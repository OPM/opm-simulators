/*
  Copyright 2017 SINTEF Digital, Mathematics and Cybernetics.
  Copyright 2017 Statoil ASA.
  Copyright 2017 IRIS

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

#ifndef OPM_AQUIFERINTERFACE_HEADER_INCLUDED
#define OPM_AQUIFERINTERFACE_HEADER_INCLUDED

#include <opm/common/ErrorMacros.hpp>

#include <opm/models/common/multiphasebaseproperties.hh>
#include <opm/models/discretization/common/fvbaseproperties.hh>

#include <opm/output/data/Aquifer.hpp>

#include <fmt/format.h>

#include <optional>
#include <stdexcept>
#include <utility>

namespace Opm::Concepts
{

// Black-oil fluid systems name a primary component for each phase. Aquifer
// inflow is added to the equation of that component.
template <class FluidSystem>
concept HasBlackoilComponents = requires {
    FluidSystem::canonicalToActiveCompIdx(FluidSystem::solventComponentIndex(0u));
};

} // namespace Opm::Concepts

namespace Opm
{

template <typename TypeTag>
class AquiferInterface
{
public:
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using RateVector = GetPropType<TypeTag, Properties::RateVector>;
    using Simulator = GetPropType<TypeTag, Properties::Simulator>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Evaluation = GetPropType<TypeTag, Properties::Evaluation>;
    using IntensiveQuantities = GetPropType<TypeTag, Properties::IntensiveQuantities>;

    // Constructor
    AquiferInterface(int aqID,
                     const Simulator& simulator)
        : aquiferID_(aqID)
        , simulator_(simulator)
    {
        const auto phaseIdx = this->phaseIdx_();

        if (! FluidSystem::phaseIsActive(phaseIdx)) {
            OPM_THROW(std::logic_error,
                      fmt::format("Aquifer {} needs an active {} phase",
                                  this->aquiferID_,
                                  FluidSystem::phaseName(phaseIdx)));
        }
    }

    // Destructor
    virtual ~AquiferInterface() = default;

    virtual void initFromRestart(const data::Aquifers& aquiferSoln) = 0;

    virtual void initialSolutionApplied() = 0;

    virtual void beginTimeStep() = 0;
    virtual void endTimeStep() = 0;

    virtual data::AquiferData aquiferData() const = 0;

    virtual void computeFaceAreaFraction(const std::vector<Scalar>& total_face_area) = 0;
    virtual Scalar totalFaceArea() const = 0;

    template <class Context>
    void addToSource(RateVector& rates,
                     const Context& context,
                     const unsigned spaceIdx,
                     const unsigned timeIdx)
    {
        const unsigned cellIdx = context.globalSpaceIndex(spaceIdx, timeIdx);
        addToSource(rates, cellIdx, timeIdx);
    }

    virtual void addToSource(RateVector& rates,
                             const unsigned cellIdx,
                             const unsigned timeIdx) = 0;

    /// Scalar influx from the last flow Newton iteration (decoupled tracer solve only).
    /// Do not use this in addToSource: Qai_ must stay as Evaluation for the Jacobian.
    virtual Scalar cachedConnectionInfluxRate([[maybe_unused]] unsigned cellIdx) const
    {
        return Scalar{0};
    }

    /// Heat carried by the flow of the last flow Newton iteration, positive into
    /// the cell (sequential temperature equation only).  Water that enters has the
    /// temperature of the aquifer, or of the cell if the aquifer has none.
    ///
    /// The rate is the one that addToSource() stored, so this must be called after
    /// addToSource() of the last iteration.
    ///
    /// \param[in] cellIdx Cell.
    /// \param[in] fs Fluid state of the cell.
    /// \return Heat per unit time, positive into the cell.
    template <class FluidState>
    typename FluidState::ValueType
    cachedConnectionHeatRate(const unsigned cellIdx, FluidState fs) const
    {
        const auto [inflow, temperature] = this->cachedConnectionInflow_(cellIdx);
        const auto phaseIdx = this->phaseIdx_();
        if (temperature.has_value() && inflow > 0) {
            fs.setTemperature(*temperature);
            fs.setEnthalpy(phaseIdx, FluidSystem::enthalpy(fs, phaseIdx, fs.pvtRegionIndex()));
        }

        return fs.enthalpy(phaseIdx)
            * (inflow * FluidSystem::referenceDensity(phaseIdx, fs.pvtRegionIndex()));
    }

    int aquiferID() const { return this->aquiferID_; }

protected:
    /// Surface volume rate of the last flow Newton iteration, positive into the
    /// cell, and the temperature of the aquifer if it has one.
    ///
    /// \param[in] cellIdx Cell.
    /// \return Rate and temperature.
    virtual std::pair<Scalar, std::optional<Scalar>>
    cachedConnectionInflow_([[maybe_unused]] const unsigned cellIdx) const
    {
        return {Scalar{0}, std::nullopt};
    }

    bool co2store_or_h2store_() const
    {
        const auto& rspec = simulator_.vanguard().eclState().runspec();
        return rspec.co2Storage() || rspec.h2Storage();
    }

    // Brine properties come from the internal brine model rather than PVTW/DENSITY
    bool internal_brine_model_() const
    {
        const auto& rspec = simulator_.vanguard().eclState().runspec();
        return rspec.co2Storage() || rspec.h2Storage() || rspec.co2Sol() || rspec.h2Sol();
    }

    int phaseIdx_() const
    {
        // If OIL is used to model brine the aquifer should do the same
        if (co2store_or_h2store_() && FluidSystem::phaseIsActive(FluidSystem::oilPhaseIdx))
            return FluidSystem::oilPhaseIdx;

        return FluidSystem::waterPhaseIdx;
    }

    //! Heat that the flow between the aquifer and a cell carries.
    //!
    //! \param[in] inflow Surface volume rate, positive into the cell.
    //!
    //! \param[in] intQuants Properties of the cell.
    //!
    //! \param[in] temperature Temperature of the aquifer.  Water that enters
    //!   the cell has the temperature of the cell if this is not given.
    //!
    //! \return Heat per unit time, positive into the cell, with its derivatives.
    Evaluation heatRate_(const Evaluation& inflow,
                         const IntensiveQuantities& intQuants,
                         const std::optional<Scalar>& temperature) const
    {
        const auto phaseIdx = this->phaseIdx_();
        const unsigned pvtRegionIdx = intQuants.pvtRegionIndex();

        auto fs = intQuants.fluidState();
        if (temperature.has_value() && inflow > 0) {
            fs.setTemperature(*temperature);
            fs.setEnthalpy(phaseIdx, FluidSystem::enthalpy(fs, phaseIdx, pvtRegionIdx));
        }

        return inflow * fs.enthalpy(phaseIdx)
            * FluidSystem::referenceDensity(phaseIdx, pvtRegionIdx);
    }

    const int aquiferID_{};
    const Simulator& simulator_;
};

} // namespace Opm

#endif
