// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 SINTEF Digital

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
/**
 * \file
 *
 * \brief Hydrostatic equilibration for the compositional simulator
 *        (EQUIL + ZMFVD/COMPVD).
 */
#ifndef OPM_INIT_STATE_EQUIL_COMP_HPP
#define OPM_INIT_STATE_EQUIL_COMP_HPP

#include <opm/common/ErrorMacros.hpp>
#include <opm/common/OpmLog/OpmLog.hpp>

#include <opm/material/common/Tabulated1DFunction.hpp>
#include <opm/material/constraintsolvers/SaturationPressure.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>

#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/EclipseState/InitConfig/Equil.hpp>
#include <opm/input/eclipse/EclipseState/Tables/CompvdTable.hpp>
#include <opm/input/eclipse/EclipseState/Tables/RtempvdTable.hpp>
#include <opm/input/eclipse/EclipseState/Tables/SwfnTable.hpp>
#include <opm/input/eclipse/EclipseState/Tables/TableContainer.hpp>
#include <opm/input/eclipse/EclipseState/Tables/TableManager.hpp>
#include <opm/input/eclipse/EclipseState/Tables/ZmfvdTable.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/simulators/flow/equil/EquilCompReport.hpp>
#include <opm/simulators/flow/equil/EquilibrationHelpers_impl.hpp>
#include <opm/simulators/flow/equil/PressureFunction.hpp>
#include <opm/simulators/utils/DeferredLoggingErrorHelpers.hpp>
#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <fmt/format.h>
#include <fmt/ranges.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>


namespace Opm::EQUIL::Comp {

namespace Details {

/// Evaluate a depth table using constant endpoint values outside its tabulated
/// range. Linear extrapolation would introduce composition or temperature
/// values not specified by the input.
template <class Scalar>
Scalar evalDepthTable(const Tabulated1DFunction<Scalar>& table, const Scalar depth)
{
    return table.eval(std::clamp(depth, table.xMin(), table.xMax()));
}

/// Right-hand side of the hydrostatic ODE dp/ddepth = rho(depth, p) * g for a
/// fluid whose density follows from the cubic equation of state at the given
/// temperature and composition.  The EOS root (liquid or vapour) is selected
/// by the phase index.
template <class FluidSystem>
class EosDensityODE
{
public:
    using Scalar = typename FluidSystem::Scalar;
    using CompVec = std::array<Scalar, FluidSystem::numComponents>;
    using CompositionFunction = std::function<CompVec(Scalar)>;
    using TabulatedFunction = Tabulated1DFunction<Scalar>;

    EosDensityODE(CompositionFunction composition,
                  const TabulatedFunction& tempVdTable,
                  const unsigned phaseIdx,
                  const unsigned eosRegion,
                  const Scalar normGrav)
        : composition_(std::move(composition))
        , tempVdTable_(tempVdTable)
        , phaseIdx_(phaseIdx)
        , eosRegion_(eosRegion)
        , g_(normGrav)
    {}

    Scalar operator()(const Scalar depth,
                      const Scalar press) const
    {
        const CompVec z = composition_(depth);
        const Scalar temp = evalDepthTable(tempVdTable_, depth);

        CompositionalFluidState<Scalar, FluidSystem> fs;
        fs.setTemperature(temp);
        fs.setPressure(FluidSystem::oilPhaseIdx, press);
        fs.setPressure(FluidSystem::gasPhaseIdx, press);
        for (unsigned compIdx = 0; compIdx < FluidSystem::numComponents; ++compIdx) {
            fs.setMoleFraction(phaseIdx_, compIdx, z[compIdx]);
        }

        typename FluidSystem::template ParameterCache<Scalar> paramCache(eosRegion_);
        paramCache.updatePhase(fs, phaseIdx_);

        return FluidSystem::density(fs, paramCache, phaseIdx_) * g_;
    }

private:
    CompositionFunction composition_;
    const TabulatedFunction& tempVdTable_;
    unsigned phaseIdx_;
    unsigned eosRegion_;
    Scalar g_;
};

/// The hydrostatic gradient of the water phase, whose density comes from the
/// water PVT rather than from the equation of state.
template <class FluidSystem>
class WaterDensityODE
{
public:
    using Scalar = typename FluidSystem::Scalar;
    using TabulatedFunction = Tabulated1DFunction<Scalar>;

    WaterDensityODE(const TabulatedFunction& tempVdTable,
                    const unsigned eosRegion,
                    const unsigned pvtRegion,
                    const Scalar normGrav)
        : tempVdTable_(tempVdTable)
        , eosRegion_(eosRegion)
        , pvtRegion_(pvtRegion)
        , g_(normGrav)
    {}

    Scalar operator()(const Scalar depth,
                      const Scalar press) const
    {
        CompositionalFluidState<Scalar, FluidSystem> fs;
        fs.setTemperature(evalDepthTable(tempVdTable_, depth));
        fs.setPressure(FluidSystem::waterPhaseIdx, press);

        typename FluidSystem::template ParameterCache<Scalar> paramCache(eosRegion_);
        paramCache.setPvtRegionIndex(pvtRegion_);

        return FluidSystem::density(fs, paramCache, FluidSystem::waterPhaseIdx) * g_;
    }

private:
    const TabulatedFunction& tempVdTable_;
    unsigned eosRegion_;
    unsigned pvtRegion_;
    Scalar g_;
};

} // namespace Details

/*!
 * \brief Computes the initial state of a compositional model from hydrostatic
 *        equilibrium (the EQUIL and ZMFVD or COMPVD keywords).
 *
 * The composition versus depth is given by ZMFVD or COMPVD and the temperature
 * by RTEMPVD (or the constant RTEMP). The pressure is obtained by integrating
 * the hydrostatic ODE with the equation-of-state density. The initializer stores
 * the pressure, temperature, overall composition, and nominal phase saturations;
 * the downstream flash recomputes the equilibrium phase split.
 *
 * The supported initialization procedures (EQUIL item 10) are
 *  - type 1 (default): the table provides the total composition. A single-zone
 *    table uses one EOS root throughout the region. When the gas-oil contact
 *    lies inside such a region, the composition must vary over the region for
 *    the downstream flash to label phases correctly. A COMPVD table naming
 *    both phases instead integrates a gas zone above the effective contact with
 *    the gas root and a liquid zone below it with the liquid root; the zone
 *    containing the datum is anchored at the datum pressure and the other at
 *    the contact;
 *  - type 3: the table provides the liquid composition below the gas-oil
 *    contact. The contact becomes the reference depth, where the pressure
 *    is the saturation (bubble-point) pressure of the contact liquid unless
 *    EQUIL item 11 retains the input pressure. Above the contact, the gas uses
 *    the COMPVD vapour rows when present, or the equilibrium vapour composition
 *    of the contact liquid otherwise.
 *
 * With EQUIL item 10 = 1, a COMPVD table naming one phase uses that phase's
 * EOS root. If it names both phases, all rows give the total composition,
 * interpolated also across the gap between the last vapour and first liquid
 * rows. The gas-oil contact selects the root within that gap; if it lies
 * outside, the effective phase boundary moves to the nearest edge with a
 * warning. The downstream flash may split cells in the gap. With type 3,
 * the vapour and liquid rows give separate zone compositions, and a contact
 * outside their gap is rejected.
 *
 * With EQUIL item 10 = 1, each zone's pressure follows the EOS density of one
 * hydrocarbon phase. At that pressure and temperature, a cell's mixture can
 * split into gas and liquid. The pressure gradient then matches neither
 * phase's density, so the gas and liquid in such a cell are not in hydrostatic
 * equilibrium and may move up or down once the simulation starts.
 * twoPhaseCheckRegions() marks the type-1 cells, except those below the
 * water-oil contact when the water phase is active, and reportTwoPhaseCells()
 * warns about those that the initial flash splits.
 *
 * Only cell-centre initialization is supported (EQUIL item 9 = 0).
 * Gas-oil contact capillary pressure must be zero: the downstream flash uses
 * a single pressure for all phases.
 *
 * Each PVT region among the cells of an equilibration region has a water column
 * of its own, integrated with its water, and each cell takes the column of its
 * PVT region. A datum below the water-oil contact anchors the water columns of
 * PVT regions with water-zone cells; they must reach the contact at the same
 * pressure. Regions confined above the contact take their water pressure from
 * the hydrocarbon pressure there.
 *
 * Each equilibration region is integrated with one equation of state, so its
 * cells must belong to a single reservoir EOS region.
 *
 * Above the water-oil contact a cell keeps its connate water, unless SWATINIT
 * gives the water instead. As in the black-oil equilibration, the water-oil
 * capillary pressure curve of such a cell is then scaled so that it holds that
 * water at the pressure difference between the hydrocarbon and the water.
 * Where the curve cannot be scaled to hold it, the cell takes the water at
 * which the resulting curve reaches that difference, unless PPCWMAX raises its
 * connate water to the SWATINIT water instead.
 *
 * With the GASWAT option, the liquid phase of the equation of state is the
 * aqueous phase, and there is no water phase of its own. The gas-water contact
 * of EQUIL item 3 then takes the place of the gas-oil contact, whose items 5
 * and 6 are ignored, and, as for the gas-oil contact, a capillary pressure at
 * the contact (item 4) is not supported. A region with an aqueous zone, of
 * type 3 or with a COMPVD table naming both phases, gives the gas above the
 * contact the connate saturation of the aqueous phase: the cell's total
 * composition mixes the gas with the aqueous composition at the contact, and
 * the initial flash splits it.
 */
template <class FluidSystem>
class InitialStateComputer
{
public:
    using Scalar = typename FluidSystem::Scalar;
    using FluidState = CompositionalFluidState<Scalar, FluidSystem>;

    /// \param[in] inputState      Input state, provides EQUIL, ZMFVD or COMPVD,
    ///                            RTEMP(VD).
    /// \param[in] eosnum          Zero-based reservoir EOS region of each cell,
    ///                            or empty for a single EOS region.
    /// \param[in] cellCenterDepth Depth of each cell centre.
    /// \param[in] eqlnum          Zero-based equilibration region of each cell.
    /// \param[in] pvtnum          Zero-based PVT region of each cell, or empty
    ///                            for a single PVT region.
    /// \param[in] comm            Communicator for parallel runs.
    /// \param[in] gravity         Norm of the gravity vector.
    /// \param[in] numSamplePoints Sample points in each pressure integration.
    /// \param[in] connateWater    Scaled connate water saturation of each cell,
    ///                            empty when the water phase is inactive.
    /// \param[in] maxWater        Scaled maximum water saturation of each cell,
    ///                            empty when the water phase is inactive.
    /// \param[in] swatinit        SWATINIT water saturation of each cell, empty
    ///                            when the input does not give it.
    /// \param[in] materialLawManager Scales the water-oil capillary pressure
    ///                            curve of each cell to hold its SWATINIT
    ///                            water, required with \p swatinit.
    template <class MaterialLawManager = void>
    InitialStateComputer(const EclipseState& inputState,
                         const std::vector<int>& eosnum,
                         const std::vector<Scalar>& cellCenterDepth,
                         const std::vector<int>& eqlnum,
                         const std::vector<int>& pvtnum,
                         const Parallel::Communication& comm,
                         const Scalar gravity,
                         const int numSamplePoints,
                         const std::vector<Scalar>& connateWater = {},
                         const std::vector<Scalar>& maxWater = {},
                         const std::vector<Scalar>& swatinit = {},
                         MaterialLawManager* materialLawManager = nullptr)
        : gravity_(gravity)
        , numSamplePoints_(numSamplePoints)
        , connateWater_(connateWater)
        , maxWater_(maxWater)
        , swatinit_(swatinit)
    {
        const auto& records = inputState.getInitConfig().getEquil();
        const auto& tables = inputState.getTableManager();

        if (!tables.hasTables("ZMFVD") && !tables.hasTables("COMPVD")) {
            OPM_THROW(std::runtime_error,
                      "Equilibration of a compositional model requires the composition "
                      "versus depth from the ZMFVD or the COMPVD keyword.");
        }

        const auto numPvtRegions = tables.getTabdims().getNumPVTTables();
        OPM_BEGIN_PARALLEL_TRY_CATCH();
        if (eqlnum.size() != cellCenterDepth.size()) {
            OPM_THROW(std::runtime_error,
                      fmt::format("EQLNUM contains {} entries for {} cell depths.",
                                  eqlnum.size(), cellCenterDepth.size()));
        }
        for (std::size_t cell = 0; cell < eqlnum.size(); ++cell) {
            const auto region = eqlnum[cell];
            if (region < 0 || std::cmp_greater_equal(region, records.size())) {
                OPM_THROW(std::runtime_error,
                          fmt::format("Cell {} has EQLNUM {} outside the {} "
                                      "equilibration regions.",
                                      cell, region + 1, records.size()));
            }
        }
        if (!pvtnum.empty() && (pvtnum.size() != cellCenterDepth.size())) {
            OPM_THROW(std::runtime_error,
                      fmt::format("PVTNUM contains {} entries for {} cell depths.",
                                  pvtnum.size(), cellCenterDepth.size()));
        }
        for (std::size_t cell = 0; cell < pvtnum.size(); ++cell) {
            const auto region = pvtnum[cell];
            if (region < 0 || std::cmp_greater_equal(region, numPvtRegions)) {
                OPM_THROW(std::runtime_error,
                          fmt::format("Cell {} has PVTNUM {} outside the {} "
                                      "PVT regions.",
                                      cell, region + 1, numPvtRegions));
            }
        }
        if (!eosnum.empty() && (eosnum.size() != cellCenterDepth.size())) {
            OPM_THROW(std::runtime_error,
                      fmt::format("EOSNUM contains {} entries for {} cell depths.",
                                  eosnum.size(), cellCenterDepth.size()));
        }
        const auto numEosRegions = inputState.runspec().tabdims().getNumEosRes();
        for (std::size_t cell = 0; cell < eosnum.size(); ++cell) {
            const auto region = eosnum[cell];
            if (region < 0 || std::cmp_greater_equal(region, numEosRegions)) {
                OPM_THROW(std::runtime_error,
                          fmt::format("Cell {} has EOSNUM {} outside the {} "
                                      "EOS regions.",
                                      cell, region + 1, numEosRegions));
            }
        }
        // The endpoint vectors are optional, but a non-empty one is indexed for
        // every cell.
        for (const auto& [name, limits] : {std::pair{"connate water", std::cref(connateWater)},
                                           std::pair{"maximum water", std::cref(maxWater)},
                                           std::pair{"SWATINIT water", std::cref(swatinit)}}) {
            if (!limits.get().empty() &&
                (limits.get().size() != cellCenterDepth.size())) {
                OPM_THROW(std::runtime_error,
                          fmt::format("The {} saturation has {} entries for {} cell depths.",
                                      name, limits.get().size(), cellCenterDepth.size()));
            }
        }
        if (!swatinit.empty() && (materialLawManager == nullptr)) {
            OPM_THROW(std::runtime_error,
                      "SWATINIT needs the material law that scales the capillary pressure.");
        }
        OPM_END_PARALLEL_TRY_CATCH("Invalid equilibration input: ", comm);

        const auto pvtRegions =
            pvtRegionsOfEachRegion(eqlnum, pvtnum, records.size(), numPvtRegions, comm);
        const auto eosRegions = eosRegionOfEachEqlRegion(eqlnum, eosnum, records.size(), comm);
        regions_.reserve(records.size());
        for (std::size_t r = 0; r < records.size(); ++r) {
            regions_.push_back(setupRegion(records.getRecord(r), tables, pvtRegions[r],
                                           eosRegions[r], cellCenterDepth, eqlnum, pvtnum, comm,
                                           gravity, numSamplePoints, r));
        }

        const bool waterActive = FluidSystem::phaseIsActive(FluidSystem::waterPhaseIdx);
        fluidStates_.resize(cellCenterDepth.size());
        referencePressures_.resize(cellCenterDepth.size());
        twoPhaseCheckRegions_.assign(cellCenterDepth.size(), -1);
        for (std::size_t cell = 0; cell < cellCenterDepth.size(); ++cell) {
            const auto& reg = regions_[eqlnum[cell]];
            const auto pvtRegion = pvtnum.empty() ? 0u : static_cast<unsigned>(pvtnum[cell]);
            referencePressures_[cell] = assignCell(fluidStates_[cell], reg, pvtRegion,
                                                   cellCenterDepth[cell], cell,
                                                   materialLawManager);
            // The type 3 gas is saturated at the contact, so the lower pressure
            // above it splits that gas slightly. Below the water-oil contact
            // the pore space holds water.
            // With GASWAT, the connate brine above the contact splits off by design.
            if ((reg.initType == 1) && !(waterActive && (cellCenterDepth[cell] > reg.zwoc))
                && !holdsConnateBrine(reg, cellCenterDepth[cell], cell)) {
                twoPhaseCheckRegions_[cell] = eqlnum[cell];
            }
        }
    }

    std::vector<FluidState>& fluidStates()
    { return fluidStates_; }

    const std::vector<FluidState>& fluidStates() const
    { return fluidStates_; }

    /// Pressure of the water column below the water-oil contact, or of the
    /// hydrocarbon column above it. The current flash uses this common pressure;
    /// fluidStates() retains the independently integrated phase pressures.
    const std::vector<Scalar>& referencePressures() const
    { return referencePressures_; }

    /// Zero-based equilibration region of each type-1 cell whose initial flash
    /// is checked for a split into gas and liquid, or -1 for the other cells.
    /// With the water phase active, cells below the water-oil contact are not
    /// checked. See reportTwoPhaseCells().
    std::vector<int>& twoPhaseCheckRegions()
    { return twoPhaseCheckRegions_; }

    const std::vector<int>& twoPhaseCheckRegions() const
    { return twoPhaseCheckRegions_; }

    /// An equilibration region as the composition versus depth report shows
    /// it: the depth range of its cells, and the water end-points and PVT
    /// region of the cell that represents it.
    struct ReportRegion
    {
        Scalar top{};
        Scalar bottom{};
        /// Connate and maximum water saturation of the representative cell.
        Scalar swl{};
        Scalar swu{1};
        /// Zero-based PVT region whose water column is reported.
        unsigned pvtRegion{};
    };

    /// One depth of the composition versus depth report.
    using ReportRow = CompositionVersusDepthRow<Scalar, FluidSystem::numComponents>;

    /// The rows of the report of the RPTSOL mnemonic SOLVD, which
    /// formatCompositionVersusDepth() prints. For each equilibration region
    /// with cells, they give at evenly spaced depths from the top to the
    /// bottom of the region the pressure and density of the oil, water and
    /// gas columns, the nominal saturations ahead of the flash, the bubble
    /// point of the liquid and the saturation pressure COMPVD states, and the
    /// oil, gas and total compositions. The water saturations are the
    /// end-points of the cell that represents the region; cells with other
    /// end-points start from their own.
    ///
    /// Each column is integrated anew over the reported depths from the depth
    /// and pressure the equilibration anchored it at, which leaves the initial
    /// state as it is. The densities are those at the pressure a cell at that
    /// depth starts from: the water pressure below the water-oil contact, and
    /// otherwise the pressure of the gas or oil column the depth lies in. With
    /// EQUIL item 10 = 1 a region holds one total composition, shown in all
    /// three composition tables, and no bubble point is reported. With type 3
    /// the oil composition is the liquid at each depth below the contact and
    /// the contact liquid above it, and the gas composition is the gas of the
    /// gas zone above the contact and the incipient vapour of the liquid below
    /// it. Past the contact the oil and gas columns carry these compositions.
    /// The bubble point is that of the oil composition at the temperature of
    /// each depth. Rows without hydrocarbon give a total composition only when
    /// the datum lies in an oil zone under a gas cap.
    ///
    /// \param[in] regions Depth range, water end-points and PVT region of each
    ///                    equilibration region.
    ///
    /// \return The rows of each equilibration region, none for a region
    ///         without cells.
    std::vector<std::vector<ReportRow>>
    compositionVersusDepth(const std::vector<ReportRegion>& regions) const
    {
        std::vector<std::vector<ReportRow>> rows(regions_.size());
        for (std::size_t r = 0; r < regions_.size(); ++r) {
            // A region without cells has no columns.
            if (regions_[r].oilPressure.has_value()) {
                rows[r] = reportRows(regions_[r], regions.at(r));
            }
        }
        return rows;
    }

private:
    using CompVec = std::array<Scalar, FluidSystem::numComponents>;
    using TabulatedFunction = Tabulated1DFunction<Scalar>;
    using ODE = Details::EosDensityODE<FluidSystem>;
    using WaterODE = Details::WaterDensityODE<FluidSystem>;
    using PressFunc = EQUIL::Details::PressureFunction<Scalar, ODE>;
    using WaterPressFunc = EQUIL::Details::PressureFunction<Scalar, WaterODE>;

    static constexpr int numComponents = FluidSystem::numComponents;

    /// A depth table with a single row is depth-independent, but the
    /// interpolant still needs two sample points; the duplicate row is placed
    /// this far below the original. The distance does not matter.
    static constexpr Scalar constantTableSpan{1.0};

    /// Regions thinner than this are padded by the same amount on either side,
    /// so the pressure integration never runs on a degenerate interval.
    static constexpr Scalar minimumSpanExtent{1.0};

    /// The equilibrated vertical distributions within one region.
    struct Region {
        int initType{1};                            // EQUIL item 10
        /// EQUIL items 1 and 5 as the deck gives them.
        Scalar datum{};
        Scalar statedGoc{};
        /// Zero-based PVT regions of the region's cells on all processes.
        std::vector<unsigned> pvtRegions;
        /// Reservoir EOS region holding the region's cells.
        unsigned eosRegion{0};
        /// Gas-oil contact. A two-zone COMPVD table may move it, see zoneBoundary().
        Scalar zgoc{};
        /// Name of the selected composition keyword, used in diagnostics.
        std::string_view compositionKeyword;
        /// EOS phase named by every row of a single-phase COMPVD table.
        std::optional<unsigned> statedPhaseIdx{};
        /// Nominal phase assigned to cells in a single-zone region.
        unsigned nominalPhaseIdx{FluidSystem::oilPhaseIdx};
        /// COMPVD naming both phases describes a gas zone over a liquid one,
        /// each with its own EOS root and its own hydrostatic column.
        bool twoZone{false};
        /// Depth of the last vapour row of such a table. With EQUIL item 10 = 1
        /// the row labels bound the gas zone, so a cell at this depth stays in
        /// it even when the contact lies on it.
        Scalar lastVaporDepth{};
        /// Depth of the first liquid row of such a table.
        Scalar firstLiquidDepth{};
        /// With GASWAT, the aqueous composition at the gas-water contact of a
        /// region with an aqueous zone, which gives the connate brine above the
        /// contact.
        std::optional<CompVec> contactAqueous{};
        /// Gas-zone composition of a type 3 region whose COMPVD names both phases.
        std::vector<TabulatedFunction> vaporVdTable;
        /// Equilibrium vapour at the contact for type 3 without gas-zone rows.
        CompVec vaporComposition{};
        /// The saturation pressure each COMPVD row states, versus depth.
        std::optional<TabulatedFunction> statedSaturationPressure;
        /// Shallowest and deepest cell centre, padded as for the integration.
        std::array<Scalar, 2> span{};
        /// Overall composition for type 1, or liquid composition for type 3.
        std::vector<TabulatedFunction> compositionVdTable;
        TabulatedFunction tempVdTable;
        std::optional<PressFunc> oilPressure;
        std::optional<PressFunc> gasPressure;       // two zones, or type 3

        Scalar zwoc{};                              // water-oil contact
        /// Set when the datum states the water pressure, so the hydrocarbon is
        /// anchored at the water-oil contact instead. The fluid there is the one
        /// just above the contact, which the EOS root has to follow.
        bool anchoredAtWaterContact{false};
        /// The water column of each PVT region in pvtRegions.
        std::map<unsigned, WaterPressFunc> waterPressure;
    };

    /// The contact between the gas and the liquid zone, as messages name it.
    /// With GASWAT the liquid is aqueous, and EQUIL item 3 gives the contact.
    static std::string contactName()
    {
        return FluidSystem::isGasWat() ? "gas-water contact" : "gas-oil contact";
    }

    /// Whether a cell holds connate brine next to its gas: with GASWAT, above
    /// the contact of a region with an aqueous zone, and with a positive
    /// connate water saturation.
    bool holdsConnateBrine(const Region& reg, const Scalar depth, const std::size_t cell) const
    {
        return FluidSystem::isGasWat() && reg.contactAqueous.has_value()
            && isInGasZone(reg, depth) && (waterLimit(connateWater_, cell, Scalar{0}) > 0);
    }

    /// The total composition of gas \p gas with the aqueous phase \p aqueous at
    /// saturation \p aqueousSaturation, at pressure \p pressure and temperature
    /// \p temperature: the phases' compositions weighted by their moles in the
    /// pore volume.
    static CompVec withConnateBrine(const Region& reg,
                                    const CompVec& gas,
                                    const CompVec& aqueous,
                                    const Scalar aqueousSaturation,
                                    const Scalar pressure,
                                    const Scalar temperature)
    {
        CompositionalFluidState<Scalar, FluidSystem> fs;
        fs.setTemperature(temperature);
        fs.setPressure(FluidSystem::oilPhaseIdx, pressure);
        fs.setPressure(FluidSystem::gasPhaseIdx, pressure);
        for (int c = 0; c < numComponents; ++c) {
            fs.setMoleFraction(FluidSystem::oilPhaseIdx, c, aqueous[c]);
            fs.setMoleFraction(FluidSystem::gasPhaseIdx, c, gas[c]);
        }
        typename FluidSystem::template ParameterCache<Scalar> paramCache(reg.eosRegion);
        paramCache.updatePhase(fs, FluidSystem::oilPhaseIdx);
        paramCache.updatePhase(fs, FluidSystem::gasPhaseIdx);
        const auto molarDensity = [&fs, &paramCache](const unsigned phaseIdx) {
            return FluidSystem::density(fs, paramCache, phaseIdx) / fs.averageMolarMass(phaseIdx);
        };
        const Scalar aqueousMoles = aqueousSaturation * molarDensity(FluidSystem::oilPhaseIdx);
        const Scalar gasMoles = (1 - aqueousSaturation) * molarDensity(FluidSystem::gasPhaseIdx);

        CompVec z{};
        for (int c = 0; c < numComponents; ++c) {
            z[c] = (aqueousMoles * aqueous[c] + gasMoles * gas[c]) / (aqueousMoles + gasMoles);
        }
        return z;
    }

    /// Each pressure column must reach the water-oil contact before another
    /// column can be anchored there. Keep the cell span separate for diagnostics.
    static std::array<Scalar, 2> waterContactSpan(const Region& reg,
                                                const std::array<Scalar, 2>& span)
    {
        if (FluidSystem::phaseIsActive(FluidSystem::waterPhaseIdx)) {
            return {std::min(span[0], reg.zwoc), std::max(span[1], reg.zwoc)};
        }
        return span;
    }

    /// Normalized gas-zone composition of a type 3 two-zone COMPVD region at a given depth.
    static CompVec vaporComposition(const Region& reg, const Scalar depth)
    {
        CompVec z{};
        Scalar sum = 0.0;
        for (int c = 0; c < numComponents; ++c) {
            z[c] = std::max(Scalar{0}, Details::evalDepthTable(reg.vaporVdTable[c], depth));
            sum += z[c];
        }
        if (!(sum > 0.0)) {
            OPM_THROW(std::runtime_error,
                      fmt::format("The COMPVD vapour composition vanishes at depth {} m.", depth));
        }
        std::ranges::transform(z, z.begin(), [sum](const Scalar zc) { return zc / sum; });
        return z;
    }

    static CompVec composition(const Region& reg, const Scalar depth)
    {
        CompVec z{};
        Scalar sum{};
        for (int c = 0; c < numComponents; ++c) {
            z[c] = std::max(Scalar{0}, Details::evalDepthTable(reg.compositionVdTable[c], depth));
            sum += z[c];
        }
        if (!(sum > 0.0)) {
            OPM_THROW(std::runtime_error,
                      fmt::format("The composition vanishes at depth {} m.", depth));
        }
        std::ranges::transform(z, z.begin(), [sum](const Scalar zc) { return zc / sum; });
        return z;
    }

    /// The composition of a region's gas column versus depth: the total
    /// composition for type 1, and for type 3 the gas-zone rows of a two-zone
    /// COMPVD table or else the equilibrium vapour of the contact liquid.
    static typename ODE::CompositionFunction gasColumnComposition(const Region& reg)
    {
        if (reg.initType == 1) {
            return [&reg](const Scalar depth) { return composition(reg, depth); };
        }
        if (reg.twoZone) {
            return [&reg](const Scalar depth) { return vaporComposition(reg, depth); };
        }
        return [vapor = reg.vaporComposition](const Scalar) { return vapor; };
    }

    /// The saturation pressure stated by each COMPVD row, versus depth.
    static TabulatedFunction saturationPressureTable(const CompvdTable& compvd)
    {
        const auto& depthCol = compvd.getDepthColumn();
        const auto& psatCol = compvd.getSaturationPressureColumn();
        std::vector<Scalar> depths(depthCol.begin(), depthCol.end());
        std::vector<Scalar> psat(psatCol.begin(), psatCol.end());
        // As for the composition, a single row needs a second sample point.
        if (depths.size() == 1) {
            depths.push_back(depths.front() + constantTableSpan);
            psat.push_back(psat.front());
        }
        TabulatedFunction table;
        table.setXYContainers(depths, psat);
        return table;
    }

    /// Build per-component composition interpolants from the selected \p rows.
    /// ZMFVD and COMPVD expose the same depth and mole-fraction columns.
    template <class Table>
    static void setupComposition(std::vector<TabulatedFunction>& out,
                                 const Table& table,
                                 const std::vector<std::size_t>& rows)
    {
        const auto& depthCol = table.getDepthColumn();

        std::vector<Scalar> depths;
        depths.reserve(rows.size() + 1);
        for (const auto row : rows) {
            depths.push_back(depthCol[row]);
        }
        // A single row means a depth-independent composition; the interpolant
        // needs two sample points, so duplicate it onto an arbitrary interval.
        const bool constantComposition = (depths.size() == 1);
        if (constantComposition) {
            depths.push_back(depths.front() + constantTableSpan);
        }

        out.resize(numComponents);
        for (int c = 0; c < numComponents; ++c) {
            const auto& col = table.getMoleFractionColumn(c);
            std::vector<Scalar> values;
            values.reserve(depths.size());
            for (const auto row : rows) {
                values.push_back(col[row]);
            }
            if (constantComposition) {
                values.push_back(values.front());
            }
            out[c].setXYContainers(depths, values);
        }
    }

    /// Return the region's table index, or the nearest preceding table index.
    /// Return no value when no table exists at or before \p regionIdx.
    static std::optional<std::size_t> sourceTable(const TableContainer& container,
                                                  const std::size_t regionIdx)
    {
        const auto& byIndex = container.tables();
        const auto after = byIndex.upper_bound(regionIdx);
        if (after == byIndex.begin()) {
            return std::nullopt;
        }
        return std::prev(after)->first;
    }

    /// Every row of a table, in order.
    static std::vector<std::size_t> allRows(const std::size_t count)
    {
        std::vector<std::size_t> rows(count);
        std::iota(rows.begin(), rows.end(), std::size_t{0});
        return rows;
    }

    /// Effective boundary between the gas and liquid zones of a COMPVD table
    /// naming both phases. It follows the specified gas-oil contact when that
    /// contact lies between the last vapour and first liquid rows. With type 1,
    /// an out-of-gap contact is clamped to the nearest edge with a warning, so
    /// every row keeps the phase it names. Type 3 uses the contact as its
    /// reference depth and rejects a contact outside the gap.
    static Scalar zoneBoundary(const CompvdTable& compvd,
                               const std::vector<std::size_t>& vaporRows,
                               const std::vector<std::size_t>& liquidRows,
                               const Region& reg,
                               const std::size_t regionIdx)
    {
        if (vaporRows.empty() || liquidRows.empty()) {
            OPM_THROW(std::runtime_error,
                      fmt::format("The COMPVD table of region {} names both phases but has "
                                  "no row for one of them.", regionIdx + 1));
        }

        const auto& depth = compvd.getDepthColumn();
        const Scalar lastVapor = depth[vaporRows.back()];
        const Scalar firstLiquid = depth[liquidRows.front()];
        if (lastVapor > firstLiquid) {
            OPM_THROW(std::runtime_error,
                      fmt::format("The COMPVD table of region {} has a vapour row at {} m "
                                  "below its liquid row at {} m. All vapour rows must lie "
                                  "above the liquid rows.",
                                  regionIdx + 1, lastVapor, firstLiquid));
        }

        const Scalar boundary = std::clamp(reg.zgoc, lastVapor, firstLiquid);
        if (boundary == reg.zgoc) {
            return boundary;
        }

        if (reg.initType != 1) {
            OPM_THROW(std::runtime_error,
                      fmt::format("The COMPVD table of region {} puts its vapour rows down to "
                                  "{} m and its liquid rows from {} m, which do not meet at "
                                  "the {} at {} m. EQUIL item 10 = {} takes the "
                                  "contact as the reference depth, so the rows must agree "
                                  "with it.",
                                  regionIdx + 1, lastVapor, firstLiquid, contactName(),
                                  reg.zgoc, reg.initType));
        }

        OpmLog::warning(fmt::format("Equilibration region {}: the {} at {} m lies "
                                    "outside the COMPVD phase change between the last vapour "
                                    "row at {} m and the first liquid row at {} m. With EQUIL "
                                    "item 10 = 1 the rows give the composition versus depth, "
                                    "so the gas zone ends at {} m instead.",
                                    regionIdx + 1, contactName(), reg.zgoc, lastVapor,
                                    firstLiquid, boundary));
        return boundary;
    }

    /// The COMPVD rows carrying \p phase.
    static std::vector<std::size_t> rowsOfPhase(const CompvdTable& compvd,
                                                const CompvdTable::Phase phase)
    {
        const auto& flags = compvd.phaseFlags();
        std::vector<std::size_t> rows;
        for (std::size_t r = 0; r < flags.size(); ++r) {
            if (flags[r] == phase) {
                rows.push_back(r);
            }
        }
        return rows;
    }

    /// Return the EOS phase named by every COMPVD row, or no value for absent or
    /// mixed phase flags.
    static std::optional<unsigned> statedPhase(const CompvdTable& compvd,
                                               const std::size_t regionIdx)
    {
        const auto& flags = compvd.phaseFlags();
        if (flags.empty()) {
            return std::nullopt;
        }

        const auto first = flags.front();
        if (std::ranges::any_of(flags, [first](const auto f) { return f != first; })) {
            OpmLog::info(fmt::format("Equilibration region {}: COMPVD names both phases, "
                                     "so the contact and row labels determine the gas and "
                                     "liquid zones.",
                                     regionIdx + 1));
            return std::nullopt;
        }

        return (first == CompvdTable::Phase::Vapor)
            ? FluidSystem::gasPhaseIdx : FluidSystem::oilPhaseIdx;
    }

    /// Whether the selected composition differs between \p depthA and \p depthB.
    static bool compositionVariesBetween(const Region& reg,
                                         const Scalar depthA,
                                         const Scalar depthB)
    {
        // Input mole fractions that differ physically across the contact should
        // exceed this round-off tolerance.
        constexpr Scalar sameComposition{1.0e-10};

        const CompVec a = composition(reg, depthA);
        const CompVec b = composition(reg, depthB);
        return !std::ranges::equal(a, b, [](const Scalar x, const Scalar y) {
            return std::abs(x - y) <= sameComposition;
        });
    }

    /// The zero-based PVT regions of the cells of each equilibration region, on
    /// all processes. A region without cells has none.
    static std::vector<std::vector<unsigned>>
    pvtRegionsOfEachRegion(const std::vector<int>& eqlnum,
                           const std::vector<int>& pvtnum,
                           const std::size_t numRegions,
                           const std::size_t numPvtRegions,
                           const Parallel::Communication& comm)
    {
        // Whether equilibration region r holds a cell of PVT region p, at
        // r * numPvtRegions + p.
        std::vector<int> present(numRegions * numPvtRegions, 0);
        for (std::size_t cell = 0; cell < eqlnum.size(); ++cell) {
            const auto pvtRegion = pvtnum.empty() ? 0 : pvtnum[cell];
            present[static_cast<std::size_t>(eqlnum[cell]) * numPvtRegions
                    + static_cast<std::size_t>(pvtRegion)] = 1;
        }
        comm.max(present.data(), static_cast<int>(present.size()));

        std::vector<std::vector<unsigned>> pvtRegions(numRegions);
        for (std::size_t r = 0; r < numRegions; ++r) {
            for (std::size_t p = 0; p < numPvtRegions; ++p) {
                if (present[r * numPvtRegions + p] != 0) {
                    pvtRegions[r].push_back(static_cast<unsigned>(p));
                }
            }
        }
        return pvtRegions;
    }

    /// The zero-based EOS region of each equilibration region, from the cells
    /// on all processes. A region without cells takes the first EOS region.
    static std::vector<unsigned>
    eosRegionOfEachEqlRegion(const std::vector<int>& eqlnum,
                             const std::vector<int>& eosnum,
                             const std::size_t numRegions,
                             const Parallel::Communication& comm)
    {
        std::vector<int> lowest(numRegions, std::numeric_limits<int>::max());
        std::vector<int> highest(numRegions, std::numeric_limits<int>::min());
        for (std::size_t cell = 0; cell < eosnum.size(); ++cell) {
            const auto region = eqlnum[cell];
            lowest[region] = std::min(lowest[region], eosnum[cell]);
            highest[region] = std::max(highest[region], eosnum[cell]);
        }
        comm.min(lowest.data(), static_cast<int>(numRegions));
        comm.max(highest.data(), static_cast<int>(numRegions));

        std::vector<unsigned> eosRegions(numRegions, 0);
        for (std::size_t r = 0; r < numRegions; ++r) {
            if (lowest[r] > highest[r]) {
                continue;
            }
            if (lowest[r] != highest[r]) {
                OPM_THROW(std::runtime_error,
                          fmt::format("Equilibration region {} holds cells of EOS regions "
                                      "{} and {}; each equilibration region must lie "
                                      "within one EOS region.",
                                      r + 1, lowest[r] + 1, highest[r] + 1));
            }
            eosRegions[r] = static_cast<unsigned>(lowest[r]);
        }
        return eosRegions;
    }

    Region setupRegion(const EquilRecord& record,
                       const TableManager& tables,
                       const std::vector<unsigned>& pvtRegions,
                       const unsigned eosRegion,
                       const std::vector<Scalar>& cellCenterDepth,
                       const std::vector<int>& eqlnum,
                       const std::vector<int>& pvtnum,
                       const Parallel::Communication& comm,
                       const Scalar gravity,
                       const int numSamplePoints,
                       const std::size_t regionIdx) const
    {
        Region reg;

        reg.pvtRegions = pvtRegions;
        reg.eosRegion = eosRegion;
        reg.initType = record.compositionalInitType();
        if (reg.initType != 1 && reg.initType != 3) {
            OPM_THROW(std::runtime_error,
                      fmt::format("Compositional initialization type {} (EQUIL item 10) is "
                                  "not supported for region {}; only type 1 (total "
                                  "composition) and type 3 (liquid composition) are.",
                                  reg.initType, regionIdx + 1));
        }

        // The flash has one pressure for the phases of the equation of state,
        // so there is no capillary pressure between them. With GASWAT, those
        // phases meet at the gas-water contact of EQUIL items 3 and 4.
        const bool gasWat = FluidSystem::isGasWat();
        const auto [pcItem, pcContact] = gasWat
            ? std::pair{4, record.waterOilContactCapillaryPressure()}
            : std::pair{6, record.gasOilContactCapillaryPressure()};
        if (pcContact != 0.0) {
            OPM_THROW(std::runtime_error,
                      fmt::format("Compositional equilibration only supports zero {} "
                                  "capillary pressure (EQUIL item {}); region {} "
                                  "specifies {} bar.",
                                  contactName(), pcItem, regionIdx + 1,
                                  unit::convert::to(pcContact, unit::barsa)));
        }

        if (const auto accuracy = record.initializationTargetAccuracy(); accuracy != 0) {
            OPM_THROW(std::runtime_error,
                      fmt::format("Compositional equilibration only supports cell-centre "
                                  "initialization (EQUIL item 9 = 0); region {} specifies {}.",
                                  regionIdx + 1, accuracy));
        }

        reg.zgoc = gasWat ? record.waterOilContactDepth() : record.gasOilContactDepth();
        reg.datum = record.datumDepth();
        reg.statedGoc = reg.zgoc;
        if (gasWat && (record.gasOilContactDepth() != 0.0)) {
            OpmLog::info(fmt::format("Equilibration region {}: the gas-oil contact (EQUIL item "
                                     "5) is ignored with GASWAT, where item 3 gives the "
                                     "gas-water contact.", regionIdx + 1));
        }

        // With one composition keyword, a missing regional record inherits the
        // nearest preceding record. If both keywords are present, each region
        // must select one explicitly because inheritance would be ambiguous.
        const bool deckHasZmfvd = tables.hasTables("ZMFVD");
        const bool deckHasCompvd = tables.hasTables("COMPVD");
        const bool statesZmfvd = deckHasZmfvd &&
                                 tables.getZmfvdTables().hasTable(regionIdx);
        const bool statesCompvd = deckHasCompvd &&
                                  tables.getCompvdTables().hasTable(regionIdx);

        if (statesZmfvd && statesCompvd) {
            OPM_THROW(std::runtime_error,
                      fmt::format("Region {} has both a ZMFVD and a COMPVD composition "
                                  "versus depth; give only one of them.", regionIdx + 1));
        }

        std::optional<std::size_t> zmfvdAt;
        std::optional<std::size_t> compvdAt;
        if (deckHasZmfvd && deckHasCompvd) {
            if (!statesZmfvd && !statesCompvd) {
                OPM_THROW(std::runtime_error,
                          fmt::format("Region {} has neither a ZMFVD nor a COMPVD "
                                      "composition versus depth. A deck using both "
                                      "keywords has to give every region a record of "
                                      "its own, as neither can be inherited.",
                                      regionIdx + 1));
            }
            (statesZmfvd ? zmfvdAt : compvdAt) = regionIdx;
        }
        else if (deckHasZmfvd) {
            zmfvdAt = sourceTable(tables.getZmfvdTables(), regionIdx);
        }
        else if (deckHasCompvd) {
            compvdAt = sourceTable(tables.getCompvdTables(), regionIdx);
        }

        if (!zmfvdAt.has_value() && !compvdAt.has_value()) {
            OPM_THROW(std::runtime_error,
                      fmt::format("Region {} has neither a ZMFVD nor a COMPVD composition "
                                  "versus depth.", regionIdx + 1));
        }

        if (zmfvdAt.has_value()) {
            reg.compositionKeyword = "ZMFVD";
            const auto& zmfvd =
                tables.getZmfvdTables().template getTable<ZmfvdTable>(*zmfvdAt);
            setupComposition(reg.compositionVdTable, zmfvd,
                             allRows(zmfvd.getDepthColumn().size()));
        }
        else {
            reg.compositionKeyword = "COMPVD";
            const auto& compvd =
                tables.getCompvdTables().template getTable<CompvdTable>(*compvdAt);
            reg.statedPhaseIdx = statedPhase(compvd, regionIdx);
            reg.statedSaturationPressure = saturationPressureTable(compvd);

            if (reg.statedPhaseIdx.has_value()) {
                // One phase named: all rows form one composition profile, and
                // the phase flag selects its EOS root.
                if ((reg.initType == 3) &&
                    (*reg.statedPhaseIdx == FluidSystem::gasPhaseIdx)) {
                    OPM_THROW(std::runtime_error,
                              fmt::format("Region {} states a vapour composition in COMPVD "
                                          "while EQUIL item 10 is 3, which takes the liquid "
                                          "composition at the {}.",
                                          regionIdx + 1, contactName()));
                }
                setupComposition(reg.compositionVdTable, compvd,
                                 allRows(compvd.getDepthColumn().size()));
            }
            else {
                // Both phases named: the gas root applies above the effective
                // contact and the liquid root below it. For type 1 all rows give
                // the total composition, interpolated across the gap between the
                // two phases as well. Type 3 takes the gas from the vapour rows
                // and the liquid from the liquid rows.
                const auto vaporRows = rowsOfPhase(compvd, CompvdTable::Phase::Vapor);
                const auto liquidRows = rowsOfPhase(compvd, CompvdTable::Phase::Liquid);
                reg.zgoc = zoneBoundary(compvd, vaporRows, liquidRows, reg, regionIdx);
                reg.twoZone = true;
                reg.lastVaporDepth = compvd.getDepthColumn()[vaporRows.back()];
                reg.firstLiquidDepth = compvd.getDepthColumn()[liquidRows.front()];
                if (reg.initType == 1) {
                    setupComposition(reg.compositionVdTable, compvd,
                                     allRows(compvd.getDepthColumn().size()));
                }
                else {
                    setupComposition(reg.vaporVdTable, compvd, vaporRows);
                    setupComposition(reg.compositionVdTable, compvd, liquidRows);
                }
            }
        }

        // With GASWAT, the liquid at the contact of a region with an aqueous zone
        // is the connate brine of the gas above it: for type 3 the liquid
        // composition at the contact, and for type 1 that of the first liquid row.
        if (gasWat && ((reg.initType == 3) || reg.twoZone)) {
            reg.contactAqueous = composition(reg, (reg.initType == 3) ? reg.zgoc
                                                                      : reg.firstLiquidDepth);
        }

        if (tables.hasTables("RTEMPVD")) {
            const auto& rtempvd =
                tables.getRtempvdTables().template getTable<RtempvdTable>(regionIdx);
            std::vector<Scalar> tempDepths(rtempvd.getDepthColumn().begin(),
                                           rtempvd.getDepthColumn().end());
            const auto& tempCol = rtempvd.getTemperatureColumn();
            std::vector<Scalar> temps(tempCol.begin(), tempCol.end());
            // As for the composition tables, a single row is a depth-independent
            // temperature and the interpolant needs a second sample point.
            if (tempDepths.size() == 1) {
                tempDepths.push_back(tempDepths.front() + constantTableSpan);
                temps.push_back(temps.front());
            }
            reg.tempVdTable.setXYContainers(tempDepths, temps);
        }
        else {
            const std::vector<Scalar> tempDepths{Scalar{0}, constantTableSpan};
            const std::vector<Scalar> temps(tempDepths.size(), tables.rtemp());
            reg.tempVdTable.setXYContainers(tempDepths, temps);
        }

        // Vertical extent of the region's cells across all processes.
        auto span = std::array{std::numeric_limits<Scalar>::max(),
                               std::numeric_limits<Scalar>::lowest()};
        for (std::size_t cell = 0; cell < cellCenterDepth.size(); ++cell) {
            if (std::cmp_equal(eqlnum[cell], regionIdx)) {
                span[0] = std::min(span[0], cellCenterDepth[cell]);
                span[1] = std::max(span[1], cellCenterDepth[cell]);
            }
        }
        span[0] = comm.min(span[0]);
        span[1] = comm.max(span[1]);
        if (span[0] > span[1]) {
            // No cells anywhere in this region.
            return reg;
        }
        const Scalar deepestCellDepth = span[1];
        if (span[1] - span[0] < minimumSpanExtent) {
            span = {span[0] - minimumSpanExtent, span[1] + minimumSpanExtent};
        }
        reg.span = span;

        const bool waterActive = FluidSystem::phaseIsActive(FluidSystem::waterPhaseIdx);
        std::vector<unsigned> waterPvtRegions;
        if (waterActive) {
            reg.zwoc = record.waterOilContactDepth();
            if (pvtRegions.size() > 1) {
                // Only PVT regions with cells below the contact have water
                // columns that can anchor the hydrocarbon there. Include cells
                // on all ranks.
                std::vector<int> present(pvtRegions.back() + 1, 0);
                for (std::size_t cell = 0; cell < cellCenterDepth.size(); ++cell) {
                    if (std::cmp_equal(eqlnum[cell], regionIdx) &&
                        cellCenterDepth[cell] > reg.zwoc) {
                        present[pvtnum[cell]] = 1;
                    }
                }
                comm.max(present.data(), static_cast<int>(present.size()));

                for (const auto pvtRegion : pvtRegions) {
                    if (present[pvtRegion] != 0) {
                        waterPvtRegions.push_back(pvtRegion);
                    }
                }
            }
        }

        // A datum below the water-oil contact states the pressure of the water
        // rather than of the hydrocarbon: integrate the water from there and
        // hand the hydrocarbon its pressure at the contact. Otherwise the
        // hydrocarbon is anchored at the datum and the water follows from the
        // contact.
        Scalar hcDatum = record.datumDepth();
        Scalar hcPressure = record.datumDepthPressure();
        const bool datumInWater = waterActive && (record.datumDepth() > reg.zwoc);
        // A datum on the water-oil contact is no more a depth the hydrocarbon
        // occupies than one below it, so the EOS root follows the fluid just
        // above the contact in both cases.
        reg.anchoredAtWaterContact = waterActive && (record.datumDepth() >= reg.zwoc);

        if (datumInWater) {
            // A PVT region confined above the contact has no water zone to
            // which the datum applies. Its connate water follows the hydrocarbon
            // pressure at the contact instead. With no water-zone cells, retain
            // the existing interpretation of the datum for every PVT region.
            const auto& datumPvtRegions =
                waterPvtRegions.empty() ? reg.pvtRegions : waterPvtRegions;
            integrateWaterPressure(reg, datumPvtRegions, span, gravity, numSamplePoints,
                                   record.datumDepth(), record.datumDepthPressure());
            hcDatum = reg.zwoc;
            hcPressure = waterContactPressure(reg, record.datumDepth(), regionIdx)
                       + record.waterOilContactCapillaryPressure();
            OpmLog::info(fmt::format("Equilibration region {}: the datum at {} m lies below the "
                                     "water-oil contact at {} m, so it gives the water pressure; "
                                     "the hydrocarbon pressure at the contact is {:.5} bar.",
                                     regionIdx + 1, record.datumDepth(), reg.zwoc,
                                     hcPressure / 1.0e5));
        }

        if (reg.initType == 1) {
            setupSinglePhaseRegion(reg, span, gravity, numSamplePoints, regionIdx,
                                   hcDatum, hcPressure);
        }
        else {
            // Type 3 anchors the hydrocarbon at the gas-oil contact on its own
            // saturation pressure, so it has no use for a datum that states the
            // water pressure: the two columns would not meet at the water-oil
            // contact.
            if (datumInWater) {
                OPM_THROW(std::runtime_error,
                          fmt::format("Compositional equilibration of region {} places the "
                                      "datum at {} m, below the water-oil contact at {} m, "
                                      "while EQUIL item 10 is 3. Put the datum in the "
                                      "hydrocarbon column or use item 10 = 1.",
                                      regionIdx + 1, record.datumDepth(), reg.zwoc));
            }
            setupTwoPhaseRegion(reg, record, span, gravity, numSamplePoints, regionIdx);
        }

        // Anchor any water columns not fixed by the datum at the contact.
        if (waterActive) {
            setupWaterZone(reg, record, span, gravity, numSamplePoints, regionIdx);
        }

        if (waterPvtRegions.size() > 1) {
            Scalar minPressure = std::numeric_limits<Scalar>::max();
            Scalar maxPressure = std::numeric_limits<Scalar>::lowest();
            for (const auto pvtRegion : waterPvtRegions) {
                const Scalar pressure = reg.waterPressure.at(pvtRegion).value(deepestCellDepth);
                minPressure = std::min(minPressure, pressure);
                maxPressure = std::max(maxPressure, pressure);
            }
            const Scalar difference = maxPressure - minPressure;
            const Scalar scale = std::max(std::abs(minPressure), std::abs(maxPressure));
            if (difference > 1.0e-10 * scale) {
                auto displayedRegions = waterPvtRegions;
                for (auto& pvtRegion : displayedRegions) {
                    ++pvtRegion;
                }
                OpmLog::warning(fmt::format(
                    "Equilibration region {} has water-zone cells in PVT regions {} "
                    "with pressures differing by {:.6g} bar at {} m. If those cells "
                    "connect (including numerical-aquifer NNCs), initial crossflow "
                    "may occur. Check PVTNUM and initial pressures.",
                    regionIdx + 1, fmt::join(displayedRegions, ", "),
                    unit::convert::to(difference, unit::barsa), deepestCellDepth));
            }
        }

        return reg;
    }

    /// Complete the water columns at the water-oil contact using the
    /// hydrocarbon pressure there. Columns already anchored by a water datum
    /// retain that anchor and their own hydrostatic gradient.
    void setupWaterZone(Region& reg,
                        const EquilRecord& record,
                        const std::array<Scalar, 2>& span,
                        const Scalar gravity,
                        const int numSamplePoints,
                        const std::size_t regionIdx) const
    {
        // The capillary pressure at the contact (EQUIL item 4) offsets the
        // water pressure from the hydrocarbon pressure there.
        if (!reg.oilPressure.has_value() && !reg.gasPressure.has_value()) {
            return;
        }
        // The water meets the hydrocarbon zone just above its contact: the gas
        // zone when the gas-oil contact lies at or below the water-oil contact.
        const bool gasAtContact = reg.gasPressure.has_value()
            && (!reg.oilPressure.has_value() || (reg.zwoc <= reg.zgoc));
        const auto& hcPressure = gasAtContact ? reg.gasPressure : reg.oilPressure;
        const Scalar pcow = record.waterOilContactCapillaryPressure();
        const Scalar pContact = hcPressure->value(reg.zwoc) - pcow;

        integrateWaterPressure(reg, reg.pvtRegions, span, gravity, numSamplePoints,
                               reg.zwoc, pContact);

        OpmLog::info(fmt::format("Equilibration region {}: the water-oil contact "
                                 "is at {} m.", regionIdx + 1, reg.zwoc));
    }

    /// Integrates the water pressure of the selected PVT regions over \p span
    /// from \p depth, where it is \p pressure. Existing columns keep their anchor.
    void integrateWaterPressure(Region& reg,
                                const std::vector<unsigned>& pvtRegions,
                                const std::array<Scalar, 2>& span,
                                const Scalar gravity,
                                const int numSamplePoints,
                                const Scalar depth,
                                const Scalar pressure) const
    {
        for (const auto pvtRegion : pvtRegions) {
            const WaterODE ode(reg.tempVdTable, reg.eosRegion, pvtRegion, gravity);
            reg.waterPressure.try_emplace(pvtRegion, ode,
                                          typename WaterPressFunc::InitCond{depth, pressure},
                                          numSamplePoints, waterContactSpan(reg, span));
        }
    }

    /// The water pressure at the water-oil contact when the datum at \p datum,
    /// below the contact, gives it. The water columns anchored at the datum
    /// must reach the contact at one pressure to anchor the hydrocarbon there.
    static Scalar waterContactPressure(const Region& reg,
                                       const Scalar datum,
                                       const std::size_t regionIdx)
    {
        // Waters that differ physically part by more than this round-off
        // tolerance between the datum and the contact.
        constexpr Scalar samePressure{1.0e-10};

        const auto& [firstPvtRegion, firstColumn] = *reg.waterPressure.begin();
        const Scalar pressure = firstColumn.value(reg.zwoc);
        for (const auto& [pvtRegion, column] : reg.waterPressure) {
            const Scalar other = column.value(reg.zwoc);
            if (std::abs(other - pressure) > samePressure * pressure) {
                OPM_THROW(std::runtime_error,
                          fmt::format("Equilibration region {} places the datum at {} m, below "
                                      "the water-oil contact at {} m, but the water of its PVT "
                                      "regions {} and {} reaches the contact at {:.6g} and "
                                      "{:.6g} bar. Put the datum in the hydrocarbon column.",
                                      regionIdx + 1, datum, reg.zwoc,
                                      firstPvtRegion + 1, pvtRegion + 1,
                                      unit::convert::to(pressure, unit::barsa),
                                      unit::convert::to(other, unit::barsa)));
            }
        }
        return pressure;
    }

    /// A per-cell saturation endpoint, or \p fallback when the caller supplied
    /// none.
    static Scalar waterLimit(const std::vector<Scalar>& limits,
                             const std::size_t cell,
                             const Scalar fallback)
    {
        return limits.empty() ? fallback : limits[cell];
    }

    /// The water of \p cell at \p pcow, the hydrocarbon pressure less the water
    /// pressure. EclMaterialLawManager::applySwatinit() scales the water-oil
    /// capillary pressure curve of the cell to hold its SWATINIT water there.
    /// Where the curve cannot be scaled to hold it (at or below the free water
    /// level, where the curve has no capillary pressure at that water, or where
    /// PPCWMAX caps the scaling without raising the connate water), the water
    /// is read off the resulting curve, as in the black-oil equilibration.
    /// Where PPCWMAX raises the connate water to the SWATINIT water instead,
    /// the cell keeps that water, and its maximum capillary pressure is lowered
    /// to \p pcow where that is below the input maximum. The cell keeps
    /// \p endPoint without SWATINIT.
    template <class MaterialLawManager>
    Scalar swatinitWater([[maybe_unused]] MaterialLawManager* materialLawManager,
                         [[maybe_unused]] const std::size_t cell,
                         [[maybe_unused]] const Scalar pcow,
                         const Scalar endPoint) const
    {
        // Reading the water off the curve indexes the water phase, so it is
        // only compiled where that phase is.
        if constexpr (std::is_void_v<MaterialLawManager> || !FluidSystem::waterEnabled) {
            return endPoint;
        }
        else {
            if (swatinit_.empty()) {
                return endPoint;
            }
            const auto result = materialLawManager->applySwatinit(static_cast<unsigned>(cell),
                                                                  pcow, swatinit_[cell]);
            return result.newSwatInit
                ? satFromPc<FluidSystem>(*materialLawManager, FluidSystem::waterPhaseIdx,
                                         static_cast<int>(cell), pcow)
                : result.sw;
        }
    }

    /// EQUIL item 10 type 1: the table gives the total composition and the
    /// pressure is integrated from the datum with the EOS density; the
    /// subsequent flash determines the phase split.
    ///
    /// A COMPVD table naming both phases describes two zones instead, each with
    /// its own EOS root and hydrostatic column. The column holding the datum is
    /// anchored there and the other picks its pressure up at the contact, so the
    /// datum pressure is honoured whichever zone it lies in.
    ///
    /// For a single zone the EOS root is the phase COMPVD names, or, when the
    /// table does not name one, the root implied by the datum's side of the
    /// gas-oil contact: EQUIL item 5 lies above the top of the reservoir when
    /// there is no initial free gas and below the bottom when the region holds
    /// only gas, so the defaulted 0 m correctly yields the liquid root.
    void setupSinglePhaseRegion(Region& reg,
                                const std::array<Scalar, 2>& span,
                                const Scalar gravity,
                                const int numSamplePoints,
                                const std::size_t regionIdx,
                                const Scalar datum,
                                const Scalar datumPressure) const
    {
        if (reg.twoZone) {
            setupTwoZoneRegion(reg, span, gravity, numSamplePoints, regionIdx,
                               datum, datumPressure);
            return;
        }

        // COMPVD states the phase its composition belongs to; without that the
        // datum's side of the gas-oil contact decides the EOS root. A datum on
        // the water-oil contact is not in the hydrocarbon at all, so there the
        // gas-oil contact itself still leaves gas above: a column whose two
        // contacts coincide holds no liquid.
        const bool gasAtDatum = reg.anchoredAtWaterContact ? (datum <= reg.zgoc)
                                                           : (datum < reg.zgoc);
        const auto phaseIdx = reg.statedPhaseIdx.value_or(
            gasAtDatum ? FluidSystem::gasPhaseIdx : FluidSystem::oilPhaseIdx);

        // A gas-oil contact inside a single-zone region requires the composition
        // to vary across it, so the flash can label the phases correctly. Only
        // the hydrocarbon above the water-oil contact needs labelling.
        const Scalar hydrocarbonBottom = FluidSystem::phaseIsActive(FluidSystem::waterPhaseIdx)
            ? std::min(span[1], reg.zwoc) : span[1];
        if ((reg.zgoc > span[0]) && (reg.zgoc < hydrocarbonBottom) &&
            !compositionVariesBetween(reg, span[0], reg.zgoc) &&
            !compositionVariesBetween(reg, reg.zgoc, hydrocarbonBottom)) {
            OpmLog::warning(fmt::format("Equilibration region {}: the {} "
                                        "at {} m lies inside a type-1 region, but the "
                                        "composition does not vary across the contact. "
                                        "Compositional variation is required for proper "
                                        "phase labeling.", regionIdx + 1, contactName(),
                                        reg.zgoc));
        }

        const ODE ode([&reg](const Scalar depth) { return composition(reg, depth); },
                      reg.tempVdTable, phaseIdx, reg.eosRegion, gravity);
        reg.oilPressure.emplace(ode,
                                typename PressFunc::InitCond{datum, datumPressure},
                                numSamplePoints, waterContactSpan(reg, span));
        reg.nominalPhaseIdx = phaseIdx;

        OpmLog::info(fmt::format("Equilibration region {}: pressure integrated with one "
                                 "EOS root and the total composition from {} "
                                 "(EQUIL item 10 = 1).",
                                 regionIdx + 1, reg.compositionKeyword));
    }

    /// For type 1, a COMPVD region naming both phases uses the same total
    /// composition profile in its gas and liquid zones. The zones meet at the
    /// effective gas-oil contact and integrate with their respective EOS roots.
    void setupTwoZoneRegion(Region& reg,
                            const std::array<Scalar, 2>& span,
                            const Scalar gravity,
                            const int numSamplePoints,
                            const std::size_t regionIdx,
                            const Scalar datum,
                            const Scalar datumPressure) const
    {
        const auto z = [&reg](const Scalar depth) { return composition(reg, depth); };
        const ODE liquidOde(z, reg.tempVdTable, FluidSystem::oilPhaseIdx, reg.eosRegion, gravity);
        const ODE gasOde(z, reg.tempVdTable, FluidSystem::gasPhaseIdx, reg.eosRegion, gravity);

        // The datum-side pressure function must reach the actual contact even
        // when it lies outside the cell span, because the other pressure function
        // is initialized from its value at the contact.
        const auto pressureSpan = waterContactSpan(reg, span);
        const std::array<Scalar, 2> datumSpan{std::min(pressureSpan[0], reg.zgoc),
                                              std::max(pressureSpan[1], reg.zgoc)};
        if ((reg.zgoc < span[0]) || (reg.zgoc > span[1])) {
            OpmLog::warning(fmt::format("Equilibration region {}: the gas zone ends at {} m, "
                                        "outside the cells of the region, so all of them "
                                        "lie in the {} zone.",
                                        regionIdx + 1,
                                        reg.zgoc,
                                        (reg.zgoc < span[0]) ? "liquid" : "gas"));
        }

        if (datum < reg.zgoc) {
            reg.gasPressure.emplace(gasOde,
                                    typename PressFunc::InitCond{datum, datumPressure},
                                    numSamplePoints, datumSpan);
            reg.oilPressure.emplace(liquidOde,
                                    typename PressFunc::InitCond{
                                        reg.zgoc, reg.gasPressure->value(reg.zgoc)},
                                    numSamplePoints, pressureSpan);
        }
        else {
            reg.oilPressure.emplace(liquidOde,
                                    typename PressFunc::InitCond{datum, datumPressure},
                                    numSamplePoints, datumSpan);
            reg.gasPressure.emplace(gasOde,
                                    typename PressFunc::InitCond{
                                        reg.zgoc, reg.oilPressure->value(reg.zgoc)},
                                    numSamplePoints, pressureSpan);
        }

        OpmLog::info(fmt::format("Equilibration region {}: COMPVD gives a gas zone above "
                                 "{} m and a liquid one below it "
                                 "(EQUIL item 10 = 1).",
                                 regionIdx + 1,
                                 reg.zgoc));
    }

    /// EQUIL item 10 type 3: the selected table supplies the liquid composition,
    /// and the gas-oil contact is used as the reference depth. If saturation-
    /// pressure adjustment is enabled and the input pressure differs by one
    /// atmosphere or more, use the saturation pressure at the contact. Item 11 = 1
    /// always preserves the input pressure. Above the contact, a two-zone COMPVD
    /// table supplies the gas composition; otherwise the equilibrium vapour of
    /// the contact liquid is used.
    void setupTwoPhaseRegion(Region& reg,
                             const EquilRecord& record,
                             const std::array<Scalar, 2>& span,
                             const Scalar gravity,
                             const int numSamplePoints,
                             const std::size_t regionIdx) const
    {
        const Scalar inputReferenceDepth = record.datumDepth();
        if (inputReferenceDepth != reg.zgoc) {
            OpmLog::warning(fmt::format("Equilibration region {}: the reference depth {} m "
                                        "does not coincide with the {} when "
                                        "EQUIL item 10 is 3; resetting it to the contact "
                                        "depth {} m.",
                                        regionIdx + 1, inputReferenceDepth, contactName(),
                                        reg.zgoc));
        }

        const CompVec liquid = composition(reg, reg.zgoc);
        const Scalar temp = Details::evalDepthTable(reg.tempVdTable, reg.zgoc);
        Scalar psat{};
        CompVec vapor{};
        if (!SaturationPressure<Scalar, FluidSystem>::bubblePressure(liquid, temp, reg.eosRegion,
                                                                     psat, vapor)) {
            OPM_THROW(std::runtime_error,
                      fmt::format("The saturation pressure calculation at the {} "
                                  "of region {} did not converge.", contactName(),
                                  regionIdx + 1));
        }
        reg.vaporComposition = vapor;

        // For type 3, the contact is the reference depth. With item 11
        // defaulted, the input pressure must agree with the saturation pressure
        // to within one atmosphere and is reset to the computed value otherwise.
        // Item 11 = 1 retains the numeric input pressure at the contact regardless
        // of that test; the result need not be an equilibrium system in that case.
        constexpr Scalar oneAtmosphere = unit::atm;
        const Scalar inputPressure = record.datumDepthPressure();
        const bool resetToPsat = record.setToSaturationPressure()
            && (std::abs(inputPressure - psat) >= oneAtmosphere);
        const Scalar referencePressure = resetToPsat ? psat : inputPressure;

        OpmLog::info(fmt::format("Equilibration region {}: two phases, liquid composition "
                                 "specified (EQUIL item 10 is 3). The saturation pressure "
                                 "at the {} ({} m) is {:.6g} bar.",
                                 regionIdx + 1, contactName(), reg.zgoc,
                                 unit::convert::to(psat, unit::barsa)));

        if (resetToPsat) {
            OpmLog::warning(fmt::format("Equilibration region {}: the datum pressure {:.6g} bar "
                                        "differs from the saturation pressure {:.6g} bar at the "
                                        "{} by one atmosphere or more; the "
                                        "saturation pressure is used instead.",
                                        regionIdx + 1,
                                        unit::convert::to(inputPressure, unit::barsa),
                                        unit::convert::to(psat, unit::barsa),
                                        contactName()));
        }

        const ODE oilOde([&reg](const Scalar depth) { return composition(reg, depth); },
                         reg.tempVdTable, FluidSystem::oilPhaseIdx, reg.eosRegion, gravity);
        reg.oilPressure.emplace(oilOde,
                                typename PressFunc::InitCond{reg.zgoc, referencePressure},
                                numSamplePoints, waterContactSpan(reg, span));

        const ODE gasOde(gasColumnComposition(reg),
                         reg.tempVdTable, FluidSystem::gasPhaseIdx, reg.eosRegion, gravity);
        reg.gasPressure.emplace(gasOde,
                                typename PressFunc::InitCond{reg.zgoc, referencePressure},
                                numSamplePoints, waterContactSpan(reg, span));
    }

    /// Whether \p depth lies in the gas zone of a region that has one. A depth
    /// on the gas-oil contact belongs to the liquid zone, except the last vapour
    /// row of a two-zone COMPVD table with EQUIL item 10 = 1, which its label
    /// keeps gas. That row, not the contact, bounds the exception: a contact
    /// moved down onto the first liquid row leaves that row liquid.
    static bool isInGasZone(const Region& reg, const Scalar depth)
    {
        if (reg.twoZone && (reg.initType == 1) && (depth <= reg.lastVaporDepth)) {
            return true;
        }
        return ((reg.initType == 3) || reg.twoZone) && (depth < reg.zgoc);
    }

    template <class MaterialLawManager>
    Scalar assignCell(FluidState& fs, const Region& reg, const unsigned pvtRegion,
                      const Scalar depth, const std::size_t cell,
                      MaterialLawManager* materialLawManager) const
    {
        const bool inGasZone = isInGasZone(reg, depth);

        const CompVec z = [&reg, depth, inGasZone]() {
            // Type 1 takes the total composition on either side of the contact.
            if (!inGasZone || (reg.initType == 1)) {
                return composition(reg, depth);
            }
            // Type 3 holds the contact vapour above the contact; a two-zone
            // COMPVD table gives the gas zone its own composition versus depth.
            return reg.twoZone ? vaporComposition(reg, depth) : reg.vaporComposition;
        }();
        const auto& pressFunc = inGasZone ? reg.gasPressure : reg.oilPressure;
        if (!pressFunc.has_value()) {
            OPM_THROW(std::runtime_error,
                      "Evaluating the equilibrated pressure of a region without cells.");
        }

        // The common pressure used by the current flash follows the water
        // column below the contact, including when the scaled maximum water
        // saturation leaves some residual hydrocarbon. Keep this separate from
        // the phase pressures so equilibration retains the capillary offset.
        const Scalar hydrocarbonPressure = pressFunc->value(depth);
        // The water column of the cell's own PVT region.
        const auto water = reg.waterPressure.find(pvtRegion);
        const WaterPressFunc* waterPressure =
            (water != reg.waterPressure.end()) ? &water->second : nullptr;
        const bool inWaterZone = (depth > reg.zwoc) && (waterPressure != nullptr);
        const Scalar press = inWaterZone ? waterPressure->value(depth)
                                         : hydrocarbonPressure;

        fs.setTemperature(Details::evalDepthTable(reg.tempVdTable, depth));
        for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
            if (FluidSystem::phaseIsActive(phaseIdx)) {
                fs.setPressure(phaseIdx, hydrocarbonPressure);
                fs.setSaturation(phaseIdx, 0.0);
            }
        }

        // Below the water-oil contact the pore space holds water alone; above
        // it the hydrocarbon leaves room for the connate water, or for the
        // SWATINIT water where it is given.
        Scalar sWat = 0.0;
        if (FluidSystem::phaseIsActive(FluidSystem::waterPhaseIdx)) {
            // The saturation function's own endpoints, per cell: below the
            // contact the water fills what it can, above it only the connate
            // water remains.
            sWat = (depth > reg.zwoc) ? waterLimit(maxWater_, cell, Scalar{1})
                                      : waterLimit(connateWater_, cell, Scalar{0});
            if (waterPressure != nullptr) {
                const Scalar waterPhasePressure = waterPressure->value(depth);
                fs.setPressure(FluidSystem::waterPhaseIdx, waterPhasePressure);
                sWat = swatinitWater(materialLawManager, cell,
                                     hydrocarbonPressure - waterPhasePressure, sWat);
            }
            fs.setSaturation(FluidSystem::waterPhaseIdx, sWat);
        }

        // Set a nominal single-phase saturation for the hydrocarbon using the
        // phase represented by the pressure integration. The downstream flash
        // recomputes the phase split from composition, pressure, and temperature.
        fs.setSaturation(inGasZone ? FluidSystem::gasPhaseIdx : reg.nominalPhaseIdx,
                         Scalar{1} - sWat);

        // With GASWAT, the gas above the contact holds the connate brine.
        CompVec cellComposition = z;
        if (holdsConnateBrine(reg, depth, cell)) {
            const Scalar sAqueous = waterLimit(connateWater_, cell, Scalar{0});
            cellComposition = withConnateBrine(reg, z, *reg.contactAqueous, sAqueous,
                                               hydrocarbonPressure, fs.temperature(0));
            fs.setSaturation(FluidSystem::oilPhaseIdx, sAqueous);
            fs.setSaturation(FluidSystem::gasPhaseIdx, Scalar{1} - sAqueous);
        }

        for (int c = 0; c < numComponents; ++c) {
            fs.setMoleFraction(c, cellComposition[c]);
        }
        return press;
    }

    /// Depths per region in the composition versus depth report.
    static constexpr int numReportDepths{50};

    /// The bubble point and incipient vapour of \p liquid at the temperature
    /// of \p depth, or no value when the calculation does not converge.
    std::optional<std::pair<Scalar, CompVec>> bubblePoint(const Region& reg,
                                                          const CompVec& liquid,
                                                          const Scalar depth) const
    {
        Scalar psat{};
        CompVec vapour{};
        const Scalar temp = Details::evalDepthTable(reg.tempVdTable, depth);
        if (!SaturationPressure<Scalar, FluidSystem>::bubblePressure(liquid, temp, reg.eosRegion,
                                                                     psat, vapour)) {
            return std::nullopt;
        }
        return std::pair{psat, vapour};
    }

    std::vector<ReportRow> reportRows(const Region& reg, const ReportRegion& where) const
    {
        // Past a type 3 contact each column carries the composition the report
        // gives its phase there: the contact liquid above the contact, and the
        // incipient vapour of the liquid below it.
        const bool type3 = (reg.initType == 3);
        const CompVec contactLiquid = type3 ? composition(reg, reg.zgoc) : CompVec{};
        const auto gasZoneComposition = gasColumnComposition(reg);
        const typename ODE::CompositionFunction oilComposition =
            [&reg, type3, contactLiquid](const Scalar depth) {
                return (type3 && isInGasZone(reg, depth)) ? contactLiquid
                                                          : composition(reg, depth);
            };
        const typename ODE::CompositionFunction gasComposition =
            [this, &reg, type3, gasZoneComposition](const Scalar depth) -> CompVec {
                if (!type3 || isInGasZone(reg, depth)) {
                    return gasZoneComposition(depth);
                }
                const auto bubble = bubblePoint(reg, composition(reg, depth), depth);
                return bubble.has_value() ? bubble->second : gasZoneComposition(depth);
            };
        // The columns' hydrostatic gradients, and with unit gravity their densities.
        const ODE oilOde(oilComposition, reg.tempVdTable, reg.nominalPhaseIdx, reg.eosRegion,
                         gravity_);
        const ODE oilDensity(oilComposition, reg.tempVdTable, reg.nominalPhaseIdx, reg.eosRegion,
                             Scalar{1});
        const ODE gasOde(gasComposition, reg.tempVdTable, FluidSystem::gasPhaseIdx,
                         reg.eosRegion, gravity_);
        const ODE gasDensity(gasComposition, reg.tempVdTable, FluidSystem::gasPhaseIdx,
                             reg.eosRegion, Scalar{1});
        // With GASWAT, the density of the contact brine that cells above the
        // contact hold as connate brine.
        std::optional<ODE> brineDensity;
        if (FluidSystem::isGasWat() && reg.contactAqueous.has_value()) {
            brineDensity.emplace([brine = *reg.contactAqueous](Scalar) { return brine; },
                                 reg.tempVdTable, FluidSystem::oilPhaseIdx, reg.eosRegion,
                                 Scalar{1});
        }

        // Each column starts where the equilibration anchored the one it
        // extends, so the zone the cells take from it is integrated alike and
        // no step crosses a contact the cells' column does not.
        const std::array<Scalar, 2> span{where.top, where.bottom};
        const PressFunc oilColumn(oilOde, reg.oilPressure->initialCondition(),
                                  numSamplePoints_, span);
        std::optional<PressFunc> gasColumn;
        if (reg.gasPressure.has_value()) {
            gasColumn.emplace(gasOde, reg.gasPressure->initialCondition(),
                              numSamplePoints_, span);
        }

        // The water of the representative PVT region, or of the region's first
        // one when that has no column. A fluid system without a water phase
        // has no water state to evaluate.
        constexpr bool hasWaterPhase = FluidSystem::numPhases > FluidSystem::waterPhaseIdx;
        std::optional<WaterPressFunc> waterColumn;
        std::optional<WaterODE> waterDensity;
        if constexpr (hasWaterPhase) {
            auto water = reg.waterPressure.find(where.pvtRegion);
            if (water == reg.waterPressure.end()) {
                water = reg.waterPressure.begin();
            }
            if (water != reg.waterPressure.end()) {
                const WaterODE waterOde(reg.tempVdTable, reg.eosRegion, water->first, gravity_);
                waterColumn.emplace(waterOde, water->second.initialCondition(),
                                    numSamplePoints_, span);
                waterDensity.emplace(reg.tempVdTable, reg.eosRegion, water->first, Scalar{1});
            }
        }

        // Rows without hydrocarbon give the total composition only when the
        // datum lies in an oil zone under a gas cap, and none otherwise.
        const bool totalWithoutHydrocarbon = (reg.statedGoc > where.top)
            && (reg.statedGoc <= reg.datum) && (reg.datum < reg.zwoc);

        const bool waterActive = FluidSystem::phaseIsActive(FluidSystem::waterPhaseIdx);
        std::vector<ReportRow> rows(numReportDepths);
        for (int i = 0; i < numReportDepths; ++i) {
            auto& row = rows[i];
            const Scalar depth = where.top + (where.bottom - where.top) * i / (numReportDepths - 1);
            row.depth = depth;

            const bool inGasZone = isInGasZone(reg, depth);
            row.poil = oilColumn.value(depth);
            row.pgas = gasColumn.has_value() ? gasColumn->value(depth) : row.poil;
            if constexpr (hasWaterPhase) {
                if (waterColumn.has_value()) {
                    row.pwat = waterColumn->value(depth);
                }
            }

            // All densities are taken at the one pressure that assignCell()
            // gives a cell at this depth, as the run starts from that state.
            const bool inWaterZone = (depth > reg.zwoc) && waterColumn.has_value();
            const Scalar cellPressure = inWaterZone ? row.pwat
                                      : (inGasZone && gasColumn.has_value()) ? row.pgas
                                      : row.poil;
            row.deno = oilDensity(depth, cellPressure);
            row.deng = gasColumn.has_value() ? gasDensity(depth, cellPressure) : row.deno;
            if constexpr (hasWaterPhase) {
                if (waterColumn.has_value()) {
                    row.denw = (*waterDensity)(depth, cellPressure);
                }
            }

            // The nominal saturations that assignCell() gives a cell at this depth.
            if (waterActive) {
                row.swat = (depth > reg.zwoc) ? where.swu : where.swl;
            }
            const auto hydrocarbonPhase = inGasZone ? FluidSystem::gasPhaseIdx
                                                    : reg.nominalPhaseIdx;
            (hydrocarbonPhase == FluidSystem::gasPhaseIdx ? row.sgas : row.soil)
                = Scalar{1} - row.swat;
            // With GASWAT, the gas above the contact holds the connate brine.
            if (FluidSystem::isGasWat() && reg.contactAqueous.has_value() && inGasZone) {
                row.soil = where.swl;
                row.sgas = Scalar{1} - where.swl;
            }

            if (reg.statedSaturationPressure.has_value()) {
                row.statedPsat = Details::evalDepthTable(*reg.statedSaturationPressure, depth);
            }

            if (!type3) {
                row.oil = row.gas = row.total = composition(reg, depth);
            }
            else if (inGasZone) {
                row.oil = contactLiquid;
                row.gas = row.total = gasZoneComposition(depth);
                // The contact liquid's bubble point at the temperature of this
                // depth; zero, as below, when it does not converge.
                if (const auto bubble = bubblePoint(reg, contactLiquid, depth);
                    bubble.has_value()) {
                    row.psat = bubble->first;
                }
            }
            else {
                row.oil = row.total = composition(reg, depth);
                // Reported as zero when the bubble point does not converge.
                if (const auto bubble = bubblePoint(reg, row.oil, depth); bubble.has_value()) {
                    row.psat = bubble->first;
                    row.gas = bubble->second;
                }
            }
            if ((row.soil + row.sgas == 0) && !totalWithoutHydrocarbon) {
                row.total = CompVec{};
            }

            // With GASWAT, a cell above the contact holds the contact brine as
            // connate brine, as in assignCell().
            if (FluidSystem::isGasWat() && reg.contactAqueous.has_value() && inGasZone
                && (where.swl > 0)) {
                row.oil = *reg.contactAqueous;
                row.deno = (*brineDensity)(depth, cellPressure);
                row.total = withConnateBrine(reg, row.gas, *reg.contactAqueous, where.swl,
                                             cellPressure,
                                             Details::evalDepthTable(reg.tempVdTable, depth));
            }

            // With GASWAT, the liquid of the equation of state is the aqueous
            // phase, which the report shows as water.
            if (FluidSystem::isGasWat()) {
                row.pwat = std::exchange(row.poil, Scalar{0});
                row.denw = std::exchange(row.deno, Scalar{0});
                row.swat = std::exchange(row.soil, Scalar{0});
            }
        }
        return rows;
    }

    Scalar gravity_;
    int numSamplePoints_;
    /// Per-cell scaled water saturation endpoints. The saturation functions are
    /// selected by SATNUM and scaled per cell, so neither can be read off the
    /// equilibration region.
    std::vector<Scalar> connateWater_;
    std::vector<Scalar> maxWater_;
    std::vector<Region> regions_;
    std::vector<Scalar> swatinit_;
    std::vector<FluidState> fluidStates_;
    std::vector<Scalar> referencePressures_;
    std::vector<int> twoPhaseCheckRegions_;
};

/// Warn about the type-1 EQUIL cells that the initial flash splits into gas
/// and liquid. For each region, a warning gives the depth range of those cells
/// and the range of their smaller phase's share of the hydrocarbon moles,
/// ignoring shares under 0.1%.
///
/// \param[in] checkRegions    Zero-based equilibration region of each checked
///                            cell, or -1, see
///                            InitialStateComputer::twoPhaseCheckRegions().
/// \param[in] cellCenterDepth Depth of each cell centre.
/// \param[in] liquidFraction  Liquid mole fraction of a checked cell's
///                            hydrocarbon after the initial flash, 0 or 1 when
///                            it stays one phase, given the cell index.
/// \param[in] numRegions      Number of equilibration regions.
/// \param[in] comm            Communicator for parallel runs.
template <class Scalar, class LiquidFraction>
void reportTwoPhaseCells(const std::vector<int>& checkRegions,
                         const std::vector<Scalar>& cellCenterDepth,
                         const LiquidFraction& liquidFraction,
                         const std::size_t numRegions,
                         const Parallel::Communication& comm)
{
    // The smallest mole fraction of the smaller phase that is reported. Gas
    // just above a saturated gas-oil contact lies slightly below its dew point
    // and condenses a trace of liquid well under it.
    constexpr Scalar minReportedFraction{1.0e-3};

    // Ranges of the depth and of the smaller phase's mole fraction of the split
    // cells of each region, over all processes. A range is unaffected by the
    // cells that several processes hold.
    std::vector<Scalar> shallowest(numRegions, std::numeric_limits<Scalar>::max());
    std::vector<Scalar> deepest(numRegions, std::numeric_limits<Scalar>::lowest());
    std::vector<Scalar> leastFraction(numRegions, std::numeric_limits<Scalar>::max());
    std::vector<Scalar> mostFraction(numRegions, std::numeric_limits<Scalar>::lowest());
    for (std::size_t cell = 0; cell < checkRegions.size(); ++cell) {
        if (checkRegions[cell] < 0) {
            continue;
        }
        const Scalar liquid = liquidFraction(cell);
        const Scalar fraction = std::min(liquid, Scalar{1} - liquid);
        // Negated so that a NaN fraction is skipped too.
        if (!(fraction >= minReportedFraction)) {
            continue;
        }
        const auto r = static_cast<std::size_t>(checkRegions[cell]);
        const Scalar depth = cellCenterDepth[cell];
        shallowest[r] = std::min(shallowest[r], depth);
        deepest[r] = std::max(deepest[r], depth);
        leastFraction[r] = std::min(leastFraction[r], fraction);
        mostFraction[r] = std::max(mostFraction[r], fraction);
    }
    const auto count = static_cast<int>(numRegions);
    comm.min(shallowest.data(), count);
    comm.max(deepest.data(), count);
    comm.min(leastFraction.data(), count);
    comm.max(mostFraction.data(), count);

    // A single depth needs no range.
    const auto depthRange = [](const Scalar top, const Scalar bottom) {
        const auto shallow = fmt::format("{:.2f} m", top);
        const auto deep = fmt::format("{:.2f} m", bottom);
        return (shallow == deep) ? "at " + shallow : "between " + shallow + " and " + deep;
    };
    for (std::size_t r = 0; r < numRegions; ++r) {
        if (shallowest[r] > deepest[r]) {
            continue;
        }
        // A single share needs no range. A share lies between the cut-off and
        // one half, so it cannot round to 0% or 100%.
        const auto least = fmt::format("{:.3g}%", 100 * leastFraction[r]);
        const auto most = fmt::format("{:.3g}%", 100 * mostFraction[r]);
        OpmLog::warning(fmt::format("Equilibration region {}: cells {} split into gas and "
                                    "liquid at their initial pressure, with the smaller phase "
                                    "holding {} of the hydrocarbon moles. With EQUIL "
                                    "item 10 = 1, that pressure comes from the density of a "
                                    "single phase, so the gas and liquid in these cells are "
                                    "not in hydrostatic equilibrium and may move up or down "
                                    "once the simulation starts.",
                                    r + 1,
                                    depthRange(shallowest[r], deepest[r]),
                                    (least == most) ? least : least + " to " + most));
    }
}

} // namespace Opm::EQUIL::Comp

#endif // OPM_INIT_STATE_EQUIL_COMP_HPP
