/*
  Copyright (C) 2020 Equinor ASA
  Copyright (C) 2020 SINTEF Digital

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

#ifndef OPM_AQUIFERNUMERICAL_HEADER_INCLUDED
#define OPM_AQUIFERNUMERICAL_HEADER_INCLUDED

#include <dune/grid/common/partitionset.hh>

#include <opm/input/eclipse/EclipseState/Aquifer/NumericalAquifer/SingleNumericalAquifer.hpp>

#include <opm/material/common/MathToolbox.hpp>
#include <opm/material/densead/Evaluation.hpp>

#include <opm/output/data/Aquifer.hpp>

#include <opm/simulators/aquifers/AquiferInterface.hpp>
#include <opm/simulators/utils/DeferredLoggingErrorHelpers.hpp>

#include <algorithm>
#include <cstddef>
#include <unordered_set>
#include <utility>
#include <vector>

namespace Opm
{
template <typename TypeTag>
class AquiferNumerical : public AquiferInterface<TypeTag>
{
public:
    using BlackoilIndices = GetPropType<TypeTag, Properties::Indices>;
    using ElementContext = GetPropType<TypeTag, Properties::ElementContext>;
    using ExtensiveQuantities = GetPropType<TypeTag, Properties::ExtensiveQuantities>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using GridView = GetPropType<TypeTag, Properties::GridView>;
    using EntitySeed = typename GridView::Grid::template Codim<0>::EntitySeed;
    using IntensiveQuantities = GetPropType<TypeTag, Properties::IntensiveQuantities>;
    using MaterialLaw = GetPropType<TypeTag, Properties::MaterialLaw>;
    using Simulator = GetPropType<TypeTag, Properties::Simulator>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

    enum { dimWorld = GridView::dimensionworld };
    enum { numPhases = FluidSystem::numPhases };
    static constexpr int numEq = BlackoilIndices::numEq;
    static constexpr bool hasInvB
        = requires(const typename IntensiveQuantities::FluidState& fs) { fs.invB(0u); };

    using Eval = GetPropType<TypeTag, Properties::Evaluation>;
    using Toolbox = MathToolbox<Eval>;

    using typename AquiferInterface<TypeTag>::RateVector;

    // Constructor
    AquiferNumerical(const SingleNumericalAquifer& aquifer,
                     const Simulator& simulator)
        : AquiferInterface<TypeTag>(aquifer.id(), simulator)
        , flux_rate_      (0.0)
        , cumulative_flux_(0.0)
        , init_pressure_  (aquifer.numCells(), 0.0)
    {
        const auto& vanguard = simulator.vanguard();

        for (std::size_t idx = 0; idx < aquifer.numCells(); ++idx) {
            const int compressed_idx
                = vanguard.compressedIndexForInterior(aquifer.getCellPrt(idx)->global_index);
            if (compressed_idx < 0) {
                continue;
            }

            this->interior_cells_.emplace_back(static_cast<unsigned>(compressed_idx), idx);
            if (idx == 0) {
                // Find the first cell's element once; the flux is computed on its faces.
                const auto& dof_mapper = simulator.model().dofMapper();
                for (const auto& elem : elements(simulator.gridView(), Dune::Partitions::interior)) {
                    if (static_cast<int>(dof_mapper.index(elem)) == compressed_idx) {
                        this->first_cell_seed_ = elem.seed();
                        this->connects_to_reservoir_ = true;
                        break;
                    }
                }
            }
        }
        // Grid order, so that the pressure is summed as in a loop over the grid.
        std::ranges::sort(this->interior_cells_);

        // Overlap cells count, since the first aquifer cell may be interior while
        // its connection cell is not.
        for (const auto& connection : aquifer.connections()) {
            const int compressed_idx = vanguard.compressedIndex(connection.global_index);
            if (compressed_idx >= 0) {
                this->connection_cells_.insert(static_cast<unsigned>(compressed_idx));
            }
        }
    }

    static AquiferNumerical serializationTestObject(const Simulator& simulator)
    {
        AquiferNumerical result({}, simulator);
        result.flux_rate_ = 1.0;
        result.cumulative_flux_ = 2.0;
        result.init_pressure_ = {3.0, 4.0};
        result.pressure_ = 5.0;

        return result;
    }

    void initFromRestart(const data::Aquifers& aquiferSoln) override
    {
        auto xaqPos = aquiferSoln.find(this->aquiferID());
        if (xaqPos == aquiferSoln.end())
            return;

        if (this->connects_to_reservoir_) {
            this->cumulative_flux_ = xaqPos->second.volume;
        }

        if (const auto* aqData = xaqPos->second.typeData.template get<data::AquiferType::Numerical>();
            aqData != nullptr)
        {
            this->init_pressure_.resize(aqData->initPressure.size());
            std::ranges::copy(aqData->initPressure, this->init_pressure_.begin());
        }

        this->solution_set_from_restart_ = true;
    }

    void beginTimeStep() override {}
    void addToSource(RateVector&, const unsigned, const unsigned) override {}

    void endTimeStep() override
    {
        this->pressure_ = this->calculateAquiferPressure();
        this->flux_rate_ = this->calculateAquiferFluxRate();
        this->cumulative_flux_ += this->flux_rate_ * this->simulator_.timeStepSize();
    }

    data::AquiferData aquiferData() const override
    {
        data::AquiferData data;
        data.aquiferID = this->aquiferID();
        data.pressure = this->pressure_;
        data.fluxRate = this->flux_rate_;
        data.volume = this->cumulative_flux_;

        auto* aquNum = data.typeData.template create<data::AquiferType::Numerical>();
        aquNum->initPressure.resize(this->init_pressure_.size());
        std::ranges::copy(this->init_pressure_, aquNum->initPressure.begin());

        return data;
    }

    void initialSolutionApplied() override
    {
        if (this->solution_set_from_restart_) {
            return;
        }

        this->pressure_ = this->calculateAquiferPressure(this->init_pressure_);
        this->flux_rate_ = 0.;
        this->cumulative_flux_ = 0.;
    }

    void computeFaceAreaFraction(const std::vector<Scalar>& /*total_face_area*/) override
    {}

    Scalar totalFaceArea() const override
    {
        return 1.0;
    }

    template<class Serializer>
    void serializeOp(Serializer& serializer)
    {
        serializer(flux_rate_);
        serializer(cumulative_flux_);
        serializer(init_pressure_);
        serializer(pressure_);
    }

    bool operator==(const AquiferNumerical& rhs) const
    {
        return this->flux_rate_ == rhs.flux_rate_ &&
               this->cumulative_flux_ == rhs.cumulative_flux_ &&
               this->init_pressure_ == rhs.init_pressure_ &&
               this->pressure_ == rhs.pressure_;
    }

    Scalar cumulativeFlux() const
    {
        return this->cumulative_flux_;
    }

private:
    Scalar calculateAquiferPressure() const
    {
        auto capture = std::vector<Scalar>(this->init_pressure_.size(), 0.0);
        return this->calculateAquiferPressure(capture);
    }

    Scalar calculateAquiferPressure(std::vector<Scalar>& cell_pressure) const
    {
        Scalar sum_pressure_watervolume = 0.;
        Scalar sum_watervolume = 0.;

        const auto& model = this->simulator_.model();
        OPM_BEGIN_PARALLEL_TRY_CATCH();

        for (const auto& [cell_index, idx] : this->interior_cells_) {
            const auto& iq0 = model.intensiveQuantities(cell_index, /*timeIdx=*/0);
            const auto& fs = iq0.fluidState();

            // TODO: the porosity of the cells are still wrong for numerical aquifer cells
            // Because the dofVolume still based on the grid information.
            // The pore volume is correct. Extra efforts will be done to get sensible porosity value here later.
            const Scalar water_saturation = fs.saturation(this->phaseIdx_()).value();
            const Scalar porosity = iq0.porosity().value();
            const Scalar volume = model.dofTotalVolume(cell_index);
            // TODO: not sure we should use water pressure here
            const Scalar water_pressure_reservoir = fs.pressure(this->phaseIdx_()).value();
            const Scalar water_volume = volume * porosity * water_saturation;
            sum_pressure_watervolume += water_volume * water_pressure_reservoir;
            sum_watervolume += water_volume;

            cell_pressure[idx] = water_pressure_reservoir;
        }
        OPM_END_PARALLEL_TRY_CATCH("AquiferNumerical::calculateAquiferPressure() failed: ",
                                   this->simulator_.vanguard().grid().comm());
        const auto& comm = this->simulator_.vanguard().grid().comm();
        comm.sum(&sum_pressure_watervolume, 1);
        comm.sum(&sum_watervolume, 1);

        // Ensure all processes have same notion of the aquifer cells' pressure values.
        comm.sum(cell_pressure.data(), cell_pressure.size());

        return sum_pressure_watervolume / sum_watervolume;
    }

    template <class ElemCtx>
    Scalar getWaterFlux(const ElemCtx& elem_ctx, unsigned face_idx) const
    {
        const auto& exQuants = elem_ctx.extensiveQuantities(face_idx, /*timeIdx*/ 0);
        const Scalar water_flux = Toolbox::value(exQuants.volumeFlux(this->phaseIdx_()));
        return water_flux;
    }

    template <class ElemCtx>
    Scalar inverseFormationVolumeFactor(const ElemCtx& elem_ctx, const std::size_t dof_idx) const
    {
        // Bound first so that fs stays valid if intensiveQuantities() returns by value.
        const auto& iq = elem_ctx.intensiveQuantities(dof_idx, /*timeIdx*/ 0);
        const auto& fs = iq.fluidState();
        if constexpr (hasInvB) {
            return Toolbox::value(fs.invB(this->phaseIdx_()));
        } else {
            // Water density at surface conditions comes from DENSITY.
            const auto& density
                = this->simulator_.vanguard().eclState().getTableManager().getDensityTable();
            const auto region
                = this->simulator_.problem().pvtRegionIndex(elem_ctx, dof_idx, /*timeIdx*/ 0);
            return Toolbox::value(fs.density(this->phaseIdx_())) / density[region].water;
        }
    }

    Scalar calculateAquiferFluxRate() const
    {
        Scalar aquifer_flux = 0.0;

        if (! this->connects_to_reservoir_) {
            return aquifer_flux;
        }

        // we only need the first aquifer cell
        const auto elem = this->simulator_.vanguard().grid().entity(this->first_cell_seed_);
        ElementContext elem_ctx(this->simulator_);
        elem_ctx.updateStencil(elem);
        const std::size_t num_interior_faces = elem_ctx.numInteriorFaces(/*timeIdx*/ 0);
        const auto& stencil = elem_ctx.stencil(0);
        elem_ctx.updateAllIntensiveQuantities();
        elem_ctx.updateAllExtensiveQuantities();

        for (std::size_t face_idx = 0; face_idx < num_interior_faces; ++face_idx) {
            const auto& face = stencil.interiorFace(face_idx);
            // dof index
            const std::size_t i = face.interiorIndex();
            const std::size_t j = face.exteriorIndex();
            // compressed index
            // const std::size_t I = stencil.globalSpaceIndex(i);
            const std::size_t J = stencil.globalSpaceIndex(j);

            // ANQR and ANQT only include AQUCON connections, not other
            // reservoir neighbours or internal aquifer connections.
            if (!this->connection_cells_.contains(J)) {
                continue;
            }

            const Scalar water_flux = getWaterFlux(elem_ctx,face_idx);
            const std::size_t up_id = water_flux >= 0.0 ? i : j;
            const Scalar invB = this->inverseFormationVolumeFactor(elem_ctx, up_id);
            const Scalar face_area = face.area();
            aquifer_flux += water_flux * invB * face_area;
        }

        return aquifer_flux;
    }

    Scalar flux_rate_; // aquifer influx rate
    Scalar cumulative_flux_; // cumulative aquifer influx
    std::vector<Scalar> init_pressure_{};
    Scalar pressure_; // aquifer pressure
    bool solution_set_from_restart_ {false};
    bool connects_to_reservoir_ {false};
    EntitySeed first_cell_seed_ {}; // element of the first aquifer cell, if connects_to_reservoir_

    // Interior aquifer cells of this process: local index and aquifer cell index.
    std::vector<std::pair<unsigned, std::size_t>> interior_cells_;
    // Local indices of the reservoir cells that AQUCON connects to.
    std::unordered_set<unsigned> connection_cells_;
};

} // namespace Opm

#endif
