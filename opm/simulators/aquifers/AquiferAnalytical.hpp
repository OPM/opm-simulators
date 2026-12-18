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

#ifndef OPM_AQUIFERANALYTICAL_HEADER_INCLUDED
#define OPM_AQUIFERANALYTICAL_HEADER_INCLUDED

#include <dune/grid/common/partitionset.hh>

#include <opm/common/ErrorMacros.hpp>
#include <opm/common/OpmLog/OpmLog.hpp>

#include <opm/input/eclipse/EclipseState/Aquifer/Aquancon.hpp>

#include <fmt/format.h>

#include <opm/material/common/MathToolbox.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>
#include <opm/material/fluidstates/BlackOilFluidState.hpp>

#include <opm/models/blackoil/blackoilproperties.hh>
#include <opm/models/utils/basicproperties.hh>

#include <opm/output/data/Aquifer.hpp>

#include <opm/simulators/aquifers/AquiferGridUtils.hpp>
#include <opm/simulators/aquifers/AquiferInterface.hpp>
#include <opm/simulators/utils/DeferredLoggingErrorHelpers.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <set>
#include <vector>

namespace Opm
{
template <typename TypeTag>
class AquiferAnalytical : public AquiferInterface<TypeTag>
{
public:
    using Simulator = GetPropType<TypeTag, Properties::Simulator>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using ElementContext = GetPropType<TypeTag, Properties::ElementContext>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using BlackoilIndices = GetPropType<TypeTag, Properties::Indices>;
    using RateVector = GetPropType<TypeTag, Properties::RateVector>;
    using IntensiveQuantities = GetPropType<TypeTag, Properties::IntensiveQuantities>;
    using ElementMapper = GetPropType<TypeTag, Properties::ElementMapper>;
    using MaterialLaw = GetPropType<TypeTag, Properties::MaterialLaw>;

    static constexpr EnergyModules energyModuleType = getPropValue<TypeTag, Properties::EnergyModuleType>();
    static constexpr bool enableBrine = getPropValue<TypeTag, Properties::EnableBrine>();
    enum { enableVapwat = getPropValue<TypeTag, Properties::EnableVapwat>() };
    enum { has_disgas_in_water = getPropValue<TypeTag, Properties::EnableDisgasInWater>() };
    static constexpr bool enableSolvent = getPropValue<TypeTag, Properties::EnableSolvent>();

    static_assert(Concepts::HasBlackoilComponents<FluidSystem>,
                  "Analytic aquifers need the black-oil components");

    enum { enableSaltPrecipitation = getPropValue<TypeTag, Properties::EnableSaltPrecipitation>() };

    using Eval = GetPropType<TypeTag, Properties::Evaluation>;

    static constexpr int numEq = BlackoilIndices::numEq;

    using FluidState = BlackOilFluidState<Eval,
                                          FluidSystem,
                                          energyModuleType != EnergyModules::NoTemperature,
                                          energyModuleType == EnergyModules::FullyImplicitThermal,
                                          BlackoilIndices::gasEnabled,
                                          enableVapwat,
                                          enableBrine,
                                          enableSaltPrecipitation,
                                          has_disgas_in_water,
                                          enableSolvent,
                                          BlackoilIndices::numPhases>;

    // Constructor
    AquiferAnalytical(const int aqID,
                      const std::vector<Aquancon::AquancCell>& connections,
                      const Simulator& simulator)
        : AquiferInterface<TypeTag>(aqID, simulator)
        , leaf_(aquiferConnectionsOnLeaf(connections, simulator))
        , connections_(leaf_.connections)
        , numDeckConnections_(connections.size())
    {
        this->initializeConnectionMappings();
    }

    void computeFaceAreaFraction(const std::vector<Scalar>& total_face_area) override
    {
        assert (total_face_area.size() >= static_cast<typename std::vector<Scalar>::size_type>(this->aquiferID()));

        const auto tfa = total_face_area[this->aquiferID() - 1];
        const auto eps_sqrt = std::sqrt(std::numeric_limits<Scalar>::epsilon());

        if (tfa < eps_sqrt) {
            this->alphai_.assign(this->size(), Scalar{0});
        }
        else {
            std::ranges::transform(this->faceArea_connected_, this->alphai_.begin(),
                                   [tfa](const Scalar area)
                                   { return area / tfa; });
        }

        this->area_fraction_ = this->totalFaceArea() / tfa;
    }

    Scalar totalFaceArea() const override
    {
        return this->total_face_area_;
    }

    void initFromRestart(const data::Aquifers& aquiferSoln) override
    {
        auto xaqPos = aquiferSoln.find(this->aquiferID());
        if (xaqPos == aquiferSoln.end())
            return;

        this->assignRestartData(xaqPos->second);

        this->W_flux_ = xaqPos->second.volume * this->area_fraction_;
        this->pa0_ = xaqPos->second.initPressure;

        this->solution_set_from_restart_ = true;
    }

    void initialSolutionApplied() override
    {
        initQuantities();
    }

    void beginTimeStep() override
    {
        ElementContext elemCtx(this->simulator_);
        OPM_BEGIN_PARALLEL_TRY_CATCH();

        for (const auto& elem : elements(this->simulator_.gridView())) {
            elemCtx.updatePrimaryStencil(elem);

            const int cellIdx = elemCtx.globalSpaceIndex(0, 0);
            const int idx = cellToConnectionIdx_[cellIdx];
            if (idx < 0)
                continue;

            elemCtx.updateIntensiveQuantities(0);
            const auto& iq = elemCtx.intensiveQuantities(0, 0);
            pressure_previous_[idx] = getValue(iq.fluidState().pressure(this->phaseIdx_()));
            krFull_[idx] = this->fullSaturationRelativePermeability
                (iq, cellIdx, this->connections_[idx].face_dir);
        }

        OPM_END_PARALLEL_TRY_CATCH("AquiferAnalytical::beginTimeStep() failed: ",
                                   this->simulator_.vanguard().grid().comm());
    }

    // Tracer assembly only: scalar readout after the flow step. Never call
    // calculateInflowRate() here (mutates Carter–Tracy state after endTimeStep).
    Scalar cachedConnectionInfluxRate(unsigned cellIdx) const override
    {
        const int idx = this->cellToConnectionIdx_[cellIdx];
        if (idx < 0) {
            return Scalar{0};
        }

        return getValue(this->Qai_[idx]);
    }

    /*!
     * \brief Add the flow between a cell and the aquifer to the cell's rates.
     *
     * The rate q follows from the pressure difference. If q < 0, the flow
     * goes from the cell into the aquifer and the cell is upstream: q is
     * multiplied by relativePermeabilityFraction(), and stops when the
     * aquifer's phase is immobile in the cell. If q > 0, the flow from the
     * aquifer into the cell is not scaled.
     */
    void addToSource(RateVector& rates,
                     const unsigned cellIdx,
                     const unsigned timeIdx) override
    {
        const auto& model = this->simulator_.model();

        const int idx = this->cellToConnectionIdx_[cellIdx];
        if (idx < 0)
            return;

        const auto& intQuants = model.intensiveQuantities(cellIdx, timeIdx);

        // This is the pressure at td + dt
        this->updateCellPressure(this->pressure_current_, idx, intQuants);
        this->calculateInflowRate(idx, this->simulator_);

        // For flow into the aquifer the cell is upstream, so its relative
        // permeability limits the rate.
        if (this->Qai_[idx] < 0) {
            this->Qai_[idx] *= this->relativePermeabilityFraction(intQuants, idx);
        }

        // Qai_[idx] is Evaluation: must not pass through getValue() or Newton loses
        // pressure derivatives and the aquifer source becomes explicit.
        rates[BlackoilIndices::conti0EqIdx + this->activeCompIdx_]
            += this->Qai_[idx] / model.dofTotalVolume(cellIdx);

        if constexpr (energyModuleType == EnergyModules::FullyImplicitThermal) {
            auto fs = intQuants.fluidState();
            if (this->Ta0_.has_value() && this->Qai_[idx] > 0)
            {
                fs.setTemperature(this->Ta0_.value());
                typedef typename std::decay<decltype(fs)>::type::ValueType FsValueType;
                typename FluidSystem::template ParameterCache<FsValueType> paramCache;
                const unsigned pvtRegionIdx = intQuants.pvtRegionIndex();
                paramCache.setPvtRegionIndex(pvtRegionIdx);
                paramCache.updatePhase(fs, this->phaseIdx_());
                const auto& h = FluidSystem::enthalpy(fs, paramCache, this->phaseIdx_());
                fs.setEnthalpy(this->phaseIdx_(), h);
            }
            rates[BlackoilIndices::contiEnergyEqIdx]
            += this->Qai_[idx] * fs.enthalpy(this->phaseIdx_()) * FluidSystem::referenceDensity(this->phaseIdx_(), intQuants.pvtRegionIndex()) / model.dofTotalVolume(cellIdx);

        }
    }

    std::size_t size() const
    {
        return this->connections_.size();
    }

    template<class Serializer>
    void serializeOp(Serializer& serializer)
    {
        serializer(pressure_previous_);
        serializer(pressure_current_);
        serializer(Qai_);
        serializer(rhow_);
        serializer(W_flux_);
    }

    bool operator==(const AquiferAnalytical& rhs) const
    {
        return this->pressure_previous_ == rhs.pressure_previous_ &&
               this->pressure_current_ == rhs.pressure_current_ &&
               this->Qai_ == rhs.Qai_ &&
               this->rhow_ == rhs.rhow_ &&
               this->W_flux_ == rhs.W_flux_;
    }

protected:
    virtual void assignRestartData(const data::AquiferData& xaq) = 0;
    virtual void calculateInflowRate(int idx, const Simulator& simulator) = 0;
    virtual void calculateAquiferCondition() = 0;
    virtual void calculateAquiferConstants() = 0;
    virtual Scalar aquiferDepth() const = 0;

    Scalar gravity_() const
    {
        return this->simulator_.problem().gravity()[2];
    }

    void initQuantities()
    {
        // We reset the cumulative flux at the start of any simulation, so, W_flux = 0
        if (! this->solution_set_from_restart_) {
            W_flux_ = Scalar{0};
        }

        this->initializeConnectionDepths();
        this->calculateAquiferCondition();
        this->calculateAquiferConstants();

        this->pressure_previous_.resize(this->size(), Scalar{0});
        this->pressure_current_.resize(this->size(), Scalar{0});
        this->Qai_.resize(this->size(), Scalar{0});
        this->krFull_.resize(this->size(), Scalar{0});
    }

    /*!
     * \brief Relative permeability of the aquifer's phase in a cell full of that phase.
     *
     * \param intQuants Intensive quantities of the cell.
     * \param cellIdx Index of the cell.
     * \param faceDir Face of the cell connected to the aquifer. It selects the
     *                directional saturation functions, if the deck has them.
     * \return Relative permeability of the aquifer's phase at a saturation of
     *         one, the other phases at zero.
     */
    Scalar fullSaturationRelativePermeability(const IntensiveQuantities& intQuants,
                                              const unsigned cellIdx,
                                              const FaceDir::DirEnum faceDir) const
    {
        const unsigned aquiferPhase = this->phaseIdx_();

        auto fs = intQuants.fluidState();
        for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
            if (FluidSystem::phaseIsActive(phaseIdx)) {
                fs.setSaturation(phaseIdx, phaseIdx == aquiferPhase ? 1.0 : 0.0);
            }
        }

        std::array<Scalar, FluidSystem::numPhases> kr{};
        MaterialLaw::relativePermeabilities
            (kr, this->simulator_.problem().materialLawParams(cellIdx, faceDir), fs);

        return kr[aquiferPhase];
    }

    /*!
     * \brief Relative permeability of the aquifer's phase in a connected cell,
     *        divided by its value in a cell full of that phase.
     *
     * The inflow rate is that of a connection full of the phase, also if the
     * cell's table ends below one.
     *
     * The relative permeability is taken as the cell's mobility times its
     * viscosity. Where a module multiplies the mobility by another factor, such
     * as the polymer viscosity and resistance factors, foam, or the effective
     * water viscosity of the CO2 and H2 solvent models, the fraction includes
     * that factor.
     *
     * \param intQuants Intensive quantities of the cell.
     * \param idx Index of the connection.
     * \return The fraction, with the derivatives of the cell's mobility. Zero
     *         if the phase has no relative permeability in the full cell.
     */
    Eval relativePermeabilityFraction(const IntensiveQuantities& intQuants,
                                      const int idx) const
    {
        const unsigned aquiferPhase = this->phaseIdx_();

        // Zero relative permeability at full saturation, for instance from an
        // end point scaled to zero, makes the phase immobile in this cell:
        // nothing flows into the aquifer.
        if (this->krFull_[idx] <= 0) {
            return 0.0;
        }

        return intQuants.mobility(aquiferPhase, this->connections_[idx].face_dir)
            * intQuants.fluidState().viscosity(aquiferPhase)
            / this->krFull_[idx];
    }

    void updateCellPressure(std::vector<Eval>& pressure_water,
                            const int idx,
                            const IntensiveQuantities& intQuants)
    {
        const auto& fs = intQuants.fluidState();
        pressure_water.at(idx) = fs.pressure(this->phaseIdx_());
    }

    void updateCellPressure(std::vector<Scalar>& pressure_water,
                            const int idx,
                            const IntensiveQuantities& intQuants)
    {
        const auto& fs = intQuants.fluidState();
        pressure_water.at(idx) = fs.pressure(this->phaseIdx_()).value();
    }

    void initializeConnectionMappings()
    {
        this->alphai_.resize(this->size(), 1.0);
        this->faceArea_connected_.resize(this->size(), Scalar{0});

        // total_face_area_ is the sum of the areas connected to an aquifer
        this->total_face_area_ = Scalar{0};
        this->cellToConnectionIdx_.resize(this->simulator_.gridView().size(/*codim=*/0), -1);
        const auto& gridView = this->simulator_.vanguard().gridView();
        auto resolved = std::set<std::size_t>{};
        for (std::size_t idx = 0; idx < this->size(); ++idx) {
            const int cell_index = this->cellIndex_(idx);
            if (cell_index < 0) {
                continue;
            }
            resolved.insert(this->leaf_.origin[idx]);

            auto elemIt = gridView.template begin</*codim=*/ 0>();
            std::advance(elemIt, cell_index);

            // The global_index is not part of this grid
            if (elemIt->partitionType() != Dune::InteriorEntity) {
                continue;
            }

            this->cellToConnectionIdx_[cell_index] = idx;
        }

        // A connection on no leaf cell (a refined host without a child face on
        // its side) would otherwise drop out without a trace.
        {
            const auto& comm = this->simulator_.vanguard().grid().comm();
            const auto found = comm.sum(static_cast<int>(resolved.size()));
            const auto deck = static_cast<int>(this->numDeckConnections_);
            if ((found < deck) && (comm.rank() == 0)) {
                OpmLog::warning(fmt::format
                                ("Analytical aquifer {}: {} of {} AQUANCON connection(s) name a "
                                 "cell that is not in the simulation grid and are dropped. "
                                 "A refined host with no child face on that side is the usual cause. "
                                 "{}",
                                 this->aquiferID(), deck - found, deck,
                                 (found == 0)
                                 ? "No connection is left, so this aquifer contributes nothing."
                                 : "The aquifer acts through the connections that remain."));
            }
        }

        // Translate the C face tag into the enum used by opm-parser's TransMult class
        FaceDir::DirEnum faceDirection;

        // Get areas for all connections
        const auto& elemMapper = this->simulator_.model().dofMapper();
        for (const auto& elem : elements(gridView)) {
            const unsigned cell_index = elemMapper.index(elem);
            const int idx = this->cellToConnectionIdx_[cell_index];

            // Only deal with connections given by the aquifer
            if (idx < 0) {
                continue;
            }

            for (const auto& intersection : intersections(gridView, elem)) {
                // Only deal with grid boundaries
                if (! intersection.boundary()) {
                    continue;
                }

                switch (intersection.indexInInside()) {
                case 0:
                    faceDirection = FaceDir::XMinus;
                    break;
                case 1:
                    faceDirection = FaceDir::XPlus;
                    break;
                case 2:
                    faceDirection = FaceDir::YMinus;
                    break;
                case 3:
                    faceDirection = FaceDir::YPlus;
                    break;
                case 4:
                    faceDirection = FaceDir::ZMinus;
                    break;
                case 5:
                    faceDirection = FaceDir::ZPlus;
                    break;
                default:
                    OPM_THROW(std::logic_error,
                              "Internal error in initialization of aquifer.");
                }

                if (faceDirection == this->connections_[idx].face_dir) {
                    this->faceArea_connected_[idx] = this->connections_[idx].influx_coeff;
                    break;
                }
            }

            this->total_face_area_ += this->faceArea_connected_.at(idx);
        }
    }

    void initializeConnectionDepths()
    {
        this->cell_depth_.resize(this->size(), this->aquiferDepth());

        const auto& gridView = this->simulator_.vanguard().gridView();
        for (std::size_t idx = 0; idx < this->size(); ++idx) {
            const int cell_index = this->cellIndex_(idx);
            if (cell_index < 0) {
                continue;
            }

            auto elemIt = gridView.template begin</*codim=*/ 0>();
            std::advance(elemIt, cell_index);

            // The global_index is not part of this grid
            if (elemIt->partitionType() != Dune::InteriorEntity) {
                continue;
            }

            this->cell_depth_.at(idx) = this->simulator_.vanguard().cellCenterDepth(cell_index);
        }
    }

    // This function is for calculating the aquifer properties from equilibrium state with the reservoir
    Scalar calculateReservoirEquilibrium()
    {
        // Since the global_indices are the reservoir index, we just need to extract the fluidstate at those indices
        std::vector<Scalar> pw_aquifer;
        Scalar water_pressure_reservoir;

        ElementContext elemCtx(this->simulator_);
        const auto& gridView = this->simulator_.gridView();
        for (const auto& elem : elements(gridView)) {
            elemCtx.updatePrimaryStencil(elem);

            const auto cellIdx = elemCtx.globalSpaceIndex(/*spaceIdx=*/0, /*timeIdx=*/0);
            const auto idx = this->cellToConnectionIdx_[cellIdx];
            if (idx < 0)
                continue;

            elemCtx.updatePrimaryIntensiveQuantities(/*timeIdx=*/0);
            const auto& iq0 = elemCtx.intensiveQuantities(/*spaceIdx=*/0, /*timeIdx=*/0);
            const auto& fs = iq0.fluidState();

            water_pressure_reservoir = fs.pressure(this->phaseIdx_()).value();
            const auto water_density = fs.density(this->phaseIdx_());

            const auto gdz =
                this->gravity_() * (this->cell_depth_[idx] - this->aquiferDepth());

            pw_aquifer.push_back(this->alphai_[idx] *
                (water_pressure_reservoir - water_density.value()*gdz));
        }

        // We take the average of the calculated equilibrium pressures.
        const auto& comm = this->simulator_.vanguard().grid().comm();

        Scalar vals[2];
        vals[0] = std::accumulate(this->alphai_.begin(), this->alphai_.end(), Scalar{0});
        vals[1] = std::accumulate(pw_aquifer.begin(), pw_aquifer.end(), Scalar{0});

        comm.sum(vals, 2);

        return vals[1] / vals[0];
    }

    LeafAquiferConnections leaf_;
    const std::vector<Aquancon::AquancCell>& connections_;
    std::size_t numDeckConnections_{};

    int cellIndex_(const std::size_t idx) const
    {
        return (this->leaf_.leafCell[idx] >= 0)
            ? this->leaf_.leafCell[idx]
            : this->simulator_.vanguard().compressedIndex(this->connections_[idx].global_index);
    }

    // Active component index of the aquifer's phase, for offsetting conti0EqIdx.
    const int activeCompIdx_{FluidSystem::canonicalToActiveCompIdx(
        FluidSystem::solventComponentIndex(this->phaseIdx_()))};

    // Grid variables
    std::vector<Scalar> faceArea_connected_;
    std::vector<int> cellToConnectionIdx_;

    // Quantities at each grid id
    std::vector<Scalar> cell_depth_;
    std::vector<Scalar> pressure_previous_;
    std::vector<Eval> pressure_current_;
    std::vector<Eval> Qai_;
    std::vector<Scalar> alphai_;

    // Relative permeability of the aquifer's phase in each connected cell when
    // full of that phase. Set at the start of each time step, after the update
    // of the hysteresis parameters, which then stay fixed during the step.
    std::vector<Scalar> krFull_;

    Scalar Tc_{}; // Time constant
    Scalar pa0_{}; // initial aquifer pressure
    std::optional<Scalar> Ta0_{}; // initial aquifer temperature
    Scalar rhow_{};

    Scalar total_face_area_{};
    Scalar area_fraction_{Scalar{1}};

    Eval W_flux_;

    bool solution_set_from_restart_ {false};
    bool has_active_connection_on_proc_{false};
};

} // namespace Opm

#endif
