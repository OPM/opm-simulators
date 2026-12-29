/*
  Copyright 2016 SINTEF ICT, Applied Mathematics.
  Copyright 2016 - 2017 Statoil ASA.
  Copyright 2017 Dr. Blatt - HPC-Simulation-Software & Services
  Copyright 2016 - 2018 IRIS AS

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

#ifndef OPM_BLACKOILWELLMODEL_HEADER_INCLUDED
#define OPM_BLACKOILWELLMODEL_HEADER_INCLUDED

#include <dune/common/fmatrix.hh>

#include <dune/istl/matrixmatrix.hh>

#include <opm/common/OpmLog/OpmLog.hpp>
#include <opm/common/utility/SparseTable.hpp>

#include <opm/input/eclipse/Schedule/Group/Group.hpp>
#include <opm/input/eclipse/Schedule/Group/GuideRate.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/Well/WellTestState.hpp>

#include <opm/material/densead/Math.hpp>

#include <opm/simulators/flow/countGlobalCells.hpp>
#include <opm/simulators/flow/FlowBaseVanguard.hpp>

#include <opm/simulators/linalg/matrixblock.hh>
#include <opm/simulators/linalg/system/SystemTypes.hpp>
#include <opm/simulators/linalg/BCRSMatrix.hpp>
#include <opm/simulators/linalg/BlockVector.hpp>

#include <opm/simulators/timestepping/SimulatorReport.hpp>
#include <opm/simulators/timestepping/gatherConvergenceReport.hpp>

#include <opm/simulators/utils/DeferredLogger.hpp>

#include <opm/simulators/wells/BlackoilWellModelGasLift.hpp>
#include <opm/simulators/wells/BlackoilWellModelGeneric.hpp>
#include <opm/simulators/wells/BlackoilWellModelGuideRates.hpp>
#include <opm/simulators/wells/BlackoilWellModelNetwork.hpp>
#include <opm/simulators/wells/BlackoilWellModelRescoup.hpp>
#include <opm/simulators/wells/GasLiftGroupInfo.hpp>
#include <opm/simulators/wells/GasLiftSingleWell.hpp>
#include <opm/simulators/wells/GasLiftSingleWellGeneric.hpp>
#include <opm/simulators/wells/GasLiftWellState.hpp>
#include <opm/simulators/wells/GroupStateHelper.hpp>
#include <opm/simulators/wells/GuideRateHandler.hpp>
#include <opm/simulators/wells/MultisegmentWell.hpp>
#include <opm/simulators/wells/ParallelWBPCalculation.hpp>
#include <opm/simulators/wells/ParallelWellInfo.hpp>
#include <opm/simulators/wells/PerforationData.hpp>
#include <opm/simulators/wells/RateConverter.hpp>
#include <opm/simulators/wells/RegionAverageCalculator.hpp>
#include <opm/simulators/wells/StandardWell.hpp>
#include <opm/simulators/wells/VFPInjProperties.hpp>
#include <opm/simulators/wells/VFPProdProperties.hpp>
#include <opm/simulators/wells/WGState.hpp>
#include <opm/simulators/wells/WellConnectionAuxiliaryModule.hpp>
#include <opm/simulators/wells/WellInterface.hpp>
#include <opm/simulators/wells/WellProdIndexCalculator.hpp>
#include <opm/simulators/wells/WellState.hpp>
#include <opm/simulators/wells/rescoup/RescoupProxy.hpp>

#include <cstddef>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

namespace Opm {

template<class Scalar> class BlackoilWellModelNldd;

#if COMPILE_GPU_BRIDGE
template<class Scalar> class WellContributions;
#endif

        /// Class for handling the blackoil well model.
        template<typename TypeTag>
        class BlackoilWellModel : public WellConnectionAuxiliaryModule<TypeTag, BlackoilWellModel<TypeTag>>
                                , public BlackoilWellModelGeneric<GetPropType<TypeTag, Properties::Scalar>,
                                                                  typename GetPropType<TypeTag, Properties::FluidSystem>::IndexTraitsType>
        {
        public:
            // ---------      Types      ---------
            using Grid = GetPropType<TypeTag, Properties::Grid>;
            using EquilGrid = GetPropType<TypeTag, Properties::EquilGrid>;
            using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
            using ElementContext = GetPropType<TypeTag, Properties::ElementContext>;
            using Indices = GetPropType<TypeTag, Properties::Indices>;
            using Simulator = GetPropType<TypeTag, Properties::Simulator>;
            using Scalar = GetPropType<TypeTag, Properties::Scalar>;
            using RateVector = GetPropType<TypeTag, Properties::RateVector>;
            using GlobalEqVector = GetPropType<TypeTag, Properties::GlobalEqVector>;
            using SparseMatrixAdapter = GetPropType<TypeTag, Properties::SparseMatrixAdapter>;
            using ModelParameters = BlackoilModelParameters<Scalar>;

            using WellConnectionModule = WellConnectionAuxiliaryModule<TypeTag, BlackoilWellModel<TypeTag>>;
            using IndexTraits = typename FluidSystem::IndexTraitsType;
            using GroupStateHelperType = GroupStateHelper<Scalar, IndexTraits>;

            constexpr static std::size_t pressureVarIndex = GetPropType<TypeTag, Properties::Indices>::pressureSwitchIdx;

            static const int numEq = Indices::numEq;
            static const int solventSaturationIdx = Indices::solventSaturationIdx;
            static constexpr bool has_solvent_ = getPropValue<TypeTag, Properties::EnableSolvent>();
            static constexpr bool has_polymer_ = getPropValue<TypeTag, Properties::EnablePolymer>();
            static constexpr EnergyModules energyModuleType_ = getPropValue<TypeTag, Properties::EnergyModuleType>();
            static constexpr bool has_energy_ = (energyModuleType_ == EnergyModules::FullyImplicitThermal);
            static constexpr bool has_micp_ = Indices::enableMICP;
            static constexpr bool has_geochem_ = getPropValue<TypeTag, Properties::EnableGeochemistry>();
            static constexpr bool has_bioeffects_ = getPropValue<TypeTag, Properties::EnableBioeffects>();

            // TODO: where we should put these types, WellInterface or Well Model?
            // or there is some other strategy, like TypeTag
            using VectorBlockType = Dune::FieldVector<Scalar, numEq>;
            using BVector = Opm::BlockVector<VectorBlockType>;

            using PolymerModule = BlackOilPolymerModule<TypeTag, has_polymer_>;
            using BioeffectsModule = BlackOilBioeffectsModule<TypeTag, has_bioeffects_>;

            // For the conversion between the surface volume rate and reservoir voidage rate
            using RateConverterType = RateConverter::
                SurfaceToReservoirVoidage<FluidSystem, std::vector<int> >;

            // For computing average pressured used by gpmaint
            using AverageRegionalPressureType = RegionAverageCalculator::
                AverageRegionalPressure<FluidSystem, std::vector<int> >;

            BlackoilWellModel(Simulator& simulator, const NewtonIterationContext& iter_ctx);

            void init();
            void initWellContainer(const int reportStepIdx) override;

            void beginEpisode()
            {
                OPM_TIMEBLOCK(beginEpsiode);
                beginReportStep(simulator_.episodeIndex());
            }

            void beginTimeStep();

            void updateFailed();

            void advanceTimeLevel();

            void beginIteration()
            {
                OPM_TIMEBLOCK(beginIteration);
                assemble(simulator_.timeStepSize());
            }

            void endIteration()
            { }

            void endTimeStep()
            {
                OPM_TIMEBLOCK(endTimeStep);
                timeStepSucceeded(simulator_.time(), simulator_.timeStepSize());
            }

            void endEpisode()
            {
                endReportStep();
            }

            void computeTotalRatesForDof(RateVector& rate,
                                         unsigned globalIdx) const;

            template <class Context>
            void computeTotalRatesForDof(RateVector& rate,
                                         const Context& context,
                                         unsigned spaceIdx,
                                         unsigned timeIdx) const;


            using WellInterfacePtr = std::unique_ptr<WellInterface<TypeTag>>;

            using BlackoilWellModelGeneric<Scalar, IndexTraits>::initFromRestartFile;
            void initFromRestartFile(const RestartValue& restartValues)
            {
                initFromRestartFile(restartValues,
                                    this->simulator_.vanguard().transferWTestState(),
                                    grid().size(0),
                                    this->simulator_.vanguard().enableDistributedWells());
            }

            using BlackoilWellModelGeneric<Scalar, IndexTraits>::prepareDeserialize;
            void prepareDeserialize(const int report_step)
            {
                prepareDeserialize(report_step, grid().size(0),
                                   this->simulator_.vanguard().enableDistributedWells());
            }

            data::Wells wellData() const
            {
                auto wsrpt = this->wellState()
                    .report(this->simulator_.vanguard().globalCell().data(),
                            [this](const std::size_t well_index)
                            { return this->wasDynamicallyShutThisTimeStep(well_index); },
                            this->rsConstInfo());

                BlackoilWellModelGuideRates(*this)
                    .assignWellGuideRates(wsrpt, this->reportStepIndex());

                this->assignWellTracerRates_(wsrpt);

                if constexpr (has_geochem_) {
                    this->assignWellSpeciesRates_(wsrpt);
                }

                if (const auto& rspec = eclState().runspec();
                    rspec.co2Storage() || rspec.h2Storage())
                {
                    // The gas reference density (surface condition) is the
                    // same for all PVT regions in CO2STORE/H2STORE runs so,
                    // for simplicity, we use region zero (0) here.

                    this->assignMassGasRate(wsrpt, FluidSystem::referenceDensity(FluidSystem::gasPhaseIdx, 0));
                }

                this->assignWellTargets(wsrpt);

                this->assignDynamicWellStatus(wsrpt);

                this->assignWellPerformanceEventTracker(wsrpt);

                // Assigning (a subset of the) property values in shut
                // connections should be the last step of wellData().
                this->assignShutConnections(wsrpt, this->reportStepIndex());

                return wsrpt;
            }

            data::WellBlockAveragePressures wellBlockAveragePressures() const
            {
                return this->wbp_.computeWellBlockAveragePressures(this->gravity_);
            }

#if COMPILE_GPU_BRIDGE
            // accumulate the contributions of all Wells in the WellContributions object
            void getWellContributions(WellContributions<Scalar>& x) const;
#endif

            // Check if well equations is converged.
            ConvergenceReport getWellConvergence(const std::vector<Scalar>& B_avg, const bool checkWellGroupControlsAndNetwork = false) const;

            const SimulatorReportSingle& lastReport() const;

            void addWellContributions(SparseMatrixAdapter& jacobian) const;

            // add source from wells to the reservoir matrix
            void addReservoirSourceTerms(GlobalEqVector& residual,
                                         const std::vector<typename SparseMatrixAdapter::MatrixBlock*>& diagMatAddress) const;

            // called at the beginning of a report step
            void beginReportStep(const int time_step);

            /// Calculating the explicit quantities used in the well calculation. By explicit, we mean they are calculated
            /// at the beginning of the time step and no derivatives are included in these quantities.
            /// Called from assemble() when needsTimestepInit() returns true.
            void calculateExplicitQuantities() const;

            /// One-time initialization at the start of each timestep.
            /// Called once per timestep from assemble() when needsTimestepInit() returns true.
            void prepareTimeStep(DeferredLogger& deferred_logger);

            bool
            updateWellControls(DeferredLogger& deferred_logger);

            void updateAndCommunicate(const int reportStepIdx);

            bool updateGroupControls(const Group& group,
                                    DeferredLogger& deferred_logger,
                                    const int reportStepIdx);

            static constexpr int numResDofs = Indices::numEq;
            static constexpr int numWellDofs = numResDofs + 1;//NB will fail for for thermal for now
            using BMatrix = Opm::BCRSMatrix<Dune::FieldMatrix<Scalar, numWellDofs, numResDofs>>;
            using CMatrix = Opm::BCRSMatrix<Dune::FieldMatrix<Scalar, numResDofs, numWellDofs>>;
            using DMatrix = Opm::BCRSMatrix<Dune::FieldMatrix<Scalar, numWellDofs, numWellDofs>>;
            using WVector = Dune::BlockVector<Dune::FieldVector<Scalar, numWellDofs>>;

            void addBCDMatrix(std::vector<BMatrix>& b_matrices,
                                            std::vector<CMatrix>& c_matrices,
                                            std::vector<DMatrix>& d_matrices,
                                            Opm::SparseTable<int>& wcells) const;

            const WellInterface<TypeTag>& getWell(const std::string& well_name) const;

            using PressureMatrix = Opm::BCRSMatrix<Opm::MatrixBlock<Scalar, 1, 1>>;

            void addWellPressureEquations(PressureMatrix& jacobian,
                                          const BVector& weights,
                                          const bool use_well_weights,
                                          const bool contract_d_diagonal) const;
            void addWellPressureEquationsStruct(PressureMatrix& jacobian) const;
            void addWellPressureEquationsDomain(PressureMatrix& jacobian,
                                                const BVector& weights,
                                                const bool use_well_weights,
                                                const bool contract_d_diagonal,
                                                const int domainIndex) const
            {
                if (!nldd_) {
                    OPM_THROW(std::logic_error, "Attempt to access NLDD data without a NLDD solver");
                }
                return nldd_->addWellPressureEquations(jacobian,
                                                       weights,
                                                       use_well_weights,
                                                       contract_d_diagonal,
                                                       domainIndex);
            }

            /// \brief Get list of local nonshut wells
            const std::vector<WellInterfacePtr>& localNonshutWells() const
            {
                return well_container_;
            }

            const SparseTable<int>& well_local_cells() const
            {
                if (!nldd_) {
                    OPM_THROW(std::logic_error, "Attempt to access NLDD data without a NLDD solver");
                }
                return nldd_->well_local_cells();
            }

            const std::map<std::string, int>& well_domain() const
            {
                if (!nldd_) {
                    OPM_THROW(std::logic_error, "Attempt to access NLDD data without a NLDD solver");
                }

                return nldd_->well_domain();
            }

            auto begin() const { return well_container_.begin(); }
            auto end() const { return well_container_.end(); }
            bool empty() const { return well_container_.empty(); }

            bool addMatrixContributions() const
            { return param_.matrix_add_well_contributions_; }

            int numStrictIterations() const
            { return param_.strict_outer_iter_wells_; }

            int compressedIndexForInterior(int cartesian_cell_idx) const override
            {
                return simulator_.vanguard().compressedIndexForInterior(cartesian_cell_idx);
            }

            int compressedIndexForInteriorLGR(const std::string& lgr_tag, const Connection& conn) const override
            {
                return simulator_.vanguard().compressedIndexForInteriorLGR(lgr_tag, conn);
            }

            // using the solution x to recover the solution xw for wells and applying
            // xw to update Well State
            void recoverWellSolutionAndUpdateWellState(const BVector& x);

            // using the solution x to recover the solution xw for wells and applying
            // xw to update Well State
            void recoverWellSolutionAndUpdateWellStateDomain(const BVector& x,
                                                             const int domainIdx);
            // Update cellRates_ with contributions from all wells
            void updateCellRates();

            // Update cellRates_ with contributions from wells in a specific domain
            void updateCellRatesForDomain(int domainIndex,
                                          const std::map<std::string, int>& well_domain_map);

            // Add the rates of wells outside a domain that perforate its
            // overlap cells, as constant sources, to cellRates_.
            void addConstantCellRatesForOverlap(int domainIndex,
                                                const std::map<std::string, int>& well_domain_map,
                                                const std::vector<int>& domain_cells,
                                                const std::vector<bool>& interior);

            const Grid& grid() const
            { return simulator_.vanguard().grid(); }

            const Simulator& simulator() const
            { return simulator_; }
            Simulator& simulator()
            { return simulator_; }

            BlackoilWellModelNetwork<TypeTag>& network() { return network_; }
            const BlackoilWellModelNetwork<TypeTag>& network() const { return network_; }

            std::vector<WellInterfacePtr>& wellContainer() { return well_container_; }
            const std::vector<WellInterfacePtr>& wellContainer() const { return well_container_; }

            void setNlddAdapter(BlackoilWellModelNldd<TypeTag>* mod)
            { nldd_ = mod; }

            GuideRateHandler<Scalar, IndexTraits>& guideRateHandler()
            { return guide_rate_handler_; }

            const GuideRateHandler<Scalar, IndexTraits>& guideRateHandler() const
            { return guide_rate_handler_; }

            // === Reservoir Coupling ===

            /// @brief Get the reservoir coupling proxy
            ReservoirCoupling::Proxy<Scalar>& rescoup() { return rescoup_; }
            const ReservoirCoupling::Proxy<Scalar>& rescoup() const { return rescoup_; }

            /// \brief Update guide rates for all wells and groups
            ///
            /// Computes guide rates based on well potentials and group hierarchy.
            /// This is typically called at the beginning of each timestep.
            ///
            /// \param report_step_idx Current report step index
            /// \param sim_time Current simulation time
            void updateGuideRates(const int report_step_idx,
                                  const double sim_time)
            {
                this->guide_rate_handler_.updateGuideRates(
                    report_step_idx, sim_time, this->wellState(), this->groupState()
                );
            }

            /// @brief Check if this process is a reservoir coupling master
            bool isReservoirCouplingMaster() const { return rescoup_.isMaster(); }

            /// @brief Check if this process is a reservoir coupling slave
            bool isReservoirCouplingSlave() const { return rescoup_.isSlave(); }

            /// @brief Check if a group is a reservoir coupling master group.
            /// @details Returns true only when this process is a master and the
            ///          named group is registered as a master group.  Safe to
            ///          call unconditionally — returns false in non-MPI builds
            ///          and on non-master processes.
            bool isReservoirCouplingMasterGroup(const std::string& group_name) const {
                return rescoup_.isMasterGroup(group_name);
            }

            /// @brief Get reference to reservoir coupling master
            /// @note Caller must ensure isReservoirCouplingMaster() is true
            ReservoirCouplingMaster<Scalar>& reservoirCouplingMaster() {
                return rescoup_.master();
            }
            const ReservoirCouplingMaster<Scalar>& reservoirCouplingMaster() const {
                return rescoup_.master();
            }

            /// @brief Get reference to reservoir coupling slave
            /// @note Caller must ensure isReservoirCouplingSlave() is true
            ReservoirCouplingSlave<Scalar>& reservoirCouplingSlave() {
                return rescoup_.slave();
            }
            const ReservoirCouplingSlave<Scalar>& reservoirCouplingSlave() const {
                return rescoup_.slave();
            }

#ifdef RESERVOIR_COUPLING_ENABLED
            void setReservoirCouplingMaster(ReservoirCouplingMaster<Scalar>* master)
            {
                rescoup_.setMaster(master);
                this->guide_rate_handler_.setReservoirCouplingMaster(master);
                this->groupStateHelper().setReservoirCouplingMaster(master);
            }
            void setReservoirCouplingSlave(ReservoirCouplingSlave<Scalar>* slave)
            {
                rescoup_.setSlave(slave);
                this->guide_rate_handler_.setReservoirCouplingSlave(slave);
                this->groupStateHelper().setReservoirCouplingSlave(slave);
            }
#endif

            bool updateWellControlsAndNetwork(const bool mandatory_network_balance,
                                              const double dt,
                                              DeferredLogger& local_deferredLogger);

            // TODO: finding a better naming
            void assembleWellEqWithoutIteration(const double dt);

            //! \brief Assemble the well equations at an already-converged state
            //!        that the caller has restored, without advancing anything.
            //!
            //! \warning Not part of the forward process. It assumes the well and
            //!   group state already hold this step's converged values, and it
            //!   deliberately skips the machinery that would re-derive them.
            //!
            //! updatePrimaryVariables() here is a *restore*, not a fresh
            //! derivation: a converged step writes its primary variables into
            //! SingleWellState::primaryvar (see
            //! StandardWellPrimaryVariables::copyToWellState), that member is
            //! serialized, and the update reads it back. The forward path throws
            //! those values away when controls change --
            //! WellInterface::updateWellStateWithTarget does
            //! \c ws.primaryvar.resize(0) -- which is one of the reasons this
            //! entry point exists rather than reusing assemble().
            //!
            //! Also skipped: updateWellControlsAndNetwork, which re-derives the
            //! group/control state. From a restored snapshot it does not
            //! reproduce the forward's converged values (different allocation)
            //! and aborts on wells that were shut at the point being restored.
            //! Likewise skipped is the forward-only preparation that precedes a
            //! normal assemble().
            //!
            //! \note The restore is exact for BHP and the phase fractions.
            //!   WQTotal is *not* taken from the stored primary variables; it is
            //!   recomputed from the well state's surface rates, and forced to
            //!   zero for a stopped or zero-rate-target well.
            //!
            //! Used by an out-of-tree adjoint module to re-linearize a
            //! previously converged step.
            void assembleWellEqAtRestoredState(const double dt)
            {
                // restore the well primary variables from the (converged) well
                // state, then the well-local quantities, then assemble --
                // without touching the group/control state.
                auto logger_guard = this->groupStateHelper().pushLogger();
                updatePrimaryVariables();
                assembleWellEqWithoutIteration(dt);
                updateCellRates();
            }

            const std::vector<Scalar>& B_avg() const
            { return B_avg_; }

            const ModelParameters& param() const
            { return param_; }

            /// @brief True when tight (per-sub-iteration) reservoir-coupling network
            ///   coupling is in effect.  This is the default; --rc-network-loose-coupling=true
            ///   selects the loose (per-outer-iteration) coupling instead.
            bool useTightRcNetworkCoupling() const
            { return !param_.rc_network_loose_coupling_; }

#ifdef RESERVOIR_COUPLING_ENABLED
            /// @brief Access the reservoir-coupling flow helper (RC builds only).
            ///   Used e.g. by the network solver to drive the per-sub-iteration
            ///   cross-rescoup node-pressure / rate exchange.
            BlackoilWellModelRescoup<TypeTag>& rescoupHelper() { return rescoupHelper_; }
#endif


            template<class FluidState, class SingleWellState>
            static Scalar computeTemperatureWeightFactor(const int perf_index, const int np, const FluidState& fs, const SingleWellState& ws)
            {
                const auto& perf_phase_rate = ws.perf_data.phase_rates;
                // we only have one temperature pr cell any phaseIdx will do
                Scalar cellTemperatures = fs.temperature(/*phaseIdx*/0).value();
                Scalar weight_factor = 0.0;
                for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
                    if (!FluidSystem::phaseIsActive(phaseIdx)) {
                        continue;
                    }
                    Scalar cellInternalEnergy = fs.enthalpy(phaseIdx).value() -
                                            fs.pressure(phaseIdx).value() / fs.density(phaseIdx).value();
                    Scalar cellBinv = fs.invB(phaseIdx).value();
                    Scalar cellDensity = fs.density(phaseIdx).value();
                    Scalar perfPhaseRate = perf_phase_rate[perf_index*np + phaseIdx];
                    weight_factor += cellDensity * (perfPhaseRate / cellBinv) * (cellInternalEnergy / cellTemperatures);
                }
                return (std::abs(weight_factor) + 1e-13);
            }

        protected:
            Simulator& simulator_;

            // a vector of all the wells.
            std::vector<WellInterfacePtr> well_container_{};

            std::vector<bool> is_cell_perforated_{};

            void initializeWellState(const int timeStepIdx);

            // create the well container
            void createWellContainer(const int report_step) override;

            WellInterfacePtr
            createWellPointer(const int wellID,
                              const int report_step) const;

            template <typename WellType>
            std::unique_ptr<WellType>
            createTypedWellPointer(const int wellID,
                                   const int time_step) const;

            WellInterfacePtr createWellForWellTest(const std::string& well_name,
                                                   const int report_step,
                                                   DeferredLogger& deferred_logger) const;

            const ModelParameters param_;
            std::size_t global_num_cells_{};
            // the number of the cells in the local grid
            std::size_t local_num_cells_{};
            Scalar gravity_{};
            std::vector<Scalar> depth_{};
            bool alternative_well_rate_init_{};
            std::unique_ptr<RateConverterType> rateConverter_{};
            std::map<std::string, std::unique_ptr<AverageRegionalPressureType>> regionalAveragePressureCalculator_{};

            SimulatorReportSingle last_report_{};
            typename WellInterface<TypeTag>::WellSolveStats pending_solve_stats_{};
            GuideRateHandler<Scalar, IndexTraits> guide_rate_handler_{};
            ReservoirCoupling::Proxy<Scalar> rescoup_{};

            // A flag to tell the convergence report whether we need to take another newton step
            bool network_needs_more_balancing_force_another_newton_iteration_{false};

            std::vector<Scalar> B_avg_{};

            const EquilGrid& equilGrid() const
            { return simulator_.vanguard().equilGrid(); }

            const EclipseState& eclState() const
            { return simulator_.vanguard().eclState(); }

            // compute the well fluxes and assemble them in to the reservoir equations as source terms
            // and in the well equations.
            void assemble(const double dt);

            // collect the statistics for the standalone well solves gathered
            // since the last call into last_report_ and reset them.
            void collectWellSolveStats();

            // Move the wells' solve statistics into pending_solve_stats_; needed
            // before the well container is rebuilt, which discards them.
            void stashWellSolveStats();
            void addSolveStats(const WellInterface<TypeTag>& well);

            // well controls and network pressures affect each other and are solved in an iterative manner.
            // the function handles one iteration of updating well controls and network pressures.
            // it is possible to decouple the update of well controls and network pressures further.
            // the returned two booleans are {continue_due_to_network, well_group_control_changed}, respectively
            std::tuple<bool, bool, Scalar> updateWellControlsAndNetworkIteration(const bool mandatory_network_balance,
                                                                        const bool relax_network_tolerance,
                                                                        const bool optimize_gas_lift,
                                                                        const double dt,
                                                                        DeferredLogger& local_deferredLogger);

            /// Update rank's notion of intersecting wells and their
            /// associate solution variables.
            ///
            /// \param[in] reportStepIdx Report step.
            ///
            /// \param[in] enableWellPIScaling Whether or not to enable WELPI
            ///   scaling.  Typically enabled (i.e., true) only at the start
            ///   of a report step.
            /// \param[in] initializeWellState Whether or not to initialize well state.
            ///   Typically true, false is used during serialized restart.
            void initializeLocalWellStructure(const int  reportStepIdx,
                                              const bool enableWellPIScaling,
                                              const bool initializeWellState);

            /// Initialize group control modes/constraints and group solution state.
            ///
            /// \param[in] reportStepIdx Report step.
            void initializeGroupStructure(const int reportStepIdx);

            // called at the end of a time step
            void timeStepSucceeded(const double simulationTime, const double dt);

            // called at the end of a report step
            void endReportStep();

            // setting the well_solutions_ based on well_state.
            void updatePrimaryVariables();

            void updateAverageFormationFactor();

            void computePotentials(const std::size_t widx,
                                   const WellState<Scalar, IndexTraits>& well_state_copy,
                                   std::string& exc_msg,
                                   ExceptionType::ExcEnum& exc_type) override;

            const std::vector<Scalar>& wellPerfEfficiencyFactors() const;

            void calculateProductivityIndexValuesShutWells(const int reportStepIdx, DeferredLogger& deferred_logger) override;
            void calculateProductivityIndexValues(DeferredLogger& deferred_logger) override;
            void calculateProductivityIndexValues(const WellInterface<TypeTag>* wellPtr,
                                                  DeferredLogger& deferred_logger);

            // The number of conservation quantities.
            int numConservationQuantities() const;

            int reportStepIndex() const;

            void assembleWellEq(const double dt);

            void prepareWellsBeforeAssembling(const double dt);

            void extractLegacyCellPvtRegionIndex_();

            void extractLegacyDepth_();

            /// upate the wellTestState related to economic limits
            void updateWellTestState(const double simulationTime, WellTestState& wellTestState);

            void wellTesting(const int timeStepIdx, const double simulationTime, DeferredLogger& deferred_logger);

            //! \brief Test one closed well, and open it if it can flow.
            void testWell_(const std::string& well_name,
                           const int timeStepIdx,
                           const double simulationTime,
                           DeferredLogger& deferred_logger);

            //! \brief Test the closed wells \p well_names of this rank if there is a production network.
            //!
            //! The pressure of a network node depends on all wells that flow. So the wells are tested one after
            //! the other, on all ranks in the same order, each together with those that have been opened before.
            void testNetworkWells_(const std::vector<std::string>& well_names,
                                   const int timeStepIdx,
                                   const double simulationTime,
                                   DeferredLogger& deferred_logger);

            void calcResvCoeff(const int fipnum,
                               const int pvtreg,
                               const std::vector<Scalar>& production_rates,
                               std::vector<Scalar>& resv_coeff) const override;

            void calcInjResvCoeff(const int fipnum,
                                  const int pvtreg,
                                  std::vector<Scalar>& resv_coeff) const override;

            void computeWellTemperature();

        private:
            // Private helper methods (alphabetical order)
            // --------------------------------------------

            void assignWellSpeciesRates_(data::Wells& wsrpt) const;
            void assignWellTracerRates_(data::Wells& wsrpt) const;

            /// @brief True when this process takes part in a *shared* (cross-rescoup)
            ///   network this sync step: a master with at least one master-group
            ///   network leaf, or a slave connected to the master's network.
            /// @details Used to gate operations whose inner network solve would
            ///   run the cross-rescoup pressure/rate exchange. A non-participant
            ///   (master with no leaves, or an unconnected slave) does no
            ///   cross-rescoup MPI in the network solve and so is safe to treat
            ///   like a standalone process.
            bool isRescoupCoupledNetworkParticipant_() const;

            /// @brief True when the master is in the active cross-rescoup network
            ///   iteration: master process AND first substep of a sync step AND at
            ///   least one master group is a network leaf AND the master has not
            ///   yet sent is_final = true.
            /// @details Gates both the per-iteration master->slave node-pressure
            ///   send inside updateWellControlsAndNetworkIteration() and the
            ///   trailing-final send at the end of updateWellControlsAndNetwork().
            bool isRescoupMasterCoupledNetworkIteration_() const;

            /// @brief True when the slave is in the active cross-rescoup network
            ///   iteration: isRescoupSlaveOnSyncStepFirstSubstep_() AND the master
            ///   has not yet signaled termination via is_final.
            /// @details Gates the per-iteration master->slave node-pressure
            ///   receive at the top of updateWellControlsAndNetworkIteration(),
            ///   and the bump of the slave's outer-loop iteration ceiling in
            ///   updateWellControlsAndNetwork().
            bool isRescoupSlaveCoupledNetworkIteration_() const;

            /// @brief True when the slave is on the first substep of a sync step,
            ///   regardless of the master's is_final state.
            /// @details Gates post-Newton handling at the end of
            ///   updateWellControlsAndNetworkIteration(), which must run on the
            ///   terminating iteration too so the slave can set
            ///   more_network_update = false and exit its outer loop.
            bool isRescoupSlaveOnSyncStepFirstSubstep_() const;

            /// @brief True when this slave participates in the master's
            ///   cross-rescoup network this sync step (at least one of its
            ///   master groups is a leaf in the master network).
            /// @details Distinct from isRescoupSlaveOnSyncStepFirstSubstep_():
            ///   a slave can be on its first sync substep yet not be connected
            ///   to the master network, in which case it balances only its own
            ///   (local) network and does not take part in the cross-rescoup
            ///   exchange.
            bool isRescoupSlaveConnectedToMasterNetwork_() const;

            /// @brief Slave-side: if the master is still iterating, ship fresh
            ///   slave rates back and request another outer iteration; if the
            ///   master has signaled termination, do nothing and exit the loop.
            /// @param reportStepIdx Current report step.
            /// @return New value for more_network_update: true to continue the
            ///   slave's outer loop, false to exit.
            bool maybeSendSlaveGroupFlowToMaster_(const int reportStepIdx);

            /// @brief Master-side: send the trailing-final is_final = true to
            ///   unblock the slave when the master's outer loop exited without
            ///   having sent is_final via the normal per-iteration path (e.g.
            ///   max_iter exceeded with the network still unconverged).
            void sendSlaveNetworkLoopTerminationSignal_();

            /// @brief Check if the network should be rebalanced initially at the start of a timestep.
            /// @return True if the network should be rebalanced initially
            bool shouldDoPreStepNetworkRebalance_(const int episodeIdx) const;

            /// @brief Refresh the network's cached `active_` flag.
            void updateNetworkActiveState_();

            BlackoilWellModelGasLift<TypeTag> gaslift_;
            BlackoilWellModelNetwork<TypeTag> network_;
#ifdef RESERVOIR_COUPLING_ENABLED
            BlackoilWellModelRescoup<TypeTag> rescoupHelper_;
#endif
            BlackoilWellModelNldd<TypeTag>* nldd_ = nullptr; //!< NLDD well model adapter (not owned)

            // These members are used to avoid reallocation in specific functions
            // instead of using local variables.
            // Their state is not relevant between function calls, so they can
            // (and must) be mutable, as the functions using them are const.
            mutable BVector x_local_;

            // Store cell rates after assembling to avoid iterating all wells and connections for every element
            std::map<int, RateVector> cellRates_;

            // Cached well solution from the system solver, consumed by
            // recoverWellSolutionAndUpdateWellState during postSolve.
            std::optional<WellVector<Scalar>> cachedSystemWellSolution_;
            std::vector<int> cachedWellDofOffsets_;

            void assignWellTracerRates(data::Wells& wsrpt) const;
            void assignWellSpeciesRates(data::Wells& wsrpt) const;

            [[nodiscard]] auto rsConstInfo() const
                -> typename WellState<Scalar,IndexTraits>::RsConstInfo;
        };

} // namespace Opm

#include "BlackoilWellModel_impl.hpp"

#endif // OPM_BLACKOILWELLMODEL_HEADER_INCLUDED
