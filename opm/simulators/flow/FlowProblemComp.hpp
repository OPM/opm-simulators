// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2024, 2026 SINTEF Digital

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

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/
/*!
 * \file
 *
 * \copydoc Opm::FlowProblemComp
 */
#ifndef OPM_FLOW_PROBLEM_COMP_HPP
#define OPM_FLOW_PROBLEM_COMP_HPP


#include <opm/common/ErrorMacros.hpp>
#include <opm/models/ptflash/flashparameters.hh>
#include <opm/simulators/flow/ExplicitInitialSaturations.hpp>
#include <opm/simulators/flow/FlowProblem.hpp>
#include <opm/simulators/flow/OutputCompositionalModule.hpp>
#include <opm/simulators/flow/equil/EquilCompReport.hpp>
#include <opm/simulators/flow/equil/InitStateEquilComp.hpp>
#include <opm/simulators/linalg/FlowLinearSolverParameters.hpp>
#include <opm/simulators/utils/DeferredLogger.hpp>
#include <opm/simulators/utils/DeferredLoggingErrorHelpers.hpp>

#include <opm/grid/LookUpData.hh>

#include <opm/material/constraintsolvers/PTFlashMethod.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>

#include <opm/material/thermal/EclThermalLawManager.hpp>

#include <opm/common/OpmLog/OpmLog.hpp>

#include <opm/input/eclipse/EclipseState/Aquifer/NumericalAquifer/NumericalAquifers.hpp>
#include <opm/input/eclipse/Schedule/BCState.hpp>
#include <opm/input/eclipse/Schedule/RPTConfig.hpp>

#include <dune/grid/common/rangegenerators.hh>

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Opm::Parameters {

// Treat explicit compositional saturations as given before the hydrocarbon
// flash and rescale SWAT accordingly. By default, keep the input SWAT.
struct NormalizeExplicitSwat { static constexpr bool value = false; };

} // namespace Opm::Parameters

namespace Opm {

/*!
 * \ingroup CompositionalSimulator
 *
 * \brief This problem simulates an input file given in the data format used by the
 *        commercial ECLiPSE simulator.
 */
template <class TypeTag>
class FlowProblemComp : public FlowProblem<TypeTag>
{
    // TODO: the naming of the Types will be adjusted
    using FlowProblemType = FlowProblem<TypeTag>;

    using typename FlowProblemType::Scalar;
    using typename FlowProblemType::Simulator;
    using typename FlowProblemType::GridView;
    using typename FlowProblemType::FluidSystem;
    using typename FlowProblemType::Vanguard;

    // might not be needed
    using FlowProblemType::dim;
    using FlowProblemType::dimWorld;

    using FlowProblemType::numPhases;
    using FlowProblemType::numComponents;

    using FlowProblemType::gasPhaseIdx;
    using FlowProblemType::oilPhaseIdx;
    using FlowProblemType::waterPhaseIdx;

    using typename FlowProblemType::Indices;
    using typename FlowProblemType::PrimaryVariables;
    using BoundaryRateVector = GetPropType<TypeTag, Properties::BoundaryRateVector>;
    using typename FlowProblemType::Evaluation;
    using typename FlowProblemType::IntensiveQuantities;
    using typename FlowProblemType::MaterialLaw;
    using typename FlowProblemType::RateVector;

    using InitialFluidState = CompositionalFluidState<Scalar, FluidSystem>;
    using EclWriterType = EclWriter<TypeTag, OutputCompositionalModule<TypeTag> >;

public:
    using FlowProblemType::porosity;
    using FlowProblemType::pvtRegionIndex;

    /*!
     * \copydoc FvBaseProblem::registerParameters
     */
    static void registerParameters()
    {
        FlowProblemType::registerParameters();
        Parameters::SetDefault<Parameters::InputSkipMode>("300");

        EclWriterType::registerParameters();

        // tighter tolerance is needed for compositional modeling here
        Parameters::SetDefault<Parameters::NewtonTolerance<Scalar>>(1e-7);
        // the CPR solves of compositional systems converge far more reliably
        // when the fine smoother also runs before the pressure correction.
        // Only ISTLSolver and its runtime proxy register the parameter;
        // flowexp_comp uses another linear solver.
        using Backend = GetPropType<TypeTag, Properties::LinearSolverBackend>;
        if constexpr (std::is_same_v<Backend, ISTLSolver<TypeTag>>
                      || std::is_same_v<Backend, ISTLSolverRuntimeOptionProxy<TypeTag>>) {
            Parameters::SetDefault<Parameters::CprPreSmooth>(1);
        }

        Parameters::Register<Parameters::NormalizeExplicitSwat>(
            "Treat the explicit initial saturations of compositional runs as "
            "saturations before the hydrocarbon flash: SGAS and the oil "
            "saturation 1 - SWAT - SGAS each hold their input composition at "
            "the vapour or liquid equation-of-state root, and water and the "
            "flashed phases are then rescaled to fill the pore volume. When "
            "disabled (the default), the input SWAT is retained.");
        GetPropType<TypeTag, Properties::WellModel>::registerParameters();
    }

    //! The zero-based reservoir EOS region of a cell.
    unsigned eosRegionIndex(const unsigned globalDofIdx) const
    { return eosnum_.empty() ? 0 : eosnum_[globalDofIdx]; }

    /*!
     * \copydoc Doxygen::defaultProblemConstructor
     */
    explicit FlowProblemComp(Simulator& simulator)
        : FlowProblemType(simulator)
    {
        eclWriter_ = std::make_unique<EclWriterType>(simulator);
        enableEclOutput_ = Parameters::Get<Parameters::EnableEclOutput>();
    }

    /*!
     * \copydoc FvBaseProblem::finishInit
     */
    void finishInit()
    {
        FlowProblemType::finishInit();

        auto& simulator = this->simulator();
        const bool transmissibilitiesFinished =
            this->prepareTransmissibilityOutput_(*eclWriter_, enableEclOutput_);
        if (!transmissibilitiesFinished) {
            this->finishTransmissibilities_();
        }

        const auto& eclState = simulator.vanguard().eclState();
        const auto& schedule = simulator.vanguard().schedule();
        this->initializeSimulatorTime_();

        this->initFluidSystem_();
        this->validateSource_();
        if (eclState.getSimulationConfig().rock_config().active()) {
            throw std::runtime_error("Rock compaction (ROCKCOMP) is not supported "
                                     "by compositional modeling yet");
        }
        if (eclState.getSimulationConfig().bcconfig().size() > 0) {
            throw std::runtime_error("Boundary conditions (BCCON) are not supported "
                                     "by compositional modeling yet");
        }
        this->updateNum("EOSNUM", eosnum_, eclState.getTableManager().getTabdims().getNumEosRes());
        this->initializeModelProperties_();
        warnUnusedGasOilCapillaryPressure_();

        // write the static output files (EGRID, INIT)
        if (enableEclOutput_) {
            eclWriter_->writeInit();
        }

        const auto& initconfig = eclState.getInitConfig();
        if (initconfig.restartRequested())
            readEclRestartSolution_();
        else
            this->readInitialCondition_();

        FlowProblemType::updatePffDofData_();

        if constexpr (getPropValue<TypeTag, Properties::EnablePolymer>()) {
            const auto& vanguard = this->simulator().vanguard();
            const auto& gridView = vanguard.gridView();
            int numElements = gridView.size(/*codim=*/0);
            this->polymer_.maxAdsorption.resize(numElements, 0.0);
        }

        /* readBoundaryConditions_();

        // compute and set eq weights based on initial b values
        computeAndSetEqWeights_();

        if (enableDriftCompensation_) {
            drift_.resize(this->model().numGridDof());
            drift_ = 0.0;
        } */

        // TODO: check wether the following can work with compostional
        if (this->enableVtkOutput_() && eclState.getIOConfig().initOnly()) {
            simulator.setTimeStepSize(0.0);
            FlowProblemType::writeOutput(true);
        }

        // after finishing the initialization and writing the initial solution, we move
        // to the first "real" episode/report step
        // for restart the episode index and start is already set
        if (!initconfig.restartRequested()) {
            simulator.startNextEpisode(schedule.seconds(1));
            simulator.setEpisodeIndex(0);
            simulator.setTimeStepIndex(0);
        }
    }

    /*!
     * \copydoc FvBaseProblem::initialSolutionApplied()
     */
    void initialSolutionApplied() override
    {
        FlowProblemType::initialSolutionApplied();

        // Defaulted threshold pressures are taken from the initial solution.
        this->thresholdPressures_.finishInit();

        reportTwoPhaseEquilCells_();
    }

    /*!
     * \brief Called by the simulator after each time integration.
     */
    void endTimeStep() override
    {
        FlowProblemType::endTimeStep();

        // after the solution is updated, the values in output module also needs to be updated
        this->eclWriter_->mutableOutputModule().invalidateLocalData();

        // For CpGrid with LGRs, ecl/vtk output is not supported yet.
        const auto& grid = this->simulator().vanguard().gridView().grid();

        using GridType = std::remove_cv_t<std::remove_reference_t<decltype(grid)>>;
        constexpr bool isCpGrid = std::is_same_v<GridType, Dune::CpGrid>;
        if (!isCpGrid || (grid.maxLevel() == 0)) {
            this->eclWriter_->evalSummaryState(! this->episodeWillBeOver());
        }
    }

    void writeReports(const SimulatorTimer& timer) {
        if (enableEclOutput_){
            eclWriter_->writeReports(timer);
        }
    }

    /*!
     * \brief Write the requested quantities of the current solution into the output
     *        files.
     */
    void writeOutput(bool verbose) override
    {
        FlowProblemType::writeOutput(verbose);

        if (! this->enableEclOutput_) {
            return;
        }

        const auto isSubStep = !this->episodeWillBeOver();

        if (!isSubStep || Parameters::Get<Parameters::EnableWriteAllSolutions>()) {
            auto localCellData = data::Solution {};

            this->eclWriter_->writeOutput(std::move(localCellData), isSubStep,
                                          this->simulator().vanguard().schedule()
                                         .exitStatus().has_value());
        }
    }

    /*!
     * \copydoc FvBaseProblem::boundary
     *
     * Reservoir simulation uses no-flow conditions as default for all boundaries.
     */
    template <class Context>
    void boundary(BoundaryRateVector& values,
                  const Context& context,
                  unsigned spaceIdx,
                  unsigned /* timeIdx */) const
    {
        OPM_TIMEBLOCK_LOCAL(eclProblemBoundary, Subsystem::Assembly);
        if (!context.intersection(spaceIdx).boundary())
            return;

        values.setNoFlow();
    }

    //! Boundary conditions are not supported; finishInit() rejects decks with BCCON.
    std::pair<BCType, RateVector>
    boundaryCondition(const unsigned int /* globalSpaceIdx */, const int /* directionId */) const
    {
        return { BCType::NONE, RateVector(0.0) };
    }

    typename IntensiveQuantities::ScalarFluidState
    boundaryFluidState(unsigned /* globalDofIdx */, const int /* directionId */) const
    {
        throw std::logic_error("Boundary conditions are not supported "
                               "by compositional modeling yet");
    }

    /*!
     * \copydoc FvBaseProblem::initial
     *
     * The reservoir problem uses a constant boundary condition for
     * the whole domain.
     */
    template <class Context>
    void initial(PrimaryVariables& values, const Context& context, unsigned spaceIdx, unsigned timeIdx) const
    {
        const unsigned globalDofIdx = context.globalSpaceIndex(spaceIdx, timeIdx);
        const unsigned eosRegionIdx = eosRegionIndex(globalDofIdx);
        const auto& initial_fs = initialFluidStates_[globalDofIdx];
        Opm::CompositionalFluidState<Scalar, FluidSystem> fs;
        fs.setEosRegionIndex(eosRegionIdx);
        for (unsigned p = 0; p < numPhases; ++p) { // TODO: assuming the phaseidx continuous
            // pressure
            fs.setPressure(p, initial_fs.pressure(p));

            // saturation
            fs.setSaturation(p, initial_fs.saturation(p));

            // temperature
            fs.setTemperature(initial_fs.temperature(p));
        }


        if (!zmf_initialization_) {
            for (unsigned p = 0; p < numPhases; ++p) {
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    fs.setMoleFraction(p, compIdx, initial_fs.moleFraction(p, compIdx));
                }
            }

            {
                typename FluidSystem::template ParameterCache<Scalar> paramCache(eosRegionIdx);
                paramCache.updatePhase(fs, FluidSystem::oilPhaseIdx);
                paramCache.updatePhase(fs, FluidSystem::gasPhaseIdx);
                fs.setDensity(FluidSystem::oilPhaseIdx, FluidSystem::density(fs, paramCache, FluidSystem::oilPhaseIdx));
                fs.setDensity(FluidSystem::gasPhaseIdx, FluidSystem::density(fs, paramCache, FluidSystem::gasPhaseIdx));
            }
            // determine the component fractions
            Dune::FieldVector<Scalar, numComponents> z(0.0);
            Scalar sumMoles = 0.0;
            for (unsigned phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
                if (Indices::waterEnabled && phaseIdx == static_cast<unsigned int>(waterPhaseIdx)){
                    continue;
                }
                const auto saturation = fs.saturation(phaseIdx);
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    Scalar tmp = fs.molarity(phaseIdx, compIdx) * saturation;
                    tmp = max(tmp, 1e-8);
                    z[compIdx] += tmp;
                    sumMoles += tmp;
                }
            }
            z /= sumMoles;
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                fs.setMoleFraction(compIdx, z[compIdx]);
            }
        } else {
            // TODO: should we normalize the input?
            for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                fs.setMoleFraction(compIdx, initial_fs.moleFraction(compIdx));
            }
        }

        // Set initial K and L
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            const auto& Ktmp = fs.wilsonK_(compIdx);
            fs.setKvalue(compIdx, Ktmp);
        }

        const Scalar& Ltmp = -1.0;
        fs.setLvalue(Ltmp);

        values.assignNaive(fs);
    }

    /*!
     * \brief Mass sources of the keyword SOURCE.
     *
     * A record gives a mass rate [mass/time] of one component of the deck, by its name in
     * CNAMES (or WATER, with the water equation), into one cell. The black-oil names GAS and
     * OIL are not components of this model. The rate is a plain source term in the mass
     * equation of that component: a positive rate injects the component, a negative rate
     * removes it, and a removal is not limited to what the cell contains. The model has no
     * energy equation, so HRATE and TEMP are not used.
     */
    void addToSourceDense(RateVector& rate,
                          unsigned globalDofIdx,
                          unsigned /*timeIdx*/) const override
    {
        if (!hasSource_) {
            return;
        }
        const auto& source = this->simulator().vanguard().schedule()[this->episodeIndex()].source();
        std::array<int, 3> ijk;
        this->simulator().vanguard().cartesianCoordinate(globalDofIdx, ijk);
        if (!source.hasSource(ijk)) {
            return;
        }

        // the rates of the equations are per unit of bulk volume
        const Scalar volume = this->model().dofTotalVolume(globalDofIdx);
        for (const auto& item : source.cell(ijk)) {
            rate[Indices::conti0EqIdx + sourceEquations_.at(item.component)] += item.rate / volume;
        }
    }

    const InitialFluidState& initialFluidState(unsigned globalDofIdx) const
    { return initialFluidStates_[globalDofIdx]; }

    std::vector<InitialFluidState>& initialFluidStates()
    { return initialFluidStates_; }

    const std::vector<InitialFluidState>& initialFluidStates() const
    { return initialFluidStates_; }

    const EclWriterType& eclWriter() const
    { return *eclWriter_; }

    EclWriterType& eclWriter()
    { return *eclWriter_; }

    void setSubStepReport(const SimulatorReportSingle& report)
    { return eclWriter_->setSubStepReport(report); }

    void setSimulationReport(const SimulatorReport& report)
    { return eclWriter_->setSimulationReport(report); }

    void finalizeOutput()
    {
        OPM_TIMEBLOCK(finalizeOutput);
        eclWriter_.reset();
    }

    // TODO: do we need this one?
    template<class Serializer>
    void serializeOp(Serializer& serializer)
    {
        serializer(static_cast<FlowProblemType&>(*this));
        serializer(*eclWriter_);
    }
protected:

    void updateExplicitQuantities_(int /* episodeIdx*/, int /* timeStepSize */, bool /* first_step_after_restart */) override
    {
        // we do nothing here for now
    }

    void readEquilInitialCondition_() override
    {
        const auto& simulator = this->simulator();
        const auto& vanguard = simulator.vanguard();
        const auto& eclState = vanguard.eclState();

        // Zero-based equilibration region of every cell (EQLNUM, or region 0).
        // EQLNUM is given on the unrefined input grid while the equilibration
        // works on the leaf grid, so a refined cell takes its parent's region;
        // without local refinement the mapping is the identity.
        std::vector<int> eqlnum(this->model().numGridDof(), 0);
        if (eclState.fieldProps().has_int("EQLNUM")) {
            const LookUpData<typename GridView::Grid, GridView>
                lookUpData(vanguard.gridView());
            eqlnum = lookUpData.template assignFieldPropsIntOnLeaf<int>(
                eclState.fieldProps(), "EQLNUM", /*needsTranslation=*/true);
        }

        // The water saturation endpoints are selected by SATNUM and scaled per
        // cell, so they are read here rather than from the equilibration region.
        std::vector<Scalar> connateWater, maxWater;
        if (FluidSystem::phaseIsActive(FluidSystem::waterPhaseIdx)) {
            const auto numDof = this->model().numGridDof();
            connateWater.resize(numDof);
            maxWater.resize(numDof);
            for (std::size_t dofIdx = 0; dofIdx < numDof; ++dofIdx) {
                const auto& eps = this->materialLawManager()
                    .oilWaterScaledEpsInfoDrainage(static_cast<int>(dofIdx));
                connateWater[dofIdx] = eps.Swl;
                maxWater[dofIdx] = eps.Swu;
            }
        }

        // SWATINIT is given on the unrefined input grid, like EQLNUM. The
        // material law scales the capillary pressure curve of each cell to hold
        // its SWATINIT water (PPCW).
        std::vector<Scalar> swatinit;
        if (FluidSystem::phaseIsActive(FluidSystem::waterPhaseIdx) &&
            eclState.fieldProps().has_double("SWATINIT")) {
            const LookUpData<typename GridView::Grid, GridView>
                lookUpData(vanguard.gridView());
            const auto input = lookUpData.assignFieldPropsDoubleOnLeaf(eclState.fieldProps(),
                                                                        "SWATINIT");
            swatinit.assign(input.begin(), input.end());
        }

        EQUIL::Comp::InitialStateComputer<FluidSystem> initialState(
            eclState,
            eosnum_,
            vanguard.cellCenterDepths(),
            eqlnum,
            this->pvtnum_,
            vanguard.gridView().comm(),
            this->gravity()[dimWorld - 1],
            this->numPressurePointsEquil(),
            connateWater,
            maxWater,
            swatinit,
            &this->materialLawManager());

        const auto& rptsol = vanguard.schedule().initialReportConfiguration();
        if (rptsol.has_value() && rptsol->contains("SOLVD") && (rptsol->at("SOLVD") > 0)) {
            reportCompositionVersusDepth_(initialState, eqlnum);
        }

        initialFluidStates_ = std::move(initialState.fluidStates());
        twoPhaseCheckRegions_ = std::move(initialState.twoPhaseCheckRegions());
        // The primary variable is the pressure the flash runs at, and the model
        // derives the water pressure from it and the water-oil capillary
        // pressure, so all phases start from that pressure.
        for (std::size_t cell = 0; cell < initialFluidStates_.size(); ++cell) {
            for (unsigned phaseIdx = 0; phaseIdx < FluidSystem::numPhases; ++phaseIdx) {
                initialFluidStates_[cell].setPressure(phaseIdx,
                                                     initialState.referencePressures()[cell]);
            }
        }
        applyNumericalAquifers_();
        // The primary variables are formed from the total composition; see initial().
        zmf_initialization_ = true;
    }

    // Numerical aquifer cells start full of water, at the AQUNUM pressure when
    // one is given. Their mole fractions are not touched: the cell keeps the
    // total composition equilibrated at its depth. With no hydrocarbon in the
    // cell that composition has no effect, but the flash still needs a valid one.
    void applyNumericalAquifers_()
    {
        const auto& vanguard = this->simulator().vanguard();
        const auto aquiferCells
            = vanguard.eclState().aquifer().numericalAquifers().allAquiferCells();
        if (aquiferCells.empty()) {
            return;
        }

        if (!FluidSystem::phaseIsActive(waterPhaseIdx)) {
            throw std::logic_error("Water phase has to be active for numerical aquifer case");
        }

        for (std::size_t cell = 0; cell < initialFluidStates_.size(); ++cell) {
            const auto pos = aquiferCells.find(vanguard.cartesianIndex(cell));
            if (pos == aquiferCells.end()) {
                continue;
            }

            const auto* aquCell = pos->second;
            auto& fs = initialFluidStates_[cell];
            fs.setSaturation(oilPhaseIdx, 0.0);
            fs.setSaturation(gasPhaseIdx, 0.0);
            fs.setSaturation(waterPhaseIdx, 1.0);
            if (aquCell->init_pressure) {
                // AQUNUM specifies water pressure. The flash takes the hydrocarbon
                // pressure and subtracts Pcow to recover the water pressure.
                using StateComputer = EQUIL::Comp::InitialStateComputer<FluidSystem>;
                const Scalar pcow = StateComputer::waterOilPcAt(&this->materialLawManager(),
                                                                 cell, Scalar{1});
                fs.setPressure(oilPhaseIdx, *aquCell->init_pressure + pcow);
                fs.setPressure(gasPhaseIdx, *aquCell->init_pressure + pcow);
                fs.setPressure(waterPhaseIdx, *aquCell->init_pressure);
            }

            OpmLog::info(fmt::format("FOR AQUIFER CELL AT ({}, {}, {}) OF NUMERICAL "
                                     "AQUIFER {}, WATER SATURATION IS SET TO BE UNITY",
                                     aquCell->I + 1,
                                     aquCell->J + 1,
                                     aquCell->K + 1,
                                     aquCell->aquifer_id));
        }
    }

    // The flash gives oil and gas one pressure, so a gas-oil capillary
    // pressure in the saturation functions is not used. Check every table
    // value: a curve can be non-zero away from its end point.
    void warnUnusedGasOilCapillaryPressure_() const
    {
        const auto& tables = this->simulator().vanguard().eclState().getTableManager();
        const auto nonZero = [](const double pc) { return pc != 0.0; };
        const auto nonZeroPcog = [nonZero](const auto& container) {
            return std::ranges::any_of(container.tables(), [nonZero](const auto& table) {
                return std::ranges::any_of(table.second->getColumn("PCOG"), nonZero);
            });
        };
        const bool nonZeroLetPc = std::ranges::any_of(tables.getSgofletTable(),
            [](const auto& record) { return record.pcir_pc != 0.0 || record.pct_pc != 0.0; });
        if (nonZeroPcog(tables.getSgofTables()) || nonZeroPcog(tables.getSlgofTables()) ||
            nonZeroPcog(tables.getSgfnTables()) || nonZeroLetPc) {
            OpmLog::warning("The saturation functions give a non-zero gas-oil capillary "
                            "pressure. Compositional runs do not use it: oil and gas share "
                            "the pressure of the flash.");
        }
    }

    void readEclRestartSolution_()
    {
        throw std::logic_error("Restarting is not supported by compositional modeling yet");
    }

    void readExplicitInitialCondition_() override
    {
        readExplicitInitialConditionCompositional_();
    }

    void readExplicitInitialConditionCompositional_()
    {
        const auto& simulator = this->simulator();
        const auto& vanguard = simulator.vanguard();
        const auto& eclState = vanguard.eclState();
        const auto& fp = eclState.fieldProps();
        const bool has_pressure = fp.has_double("PRESSURE");
        if (!has_pressure)
            throw std::runtime_error("The ECL input file requires the presence of the PRESSURE "
                                     "keyword if the model is initialized explicitly");

        const bool has_xmf = fp.has_double("XMF");
        const bool has_ymf = fp.has_double("YMF");
        const bool has_zmf = fp.has_double("ZMF");
        if ( !has_zmf && !(has_xmf && has_ymf) ) {
            throw std::runtime_error("The ECL input file requires the presence of ZMF or XMF and YMF "
                                     "keyword if the model is initialized explicitly");
        }

        if (has_zmf && (has_xmf || has_ymf)) {
            throw std::runtime_error("The ECL input file can not handle explicit initialization "
                                     "with both ZMF and XMF or YMF");
        }

        if (has_xmf != has_ymf) {
            throw std::runtime_error("The ECL input file needs XMF and YMF combined to do the explicit "
                                     "initializtion when using XMF or YMF");
        }

        std::size_t numDof = this->model().numGridDof();

        initialFluidStates_.resize(numDof);

        const bool water_active = FluidSystem::phaseIsActive(waterPhaseIdx);
        const bool gas_active = FluidSystem::phaseIsActive(gasPhaseIdx);
        const bool oil_active = FluidSystem::phaseIsActive(oilPhaseIdx);
        const std::array activePhases {water_active, oil_active, gas_active};
        constexpr std::array saturationKeywords {"SWAT", "SOIL", "SGAS"};
        std::array<const std::vector<double>*, 3> saturationData {};
        bool allActiveSaturationsSupplied = true;
        for (std::size_t phase = 0; phase < activePhases.size(); ++phase) {
            if (!activePhases[phase]) {
                continue;
            }
            if (fp.has_double(saturationKeywords[phase])) {
                saturationData[phase] = &fp.get_double(saturationKeywords[phase]);
            } else {
                allActiveSaturationsSupplied = false;
            }
        }

        const auto& pressureData = fp.get_double("PRESSURE");

        // Without TEMPI in the deck, this is the temperature from RTEMPVD or RTEMP.
        const auto& tempiData = fp.get_double("TEMPI");

        const auto cellName = [&vanguard](const std::size_t dofIdx) {
            std::array<int, 3> ijk;
            vanguard.cartesianCoordinate(dofIdx, ijk);
            return fmt::format("cell ({}, {}, {})", ijk[0] + 1, ijk[1] + 1, ijk[2] + 1);
        };

        // Invalid input on one rank must not leave the others entering the
        // collective operations in normalizeExplicitSwat_().
        const auto& comm = vanguard.grid().comm();
        DeferredLogger deferredLogger;
        std::vector<bool> ownedCells;
        if (allActiveSaturationsSupplied) {
            ownedCells.resize(numDof, false);
            for (const auto& element : elements(vanguard.gridView(), Dune::Partitions::interior)) {
                ownedCells[this->elementMapper().index(element)] = true;
            }
        }
        std::uint64_t normalizedCellCount = 0;
        double maxNormalizationDeviation = 0.0;
        OPM_BEGIN_PARALLEL_TRY_CATCH();
        for (std::size_t dofIdx = 0; dofIdx < numDof; ++dofIdx) {
            auto& dofFluidState = initialFluidStates_[dofIdx];
            // dofFluidState.setPvtRegionIndex(pvtRegionIndex(dofIdx));

            std::array<std::optional<double>, 3> supplied;
            for (std::size_t phase = 0; phase < saturationData.size(); ++phase) {
                if (saturationData[phase]) {
                    supplied[phase] = (*saturationData[phase])[dofIdx];
                }
            }
            ExplicitInitialSaturations completed;
            try {
                completed = completeExplicitSaturations(supplied, activePhases);
            } catch (const std::invalid_argument& error) {
                throw std::invalid_argument("Invalid explicit saturations in "
                                            + cellName(dofIdx) + ": " + error.what());
            }
            const auto& saturations = completed.saturations;
            if (allActiveSaturationsSupplied && ownedCells[dofIdx]
                && completed.normalizationDeviation > 0.0) {
                ++normalizedCellCount;
                maxNormalizationDeviation
                    = std::max(maxNormalizationDeviation, completed.normalizationDeviation);
            }

            const Scalar temperatureLoc = tempiData[dofIdx];
            if (!std::isfinite(temperatureLoc) || temperatureLoc <= 0) {
                throw std::invalid_argument(fmt::format("Invalid temperature in {}: "
                                                       "expected a finite, positive value, got {} K",
                                                       cellName(dofIdx), temperatureLoc));
            }
            dofFluidState.setTemperature(temperatureLoc);

            if (gas_active) {
                dofFluidState.setSaturation(FluidSystem::gasPhaseIdx,
                                            saturations[2]);
            }
            if (oil_active) {
                dofFluidState.setSaturation(FluidSystem::oilPhaseIdx,
                                            saturations[1]);
            }
            if (water_active) {
                dofFluidState.setSaturation(FluidSystem::waterPhaseIdx,
                                            saturations[0]);
            }

            //////
            // set phase pressures
            //////
            const Scalar pressure = pressureData[dofIdx]; // oil pressure (or gas pressure for water-gas system or water pressure for single phase)

            // TODO: zero capillary pressure for now
            const std::array<Scalar, numPhases> pc = {0};
            for (unsigned phaseIdx = 0; phaseIdx < numPhases; ++phaseIdx) {
                if (!FluidSystem::phaseIsActive(phaseIdx))
                    continue;

                if (Indices::oilEnabled)
                    dofFluidState.setPressure(phaseIdx, pressure + (pc[phaseIdx] - pc[oilPhaseIdx]));
                else if (Indices::gasEnabled)
                    dofFluidState.setPressure(phaseIdx, pressure + (pc[phaseIdx] - pc[gasPhaseIdx]));
                else if (Indices::waterEnabled)
                    // single (water) phase
                    dofFluidState.setPressure(phaseIdx, pressure);
            }

            if (has_xmf && has_ymf) {
                const auto& xmfData = fp.get_double("XMF");
                const auto& ymfData = fp.get_double("YMF");
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    const std::size_t data_idx = compIdx * numDof + dofIdx;
                    const Scalar xmf = xmfData[data_idx];
                    const Scalar ymf = ymfData[data_idx];

                    dofFluidState.setMoleFraction(FluidSystem::oilPhaseIdx, compIdx, xmf);
                    dofFluidState.setMoleFraction(FluidSystem::gasPhaseIdx, compIdx, ymf);
                }
            }

            if (has_zmf) {
                zmf_initialization_ = true;
                const auto& zmfData = fp.get_double("ZMF");
                for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
                    const std::size_t data_idx = compIdx * numDof + dofIdx;
                    const Scalar zmf = zmfData[data_idx];
                    dofFluidState.setMoleFraction(compIdx, zmf);

                    if (gas_active) {
                        const auto ymf = (dofFluidState.saturation(FluidSystem::gasPhaseIdx) > 0.) ? zmf : Scalar{0};
                        dofFluidState.setMoleFraction(FluidSystem::gasPhaseIdx, compIdx, ymf);
                    }
                    if (oil_active) {
                        const auto xmf = (dofFluidState.saturation(FluidSystem::oilPhaseIdx) > 0.) ? zmf : Scalar{0};
                        dofFluidState.setMoleFraction(FluidSystem::oilPhaseIdx, compIdx, xmf);
                    }
                }
            }
        }
        OPM_END_PARALLEL_TRY_CATCH_LOG(deferredLogger,
                                     "FlowProblemComp: invalid explicit initial state: ",
                                     comm.rank() == 0, comm);

        const auto globalNormalizedCellCount = comm.sum(normalizedCellCount);
        const auto globalMaxDeviation = comm.max(maxNormalizationDeviation);
        if (globalNormalizedCellCount > 0 && comm.rank() == 0) {
            OpmLog::warning(
                "EXPLICIT_SATURATION_NORMALIZATION",
                fmt::format("Normalized explicit saturations in {} cells; "
                            "largest absolute deviation of their input sum from 1: {:.6g}",
                            globalNormalizedCellCount,
                            globalMaxDeviation));
        }

        if (water_active && Parameters::Get<Parameters::NormalizeExplicitSwat>()) {
            normalizeExplicitSwat_();
        }
    }

    // The explicit saturations describe the cell before the hydrocarbon
    // flash. SGAS and the oil saturation So = 1 - SWAT - SGAS each hold
    // their input composition at the vapour or liquid EOS root, whatever the
    // stable state, and with volume shift applied. After flashing the total,
    // water and the flashed phases are rescaled to fill the pore volume:
    //
    //   Sw = SWAT / (SWAT + n * Vm_flash),  n = So / Vm_liquid + SGAS / Vm_vapour
    void normalizeExplicitSwat_()
    {
        using FlashSolver = GetPropType<TypeTag, Properties::FlashSolver>;
        // Flash as the model does, so that this converges wherever the model's flash does.
        const Scalar flash_tolerance = Parameters::Get<Parameters::FlashTolerance<Scalar>>();
        const int flash_verbosity = Parameters::Get<Parameters::FlashVerbosity>();
        const auto flash_method
            = ptFlashMethodFromString(Parameters::Get<Parameters::FlashTwoPhaseMethod>());
        bool zmf_oil_and_gas = false;

        // A failing flash on one rank must not leave the others in the reduction below.
        const auto& comm = this->simulator().vanguard().grid().comm();
        OPM_BEGIN_PARALLEL_TRY_CATCH();
        for (std::size_t cell = 0; cell < initialFluidStates_.size(); ++cell) {
            auto& fs = initialFluidStates_[cell];
            const Scalar sw_in = fs.saturation(FluidSystem::waterPhaseIdx);
            if (sw_in <= 0.0 || sw_in >= 1.0) {
                continue;
            }
            if (!zmf_oil_and_gas && zmf_initialization_
                && FluidSystem::phaseIsActive(FluidSystem::oilPhaseIdx)
                && FluidSystem::phaseIsActive(FluidSystem::gasPhaseIdx)
                && fs.saturation(FluidSystem::oilPhaseIdx) > 0.0
                && fs.saturation(FluidSystem::gasPhaseIdx) > 0.0) {
                zmf_oil_and_gas = true;
            }

            const unsigned eos_region = eosRegionIndex(cell);
            typename FluidSystem::template ParameterCache<Scalar> param_cache(eos_region);

            // Hydrocarbon moles per unit pore volume as given. Each given phase holds its
            // input composition, ZMF or XMF/YMF, before the flash, so this is the molar
            // volume of that composition at the phase's own root.
            Dune::FieldVector<Scalar, numComponents> moles(0.0);
            Scalar total_moles = 0.0;
            for (const unsigned phaseIdx : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                const Scalar saturation = fs.saturation(phaseIdx);
                if (!FluidSystem::phaseIsActive(phaseIdx) || saturation <= 0.0) {
                    continue;
                }
                param_cache.updatePhase(fs, phaseIdx);
                const Scalar phase_moles = saturation / param_cache.correctedMolarVolume(phaseIdx);
                for (unsigned c = 0; c < numComponents; ++c) {
                    moles[c] += phase_moles * fs.moleFraction(phaseIdx, c);
                }
                total_moles += phase_moles;
            }
            if (total_moles <= 0.0) {
                continue;
            }

            // Overall composition of the given phases, which is ZMF itself with ZMF input.
            // Floor and renormalize it as the model does before its flash.
            Dune::FieldVector<Scalar, numComponents> z(0.0);
            Scalar sum_z = 0.0;
            for (unsigned c = 0; c < numComponents; ++c) {
                z[c] = std::max(moles[c] / total_moles, IntensiveQuantities::compositionFloor);
                sum_z += z[c];
            }

            InitialFluidState flash_fs;
            flash_fs.setEosRegionIndex(eos_region);
            flash_fs.setTemperature(fs.temperature(0));
            flash_fs.setPressure(FluidSystem::oilPhaseIdx, fs.pressure(FluidSystem::oilPhaseIdx));
            flash_fs.setPressure(FluidSystem::gasPhaseIdx, fs.pressure(FluidSystem::gasPhaseIdx));
            for (unsigned c = 0; c < numComponents; ++c) {
                flash_fs.setMoleFraction(c, z[c] / sum_z);
                flash_fs.setKvalue(c, flash_fs.wilsonK_(c));
            }
            flash_fs.setLvalue(-1.0);
            FlashSolver::flash_solve_scalar(
                flash_fs, flash_method, flash_tolerance, flash_verbosity);

            // A single-phase result has L = 0 or 1, so only one phase counts.
            const Scalar L = flash_fs.L();
            Scalar vm_flash = 0.0;
            if (L > 0.0) {
                param_cache.updatePhase(flash_fs, FluidSystem::oilPhaseIdx);
                vm_flash += L * param_cache.correctedMolarVolume(FluidSystem::oilPhaseIdx);
            }
            if (L < 1.0) {
                param_cache.updatePhase(flash_fs, FluidSystem::gasPhaseIdx);
                vm_flash += (1.0 - L) * param_cache.correctedMolarVolume(FluidSystem::gasPhaseIdx);
            }

            const Scalar sw = sw_in / (sw_in + total_moles * vm_flash);
            const Scalar hc_scale = (1.0 - sw) / (1.0 - sw_in);

            fs.setSaturation(FluidSystem::waterPhaseIdx, sw);
            if (FluidSystem::phaseIsActive(FluidSystem::gasPhaseIdx)) {
                fs.setSaturation(FluidSystem::gasPhaseIdx,
                                 fs.saturation(FluidSystem::gasPhaseIdx) * hc_scale);
            }
            if (FluidSystem::phaseIsActive(FluidSystem::oilPhaseIdx)) {
                fs.setSaturation(FluidSystem::oilPhaseIdx,
                                 fs.saturation(FluidSystem::oilPhaseIdx) * hc_scale);
            }
        }
        OPM_END_PARALLEL_TRY_CATCH("FlowProblemComp::normalizeExplicitSwat_() failed: ", comm);

        if (comm.max(zmf_oil_and_gas ? 1 : 0) > 0 && comm.rank() == 0) {
            OpmLog::warning("ZMF is given with both oil and gas saturations; both phases take "
                            "the ZMF composition when SWAT is normalized.");
        }
    }

private:
    //! The index (from conti0EqIdx) of the conservation equation of the component of SOURCE
    //! with this name.
    static unsigned sourceEquation_(const std::string& name)
    {
        const auto upper = [](std::string_view text) {
            std::string result(text);
            std::ranges::transform(result, result.begin(),
                                   [](const unsigned char c) { return std::toupper(c); });
            return result;
        };
        // the name is in upper case, as Source stores it
        const std::string& wanted = name;
        std::string known;
        for (unsigned compIdx = 0; compIdx < numComponents; ++compIdx) {
            if (upper(FluidSystem::componentName(compIdx)) == wanted) {
                return compIdx;
            }
            known += (known.empty() ? "" : " ") + std::string(FluidSystem::componentName(compIdx));
        }
        if constexpr (Indices::waterEnabled) {
            if (wanted == "WATER") {
                return numComponents;
            }
            known += (known.empty() ? "" : " ") + std::string("WATER");
        }
        OPM_THROW(std::runtime_error,
                  "SOURCE: unknown component " + name + ", the components are " + known);
    }

    //! The components of all SOURCE records, in every report step, have to be components of
    //! the deck (or WATER): checked, and the equation of each name found, before the run
    //! starts (single-threaded, so that the assembly only looks them up).
    void validateSource_()
    {
        const auto& schedule = this->simulator().vanguard().schedule();
        bool energyGiven = false;
        for (std::size_t step = 0; step < schedule.size(); ++step) {
            const auto& source = schedule[step].source();
            hasSource_ = hasSource_ || source.size() > 0;
            for (const auto& cell : source) {
                for (const auto& item : cell.second) {
                    // throws for an unknown name
                    sourceEquations_.try_emplace(item.component, sourceEquation_(item.component));
                    energyGiven = energyGiven || item.hrate || item.temperature;
                }
            }
        }
        if (energyGiven) {
            OpmLog::warning("SOURCE: HRATE and TEMP are ignored, the model has no energy equation");
        }
    }

    bool hasSource_ = false;
    // the equation (from conti0EqIdx) of each component name of SOURCE
    std::unordered_map<std::string, unsigned> sourceEquations_;

    /// Warn about the type-1 EQUIL cells that the initial flash split into gas
    /// and liquid.
    void reportTwoPhaseEquilCells_()
    {
        if (!twoPhaseCheckRegions_.has_value()) {
            return;
        }

        const auto liquidFraction = [this](const std::size_t cell) {
            const auto& intQuants
                = this->model().intensiveQuantities(static_cast<unsigned>(cell), /*timeIdx=*/0);
            return getValue(intQuants.fluidState().L());
        };
        const auto& vanguard = this->simulator().vanguard();
        EQUIL::Comp::reportTwoPhaseCells(*twoPhaseCheckRegions_,
                                         vanguard.cellCenterDepths(),
                                         liquidFraction,
                                         vanguard.eclState().getInitConfig().getEquil().size(),
                                         vanguard.gridView().comm());
        twoPhaseCheckRegions_.reset();
    }

    /// Print the composition versus depth of each equilibration region, as
    /// RPTSOL's SOLVD mnemonic requests. A region spans the mean depths of its
    /// cells' top and bottom faces, with numerical aquifer cells at their
    /// aquifer depths. It is represented by its last cell in input order
    /// other than a numerical aquifer cell, whose saturation table and scaled
    /// water end-points give the water saturations and whose PVT region gives
    /// the water column.
    void reportCompositionVersusDepth_(const EQUIL::Comp::InitialStateComputer<FluidSystem>& initialState,
                                       const std::vector<int>& eqlnum) const
    {
        const auto& vanguard = this->simulator().vanguard();
        const auto& comm = vanguard.gridView().comm();
        const auto numRegions = vanguard.eclState().getInitConfig().getEquil().size();
        const auto count = static_cast<int>(numRegions);
        const auto& depths = vanguard.cellCenterDepths();
        const auto aquiferCells =
            vanguard.eclState().aquifer().numericalAquifers().allAquiferCells();

        // Half the distance between the mean depths of a hexahedron's top and
        // bottom faces, or between the extreme corners of another cell.
        const auto halfThickness = [](const auto& geometry) {
            const auto depth = [&geometry](const int corner) -> Scalar
            { return geometry.corner(corner)[dimWorld - 1]; };
            if (geometry.corners() == 8) {
                Scalar topFace = 0;
                Scalar bottomFace = 0;
                for (int corner = 0; corner < 4; ++corner) {
                    topFace += depth(corner);
                    bottomFace += depth(corner + 4);
                }
                return std::abs(bottomFace - topFace) / 8;
            }
            Scalar shallowest = std::numeric_limits<Scalar>::max();
            Scalar deepest = std::numeric_limits<Scalar>::lowest();
            for (int corner = 0; corner < geometry.corners(); ++corner) {
                shallowest = std::min(shallowest, depth(corner));
                deepest = std::max(deepest, depth(corner));
            }
            return (deepest - shallowest) / 2;
        };

        // The last cell in input order represents a region, a numerical
        // aquifer cell only if the region has no other: those rank first.
        const auto representativeRank = [&aquiferCells,
                                          numCartesian = vanguard.cartesianSize()](const auto cartesianCell)
        {
            return static_cast<int>(cartesianCell)
                + (aquiferCells.contains(cartesianCell) ? 0 : numCartesian);
        };

        std::vector<Scalar> top(numRegions, std::numeric_limits<Scalar>::max());
        std::vector<Scalar> bottom(numRegions, std::numeric_limits<Scalar>::lowest());
        std::vector<int> lastCell(numRegions, -1);
        for (const auto& element : elements(vanguard.gridView())) {
            const auto cell = this->elementMapper().index(element);
            const auto r = static_cast<std::size_t>(eqlnum[cell]);
            const auto cartesianCell = vanguard.cartesianIndex(cell);
            // A numerical aquifer cell sits at its aquifer depth.
            const Scalar half = aquiferCells.contains(cartesianCell)
                ? Scalar{0} : halfThickness(element.geometry());
            top[r] = std::min(top[r], depths[cell] - half);
            bottom[r] = std::max(bottom[r], depths[cell] + half);
            lastCell[r] = std::max(lastCell[r], representativeRank(cartesianCell));
        }
        comm.min(top.data(), count);
        comm.max(bottom.data(), count);
        comm.max(lastCell.data(), count);

        const bool waterActive = FluidSystem::phaseIsActive(FluidSystem::waterPhaseIdx);
        std::vector<int> satTable(numRegions, -1);
        std::vector<int> pvtRegion(numRegions, -1);
        std::vector<Scalar> swl(numRegions, std::numeric_limits<Scalar>::lowest());
        std::vector<Scalar> swu(numRegions, std::numeric_limits<Scalar>::lowest());
        for (const auto& element : elements(vanguard.gridView())) {
            const auto cell = this->elementMapper().index(element);
            const auto r = static_cast<std::size_t>(eqlnum[cell]);
            if (representativeRank(vanguard.cartesianIndex(cell)) == lastCell[r]) {
                satTable[r] = this->materialLawManager().satnumRegionIdx(cell);
                pvtRegion[r] = this->pvtnum_.empty() ? 0 : this->pvtnum_[cell];
                if (waterActive) {
                    const auto& eps = this->materialLawManager().oilWaterScaledEpsInfoDrainage(cell);
                    swl[r] = eps.Swl;
                    swu[r] = eps.Swu;
                }
            }
        }
        comm.max(satTable.data(), count);
        comm.max(pvtRegion.data(), count);
        comm.max(swl.data(), count);
        comm.max(swu.data(), count);

        using StateComputer = EQUIL::Comp::InitialStateComputer<FluidSystem>;
        using ReportRegion = typename StateComputer::ReportRegion;
        std::vector<ReportRegion> regions(numRegions);
        for (std::size_t r = 0; r < numRegions; ++r) {
            // A region without cells is left out of the report.
            if (satTable[r] < 0) {
                continue;
            }
            regions[r] = ReportRegion{top[r], bottom[r],
                                      waterActive ? swl[r] : Scalar{0},
                                      waterActive ? swu[r] : Scalar{1},
                                      static_cast<unsigned>(pvtRegion[r])};
        }

        // The process that holds a region's representative cell reads the
        // water at the report depths off that cell's capillary pressure curve.
        // The lowest value marks a region without one.
        constexpr auto numDepths = static_cast<std::size_t>(StateComputer::numReportDepths);
        // Pack saturation and Pcow together for a single reduction.
        constexpr auto stride = 2 * numDepths;
        std::vector<Scalar> water(numRegions * stride, std::numeric_limits<Scalar>::lowest());
        if constexpr (Indices::waterEnabled) {
            for (const auto& element : elements(vanguard.gridView())) {
                const auto cell = this->elementMapper().index(element);
                const auto r = static_cast<std::size_t>(eqlnum[cell]);
                if (representativeRank(vanguard.cartesianIndex(cell)) == lastCell[r]) {
                    const auto profile = initialState.reportWater(r, regions[r], cell,
                                                                  this->materialLawManager());
                    auto pos = r * stride;
                    for (const auto& entry : profile) {
                        water[pos++] = entry.swat;
                        water[pos++] = entry.pcow;
                    }
                }
            }
        }
        comm.max(water.data(), static_cast<int>(water.size()));

        if (comm.rank() != 0) {
            return;
        }
        for (std::size_t r = 0; r < numRegions; ++r) {
            const auto first = r * stride;
            if (water[first] > std::numeric_limits<Scalar>::lowest()) {
                regions[r].water.reserve(numDepths);
                for (auto pos = first; pos < first + stride; pos += 2) {
                    regions[r].water.push_back({water[pos], water[pos + 1]});
                }
            }
        }
        std::array<std::string_view, FluidSystem::numComponents> componentNames{};
        for (unsigned c = 0; c < componentNames.size(); ++c) {
            componentNames[c] = FluidSystem::componentName(c);
        }
        const auto rows = initialState.compositionVersusDepth(regions);
        std::string report;
        for (std::size_t r = 0; r < numRegions; ++r) {
            if (!rows[r].empty()) {
                report += EQUIL::Comp::formatCompositionVersusDepth(
                    r + 1, satTable[r] + 1, rows[r], componentNames,
                    vanguard.eclState().getDeckUnitSystem());
            }
        }
        OpmLog::note(report);
    }

    void handleSolventBC(const BCState::BCFace& /* bc */, RateVector& /* rate */) const override
    {
        throw std::logic_error("solvent is disabled for compositional modeling and you're trying to add solvent to BC");
    }

    void handlePolymerBC(const BCState::BCFace& /* bc */, RateVector& /* rate */) const override
    {
        throw std::logic_error("polymer is disabled for compositional modeling and you're trying to add polymer to BC");
    }

    void handleMicrBC(const BCState::BCFace& /* bc */, RateVector& /* rate */) const override
    {
        throw std::logic_error("MICP is disabled for compositional modeling and you're trying to add microbes to BC");
    }

    void handleOxygBC(const BCState::BCFace& /* bc */, RateVector& /* rate */) const override
    {
        throw std::logic_error("MICP is disabled for compositional modeling and you're trying to add oxygen to BC");
    }

    void handleUreaBC(const BCState::BCFace& /* bc */, RateVector& /* rate */) const override
    {
        throw std::logic_error("MICP is disabled for compositional modeling and you're trying to add urea to BC");
    }

    std::vector<InitialFluidState> initialFluidStates_;
    /// Set by EQUIL until the initial flash has been checked, see
    /// EQUIL::Comp::InitialStateComputer::twoPhaseCheckRegions().
    std::optional<std::vector<int>> twoPhaseCheckRegions_;
    // Zero-based reservoir EOS region of each cell, empty for a single region.
    std::vector<int> eosnum_;

    bool zmf_initialization_ {false};

    bool enableEclOutput_{false};
    std::unique_ptr<EclWriterType> eclWriter_;
};

} // namespace Opm

#endif // OPM_FLOW_PROBLEM_COMP_HPP
