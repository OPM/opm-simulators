/*
  Copyright 2024, SINTEF Digital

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

#ifndef OPM_COMPOSITIONAL_WELL_MODEL_HPP
#define OPM_COMPOSITIONAL_WELL_MODEL_HPP

#include <opm/common/ErrorMacros.hpp>
#include <opm/output/data/Wells.hpp>

#include <opm/models/discretization/common/baseauxiliarymodule.hh>
#include <opm/input/eclipse/Schedule/Events.hpp>
#include <opm/input/eclipse/Schedule/Well/WellTestState.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>

#include <opm/material/constraintsolvers/PTFlashMethod.hpp>

#include <flowexperimental/comp/wells/CompWell.hpp>
#include <flowexperimental/comp/wells/CompWellState.hpp>

#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <opm/simulators/wells/WellConnectionAuxiliaryModule.hpp>

#include <opm/simulators/wells/PerforationData.hpp>

#include <opm/simulators/timestepping/SimulatorReport.hpp>

#include <opm/simulators/linalg/BlockVector.hpp>

#include <cstddef>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace Opm::Parameters {

// Damp the density of each wellbore section between two connections from one
// time step to the next. By default, the hydrostatic offset of each connection
// is damped instead.
struct CompWellDampSectionDensities { static constexpr bool value = false; };

} // namespace Opm::Parameters

namespace Opm {

class RegionVariableCollection;
class Schedule;
struct NewtonIterationContext;

template<typename TypeTag>
class CompWellModel : public WellConnectionAuxiliaryModule<TypeTag, CompWellModel<TypeTag>>
{
    using ElementContext = GetPropType<TypeTag, Properties::ElementContext>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using GridView = GetPropType<TypeTag, Properties::GridView>;
    using GlobalEqVector = GetPropType<TypeTag, Properties::GlobalEqVector>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using RateVector = GetPropType<TypeTag, Properties::RateVector>;
    using SparseMatrixAdapter = GetPropType<TypeTag, Properties::SparseMatrixAdapter>;
    using CompConnectionData = PerforationData<Scalar>;

    // using NeighborSet = typename BaseAuxiliaryModule<TypeTag>::NeighborSet;

public:
    using Simulator = GetPropType<TypeTag, Properties::Simulator>;

    using WellConnectionModule = WellConnectionAuxiliaryModule<TypeTag, CompWellModel<TypeTag>>;

    using Indices = GetPropType<TypeTag, Properties::Indices>;
    static const int numEq = Indices::numEq;
    using VectorBlockType = Dune::FieldVector<Scalar, numEq>;
    typedef Opm::BlockVector<VectorBlockType> BVector;


    // TODO: Scalar will probably to be TypeTag later
    using CompWellPtr = std::shared_ptr<CompWell<TypeTag> >;
    CompWellModel(Simulator& /*simulator*/, const NewtonIterationContext& /*iter_ctx*/);

    static void registerParameters();

    // No extra dofs are inserted for wells. (we use a Schur complement.)
    [[nodiscard]] unsigned numDofs() const override
    { return 0; }

//    void addNeighbors(std::vector<NeighborSet>& /* neighbors */) const override
//    {}

    void applyInitial() override {}

    // void linearize(SparseMatrixAdapter& /*matrix*/, GlobalEqVector& /*residual*/) override;

    template <class Restarter>
    void serialize(Restarter& /*res*/)
    {}

    template <class Restarter>
    void deserialize(Restarter& /*res*/)
    {}

    // OPMRST restart of compositional wells is not supported yet
    template<class Serializer>
    void serializeOp(Serializer& /*serializer*/)
    {}


    void beginEpisode() { beginReportStep(simulator_.episodeIndex()); }
    void beginReportStep(unsigned report_step);
    bool wellStructureChanged() const { return false; }
    void markWellStructureChanged() {}
    void continueReportStep() {}
    void beginTimeStep();
    void beginIteration();
    void restoreLastValidState();

     // FlowProblem calls these lifecycle hooks for well models.
     // Compositional wells currently keep no extra timestep snapshot state.
     void updateFailed() {}
     void advanceTimeLevel() {}

    void init();
    void endIteration() const {}
    void endTimeStep();
    void endEpisode() {}

    void computeTotalRatesForDof(RateVector& /*rate*/, unsigned /*globalIdx*/) const;

    // Adds the well sources to the residual and the diagonal Jacobian blocks in
    // one pass, which the TPFA linearizer does with --separate-sparse-source-terms.
    void addReservoirSourceTerms(GlobalEqVector& residual,
                                 const std::vector<typename SparseMatrixAdapter::MatrixBlock*>&
                                     diagMatAddress) const;
    //
    [[nodiscard]] data::Wells wellData() const;

    [[nodiscard]] data::WellBlockAveragePressures wellBlockAveragePressures() const {
         return data::WellBlockAveragePressures{};
    }
    [[nodiscard]] data::GroupAndNetworkValues groupAndNetworkData(const int&) const {
         return data::GroupAndNetworkValues{};
    }
    [[nodiscard]] WellTestState wellTestState() const {
         return WellTestState{};
    }

    void reportIntervalConnectionOilProduction([[maybe_unused]] const double              dt,
                                               [[maybe_unused]] const std::size_t         conn_opt_ix,
                                               [[maybe_unused]] RegionVariableCollection& regVars) const
    {}

    // using the solution x to recover the solution xw for wells and applying
    // xw to update Well State
    void recoverWellSolutionAndUpdateWellState(const BVector& x);

    bool addMatrixContributions() const { return add_matrix_contributions_; }

    // some functions to compile
    const Schedule& schedule() const { return schedule_; }
    auto begin() const { return well_container_.begin(); }
    auto end() const { return well_container_.end(); }
    bool empty() const { return well_container_.empty(); }

    // For the linear solver's well operator. The wells add no equations to
    // the CPR pressure system, so cprw works as cpr.
    int numLocalWellsEnd() const { return 0; }

    template <class PressureMatrix, class Vector>
    void addWellPressureEquations(PressureMatrix&, const Vector&, const bool, const bool) const {}

    template <class PressureMatrix>
    void addWellPressureEquationsStruct(PressureMatrix&) const {}

    template <class PressureMatrix, class Vector>
    void addWellPressureEquationsDomain(PressureMatrix&,
                                        const Vector&,
                                        const bool,
                                        const bool,
                                        const int) const
    { OPM_THROW(std::logic_error, "NLDD is not supported for compositional wells"); }

    const std::vector<std::vector<int>>& well_local_cells() const
    { OPM_THROW(std::logic_error, "NLDD is not supported for compositional wells"); }

    const std::map<std::string, int>& well_domain() const
    { OPM_THROW(std::logic_error, "NLDD is not supported for compositional wells"); }

    const SimulatorReportSingle& lastReport() const { return last_report_; }
    void prepareDeserialize(const int) {}
    const std::map<std::string, double>& wellOpenTimes() const { return well_open_times_; }
    const std::map<std::string, double>& wellCloseTimes() const { return well_close_times_; }
    const WellGroupEvents& reportStepStartEvents() const { return report_step_start_events_; }
    bool forceShutWellByName(const std::string& well_name, double simulation_time, bool dont_shut_grup_wells);

    template <class ReservoirCouplingSlave>
    void setReservoirCouplingSlave(ReservoirCouplingSlave*) {}

    template <class ReservoirCouplingMaster>
    void setReservoirCouplingMaster(ReservoirCouplingMaster*) {}

    bool getWellConvergence() const;

    // Stops or reopens the wells whose status does not fit the converged state
    // of a time step; returns whether any did, so that the iterations go on.
    bool updateWellStatusAtConvergence();

    // WellConnectionAuxiliaryModule uses these to put the connection cells into
    // the sparsity pattern
    int compressedIndexForInterior(std::size_t cartesian_cell_idx) const;

    std::vector<int> getCellsForConnections(const Well& well) const;

private:
     Simulator& simulator_;
     const Schedule& schedule_;
     const SummaryState& summary_state_;
     const EclipseState& ecl_state_;
     const Parallel::Communication& comm_;
     const bool add_matrix_contributions_;

     // we might need something lighter
     const CompositionalConfig& comp_config_;

     // we will need two to handle the changes between time stepping
     CompWellState<FluidSystem> comp_well_states_;

     // last accepted state, saved at the start of each report step and after each
     // successful time step; a failed time step restarts from it
     CompWellState<FluidSystem> last_valid_comp_well_states_;

     // limits of a Newton update of the wells, as for the black-oil wells
     Scalar dwell_fraction_max_;
     Scalar dbhp_max_rel_;
     // damp the density of each wellbore section rather than the hydrostatic
     // offset of each connection
     bool damp_section_densities_;
     // two-phase flash method of the wells, the one of the reservoir cells
     PTFlashMethod flash_method_;

     // this is needed for parallel running, not all the wells will be in the same process
     std::vector<Well> wells_ecl_;
     std::vector<std::vector<CompConnectionData> > well_connection_data_;
     std::vector<bool> locally_owned_wells_;
     std::vector<int> local_well_reference_cells_;
     // const Schedule& schedule_;
     std::vector<CompWellPtr> well_container_;

     mutable BVector x_local_;

     std::size_t local_num_cells_{0};
     SimulatorReportSingle last_report_{};
     std::map<std::string, double> well_open_times_;
     std::map<std::string, double> well_close_times_;
     WellGroupEvents report_step_start_events_{};

     void createWellContainer();
     void initWellContainer();

     void initWellConnectionData();
     void initWellState(unsigned report_step);

     void assemble(const double dt);

     void calculateExplicitQuantities();

     // flow_comp registers the black-oil model parameters, flowexp_comp does
     // not, so fall back to the default unless the parameter was given
     template <class Param>
     static Scalar wellNewtonLimit_();
};

} // end of namespace Opm

#include "CompWellModel_impl.hpp"

#endif // OPM_COMPOSITIONAL_WELL_MODEL_HPP
