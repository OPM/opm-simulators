/*
  Copyright 2026, SINTEF Digital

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

#ifndef OPM_COMP_GRAPH_WELL_HPP
#define OPM_COMP_GRAPH_WELL_HPP

#include <opm/models/utils/propertysystem.hh>

#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/fluidstates/CompositionalFluidState.hpp>

#include <flowexperimental/comp/wells/CompWellFlash.hpp>
#include <flowexperimental/comp/wells/CompWellInterface.hpp>
#include <flowexperimental/graphwell/GraphWellEquations.hpp>
#include <flowexperimental/graphwell/GraphWellTopology.hpp>

#include <opm/simulators/wells/PerforationData.hpp>

#include <array>
#include <optional>
#include <vector>

namespace Opm {

class StandardCond;
class SummaryState;

/// A compositional well on the segment/connection layout of GraphWell.
///
/// A segment holds a pressure, the overall mole fractions and, with water, the
/// water volume fraction, and carries a mass balance for each component and
/// water. A connection between two segments holds the total mass rate from
/// the lower segment to the upper one and carries the pressure drop between
/// them. The connection of the top segment to the surface holds the total
/// surface rate, positive for injection, and carries the well control.
///
/// A standard well is one segment, and its connections take hydrostatic
/// offsets from the flow past each of them at the start of the time step. A
/// multisegment well has a segment for each WELSEGS segment, with implicit
/// hydrostatic and friction drops between them.
template <typename TypeTag>
class CompGraphWell : public CompWellInterface<TypeTag>
{
public:
    using Base = CompWellInterface<TypeTag>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Simulator = GetPropType<TypeTag, Properties::Simulator>;
    using Indices = GetPropType<TypeTag, Properties::Indices>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using SparseMatrixAdapter = GetPropType<TypeTag, Properties::SparseMatrixAdapter>;
    using BVector = typename Base::BVector;
    using SingleWellState = typename Base::SingleWellState;
    using CompConnectionData = PerforationData<Scalar>;

    static constexpr int num_comp = FluidSystem::numComponents;
    static constexpr int num_phases = FluidSystem::numPhases;
    static constexpr bool waterEnabled = Indices::waterEnabled;
    // water follows the hydrocarbon components in the segment equations
    static constexpr int water_comp_idx = num_comp;
    // unknowns and mass balances of a segment
    static constexpr int num_seg_eq = num_comp + (waterEnabled ? 1 : 0);
    static constexpr int num_res_eq = Indices::numEq;

    // segment unknowns: pressure, the first num_comp - 1 mole fractions, and
    // the water volume fraction
    static constexpr int SPres = 0;
    static constexpr int SZ0 = 1;
    static constexpr int SWFrac = waterEnabled ? num_comp : -1000;

    // Derivative slots of a term between two segments: the reservoir cell,
    // the segment the term is written for, the other segment, and the
    // connection rate.
    static constexpr int RES = num_res_eq;
    static constexpr int OTH = num_res_eq + num_seg_eq;
    static constexpr int QIDX = num_res_eq + 2 * num_seg_eq;
    using GEval = DenseAd::Evaluation<Scalar, num_res_eq + 2 * num_seg_eq + 1>;
    // derivatives with respect to the unknowns of one segment
    using SegEval = DenseAd::Evaluation<Scalar, num_seg_eq>;

    using Topology = GraphWellTopology<Scalar>;
    using Equations = GraphWellEquations<Scalar, num_seg_eq, num_res_eq>;
    using BVectorWell = typename Equations::BVectorWell;

    template <typename T>
    using FluidState = CompositionalFluidState<T, FluidSystem>;

    // the split of a stream at surface conditions
    struct SurfaceConditions
    {
        std::array<SegEval, num_phases> surface_densities{};
        std::array<SegEval, num_phases> volume_fractions{};
        std::array<std::array<SegEval, num_comp>, num_phases> mass_fractions{};

        SegEval density() const;
        SegEval massFraction(int comp_idx) const;
        SegEval waterMassFraction() const;
    };

    // fluid in a segment, per unit of its volume
    struct SegmentFluid
    {
        SegEval density{};
        SegEval viscosity{};
        // of each component, then of water
        std::array<SegEval, num_seg_eq> mass_fractions{};
        std::array<SegEval, num_seg_eq> concentrations{};
        bool water_only{false};
    };

    CompGraphWell(const Well& well,
                  int index_of_well,
                  const std::vector<CompConnectionData>& well_connection_data,
                  Scalar dwell_fraction_max,
                  Scalar dbhp_max_rel,
                  unsigned pvt_region_idx,
                  unsigned eos_region,
                  bool damp_section_densities);

    void init() override;

    void calculateExplicitQuantities(const Simulator& simulator,
                                     const SingleWellState& well_state) override;

    void updatePrimaryVariables(const Simulator& simulator,
                                const SingleWellState& well_state) override;

    bool iterateWellEq(const Simulator& simulator,
                       const Scalar dt,
                       SingleWellState& well_state) override;

    void apply(BVector& r) const override;

    void apply(const BVector& x, BVector& Ax) const override;

    void recoverWellSolutionAndUpdateWellState(const BVector& x,
                                               SingleWellState& well_state) override;

    bool getConvergence() const override;

    bool updateWellStatusAtConvergence(const SummaryState& summary_state,
                                       SingleWellState& well_state) const override;

    void addWellContributions(SparseMatrixAdapter& jacobian) const override;

    int numSegments() const { return topo_.numSegments(); }

private:
    const Scalar dwell_fraction_max_;
    const Scalar dbhp_max_rel_;
    const unsigned pvt_region_idx_;
    const unsigned eos_region_;
    const bool damp_section_densities_;

    Topology topo_;
    Equations equations_;
    bool multi_segment_{false};
    bool friction_{false};
    std::vector<Scalar> segment_volumes_;

    // unknowns of each segment and of each connection
    std::vector<std::array<Scalar, num_seg_eq>> seg_values_;
    std::vector<Scalar> conn_values_;
    Scalar temperature_{0};
    Scalar gravity_{0};
    // the last unknowns the well equations could be assembled for
    std::optional<std::pair<std::vector<std::array<Scalar, num_seg_eq>>,
                            std::vector<Scalar>>> assembled_values_;

    // the connection from each segment towards the wellhead
    std::vector<int> outlet_connections_;
    // hydrostatic and friction pressure drop over each connection between two
    // segments in the last assembly
    std::vector<Scalar> hydrostatic_drops_;
    std::vector<Scalar> friction_drops_;

    std::vector<SegmentFluid> segment_fluids_;
    // mass of each component and of water in each segment at the start of
    // the time step
    std::vector<std::array<Scalar, num_seg_eq>> prev_masses_;
    SurfaceConditions surface_conditions_;

    // wellbore volume of a standard well
    static constexpr Scalar standard_well_volume_ {21.6 * 0.001};
    // hydrocarbon volume fraction below which a segment holds water alone
    static constexpr Scalar min_hydrocarbon_fraction_ {1.e-8};
    // largest momentum residual [Pa] of a converged connection between segments
    static constexpr Scalar momentum_tolerance_ {1.0};

    // standard well: hydrostatic offset of each connection from the segment
    // pressure, and the density of the wellbore above each connection
    std::vector<Scalar> connection_pressure_diffs_;
    std::vector<Scalar> connection_densities_;
    static constexpr Scalar connection_density_weight_ {1. / 3.};

    // -- unknowns --
    SegEval segVariable(int seg, int idx) const;
    GEval connectionRate(int conn) const;
    template <typename T>
    FluidState<T> segmentFluidState(int seg) const;
    template <typename T>
    T segmentWaterFraction(int seg) const;
    void fillSegmentsWithInflow(const Simulator& simulator);
    void updateNewton(const BVectorWell& dx);
    void moveHalfwayTo(const std::vector<std::array<Scalar, num_seg_eq>>& seg,
                       const std::vector<Scalar>& conn);

    // -- AD layout --
    static GEval self(const SegEval& v);
    static GEval other(const SegEval& v);
    template <class ResEval>
    static GEval reservoir(const ResEval& v);

    // -- secondary quantities --
    void computeSegmentFluid(int seg, SegmentFluid& fluid) const;
    void updateSegmentFluids();
    void updateSurfaceConditions(const Simulator& simulator);
    template <typename T>
    void setSurfaceConditions(const StandardCond& surface_cond,
                              Scalar surface_water_density,
                              FluidState<T>& fluid_state,
                              const T& water_mass_fraction);

    // -- assembly --
    void assembleWellEq(const Simulator& simulator,
                        const SingleWellState& well_state,
                        double dt);
    bool assembleWellEqWithBackoff(const Simulator& simulator,
                                   SingleWellState& well_state,
                                   double dt);
    void addSegmentTerm(int row_seg, int eq, int self_seg, int other_seg, int conn,
                        const GEval& term);
    void addConnectionTerm(int conn, int self_seg, int other_seg, const GEval& term);
    void pinWaterOnlySegment(int seg);
    GEval perforationPressure(int perf) const;
    void perforationRates(const Simulator& simulator, int perf, bool allow_crossflow,
                          std::array<GEval, num_seg_eq>& rates) const;
    bool allDrawDownWrongDirection(const Simulator& simulator) const;
    void getMobility(const Simulator& simulator, int perf, std::vector<GEval>& mob) const;
    GEval controlEquation(const SingleWellState& well_state,
                          const SummaryState& summary_state) const;
    GEval productionControlEquation(const SingleWellState& well_state,
                                    const Well::ProductionControls& controls) const;
    GEval injectionControlEquation(const SingleWellState& well_state,
                                   const Well::InjectionControls& controls) const;

    // -- well state --
    void solveEqAndUpdateWellState(SingleWellState& well_state);
    void updateWellState(const BVectorWell& dx, SingleWellState& well_state);
    void updateWellStateFromPrimaryVariables(SingleWellState& well_state) const;
    void updateConnectionQuantities(const Simulator& simulator,
                                    SingleWellState& well_state) const;
    void updateSegmentQuantities(const StandardCond& surface_cond,
                                 Scalar surface_water_density,
                                 SingleWellState& well_state) const;
    bool updateWellControl(const SummaryState& summary_state,
                           SingleWellState& well_state,
                           bool check_rate_limits,
                           bool allow_status_change) const;

    // -- standard well hydrostatics --
    void updateConnectionPressureDiffs(const Simulator& simulator,
                                       Scalar wellbore_density,
                                       const SingleWellState& well_state);
    std::optional<Scalar>
    streamDensity(const std::array<Scalar, num_seg_eq>& mass_rates, Scalar pressure) const;

    bool isWaterInjector() const;
    template <typename T>
    T waterDensity(const T& pressure) const;
    template <typename T>
    T waterViscosity(const T& pressure) const;
    template <typename T>
    void flashFluidState(FluidState<T>& fluid_state) const;
};

} // end of namespace Opm

#include "CompGraphWell_impl.hpp"

#endif // OPM_COMP_GRAPH_WELL_HPP
