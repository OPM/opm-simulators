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

#ifndef OPM_COMP_WELL_HPP
#define OPM_COMP_WELL_HPP

#include <opm/models/utils/propertysystem.hh>

#include <flowexperimental/comp/wells/CompWellEquations.hpp>
#include <flowexperimental/comp/wells/CompWellFlash.hpp>
#include <flowexperimental/comp/wells/CompWellInterface.hpp>
#include <flowexperimental/comp/wells/CompWellPhases.hpp>
#include <flowexperimental/comp/wells/CompWellPrimaryVariables.hpp>

#include <opm/material/constraintsolvers/PTFlashMethod.hpp>

#include <opm/simulators/wells/PerforationData.hpp>

#include <optional>

namespace Opm {

template <typename TypeTag>
class CompWell  : public CompWellInterface<TypeTag>
{
public:
    using Base = CompWellInterface<TypeTag>;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Simulator = GetPropType<TypeTag, Properties::Simulator>;
    using Indices = GetPropType<TypeTag, Properties::Indices>;
    using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
    using PrimaryVariables = CompWellPrimaryVariables<FluidSystem, Indices>;
    using SparseMatrixAdapter = GetPropType<TypeTag, Properties::SparseMatrixAdapter>;
    using WellEquations = CompWellEquations<Scalar, PrimaryVariables::numWellEq, Indices::numEq>;

    constexpr static unsigned num_comp = FluidSystem::numComponents;
    constexpr static int num_phases = FluidSystem::numPhases;
    constexpr static bool waterEnabled = Indices::waterEnabled;
    // water follows the hydrocarbon components in the rates and well equations
    constexpr static unsigned water_comp_idx = num_comp;

    using EvalWell = typename PrimaryVariables::EvalWell;
    using BVectorWell = typename WellEquations::BVectorWell;

    using VectorBlockType = typename Base::VectorBlockType;
    using BVector = typename Base::BVector;

    using SingleWellState = typename Base::SingleWellState;

    using CompConnectionData = PerforationData<Scalar>;

    template <typename T>
    using FluidState = CompositionalFluidState<T, FluidSystem>;

    // TODO: this can be a rate converter role later
    // currently, it has the surface densities for each phase and volume fractions for each phase
    // it is part of the secondary variables used in the assembling of the well equations
    struct SurfaceConditions
    {
        std::array<EvalWell, num_phases> surface_densities_{};
        std::array<EvalWell, num_phases> volume_fractions_{};
        std::array<std::array<EvalWell, num_comp>, num_phases> mass_fractions_{};

        EvalWell density() const {
            EvalWell density = 0.;
            for (int i = 0; i < num_phases; ++i) {
                density += surface_densities_[i] * volume_fractions_[i];
            }
            return density;
        }

        // TODO: it looks like that we can have a concept of component mass density?
        EvalWell massFraction(int comp_idx) const {
            EvalWell mass = 0.;
            // water carries no hydrocarbon components, so the miscible phases suffice
            for (unsigned  p = 0; p < FluidSystem::numMisciblePhases; ++p) {
                mass += surface_densities_[p] * volume_fractions_[p] * mass_fractions_[p][comp_idx];
            }
            return mass / density();
        }

        // mass fraction of the water phase in the surface stream
        EvalWell waterMassFraction() const {
            if constexpr (waterEnabled) {
                return surface_densities_[FluidSystem::waterPhaseIdx] *
                       volume_fractions_[FluidSystem::waterPhaseIdx] / density();
            } else {
                return EvalWell{0.};
            }
        }
    };

    CompWell(const Well& well,
             int index_of_well,
             const std::vector<CompConnectionData>& well_connection_data,
             Scalar dwell_fraction_max,
             Scalar dbhp_max_rel,
             unsigned pvt_region_idx,
             unsigned eos_region,
             bool damp_section_densities,
             PTFlashMethod flash_method);

    void init() override;

    void calculateExplicitQuantities(const Simulator& simulator,
                                     const SingleWellState& well_state) override;

    void updatePrimaryVariables(const Simulator& simulator,
                                const SingleWellState& well_state) override;

    void updateSecondaryQuantities(const Simulator& simulator);

    // TODO: control should be passed in later
    void assembleWellEq(const Simulator& simulator,
                        const SingleWellState& well_state,
                        const double dt);

    // assembleWellEq() that steps back towards the last primary variables it
    // succeeded for when assembly fails for the current ones; returns false
    // when it had to return to those
    bool assembleWellEqWithBackoff(const Simulator& simulator,
                                   SingleWellState& well_state,
                                   const double dt);

    bool iterateWellEq(const Simulator& simulator,
                       const Scalar dt,
                       SingleWellState& well_state) override;

    void solveEqAndUpdateWellState(SingleWellState& well_state);

    void apply(BVector& r) const override;

    void apply(const BVector& x, BVector& Ax) const override;

    void recoverWellSolutionAndUpdateWellState(const BVector& x,
                                               SingleWellState& well_state) override;

    bool getConvergence() const override;

    // Stops or reopens the well when its status does not fit the converged
    // state of a time step, and returns whether it did.
    bool updateWellStatusAtConvergence(const SummaryState& summary_state,
                                       SingleWellState& well_state) const;

    void addWellContributions(SparseMatrixAdapter&) const override;

private:

    // largest change of a fraction and relative change of the bhp in one
    // Newton update
    const Scalar dwell_fraction_max_;
    const Scalar dbhp_max_rel_;
    // PVT region of the connection cell, which gives the water properties
    const unsigned pvt_region_idx_;
    // reservoir EOS region of the wellbore flash, from the cell of the first
    // open connection
    const unsigned eos_region_;
    // damp the density of each wellbore section rather than the hydrostatic
    // offset of each connection
    const bool damp_section_densities_;
    // two-phase flash method of the wellbore and surface flashes, the one of
    // the reservoir cells
    const PTFlashMethod flash_method_;

    // primary variables
    PrimaryVariables primary_variables_;
    // the last primary variables the well equations could be assembled for
    std::optional<PrimaryVariables> assembled_primary_variables_;
    WellEquations well_equations_;

    // the following varialbes are temporary and remain to be cleaned up and re-organized
    // some are testing variables, and some are secondary variables might be kept
    // anyway, they are very rough prototype code for testing and will be changed
    const Scalar wellbore_volume_ {21.6*0.001};
    // hydrocarbon volume fraction below which the wellbore counts as holding water alone
    static constexpr Scalar min_hydrocarbon_fraction_ {1.e-8};
    // Hydrostatic pressure offset of each connection from BHP, calculated
    // from the flow past each connection at the start of the time step.
    std::vector<Scalar> connection_pressure_diffs_;
    // density of the wellbore fluid between each connection and the one above
    // it that gives these offsets
    std::vector<Scalar> connection_densities_;
    // Weight of the new density of each wellbore section between two connections,
    // or of the new offset of each connection, against the one of the last time
    // step. The densities are explicit, and the damping keeps them from swinging
    // with the flow they lead to.
    static constexpr Scalar connection_density_weight_ {1. / 3.};

    std::array<EvalWell, num_comp> mass_fractions_{0.};
    EvalWell fluid_density_{0.};
    // the mass for each component in wellbore at the start of the time step
    std::array<Scalar, num_comp> prev_component_masses_{0.};
    // the current mass for each component in wellbore, derived from the primary variables
    std::array<EvalWell, num_comp> component_masses_{0.};
    // water in the wellbore, kept outside the flash: mass at the start of the
    // time step, current mass and current mass fraction of the wellbore mixture
    Scalar prev_water_mass_{0.};
    EvalWell water_mass_{0.};
    EvalWell water_mass_fraction_{0.};
    // quantities used to calculate the quantities under the surface conditions
    SurfaceConditions surface_conditions_;

    // following are some secondary property or variables to be used for later
    void calculateSingleConnectionRate(const Simulator& simulator,
                                       const int con_idx,
                                       const bool allow_crossflow,
                                       std::vector<EvalWell>& con_rates) const;

    // whether no connection would flow in the direction of the well at the
    // current BHP
    bool allDrawDownWrongDirection_(const Simulator& simulator) const;

    void updateWellboreContents();

    // TODO: a better name
    void updateSurfaceQuantities(const Simulator& simulator);

    void getMobility(const Simulator& simulator,
                     const int connection_idx,
                     std::vector<EvalWell>& mob) const;


    // TODO: the following assembling functions will be moved to a separate assmeble class
    void assembleSourceTerm(const Scalar dt);

    void assembleControlEq(const SingleWellState& well_state,
                           const SummaryState& summary_state);

    void assembleControlEqProd(const SingleWellState& well_state,
                               const Well::ProductionControls& prod_controls,
                               EvalWell& control_eq) const;

    void assembleControlEqInj(const SingleWellState& well_state,
                              const Well::InjectionControls& inj_controls,
                              EvalWell& control_eq) const;

    void updatePrimaryVariablesNewton(const BVectorWell& dwells);

    // with passing in the SurfaceCondition, we should be able to do this in the primary variable class
    void updateWellStateFromPrimaryVariables(SingleWellState& well_state) const;

    // store the connection rates at surface conditions and the connection
    // pressures in the well state
    void updateConnectionQuantities(const Simulator& simulator,
                                    SingleWellState& well_state) const;

    void updateWellState(const BVectorWell& dwells,
                         SingleWellState& well_state);

    bool updateWellControl(const SummaryState& summary_state,
                           SingleWellState& well_state,
                           bool check_rate_limits,
                           bool allow_status_change) const;

    template <typename T>
    void
    updateSurfaceCondition_(const StandardCond& surface_cond,
                            const Scalar surface_water_density,
                            FluidState<T>& fluid_state,
                            const T& water_mass_fraction);

    bool isWaterInjector_() const;

    // water density at the given pressure and temperature via the fluid
    // system's water PVT of the well's PVT region
    template <typename T>
    T waterDensity_(const T& pressure, const Scalar temperature) const;

    // hydrostatic pressure offset of each connection from the reference depth,
    // from the density of the fluid flowing past it in the wellbore, damped
    // by the densities or offsets in the well state when they are for the same
    // connections
    void updateConnectionPressureDiffs_(const Simulator& simulator,
                                        const Scalar wellbore_density,
                                        const Scalar temperature,
                                        const SingleWellState& well_state);

    // density of a stream of the given component mass rates at the given
    // pressure and temperature; none for a stream without flow
    std::optional<Scalar>
    streamDensity_(const std::array<Scalar, PrimaryVariables::numWellConservationEq>& mass_rates,
                   const Scalar pressure,
                   const Scalar temperature);

    template <typename T>
    void
    flashFluidState_(FluidState<T>& fluid_state);
};

} // end of namespace Opm

#include "CompWell_impl.hpp"

#endif // OPM_COMPOSITIONAL_WELL_MODEL_HPP
