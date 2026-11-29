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

#ifndef OPM_SINGLE_COMP_WELL_STATE_HPP
#define OPM_SINGLE_COMP_WELL_STATE_HPP

#include <opm/common/ErrorMacros.hpp>

#include <opm/input/eclipse/Schedule/Well/WellEnums.hpp>
#include <opm/simulators/wells/PerforationData.hpp>

#include <stdexcept>
#include <string>
#include <vector>


namespace Opm {

class ScheduleState;

template <typename Scalar>
class CompConnectionData
{
public:
    CompConnectionData() = default;
    CompConnectionData(std::size_t num_connection,
                       std::size_t num_phases,
                       std::size_t num_components);

    CompConnectionData(const std::vector<PerforationData<Scalar>>& connections,
                       const std::size_t num_phases,
                       const CompositionalConfig& comp_config);

    std::vector<Scalar> pressure {};
    std::vector<Scalar> surface_phase_rates {}; // surface phase rates
    std::vector<Scalar> reservoir_phase_rates {}; // phase rates
    std::vector<Scalar> total_molar_fractions {};

    // connection_transmissibility_factor
    std::vector<Scalar> transmissibility_factor {};
    std::vector<int> satnum_id {};
    // local index of the connection cell
    std::vector<std::size_t> cell_index {};
    // global Cartesian index of the connection cell
    std::vector<std::size_t> global_index {};
};

template <typename FluidSystem>
class SingleCompWellState
{
public:
    using Scalar = typename FluidSystem::Scalar;

    SingleCompWellState(const std::string& name,
                        const CompositionalConfig& comp_config,
                        const Scalar temperature,
                        const std::vector<PerforationData<Scalar>>& connections,
                        bool is_producer);

    std::string name;
    bool producer;

    WellStatus status{WellStatus::OPEN};
    // the well cannot flow at its BHP limit: zero surface rate, floating BHP
    bool stopped{false};
    Scalar bhp{0};
    Scalar temperature{0};

    std::vector<Scalar> surface_phase_rates;
    // volume fraction of water in the wellbore; stays zero without a water phase
    Scalar wellbore_water_volume_fraction{0.};
    std::vector<Scalar> phase_fractions; // V or L
    std::vector<Scalar> reservoir_phase_rates;
    // WZMF
    std::vector<Scalar> total_molar_fractions;
    // WXMF WYMF and WAMF
    std::vector<std::vector<Scalar> > phase_molar_fractions;

    CompConnectionData<Scalar> connection_data;
    // density of the wellbore fluid between each connection and the one above
    // it and hydrostatic offset of each connection in the last time step the
    // well was solved, and the cells and depths of those connections and the
    // reference depth of the offsets; all empty before that
    std::vector<Scalar> connection_densities;
    std::vector<Scalar> connection_pressure_diffs;
    std::vector<std::size_t> connection_density_cells;
    std::vector<Scalar> connection_density_depths;
    Scalar connection_reference_depth{0};
    // pressure, overall mole fractions and water volume fraction of each
    // segment, and the mass rate through each connection between segments,
    // for a well solved on segments; empty before that
    std::vector<Scalar> segment_pressures;
    std::vector<Scalar> segment_mole_fractions;
    std::vector<Scalar> segment_water_fractions;
    std::vector<Scalar> segment_mass_rates;
    // for a multisegment well: the number of each segment, the surface phase
    // rates out of it towards the wellhead, negative for production, and the
    // hydrostatic and friction pressure drop from it to its outlet
    std::vector<int> segment_numbers;
    std::vector<Scalar> segment_surface_phase_rates;
    std::vector<Scalar> segment_hydrostatic_drops;
    std::vector<Scalar> segment_friction_drops;

    WellInjectorCMode injection_cmode{WellInjectorCMode::CMODE_UNDEFINED};
    WellProducerCMode production_cmode{WellProducerCMode::CMODE_UNDEFINED};

    // TODO: the function can be reorganized so that we do not need to have initSingleInjector
    // and initSingleProducer, but we split when update the targets
    // so we have a function update_targets() to split between injector and producer
    void update_producer_targets(const Well& well,
                                 const std::vector<std::vector<Scalar>>& cell_mole_fractions,
                                 const SummaryState& st);

    void update_injector_targets(const Well& well,
                                 const std::vector<std::vector<Scalar>>& cell_mole_fractions,
                                 const ScheduleState& schedule_state,
                                 const SummaryState& st);

    // The WELLSTRE composition an oil or gas injector injects.
    static const std::vector<double>& injectionStream(const ScheduleState& schedule_state,
                                                      const Well& well);

    void copyRuntimeStateFrom(const SingleCompWellState& other, bool keep_control);

    // stopped by the schedule or at its BHP limit: zero surface rate, floating BHP
    bool isStopped() const
    { return status == WellStatus::STOP || stopped; }

    Scalar get_total_surface_rate() const;
};

} // namespace Opm

#include "SingleCompWellState_impl.hpp"

#endif // OPM_SINGLE_COMP_WELL_STATE_HPP
