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

#include <fmt/format.h>
#include <fmt/ranges.h>

#include <opm/common/ErrorMacros.hpp>
#include <opm/common/Exceptions.hpp>
#include <opm/common/OpmLog/OpmLog.hpp>

#include <opm/input/eclipse/EclipseState/Tables/StandardCond.hpp>
#include <opm/input/eclipse/Schedule/MSW/WellSegments.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/simulators/wells/WellHelpers.hpp>

#include <flowexperimental/graphwell/GraphWellHelpers.hpp>

#include <dune/common/fmatrix.hh>
#include <dune/common/indices.hh>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <string>

namespace Opm {

template <typename TypeTag>
typename CompGraphWell<TypeTag>::SegEval
CompGraphWell<TypeTag>::SurfaceConditions::
density() const
{
    SegEval density = 0.;
    for (int p = 0; p < num_phases; ++p) {
        density += surface_densities[p] * volume_fractions[p];
    }
    return density;
}

template <typename TypeTag>
typename CompGraphWell<TypeTag>::SegEval
CompGraphWell<TypeTag>::SurfaceConditions::
massFraction(const int comp_idx) const
{
    // water carries no hydrocarbon components
    SegEval mass = 0.;
    for (unsigned p = 0; p < FluidSystem::numMisciblePhases; ++p) {
        mass += surface_densities[p] * volume_fractions[p] * mass_fractions[p][comp_idx];
    }
    return mass / density();
}

template <typename TypeTag>
typename CompGraphWell<TypeTag>::SegEval
CompGraphWell<TypeTag>::SurfaceConditions::
waterMassFraction() const
{
    if constexpr (waterEnabled) {
        return surface_densities[FluidSystem::waterPhaseIdx]
            * volume_fractions[FluidSystem::waterPhaseIdx] / density();
    } else {
        return SegEval{0.};
    }
}

template <typename TypeTag>
CompGraphWell<TypeTag>::
CompGraphWell(const Well& well,
              const int index_of_well,
              const std::vector<CompConnectionData>& well_connection_data,
              const Scalar dwell_fraction_max,
              const Scalar dbhp_max_rel,
              const unsigned pvt_region_idx,
              const unsigned eos_region,
              const bool damp_section_densities)
    : CompWellInterface<TypeTag>(well, index_of_well, well_connection_data)
    , dwell_fraction_max_(dwell_fraction_max)
    , dbhp_max_rel_(dbhp_max_rel)
    , pvt_region_idx_(pvt_region_idx)
    , eos_region_(eos_region)
    , damp_section_densities_(damp_section_densities)
{
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
init()
{
    Base::init();
    multi_segment_ = this->well_ecl_.isMultiSegment();
    if (multi_segment_) {
        const auto& segments = this->well_ecl_.getSegments();
        topo_ = Topology::fromWellSegments(segments, this->well_ecl_.getConnections());
        friction_ = segments.compPressureDrop() != WellSegments::CompPressureDrop::H__;
    } else {
        topo_ = Topology::singleSegment(this->well_ecl_);
    }
    if (topo_.numPerforations() != this->number_of_connection_) {
        OPM_THROW(std::logic_error,
                  fmt::format("Well {}: {} open connections in the segments, {} in the well",
                              this->name(), topo_.numPerforations(), this->number_of_connection_));
    }
    const int nseg = topo_.numSegments();
    segment_volumes_.resize(nseg);
    for (int seg = 0; seg < nseg; ++seg) {
        segment_volumes_[seg] = multi_segment_ ? topo_.segment(seg).volume : standard_well_volume_;
    }
    equations_.init(topo_);
    connection_pressure_diffs_.assign(this->number_of_connection_, 0.);
    seg_values_.assign(nseg, {});
    conn_values_.assign(topo_.numConnections(), 0.);
    // each segment is the lower end of the one connection towards the wellhead
    outlet_connections_.assign(nseg, -1);
    for (int conn = 0; conn < topo_.numConnections(); ++conn) {
        outlet_connections_[topo_.connection(conn).down] = conn;
    }
    hydrostatic_drops_.assign(topo_.numConnections(), 0.);
    friction_drops_.assign(topo_.numConnections(), 0.);
}

// ---------------------------------------------------------------------------
// unknowns

template <typename TypeTag>
typename CompGraphWell<TypeTag>::SegEval
CompGraphWell<TypeTag>::
segVariable(const int seg, const int idx) const
{
    SegEval v(seg_values_[seg][idx]);
    v.setDerivative(idx, 1.);
    return v;
}

template <typename TypeTag>
typename CompGraphWell<TypeTag>::GEval
CompGraphWell<TypeTag>::
connectionRate(const int conn) const
{
    GEval q(conn_values_[conn]);
    q.setDerivative(QIDX, 1.);
    return q;
}

template <typename TypeTag>
template <typename T>
typename CompGraphWell<TypeTag>::template FluidState<T>
CompGraphWell<TypeTag>::
segmentFluidState(const int seg) const
{
    static_assert(std::is_same_v<T, Scalar> || std::is_same_v<T, SegEval>);
    const auto value = [this, seg](const int idx) -> T {
        if constexpr (std::is_same_v<T, Scalar>) {
            return seg_values_[seg][idx];
        } else {
            return segVariable(seg, idx);
        }
    };
    FluidState<T> fluid_state;
    std::array<T, num_comp> mole_fractions;
    T sum = 0.;
    for (int i = 0; i < num_comp - 1; ++i) {
        mole_fractions[i] = value(SZ0 + i);
        sum += mole_fractions[i];
    }
    mole_fractions[num_comp - 1] = 1. - sum;
    for (int i = 0; i < num_comp; ++i) {
        if constexpr (std::is_same_v<T, Scalar>) {
            mole_fractions[i] = std::max(mole_fractions[i], Scalar{1.e-10});
        } else {
            mole_fractions[i].setValue(std::max(mole_fractions[i].value(), Scalar{1.e-10}));
        }
        fluid_state.setMoleFraction(i, mole_fractions[i]);
    }
    const T pressure = value(SPres);
    fluid_state.setPressure(FluidSystem::oilPhaseIdx, pressure);
    fluid_state.setPressure(FluidSystem::gasPhaseIdx, pressure);
    if constexpr (waterEnabled) {
        fluid_state.setPressure(FluidSystem::waterPhaseIdx, pressure);
    }
    fluid_state.setTemperature(temperature_);
    for (int i = 0; i < num_comp; ++i) {
        fluid_state.setKvalue(i, fluid_state.wilsonK_(i, eos_region_));
    }
    fluid_state.setLvalue(-1.);
    return fluid_state;
}

template <typename TypeTag>
template <typename T>
T
CompGraphWell<TypeTag>::
segmentWaterFraction(const int seg) const
{
    if constexpr (!waterEnabled) {
        return T{0.};
    } else if constexpr (std::is_same_v<T, Scalar>) {
        return seg_values_[seg][SWFrac];
    } else {
        return segVariable(seg, SWFrac);
    }
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
updatePrimaryVariables(const Simulator& simulator,
                       const SingleWellState& well_state)
{
    temperature_ = well_state.temperature;
    gravity_ = simulator.problem().gravity()[2];
    const int nseg = topo_.numSegments();
    const int nconn = topo_.numConnections();
    const int top = topo_.topSegment();

    const bool have_segments = std::ssize(well_state.segment_pressures) == nseg
        && std::ssize(well_state.segment_mole_fractions) == nseg * num_comp
        && std::ssize(well_state.segment_water_fractions) == nseg
        && std::ssize(well_state.segment_mass_rates) == nconn;

    const auto set_segment = [this](const int seg, const Scalar pressure,
                                    const auto& mole_fractions, const Scalar water_fraction) {
        auto& values = seg_values_[seg];
        values[SPres] = pressure;
        Scalar sum = 0.;
        for (int i = 0; i < num_comp; ++i) {
            sum += std::max(mole_fractions[i], Scalar{1.e-10});
        }
        for (int i = 0; i < num_comp - 1; ++i) {
            values[SZ0 + i] = std::max(mole_fractions[i], Scalar{1.e-10}) / sum;
        }
        if constexpr (waterEnabled) {
            values[SWFrac] = std::clamp(water_fraction, Scalar{0.}, Scalar{1.});
        }
    };

    if (have_segments) {
        // The top segment holds the BHP of the well state, which a control
        // change can set; the segments below keep their pressure differences.
        const Scalar shift = well_state.bhp - well_state.segment_pressures[top];
        for (int seg = 0; seg < nseg; ++seg) {
            const auto first = well_state.segment_mole_fractions.begin() + seg * num_comp;
            set_segment(seg, well_state.segment_pressures[seg] + shift,
                        std::vector<Scalar>(first, first + num_comp),
                        well_state.segment_water_fractions[seg]);
        }
        conn_values_ = well_state.segment_mass_rates;
    } else {
        for (int seg = 0; seg < nseg; ++seg) {
            set_segment(seg, well_state.bhp, well_state.total_molar_fractions,
                        well_state.wellbore_water_volume_fraction);
        }
        if (nseg > 1) {
            // a hydrostatic column of the fluid of the top segment
            SegmentFluid fluid;
            computeSegmentFluid(top, fluid);
            const Scalar top_depth = topo_.segment(top).depth;
            for (int seg = 0; seg < nseg; ++seg) {
                seg_values_[seg][SPres] += fluid.density.value() * gravity_
                    * (topo_.segment(seg).depth - top_depth);
            }
        }
        conn_values_.assign(nconn, 0.);
        if (multi_segment_ && this->well_ecl_.isProducer()) {
            fillSegmentsWithInflow(simulator);
        }
    }
    conn_values_[topo_.surfaceConnection()] = well_state.get_total_surface_rate();
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
fillSegmentsWithInflow(const Simulator& simulator)
{
    // A new producer starts with each segment full of the stream flowing
    // through it: what its connections and the segments below it take from the
    // reservoir at the start.
    updateSegmentFluids();
    const bool allow_crossflow = this->well_ecl_.getAllowCrossFlow()
        || allDrawDownWrongDirection(simulator);
    const int nseg = topo_.numSegments();
    const auto outlet = [this](const int seg) {
        const auto& connection = topo_.connection(outlet_connections_[seg]);
        return connection.kind == Topology::ConnectionKind::Surface ? -1 : connection.up;
    };
    std::vector<std::array<Scalar, num_seg_eq>> through(nseg);
    std::array<GEval, num_seg_eq> rates;
    for (int perf = 0; perf < this->number_of_connection_; ++perf) {
        perforationRates(simulator, perf, allow_crossflow, rates);
        for (int seg = topo_.segmentOfPerforation(perf); seg >= 0; seg = outlet(seg)) {
            for (int i = 0; i < num_seg_eq; ++i) {
                // the rates are into the reservoir
                through[seg][i] -= rates[i].value();
            }
        }
    }

    for (int seg = 0; seg < nseg; ++seg) {
        Scalar hydrocarbon_mass = 0.;
        std::array<Scalar, num_comp> moles{};
        for (int i = 0; i < num_comp; ++i) {
            const Scalar mass = std::max(through[seg][i], Scalar{0.});
            hydrocarbon_mass += mass;
            moles[i] = mass / FluidSystem::molarMass(i);
        }
        Scalar water_mass = 0.;
        if constexpr (waterEnabled) {
            water_mass = std::max(through[seg][water_comp_idx], Scalar{0.});
        }
        if (hydrocarbon_mass + water_mass == 0.) {
            continue; // nothing flows in, so the segment keeps its fluid
        }
        auto& values = seg_values_[seg];
        if (hydrocarbon_mass > 0.) {
            // the floor the mole fractions of a segment have elsewhere
            constexpr Scalar min_mole_fraction = 1.e-10;
            const Scalar total = std::accumulate(moles.begin(), moles.end(), Scalar{0.});
            Scalar sum = 0.;
            for (auto& n : moles) {
                n = std::max(n / total, min_mole_fraction);
                sum += n;
            }
            for (int i = 0; i < num_comp - 1; ++i) {
                values[SZ0 + i] = moles[i] / sum;
            }
        }
        if constexpr (waterEnabled) {
            // the volume fraction of water at the segment pressure
            Scalar water_fraction = 1.;
            if (hydrocarbon_mass > 0.) {
                values[SWFrac] = 0.;
                SegmentFluid hydrocarbon;
                computeSegmentFluid(seg, hydrocarbon);
                const Scalar water_volume = water_mass / waterDensity(values[SPres]);
                const Scalar hydrocarbon_volume = hydrocarbon_mass / hydrocarbon.density.value();
                water_fraction = water_volume / (water_volume + hydrocarbon_volume);
            }
            values[SWFrac] = water_fraction;
        }
        const int conn = outlet_connections_[seg];
        if (topo_.connection(conn).kind != Topology::ConnectionKind::Surface) {
            conn_values_[conn] = std::accumulate(through[seg].begin(), through[seg].end(),
                                                 Scalar{0.});
        }
    }

    // a hydrostatic column of the fluid in each segment
    updateSegmentFluids();
    const Scalar top_pressure = seg_values_[topo_.topSegment()][SPres];
    std::vector<Scalar> pressures(nseg, top_pressure);
    for (int seg = 0; seg < nseg; ++seg) {
        for (int down = seg; outlet(down) >= 0; down = outlet(down)) {
            pressures[seg] += segment_fluids_[down].density.value() * gravity_
                * topo_.connection(outlet_connections_[down]).depth_diff;
        }
    }
    for (int seg = 0; seg < nseg; ++seg) {
        seg_values_[seg][SPres] = pressures[seg];
    }
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
updateNewton(const BVectorWell& dx)
{
    using namespace Dune::Indices;
    constexpr Scalar pressure_lower_limit = 1. * unit::barsa - 1. * unit::Pascal;
    for (int seg = 0; seg < topo_.numSegments(); ++seg) {
        auto& values = seg_values_[seg];
        const auto& dseg = dx[_0][seg];
        const Scalar max_change = dbhp_max_rel_ * std::abs(values[SPres]);
        values[SPres] = std::max(values[SPres] - std::clamp(dseg[SPres], -max_change, max_change),
                                 pressure_lower_limit);
        for (int i = SZ0; i < num_seg_eq; ++i) {
            values[i] -= std::clamp(dseg[i], -dwell_fraction_max_, dwell_fraction_max_);
        }
        std::array<Scalar, num_comp> mole_fractions{};
        Scalar sum = 0.;
        for (int i = 0; i < num_comp - 1; ++i) {
            mole_fractions[i] = std::clamp(values[SZ0 + i], Scalar{1.e-10}, Scalar{1.});
            sum += mole_fractions[i];
        }
        mole_fractions[num_comp - 1] = std::max(1. - sum, 1.e-10);
        sum += mole_fractions[num_comp - 1];
        for (int i = 0; i < num_comp - 1; ++i) {
            values[SZ0 + i] = mole_fractions[i] / sum;
        }
        if constexpr (waterEnabled) {
            values[SWFrac] = std::clamp(values[SWFrac], Scalar{0.}, Scalar{1.});
        }
    }
    for (int conn = 0; conn < topo_.numConnections(); ++conn) {
        conn_values_[conn] -= dx[_1][conn][0];
    }
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
moveHalfwayTo(const std::vector<std::array<Scalar, num_seg_eq>>& seg,
              const std::vector<Scalar>& conn)
{
    for (std::size_t s = 0; s < seg_values_.size(); ++s) {
        for (int i = 0; i < num_seg_eq; ++i) {
            seg_values_[s][i] = 0.5 * (seg_values_[s][i] + seg[s][i]);
        }
    }
    for (std::size_t c = 0; c < conn_values_.size(); ++c) {
        conn_values_[c] = 0.5 * (conn_values_[c] + conn[c]);
    }
}

// ---------------------------------------------------------------------------
// AD layout

template <typename TypeTag>
typename CompGraphWell<TypeTag>::GEval
CompGraphWell<TypeTag>::
self(const SegEval& v)
{
    GEval out(v.value());
    for (int k = 0; k < num_seg_eq; ++k) {
        out.setDerivative(RES + k, v.derivative(k));
    }
    return out;
}

template <typename TypeTag>
typename CompGraphWell<TypeTag>::GEval
CompGraphWell<TypeTag>::
other(const SegEval& v)
{
    GEval out(v.value());
    for (int k = 0; k < num_seg_eq; ++k) {
        out.setDerivative(OTH + k, v.derivative(k));
    }
    return out;
}

template <typename TypeTag>
template <class ResEval>
typename CompGraphWell<TypeTag>::GEval
CompGraphWell<TypeTag>::
reservoir(const ResEval& v)
{
    GEval out(v.value());
    for (int k = 0; k < num_res_eq; ++k) {
        out.setDerivative(k, v.derivative(k));
    }
    return out;
}

// ---------------------------------------------------------------------------
// secondary quantities

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
computeSegmentFluid(const int seg, SegmentFluid& fluid) const
{
    const SegEval water_fraction = segmentWaterFraction<SegEval>(seg);
    const SegEval pressure = segVariable(seg, SPres);
    SegEval water_density = 0.;
    SegEval water_viscosity = 0.;
    if constexpr (waterEnabled) {
        water_density = waterDensity(pressure);
        if (friction_) {
            water_viscosity = waterViscosity(pressure);
        }
    }
    // per unit volume, so that a segment without volume has a density too
    WellboreContents<SegEval, num_comp> contents;
    fluid.water_only = !(water_fraction.value() < 1.);
    if (!fluid.water_only) {
        auto fluid_state = segmentFluidState<SegEval>(seg);
        flashFluidState(fluid_state);
        contents = wellboreContents(fluid_state, water_fraction, water_density, Scalar{1.});
        if (friction_) {
            typename FluidSystem::template ParameterCache<SegEval> param_cache {eos_region_};
            param_cache.updateAll(fluid_state);
            SegEval hydrocarbon_viscosity = 0.;
            for (const int phase : {FluidSystem::oilPhaseIdx, FluidSystem::gasPhaseIdx}) {
                hydrocarbon_viscosity += fluid_state.saturation(phase)
                    * FluidSystem::viscosity(fluid_state, param_cache, phase);
            }
            fluid.viscosity = (1. - water_fraction) * hydrocarbon_viscosity
                + water_fraction * water_viscosity;
        }
    } else {
        const auto fluid_state = segmentFluidState<Scalar>(seg);
        contents = waterOnlyWellboreContents(fluid_state, water_fraction, water_density,
                                             Scalar{1.});
        fluid.viscosity = water_viscosity;
    }
    fluid.density = contents.density;
    for (int i = 0; i < num_comp; ++i) {
        fluid.mass_fractions[i] = contents.mass_fractions[i];
        fluid.concentrations[i] = contents.component_masses[i];
    }
    if constexpr (waterEnabled) {
        fluid.mass_fractions[water_comp_idx] = contents.water_mass_fraction;
        fluid.concentrations[water_comp_idx] = contents.water_mass;
    }
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
updateSegmentFluids()
{
    segment_fluids_.resize(topo_.numSegments());
    for (int seg = 0; seg < topo_.numSegments(); ++seg) {
        computeSegmentFluid(seg, segment_fluids_[seg]);
    }
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
updateSurfaceConditions(const Simulator& simulator)
{
    const auto& tables = simulator.vanguard().eclState().getTableManager();
    const auto& surface_cond = tables.stCond();
    // Surface volumes of water are defined by DENSITY.
    Scalar surface_water_density = 0.;
    if constexpr (waterEnabled) {
        surface_water_density = tables.getDensityTable()[this->pvt_region_idx_].water;
    }
    // The surface stream is the injection stream while an injector injects,
    // and the fluid of the top segment otherwise.
    const bool injecting = this->well_ecl_.isInjector()
        && conn_values_[topo_.surfaceConnection()] >= 0.;
    if (injecting && isWaterInjector()) {
        if constexpr (waterEnabled) {
            surface_conditions_ = SurfaceConditions{};
            surface_conditions_.surface_densities[FluidSystem::waterPhaseIdx]
                = surface_water_density;
            surface_conditions_.volume_fractions[FluidSystem::waterPhaseIdx] = 1.;
        }
    } else if (injecting) {
        const auto& schedule_state = simulator.vanguard().schedule()[simulator.episodeIndex()];
        const auto& composition = SingleWellState::injectionStream(schedule_state, this->well_ecl_);
        FluidState<Scalar> fluid_state;
        for (int i = 0; i < num_comp; ++i) {
            fluid_state.setMoleFraction(i, std::max(composition[i], 1.e-10));
        }
        setSurfaceConditions(surface_cond, surface_water_density, fluid_state, Scalar{0.});
    } else {
        const int top = topo_.topSegment();
        auto fluid_state = segmentFluidState<SegEval>(top);
        SegEval water_mass_fraction = 0.;
        if constexpr (waterEnabled) {
            water_mass_fraction = segment_fluids_[top].mass_fractions[water_comp_idx];
        }
        setSurfaceConditions(surface_cond, surface_water_density, fluid_state, water_mass_fraction);
    }
}

template <typename TypeTag>
template <typename T>
void
CompGraphWell<TypeTag>::
setSurfaceConditions(const StandardCond& surface_cond,
                     const Scalar surface_water_density,
                     FluidState<T>& fluid_state,
                     const T& water_mass_fraction)
{
    // The stock-tank flash uses the first reservoir EOS region until the
    // surface equation of state is supported.
    flashAtSurfaceConditions(fluid_state, surface_cond.pressure, surface_cond.temperature);

    auto& cond = surface_conditions_;
    for (int i = 0; i < num_comp; ++i) {
        cond.mass_fractions[FluidSystem::oilPhaseIdx][i]
            = fluid_state.massFraction(FluidSystem::oilPhaseIdx, i);
        cond.mass_fractions[FluidSystem::gasPhaseIdx][i]
            = fluid_state.massFraction(FluidSystem::gasPhaseIdx, i);
    }
    const auto& density_oil = fluid_state.density(FluidSystem::oilPhaseIdx);
    const auto& density_gas = fluid_state.density(FluidSystem::gasPhaseIdx);
    cond.surface_densities[FluidSystem::oilPhaseIdx] = density_oil;
    cond.surface_densities[FluidSystem::gasPhaseIdx] = density_gas;

    const auto& so = fluid_state.saturation(FluidSystem::oilPhaseIdx);
    const auto& sg = fluid_state.saturation(FluidSystem::gasPhaseIdx);
    if constexpr (waterEnabled) {
        // per unit mass of stream: the volumes of the water and hydrocarbon parts
        const T hc_density = so * density_oil + sg * density_gas;
        const T water_volume = water_mass_fraction / surface_water_density;
        const T hc_volume = (1. - water_mass_fraction) / hc_density;
        const T water_volume_fraction = water_volume / (water_volume + hc_volume);
        cond.surface_densities[FluidSystem::waterPhaseIdx] = surface_water_density;
        cond.volume_fractions[FluidSystem::waterPhaseIdx] = water_volume_fraction;
        cond.volume_fractions[FluidSystem::oilPhaseIdx] = (1. - water_volume_fraction) * so;
        cond.volume_fractions[FluidSystem::gasPhaseIdx] = (1. - water_volume_fraction) * sg;
    } else {
        static_cast<void>(surface_water_density);
        static_cast<void>(water_mass_fraction);
        cond.volume_fractions[FluidSystem::oilPhaseIdx] = so;
        cond.volume_fractions[FluidSystem::gasPhaseIdx] = sg;
    }
}

// ---------------------------------------------------------------------------
// assembly

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
addSegmentTerm(const int row_seg, const int eq, const int self_seg, const int other_seg,
               const int conn, const GEval& term)
{
    equations_.resSeg()[row_seg][eq] += term.value();
    auto& dss = equations_.Dss();
    for (int k = 0; k < num_seg_eq; ++k) {
        dss[row_seg][self_seg][eq][k] += term.derivative(RES + k);
    }
    if (other_seg >= 0) {
        for (int k = 0; k < num_seg_eq; ++k) {
            dss[row_seg][other_seg][eq][k] += term.derivative(OTH + k);
        }
    }
    if (conn >= 0) {
        equations_.Dsc()[row_seg][conn][eq][0] += term.derivative(QIDX);
    }
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
addConnectionTerm(const int conn, const int self_seg, const int other_seg, const GEval& term)
{
    equations_.resConn()[conn][0] += term.value();
    auto& dcs = equations_.Dcs();
    for (int k = 0; k < num_seg_eq; ++k) {
        dcs[conn][self_seg][0][k] += term.derivative(RES + k);
    }
    if (other_seg >= 0) {
        for (int k = 0; k < num_seg_eq; ++k) {
            dcs[conn][other_seg][0][k] += term.derivative(OTH + k);
        }
    }
    equations_.Dcc()[conn][conn][0][0] += term.derivative(QIDX);
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
pinWaterOnlySegment(const int seg)
{
    // Every component row scales with the hydrocarbon share of the segment.
    // Once it holds water alone, the rows no longer determine the mole
    // fractions. Keep those and balance the hydrocarbons as a whole instead.
    constexpr int last_row = num_comp - 1;
    auto& residual = equations_.resSeg()[seg];
    for (int row = 0; row < last_row; ++row) {
        residual[last_row] += residual[row];
        residual[row] = 0.;
    }
    for (auto col = equations_.Dss()[seg].begin(); col != equations_.Dss()[seg].end(); ++col) {
        for (int row = 0; row < last_row; ++row) {
            (*col)[last_row] += (*col)[row];
            (*col)[row] = 0.;
            if (static_cast<int>(col.index()) == seg) {
                (*col)[row][row + SZ0] = 1.;
            }
        }
    }
    for (auto col = equations_.Dsc()[seg].begin(); col != equations_.Dsc()[seg].end(); ++col) {
        for (int row = 0; row < last_row; ++row) {
            (*col)[last_row][0] += (*col)[row][0];
            (*col)[row][0] = 0.;
        }
    }
    for (auto col = equations_.B()[seg].begin(); col != equations_.B()[seg].end(); ++col) {
        for (int row = 0; row < last_row; ++row) {
            (*col)[last_row] += (*col)[row];
            (*col)[row] = 0.;
        }
    }
}

template <typename TypeTag>
typename CompGraphWell<TypeTag>::GEval
CompGraphWell<TypeTag>::
perforationPressure(const int perf) const
{
    const int seg = topo_.segmentOfPerforation(perf);
    GEval pressure = self(segVariable(seg, SPres));
    if (multi_segment_) {
        pressure += self(segment_fluids_[seg].density) * gravity_
            * topo_.perforationDepthDiff(perf);
    } else {
        pressure += connection_pressure_diffs_[perf];
    }
    return pressure;
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
perforationRates(const Simulator& simulator,
                 const int perf,
                 const bool allow_crossflow,
                 std::array<GEval, num_seg_eq>& rates) const
{
    // Mass rates from the well into the reservoir. The components travel in
    // the oil and gas phases; water is pure and gets its own rate.
    rates.fill(GEval{0.});
    constexpr int num_hydrocarbon_phases = FluidSystem::numMisciblePhases;
    const unsigned cell_idx = this->well_cells_[perf];
    const auto& int_quantities = simulator.problem().model().cachedIntensiveQuantities(cell_idx, 0);
    assert(int_quantities);
    const auto& fluid_state = int_quantities->fluidState();
    std::vector<GEval> mob(num_phases, 0.);
    getMobility(simulator, perf, mob);
    const Scalar tw = this->well_index_[perf];
    const GEval drawdown = reservoir(fluid_state.pressure(FluidSystem::oilPhaseIdx))
        - perforationPressure(perf);

    if (drawdown > 0.) { // producing connection
        if (!allow_crossflow && this->well_ecl_.isInjector()) {
            return;
        }
        for (int phase = 0; phase < num_hydrocarbon_phases; ++phase) {
            const GEval cq_v = -mob[phase] * tw * drawdown;
            const GEval density = reservoir(fluid_state.density(phase));
            for (int i = 0; i < num_comp; ++i) {
                rates[i] += cq_v * density * reservoir(fluid_state.massFraction(phase, i));
            }
        }
        if constexpr (waterEnabled) {
            rates[water_comp_idx] += -mob[FluidSystem::waterPhaseIdx] * tw * drawdown
                * reservoir(fluid_state.density(FluidSystem::waterPhaseIdx));
        }
    } else { // injecting connection
        if (!allow_crossflow && this->well_ecl_.isProducer()) {
            return;
        }
        // the segment fluid displaces every mobile phase in the cell
        GEval total_mobility = 0.;
        for (int phase = 0; phase < num_phases; ++phase) {
            total_mobility += mob[phase];
        }
        const GEval cq_v = -total_mobility * tw * drawdown;
        const auto& fluid = segment_fluids_[topo_.segmentOfPerforation(perf)];
        const GEval density = self(fluid.density);
        for (int i = 0; i < num_seg_eq; ++i) {
            rates[i] = cq_v * density * self(fluid.mass_fractions[i]);
        }
    }
}

template <typename TypeTag>
bool
CompGraphWell<TypeTag>::
allDrawDownWrongDirection(const Simulator& simulator) const
{
    const bool producer = this->well_ecl_.isProducer();
    for (int perf = 0; perf < this->number_of_connection_; ++perf) {
        const auto& int_quantities
            = simulator.problem().model().cachedIntensiveQuantities(this->well_cells_[perf], 0);
        assert(int_quantities);
        const auto& fluid_state = int_quantities->fluidState();
        const Scalar drawdown = getValue(fluid_state.pressure(FluidSystem::oilPhaseIdx))
            - perforationPressure(perf).value();
        if (producer ? drawdown > 0. : drawdown < 0.) {
            return false;
        }
    }
    return true;
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
getMobility(const Simulator& simulator, const int perf, std::vector<GEval>& mob) const
{
    const unsigned cell_idx = this->well_cells_[perf];
    const auto& int_quants = simulator.problem().model().cachedIntensiveQuantities(cell_idx, 0);
    assert(int_quants);
    const auto& material_law_manager = simulator.problem().materialLawManager();
    const int satid = this->saturation_table_number_[perf] - 1;
    if (satid != static_cast<int>(material_law_manager.satnumRegionIdx(cell_idx))) {
        OPM_THROW(std::logic_error,
                  "CompGraphWell: a connection saturation table differing from the "
                  "cell saturation region is not supported yet");
    }
    for (int phase = 0; phase < num_phases; ++phase) {
        mob[phase] = reservoir(int_quants->mobility(phase));
    }
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
assembleWellEq(const Simulator& simulator,
               const SingleWellState& well_state,
               const double dt)
{
    equations_.clear();
    gravity_ = simulator.problem().gravity()[2];
    updateSegmentFluids();
    updateSurfaceConditions(simulator);

    const int nseg = topo_.numSegments();
    for (int seg = 0; seg < nseg; ++seg) {
        const auto& fluid = segment_fluids_[seg];
        for (int eq = 0; eq < num_seg_eq; ++eq) {
            const SegEval accumulation
                = (segment_volumes_[seg] * fluid.concentrations[eq] - prev_masses_[seg][eq]) / dt;
            addSegmentTerm(seg, eq, seg, -1, -1, self(accumulation));
        }
    }

    // Without crossflow, a connection flowing against the direction of the
    // well is closed, unless all of them would be, which leaves the well
    // matrix singular.
    const bool allow_crossflow = this->well_ecl_.getAllowCrossFlow()
        || allDrawDownWrongDirection(simulator);
    std::array<GEval, num_seg_eq> rates;
    for (int perf = 0; perf < this->number_of_connection_; ++perf) {
        const int seg = topo_.segmentOfPerforation(perf);
        perforationRates(simulator, perf, allow_crossflow, rates);
        auto& con_rates = this->connectionRates_[perf];
        // C holds derivatives of the reservoir equations, which are per unit
        // of the connected cell's volume when the residual is volumetric
        const Scalar res_eq_scale = getPropValue<TypeTag, Properties::UseVolumetricResidual>()
            ? 1.0 / simulator.model().dofTotalVolume(this->well_cells_[perf])
            : 1.0;
        for (int eq = 0; eq < num_seg_eq; ++eq) {
            auto& rate = con_rates[eq];
            rate = rates[eq].value();
            for (int k = 0; k < num_res_eq; ++k) {
                rate.setDerivative(k, rates[eq].derivative(k));
                equations_.B()[seg][perf][eq][k] += rates[eq].derivative(k);
            }
            equations_.resSeg()[seg][eq] += rates[eq].value();
            for (int k = 0; k < num_seg_eq; ++k) {
                equations_.Dss()[seg][seg][eq][k] += rates[eq].derivative(RES + k);
                equations_.C()[seg][perf][k][eq] -= rates[eq].derivative(RES + k) * res_eq_scale;
            }
        }
    }

    // The flow between two segments takes the fluid of the one it comes from.
    for (int conn = 0; conn < topo_.numConnections(); ++conn) {
        const auto& connection = topo_.connection(conn);
        if (connection.kind == Topology::ConnectionKind::Surface) {
            continue;
        }
        const int down = connection.down;
        const int up = connection.up;
        const GEval rate = connectionRate(conn);
        const bool from_down = rate.value() >= 0.;
        const auto& upwind = from_down ? segment_fluids_[down] : segment_fluids_[up];
        const auto lift = [from_down](const SegEval& v) { return from_down ? self(v) : other(v); };
        for (int eq = 0; eq < num_seg_eq; ++eq) {
            const GEval flow = rate * lift(upwind.mass_fractions[eq]);
            addSegmentTerm(down, eq, down, up, conn, flow);
            addSegmentTerm(up, eq, down, up, conn, -flow);
        }

        const GEval hydrostatic
            = self(segment_fluids_[down].density) * gravity_ * connection.depth_diff;
        GEval drop = self(segVariable(down, SPres)) - other(segVariable(up, SPres)) - hydrostatic;
        hydrostatic_drops_[conn] = hydrostatic.value();
        friction_drops_[conn] = 0.;
        if (friction_ && connection.diameter > 0.) {
            const Scalar sign = from_down ? 1. : -1.;
            const GEval friction
                = sign * graphwellhelpers::frictionPressureLoss(connection.length,
                                                                connection.diameter,
                                                                connection.area,
                                                                connection.roughness,
                                                                lift(upwind.density),
                                                                rate,
                                                                lift(upwind.viscosity));
            drop -= friction;
            friction_drops_[conn] = friction.value();
        }
        addConnectionTerm(conn, down, up, drop);
    }

    // the surface stream enters the top segment, and the well control
    const int surface = topo_.surfaceConnection();
    const int top = topo_.topSegment();
    const GEval mass_rate = connectionRate(surface) * self(surface_conditions_.density());
    for (int i = 0; i < num_comp; ++i) {
        addSegmentTerm(top, i, top, -1, surface,
                       -mass_rate * self(surface_conditions_.massFraction(i)));
    }
    if constexpr (waterEnabled) {
        addSegmentTerm(top, water_comp_idx, top, -1, surface,
                       -mass_rate * self(surface_conditions_.waterMassFraction()));
    }
    const auto& summary_state = simulator.vanguard().summaryState();
    addConnectionTerm(surface, top, -1, controlEquation(well_state, summary_state));

    if constexpr (waterEnabled) {
        for (int seg = 0; seg < nseg; ++seg) {
            if (1. - seg_values_[seg][SWFrac] < min_hydrocarbon_fraction_) {
                pinWaterOnlySegment(seg);
            }
        }
    }

    equations_.createSolver();
}

template <typename TypeTag>
bool
CompGraphWell<TypeTag>::
assembleWellEqWithBackoff(const Simulator& simulator,
                          SingleWellState& well_state,
                          const double dt)
{
    // A Newton update can land on a state the flash fails for. Step back
    // towards the last state that worked, and return to it if the steps back
    // keep failing.
    constexpr int max_backoffs = 5;
    bool restored = false;
    for (int backoff = 0; ; ++backoff) {
        std::string failure;
        try {
            assembleWellEq(simulator, well_state, dt);
            break;
        } catch (const NumericalProblem& e) {
            failure = e.what();
        } catch (const Dune::FMatrixError& e) {
            failure = e.what();
        }
        if (!assembled_values_ || restored) {
            throw NumericalProblem(fmt::format("Well {}: {}", this->name(), failure));
        }
        OpmLog::debug(fmt::format("Well {}: stepping back from a wellbore state that cannot "
                                  "be assembled ({})", this->name(), failure));
        if (backoff < max_backoffs) {
            moveHalfwayTo(assembled_values_->first, assembled_values_->second);
        } else {
            seg_values_ = assembled_values_->first;
            conn_values_ = assembled_values_->second;
            restored = true;
        }
    }
    updateWellStateFromPrimaryVariables(well_state);
    assembled_values_ = std::make_pair(seg_values_, conn_values_);
    return !restored;
}

template <typename TypeTag>
typename CompGraphWell<TypeTag>::GEval
CompGraphWell<TypeTag>::
controlEquation(const SingleWellState& well_state,
                const SummaryState& summary_state) const
{
    if (well_state.isStopped()) {
        return connectionRate(topo_.surfaceConnection());
    }
    if (this->well_ecl_.isProducer()) {
        return productionControlEquation(well_state,
                                         this->well_ecl_.productionControls(summary_state));
    }
    return injectionControlEquation(well_state, this->well_ecl_.injectionControls(summary_state));
}

template <typename TypeTag>
typename CompGraphWell<TypeTag>::GEval
CompGraphWell<TypeTag>::
productionControlEquation(const SingleWellState& well_state,
                          const Well::ProductionControls& controls) const
{
    const auto current = well_state.production_cmode;
    const GEval total_rate = connectionRate(topo_.surfaceConnection());
    // A zero rate target constrains the total surface rate, which has a
    // derivative even when the controlled phase has no surface share.
    if (wellhelpers::rateControlWithZeroProdTarget(controls, current)) {
        return total_rate;
    }
    const auto phase_rate = [this, &total_rate](const int phase) {
        return total_rate * self(surface_conditions_.volume_fractions[phase]);
    };
    switch (current) {
    case WellProducerCMode::BHP:
        return self(segVariable(topo_.topSegment(), SPres)) - controls.bhp_limit;
    case WellProducerCMode::ORAT:
        return phase_rate(FluidSystem::oilPhaseIdx) + controls.oil_rate;
    case WellProducerCMode::GRAT:
        return phase_rate(FluidSystem::gasPhaseIdx) + controls.gas_rate;
    case WellProducerCMode::WRAT:
        if constexpr (waterEnabled) {
            return phase_rate(FluidSystem::waterPhaseIdx) + controls.water_rate;
        } else {
            OPM_THROW(std::logic_error, "WRAT control requires an active water phase");
        }
    case WellProducerCMode::LRAT: {
        GEval liquid_rate = phase_rate(FluidSystem::oilPhaseIdx);
        if constexpr (waterEnabled) {
            liquid_rate += phase_rate(FluidSystem::waterPhaseIdx);
        }
        return liquid_rate + controls.liquid_rate;
    }
    default:
        OPM_THROW(std::logic_error,
                  "only handles BHP, ORAT, GRAT, WRAT and LRAT control for producers for now");
    }
}

template <typename TypeTag>
typename CompGraphWell<TypeTag>::GEval
CompGraphWell<TypeTag>::
injectionControlEquation(const SingleWellState& well_state,
                         const Well::InjectionControls& controls) const
{
    switch (well_state.injection_cmode) {
    case WellInjectorCMode::BHP:
        return self(segVariable(topo_.topSegment(), SPres)) - controls.bhp_limit;
    case WellInjectorCMode::RATE:
        return connectionRate(topo_.surfaceConnection()) - controls.surface_rate;
    default:
        OPM_THROW(std::logic_error, "only handles BHP and RATE control for injectors for now");
    }
}

// ---------------------------------------------------------------------------
// iterations and the well state

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
calculateExplicitQuantities(const Simulator& simulator,
                            const SingleWellState& well_state)
{
    updatePrimaryVariables(simulator, well_state);
    updateSegmentFluids();
    const int nseg = topo_.numSegments();
    prev_masses_.resize(nseg);
    for (int seg = 0; seg < nseg; ++seg) {
        for (int eq = 0; eq < num_seg_eq; ++eq) {
            prev_masses_[seg][eq]
                = segment_volumes_[seg] * segment_fluids_[seg].concentrations[eq].value();
        }
    }
    assembled_values_.reset();
    if (!multi_segment_) {
        // Keep each connection's hydrostatic offset fixed for the time step.
        updateConnectionPressureDiffs(simulator, segment_fluids_[0].density.value(), well_state);
    }
}

template <typename TypeTag>
bool
CompGraphWell<TypeTag>::
iterateWellEq(const Simulator& simulator,
              const Scalar dt,
              SingleWellState& well_state)
{
    constexpr int max_iter = 200;
    const auto& summary_state = simulator.vanguard().summaryState();
    // A well is only stopped or reopened from a converged reservoir state.
    const bool allow_status_change = simulator.problem().iterationContext().iteration() == 0;

    for (int it = 0; it <= max_iter; ++it) {
        updateWellControl(summary_state, well_state, /*check_rate_limits=*/false,
                          allow_status_change);
        if (!assembleWellEqWithBackoff(simulator, well_state, dt)) {
            updateConnectionQuantities(simulator, well_state);
            return false;
        }
        const bool converged = this->getConvergence();
        if (converged
            && !updateWellControl(summary_state, well_state, /*check_rate_limits=*/true,
                                  allow_status_change)) {
            updateConnectionQuantities(simulator, well_state);
            return true;
        }
        if (!converged && it < max_iter) {
            solveEqAndUpdateWellState(well_state);
        }
    }
    // A control switch in the last iteration leaves the converged equations
    // of the previous control. Assemble the new control instead.
    if (this->getConvergence()) {
        assembleWellEqWithBackoff(simulator, well_state, dt);
    }
    updateConnectionQuantities(simulator, well_state);
    return false;
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
solveEqAndUpdateWellState(SingleWellState& well_state)
{
    updateWellState(equations_.solve(), well_state);
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
apply(BVector& r) const
{
    equations_.apply(r);
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
apply(const BVector& x, BVector& Ax) const
{
    equations_.apply(x, Ax);
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
recoverWellSolutionAndUpdateWellState(const BVector& x,
                                      SingleWellState& well_state)
{
    BVectorWell xw;
    equations_.recoverSolutionWell(x, xw);
    updateWellState(xw, well_state);
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
updateWellState(const BVectorWell& dx, SingleWellState& well_state)
{
    updateNewton(dx);
    if (well_state.isStopped()) {
        conn_values_[topo_.surfaceConnection()] = 0.;
    }
    updateWellStateFromPrimaryVariables(well_state);
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
updateWellStateFromPrimaryVariables(SingleWellState& well_state) const
{
    const int nseg = topo_.numSegments();
    const int top = topo_.topSegment();
    well_state.segment_pressures.resize(nseg);
    well_state.segment_mole_fractions.resize(nseg * num_comp);
    well_state.segment_water_fractions.resize(nseg);
    for (int seg = 0; seg < nseg; ++seg) {
        well_state.segment_pressures[seg] = seg_values_[seg][SPres];
        const auto fluid_state = segmentFluidState<Scalar>(seg);
        for (int i = 0; i < num_comp; ++i) {
            well_state.segment_mole_fractions[seg * num_comp + i] = fluid_state.moleFraction(i);
        }
        well_state.segment_water_fractions[seg] = segmentWaterFraction<Scalar>(seg);
    }
    well_state.segment_mass_rates = conn_values_;

    well_state.bhp = seg_values_[top][SPres];
    for (int i = 0; i < num_comp; ++i) {
        well_state.total_molar_fractions[i] = well_state.segment_mole_fractions[top * num_comp + i];
    }
    if constexpr (waterEnabled) {
        well_state.wellbore_water_volume_fraction = seg_values_[top][SWFrac];
    }

    const Scalar total_rate = conn_values_[topo_.surfaceConnection()];
    auto& surface_phase_rates = well_state.surface_phase_rates;
    if (well_state.producer) {
        for (int p = 0; p < num_phases; ++p) {
            surface_phase_rates[p] = total_rate * surface_conditions_.volume_fractions[p].value();
        }
    } else {
        std::ranges::fill(surface_phase_rates, Scalar{0.});
        switch (this->well_ecl_.getInjectionProperties().injectorType) {
        case InjectorType::WATER:
            surface_phase_rates[FluidSystem::waterPhaseIdx] = total_rate;
            break;
        case InjectorType::OIL:
            surface_phase_rates[FluidSystem::oilPhaseIdx] = total_rate;
            break;
        default:
            surface_phase_rates[FluidSystem::gasPhaseIdx] = total_rate;
        }
    }
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
updateConnectionQuantities(const Simulator& simulator,
                           SingleWellState& well_state) const
{
    // A connection stream can differ in composition from the segment fluid,
    // so it is flashed on its own.
    const auto& tables = simulator.vanguard().eclState().getTableManager();
    const auto& surface_cond = tables.stCond();
    auto& conn_data = well_state.connection_data;
    for (int perf = 0; perf < this->number_of_connection_; ++perf) {
        std::array<Scalar, num_comp> mass_rates{};
        for (int i = 0; i < num_comp; ++i) {
            mass_rates[i] = getValue(this->connectionRates_[perf][i]);
        }
        auto rates = surfacePhaseRates<FluidSystem>(mass_rates, surface_cond.pressure,
                                                    surface_cond.temperature);
        if constexpr (waterEnabled) {
            rates[FluidSystem::waterPhaseIdx]
                = getValue(this->connectionRates_[perf][water_comp_idx])
                / tables.getDensityTable()[this->pvt_region_idx_].water;
        }
        std::ranges::copy(rates, conn_data.surface_phase_rates.begin() + perf * num_phases);
        conn_data.pressure[perf] = perforationPressure(perf).value();
    }
    if (multi_segment_) {
        Scalar surface_water_density = 0.;
        if constexpr (waterEnabled) {
            surface_water_density = tables.getDensityTable()[this->pvt_region_idx_].water;
        }
        updateSegmentQuantities(surface_cond, surface_water_density, well_state);
    } else {
        well_state.connection_densities = this->connection_densities_;
        well_state.connection_pressure_diffs = this->connection_pressure_diffs_;
        well_state.connection_density_cells = this->well_cells_;
        well_state.connection_density_depths = this->connection_depths_;
        well_state.connection_reference_depth = this->reference_depth_;
    }
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
updateSegmentQuantities(const StandardCond& surface_cond,
                        const Scalar surface_water_density,
                        SingleWellState& well_state) const
{
    // The flow out of each segment towards the wellhead at surface
    // conditions, negative for production as the well rates. The top segment
    // passes on the stream of the well, and any other one the fluid of the
    // segment it comes from.
    const auto& segments = this->well_ecl_.getSegments();
    const int nseg = topo_.numSegments();
    const int surface = topo_.surfaceConnection();
    well_state.segment_numbers.resize(nseg);
    well_state.segment_surface_phase_rates.assign(nseg * num_phases, 0.);
    well_state.segment_hydrostatic_drops.resize(nseg);
    well_state.segment_friction_drops.resize(nseg);
    for (int seg = 0; seg < nseg; ++seg) {
        well_state.segment_numbers[seg] = segments[seg].segmentNumber();
        const int conn = outlet_connections_[seg];
        well_state.segment_hydrostatic_drops[seg] = hydrostatic_drops_[conn];
        well_state.segment_friction_drops[seg] = friction_drops_[conn];
        const auto rates = well_state.segment_surface_phase_rates.begin() + seg * num_phases;
        if (conn == surface) {
            std::ranges::copy(well_state.surface_phase_rates, rates);
            continue;
        }
        const Scalar mass_rate = conn_values_[conn];
        const auto& upwind = segment_fluids_[mass_rate >= 0. ? seg : topo_.connection(conn).up];
        std::array<Scalar, num_comp> mass_rates{};
        for (int i = 0; i < num_comp; ++i) {
            mass_rates[i] = -mass_rate * upwind.mass_fractions[i].value();
        }
        auto phase_rates = surfacePhaseRates<FluidSystem>(mass_rates, surface_cond.pressure,
                                                          surface_cond.temperature);
        if constexpr (waterEnabled) {
            phase_rates[FluidSystem::waterPhaseIdx]
                = -mass_rate * upwind.mass_fractions[water_comp_idx].value()
                / surface_water_density;
        } else {
            static_cast<void>(surface_water_density);
        }
        std::ranges::copy(phase_rates, rates);
    }
}

template <typename TypeTag>
bool
CompGraphWell<TypeTag>::
getConvergence() const
{
    using namespace Dune::Indices;
    const auto& residual = equations_.residual();
    for (int seg = 0; seg < topo_.numSegments(); ++seg) {
        for (int eq = 0; eq < num_seg_eq; ++eq) {
            if (!(std::abs(residual[_0][seg][eq]) < 1.e-8)) {
                return false;
            }
        }
    }
    const int surface = topo_.surfaceConnection();
    for (int conn = 0; conn < topo_.numConnections(); ++conn) {
        const Scalar tolerance = conn == surface ? 1.e-8 : momentum_tolerance_;
        if (!(std::abs(residual[_1][conn][0]) < tolerance)) {
            return false;
        }
    }
    return true;
}

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
addWellContributions(SparseMatrixAdapter& jacobian) const
{
    // -C^T inv(D) B, one column of B at a time
    using namespace Dune::Indices;
    using MatrixBlock = typename SparseMatrixAdapter::MatrixBlock;
    const auto& B = equations_.B();
    const auto& C = equations_.C();
    const int nperf = this->number_of_connection_;
    BVectorWell rhs;
    rhs[_0].resize(topo_.numSegments());
    rhs[_1].resize(topo_.numConnections());
    for (int col = 0; col < nperf; ++col) {
        const int col_seg = topo_.segmentOfPerforation(col);
        std::vector<MatrixBlock> blocks(nperf, MatrixBlock(0.));
        for (int k = 0; k < num_res_eq; ++k) {
            rhs = 0.;
            for (int eq = 0; eq < num_seg_eq; ++eq) {
                rhs[_0][col_seg][eq] = B[col_seg][col][eq][k];
            }
            const BVectorWell y = equations_.solve(rhs);
            for (int row = 0; row < nperf; ++row) {
                const int row_seg = topo_.segmentOfPerforation(row);
                for (int l = 0; l < num_res_eq; ++l) {
                    Scalar value = 0.;
                    for (int m = 0; m < num_seg_eq; ++m) {
                        value += C[row_seg][row][m][l] * y[_0][row_seg][m];
                    }
                    blocks[row][l][k] -= value;
                }
            }
        }
        for (int row = 0; row < nperf; ++row) {
            jacobian.addToBlock(this->well_cells_[row], this->well_cells_[col], blocks[row]);
        }
    }
}

template <typename TypeTag>
bool
CompGraphWell<TypeTag>::
updateWellStatusAtConvergence(const SummaryState& summary_state,
                              SingleWellState& well_state) const
{
    const bool stopped = well_state.stopped;
    updateWellControl(summary_state, well_state, /*check_rate_limits=*/true,
                      /*allow_status_change=*/true);
    return well_state.stopped != stopped;
}

template <typename TypeTag>
bool
CompGraphWell<TypeTag>::
updateWellControl(const SummaryState& summary_state,
                  SingleWellState& well_state,
                  const bool check_rate_limits,
                  const bool allow_status_change) const
{
    // A well stopped by the schedule stays stopped until the schedule opens it.
    if (well_state.status == WellStatus::STOP) {
        return false;
    }
    const bool producer = this->well_ecl_.isProducer();
    const Scalar bhp_limit = producer
        ? this->well_ecl_.productionControls(summary_state).bhp_limit
        : this->well_ecl_.injectionControls(summary_state).bhp_limit;
    if (well_state.stopped) {
        // Once converged, a stopped well's BHP is where it has no net flow.
        // Beyond its limit, the well can flow at the limit and reopens there.
        const bool can_flow = producer ? well_state.bhp > bhp_limit : well_state.bhp < bhp_limit;
        if (!check_rate_limits || !allow_status_change || !can_flow) {
            return false;
        }
        well_state.stopped = false;
        well_state.bhp = bhp_limit;
        if (producer) {
            well_state.production_cmode = WellProducerCMode::BHP;
        } else {
            well_state.injection_cmode = WellInjectorCMode::BHP;
        }
        OpmLog::debug(fmt::format("Well {} can flow again and is reopened", this->name()));
        return true;
    }
    // A well on BHP control whose surface rate has the wrong sign cannot flow
    // at its limit and is stopped.
    const bool bhp_control = producer ? well_state.production_cmode == WellProducerCMode::BHP
                                      : well_state.injection_cmode == WellInjectorCMode::BHP;
    const Scalar total_rate = well_state.get_total_surface_rate();
    if (allow_status_change && bhp_control && (producer ? total_rate > 0. : total_rate < 0.)) {
        well_state.stopped = true;
        OpmLog::debug(fmt::format("Well {} cannot flow at its bhp limit and is stopped",
                                  this->name()));
        return true;
    }
    const std::string from = producer ? WellProducerCMode2String(well_state.production_cmode)
                                      : WellInjectorCMode2String(well_state.injection_cmode);
    bool changed = false;
    if (producer) {
        const auto controls = this->well_ecl_.productionControls(summary_state);
        const auto current = well_state.production_cmode;
        if (controls.hasControl(Well::ProducerCMode::BHP) && current != WellProducerCMode::BHP
            && well_state.bhp < bhp_limit) {
            well_state.bhp = bhp_limit;
            well_state.production_cmode = WellProducerCMode::BHP;
            changed = true;
        }
        const auto check_rate = [&](const Well::ProducerCMode mode, const WellProducerCMode cmode,
                                    const Scalar rate, const Scalar limit) {
            if (!changed && controls.hasControl(mode) && current != cmode && rate > limit) {
                well_state.production_cmode = cmode;
                changed = true;
            }
        };
        if (check_rate_limits) {
            const auto& rates = well_state.surface_phase_rates;
            check_rate(Well::ProducerCMode::ORAT, WellProducerCMode::ORAT,
                       -rates[FluidSystem::oilPhaseIdx], controls.oil_rate);
            // WELTARG can add a WRAT limit without a water phase
            if constexpr (waterEnabled) {
                check_rate(Well::ProducerCMode::WRAT, WellProducerCMode::WRAT,
                           -rates[FluidSystem::waterPhaseIdx], controls.water_rate);
            }
            check_rate(Well::ProducerCMode::GRAT, WellProducerCMode::GRAT,
                       -rates[FluidSystem::gasPhaseIdx], controls.gas_rate);
            Scalar liquid_rate = -rates[FluidSystem::oilPhaseIdx];
            if constexpr (waterEnabled) {
                liquid_rate -= rates[FluidSystem::waterPhaseIdx];
            }
            check_rate(Well::ProducerCMode::LRAT, WellProducerCMode::LRAT,
                       liquid_rate, controls.liquid_rate);
        }
    } else {
        const auto controls = this->well_ecl_.injectionControls(summary_state);
        const auto current = well_state.injection_cmode;
        if (controls.hasControl(Well::InjectorCMode::BHP) && current != WellInjectorCMode::BHP
            && well_state.bhp > bhp_limit) {
            well_state.bhp = bhp_limit;
            well_state.injection_cmode = WellInjectorCMode::BHP;
            changed = true;
        }
        if (check_rate_limits && !changed && controls.hasControl(Well::InjectorCMode::RATE)
            && current != WellInjectorCMode::RATE) {
            // an injector's surface rates hold its injected phase only
            const Scalar rate = std::accumulate(well_state.surface_phase_rates.begin(),
                                                well_state.surface_phase_rates.end(), Scalar{0.});
            if (rate > controls.surface_rate) {
                well_state.injection_cmode = WellInjectorCMode::RATE;
                changed = true;
            }
        }
    }
    if (changed) {
        const std::string to = producer ? WellProducerCMode2String(well_state.production_cmode)
                                        : WellInjectorCMode2String(well_state.injection_cmode);
        OpmLog::info(fmt::format("Well {} changed control from {} to {} \n",
                                 this->name(), from, to));
    }
    return changed;
}

// ---------------------------------------------------------------------------
// standard well hydrostatics

template <typename TypeTag>
void
CompGraphWell<TypeTag>::
updateConnectionPressureDiffs(const Simulator& simulator,
                              const Scalar wellbore_density,
                              const SingleWellState& well_state)
{
    // The connections are ordered from the top of the well. The wellbore
    // between a connection and the one above it carries the flow of that
    // connection and all below it, at the start of the time step, with offsets
    // from the density of the segment.
    const int num_conn = this->number_of_connection_;
    for (int perf = 0; perf < num_conn; ++perf) {
        connection_pressure_diffs_[perf] = wellbore_density * gravity_
            * (this->connection_depths_[perf] - this->reference_depth_);
    }
    const bool allow_crossflow = this->well_ecl_.getAllowCrossFlow()
        || allDrawDownWrongDirection(simulator);
    std::vector<std::array<Scalar, num_seg_eq>> flow_up(num_conn);
    std::array<Scalar, num_seg_eq> flow_below{};
    std::array<GEval, num_seg_eq> rates;
    for (int perf = num_conn - 1; perf >= 0; --perf) {
        perforationRates(simulator, perf, allow_crossflow, rates);
        for (int i = 0; i < num_seg_eq; ++i) {
            flow_below[i] += rates[i].value();
        }
        flow_up[perf] = flow_below;
    }

    // Without flow, the wellbore holds the fluid above it, and at the top
    // that of the segment. Either the density of each section between two
    // connections or the offset of each connection is damped against the
    // last time step, while the well has the same connections.
    const auto& last_densities = well_state.connection_densities;
    const auto& last_diffs = well_state.connection_pressure_diffs;
    const bool same_connections = well_state.connection_density_cells == this->well_cells_
        && well_state.connection_density_depths == this->connection_depths_;
    const bool damp_sections = same_connections && damp_section_densities_;
    const bool damp_offsets = same_connections && !damp_section_densities_
        && well_state.connection_reference_depth == this->reference_depth_;
    constexpr Scalar weight = connection_density_weight_;
    connection_densities_.resize(num_conn);
    const Scalar bhp = seg_values_[0][SPres];
    Scalar density = wellbore_density;
    Scalar depth_above = this->reference_depth_;
    Scalar diff_above = 0.;
    for (int perf = 0; perf < num_conn; ++perf) {
        const Scalar pressure = bhp + connection_pressure_diffs_[perf];
        density = streamDensity(flow_up[perf], pressure).value_or(density);
        const Scalar section_density = damp_sections
            ? weight * density + (1. - weight) * last_densities[perf]
            : density;
        const Scalar depth = this->connection_depths_[perf];
        diff_above += section_density * gravity_ * (depth - depth_above);
        if (damp_offsets) {
            diff_above = weight * diff_above + (1. - weight) * last_diffs[perf];
        }
        depth_above = depth;
        connection_densities_[perf] = section_density;
        connection_pressure_diffs_[perf] = diff_above;
    }
}

template <typename TypeTag>
std::optional<typename CompGraphWell<TypeTag>::Scalar>
CompGraphWell<TypeTag>::
streamDensity(const std::array<Scalar, num_seg_eq>& mass_rates, const Scalar pressure) const
{
    // The rates are the net flow of each component past the connection. A
    // component fills the wellbore whichever way it flows, so its magnitude
    // counts.
    Scalar hydrocarbon_mass = 0.;
    Scalar molar_rate = 0.;
    std::array<Scalar, num_comp> molar_rates{};
    for (int i = 0; i < num_comp; ++i) {
        hydrocarbon_mass += std::abs(mass_rates[i]);
        molar_rates[i] = std::abs(mass_rates[i]) / FluidSystem::molarMass(i);
        molar_rate += molar_rates[i];
    }
    Scalar water_mass = 0.;
    if constexpr (waterEnabled) {
        water_mass = std::abs(mass_rates[water_comp_idx]);
    }
    if (hydrocarbon_mass + water_mass == 0.) {
        return std::nullopt;
    }
    Scalar volume = 0.;
    if (molar_rate > 0.) {
        // the floor the mole fractions of the segment fluid have as well
        constexpr Scalar min_mole_fraction = 1.e-10;
        FluidState<Scalar> fluid_state;
        for (int i = 0; i < num_comp; ++i) {
            fluid_state.setMoleFraction(i, std::max(molar_rates[i] / molar_rate,
                                                    min_mole_fraction));
        }
        fluid_state.setPressure(FluidSystem::oilPhaseIdx, pressure);
        fluid_state.setPressure(FluidSystem::gasPhaseIdx, pressure);
        fluid_state.setTemperature(temperature_);
        for (int i = 0; i < num_comp; ++i) {
            fluid_state.setKvalue(i, fluid_state.wilsonK_(i, eos_region_));
        }
        fluid_state.setLvalue(-1.);
        flashFluidState(fluid_state);
        const Scalar so = fluid_state.saturation(FluidSystem::oilPhaseIdx);
        const Scalar sg = fluid_state.saturation(FluidSystem::gasPhaseIdx);
        volume += hydrocarbon_mass / (so * fluid_state.density(FluidSystem::oilPhaseIdx)
                                      + sg * fluid_state.density(FluidSystem::gasPhaseIdx));
    }
    if constexpr (waterEnabled) {
        if (water_mass > 0.) {
            volume += water_mass / waterDensity(pressure);
        }
    }
    return (hydrocarbon_mass + water_mass) / volume;
}

// ---------------------------------------------------------------------------
// fluid properties

template <typename TypeTag>
bool
CompGraphWell<TypeTag>::
isWaterInjector() const
{
    return this->well_ecl_.isInjector()
        && this->well_ecl_.getInjectionProperties().injectorType == InjectorType::WATER;
}

template <typename TypeTag>
template <typename T>
T
CompGraphWell<TypeTag>::
waterDensity(const T& pressure) const
{
    // the water PVT reads pressure, temperature and the PVT region only
    FluidState<T> fluid_state;
    fluid_state.setPressure(FluidSystem::waterPhaseIdx, pressure);
    fluid_state.setTemperature(temperature_);
    typename FluidSystem::template ParameterCache<T> param_cache {eos_region_};
    param_cache.setPvtRegionIndex(pvt_region_idx_);
    return FluidSystem::density(fluid_state, param_cache, FluidSystem::waterPhaseIdx);
}

template <typename TypeTag>
template <typename T>
T
CompGraphWell<TypeTag>::
waterViscosity(const T& pressure) const
{
    FluidState<T> fluid_state;
    fluid_state.setPressure(FluidSystem::waterPhaseIdx, pressure);
    fluid_state.setTemperature(temperature_);
    typename FluidSystem::template ParameterCache<T> param_cache {eos_region_};
    param_cache.setPvtRegionIndex(pvt_region_idx_);
    return FluidSystem::viscosity(fluid_state, param_cache, FluidSystem::waterPhaseIdx);
}

template <typename TypeTag>
template <typename T>
void
CompGraphWell<TypeTag>::
flashFluidState(FluidState<T>& fluid_state) const
{
    flashWellboreFluidState(fluid_state, 1.e-6, eos_region_);
}

} // end of namespace Opm
