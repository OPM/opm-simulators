// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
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
 * \copydoc Opm::FlowProblem
 */
#ifndef OPM_FLOW_PROBLEM_PARAMETERS_HPP
#define OPM_FLOW_PROBLEM_PARAMETERS_HPP

#include <opm/input/eclipse/Parser/ParserKeywords/E.hpp>

namespace Opm::Parameters {

// Enable partial compensation of systematic mass losses via
// the source term of the next time step
struct EnableDriftCompensation { static constexpr bool value = false; };

// Enable compensation of systematic mass losses in
// the sequential energy equation
struct EnableDriftCompensationTemp { static constexpr bool value = true; };

// implicit or explicit pressure in rock compaction
struct ExplicitRockCompaction { static constexpr bool value = false; };

// Whether or not to check saturation function consistency requirements.
struct CheckSatfuncConsistency { static constexpr bool value = true; };

// Allow numerical aquifers which connect cells of different equilibration
// regions that are not in hydrostatic equilibrium with each other.
struct AllowInconsistentAquiferEquilibration { static constexpr bool value = false; };

// Whether SWATINIT may scale the maximum capillary pressure up in cells
// where SWATINIT is at or below the connate water saturation.
struct SwatinitPcScaleUpAtConnate { static constexpr bool value = false; };

// Maximum number of reported failures for each saturation function
// consistency check.
struct NumSatfuncConsistencySamplePoints { static constexpr int value = 5; };

// Parameterize equilibration accuracy
struct NumPressurePointsEquil
{ static constexpr int value = ParserKeywords::EQLDIMS::DEPTH_NODES_P::defaultValue; };

struct OutputMode { static constexpr auto value = "all"; };

// The frequency of writing restart (*.ers) files. This is the number of time steps
// between writing restart files
struct RestartWritingInterval { static constexpr int value = 0xffffff; }; // disable

// Path to the config file containing all Hybrid Newton parameters
struct HybridNewtonConfigFile { static constexpr auto value = "hybridNewtonConfig.json"; };

// Wheter or not to use Hybrid Newton nonlinear preconditioning
struct UseHybridNewton { static constexpr bool value = false; };

// Conserve inner energy instead of enthalpy even if THERMAL is used
struct ConserveInnerEnergyThermal { static constexpr bool value = false; };

// Linear solver for the tracer equations: "istl" or "reorder"
struct TracerSolver { static constexpr auto value = "istl"; };

// Time steps that use the ISTL tracer solver after the reorder solver failed for a tracer batch
struct TracerReorderRetrySteps { static constexpr int value = 10; };

// Max. passes (local solve + overlap exchange) of the parallel reorder tracer solver
struct TracerReorderMaxOuterIterations { static constexpr int value = 20; };

// Parallel reorder tracer solver: stop the passes when the feeding overlap cells change by at
// most this times the largest solution value
template<class Scalar>
struct TracerReorderOuterTolerance { static constexpr Scalar value = 1e-6; };

// Use saturation-weighted instead of arithmetic averages of the phase densities
// in the gravity term of the phase potential across a face
struct SaturationWeightedDensity { static constexpr bool value = false; };

} // namespace Opm::Parameters

namespace Opm {

template<class Scalar>
void registerFlowProblemParameters();

}

#endif // OPM_FLOW_PROBLEM_PARAMETERS_HPP
