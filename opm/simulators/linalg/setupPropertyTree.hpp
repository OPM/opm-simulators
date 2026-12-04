/*
  Copyright 2019 SINTEF Digital, Mathematics and Cybernetics.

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

#ifndef OPM_SETUPPROPERTYTREE_HEADER_INCLUDED
#define OPM_SETUPPROPERTYTREE_HEADER_INCLUDED

#include <opm/simulators/linalg/PropertyTree.hpp>

#include <optional>
#include <string>

namespace Opm
{

struct FlowLinearSolverParameters;

PropertyTree setupPropertyTree(FlowLinearSolverParameters p,
                               bool linearSolverMaxIterSet,
                               bool linearSolverReductionSet,
                               bool tpsaSetup = false);

// Read and validate the option relative to a preconditioner configuration.
std::optional<double> getTransmissibilityDropFraction(const PropertyTree& preconditioner);

PropertyTree setupCPRW(const std::string& conf, const FlowLinearSolverParameters& p);
PropertyTree setupCPR(const std::string& conf, const FlowLinearSolverParameters& p);
PropertyTree setupSystemCPR(const std::string& conf, const FlowLinearSolverParameters& p);

// Validates that a PropertyTree with preconditioner.type == "system_cpr" contains
// all three required sub-trees. Throws std::invalid_argument if any are missing.
// No-op when the preconditioner type is not system_cpr.
void validateSystemCPRTree(const PropertyTree& prm);

// Throws std::invalid_argument when system_cpr is combined with
// --matrix-add-well-contributions=true. Call this after detecting system_cpr is active.
void checkSystemCPRMatrixAddWell(bool matrixAddWellContributions);

// Throws std::invalid_argument when UMFPACK is the solver of prm while the well
// coupling is applied outside the matrix, since UMFPACK only factorizes the matrix.
void checkUmfpackMatrixAddWell(const PropertyTree& prm,
                               bool matrixAddWellContributions,
                               bool hasWells);
PropertyTree setupAMG(const std::string& conf, const FlowLinearSolverParameters& p);
PropertyTree setupTpsa(std::string conf, const FlowLinearSolverParameters& p);
PropertyTree setupILU(const std::string& conf, const FlowLinearSolverParameters& p);
PropertyTree setupLegacyMixedILU(const std::string& conf, const FlowLinearSolverParameters& p);
PropertyTree setupMixedILU(const std::string& conf, const FlowLinearSolverParameters& p);
PropertyTree setupDILU(const std::string& conf, const FlowLinearSolverParameters& p);
PropertyTree setupLegacyMixedDILU(const std::string& conf, const FlowLinearSolverParameters& p);
PropertyTree setupMixedDILU(const std::string& conf, const FlowLinearSolverParameters& p);
PropertyTree setupUMFPack(const std::string& conf, const FlowLinearSolverParameters& p);

} // namespace Opm

#endif // OPM_SETUPPROPERTYTREE_HEADER_INCLUDED
