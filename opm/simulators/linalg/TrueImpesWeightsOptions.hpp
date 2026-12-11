/*
  Copyright 2026 Equinor ASA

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

#ifndef OPM_TRUE_IMPES_WEIGHTS_OPTIONS_HEADER_INCLUDED
#define OPM_TRUE_IMPES_WEIGHTS_OPTIONS_HEADER_INCLUDED

#include <opm/simulators/linalg/PropertyTree.hpp>

#include <string>

namespace Opm::Amg
{

/// Options for the numerical true-IMPES CPR weights, read from the
/// preconditioner sub-tree of the linear solver configuration.
struct TrueImpesWeightsOptions
{
    /// The weights of each cell are max-abs scaled, except in cells where the
    /// largest partial volume of the stored fluid amounts (reservoir volume
    /// per surface volume) exceeds this limit, which use pore volume scaling.
    /// Physical partial volumes are of order one; a larger one makes the
    /// max-abs scaled row correspondingly weaker than its neighbours, and
    /// already a factor of about 7 can make the CPR pressure solve fail.
    /// 0 gives pore volume scaling in every cell, a negative value disables it.
    /// Pore volume scaling applies to black-oil models only.
    double partial_volume_limit = 5.0;

    bool usePoreVolumeScaling(const double largestPartialVolume) const
    {
        return partial_volume_limit >= 0.0 && largestPartialVolume > partial_volume_limit;
    }

    /// Store the options in a preconditioner sub-tree under the given prefix.
    void put(PropertyTree& prm, const std::string& prefix) const
    {
        prm.put(prefix + "partial_volume_limit", partial_volume_limit);
    }

    /// Read the options from a preconditioner sub-tree, using the defaults
    /// for missing entries.
    static TrueImpesWeightsOptions fromPropertyTree(const PropertyTree& prm)
    {
        TrueImpesWeightsOptions options;
        options.partial_volume_limit =
            prm.get<double>("partial_volume_limit", options.partial_volume_limit);
        return options;
    }
};

} // namespace Opm::Amg

#endif // OPM_TRUE_IMPES_WEIGHTS_OPTIONS_HEADER_INCLUDED
