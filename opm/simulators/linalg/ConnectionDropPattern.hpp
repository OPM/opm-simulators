/*
  Copyright 2026 SINTEF AS
  This file is part of OPM, licensed under the GNU General Public License v3
  or (at your option) any later version. See <http://www.gnu.org/licenses/>.
*/
#ifndef OPM_CONNECTION_DROP_PATTERN_HPP
#define OPM_CONNECTION_DROP_PATTERN_HPP

#include <opm/common/ErrorMacros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace Opm
{

/// A fixed, symmetrically pruned BCSR graph. Values are gathered from the
/// original matrix using sourceBlocks; the Krylov operator is never modified.
struct ConnectionDropPattern {
    std::vector<int> rows;
    std::vector<int> columns;
    std::vector<int> sourceBlocks;
    std::size_t eligibleConnections = 0;
    std::size_t droppedConnections = 0;

    /// Weights are physical transmissibilities in original BCSR order.
    /// Positive infinity protects a connection (e.g. a well coupling).
    /// Drop floor(fraction * eligibleConnections) undirected connections,
    /// breaking equal-weight ties by row/column index for reproducibility.
    static ConnectionDropPattern build(const std::vector<int>& rowOffsets,
                                       const std::vector<int>& colIndices,
                                       const std::vector<double>& weights,
                                       double fraction)
    {
        if (!std::isfinite(fraction) || fraction < 0 || fraction > 1) {
            OPM_THROW(std::invalid_argument, "Connection drop fraction must be finite and in [0,1]");
        }
        if (rowOffsets.empty() || rowOffsets.front() != 0
            || rowOffsets.size() - 1 > static_cast<std::size_t>(std::numeric_limits<int>::max())
            || rowOffsets.back() < 0
            || static_cast<std::size_t>(rowOffsets.back()) != colIndices.size()
            || weights.size() != colIndices.size()) {
            OPM_THROW(std::invalid_argument, "Invalid connection graph or transmissibility count");
        }
        const int n = static_cast<int>(rowOffsets.size() - 1);
        for (int i = 0; i < n; ++i) {
            if (rowOffsets[i] > rowOffsets[i + 1] || rowOffsets[i] < 0
                || rowOffsets[i + 1] > rowOffsets.back()) {
                OPM_THROW(std::invalid_argument, "Invalid connection row offsets");
            }
            int previous = -1;
            bool diagonal = false;
            for (int k = rowOffsets[i]; k < rowOffsets[i + 1]; ++k) {
                const int j = colIndices[k];
                if (j <= previous || j >= n || std::isnan(weights[k]) || weights[k] < 0) {
                    OPM_THROW(std::invalid_argument,
                              "Expected sorted unique columns and nonnegative transmissibilities");
                }
                previous = j;
                diagonal |= j == i;
            }
            if (!diagonal) {
                OPM_THROW(std::invalid_argument, "Connection graph must contain every diagonal");
            }
        }
        struct Edge {
            double weight;
            int forward;
            int reverse;
        };
        std::vector<Edge> edges;
        for (int i = 0; i < n; ++i) {
            for (int k = rowOffsets[i]; k < rowOffsets[i + 1]; ++k) {
                const int j = colIndices[k];
                if (j == i) {
                    continue;
                }
                const auto begin = colIndices.begin() + rowOffsets[j];
                const auto end = colIndices.begin() + rowOffsets[j + 1];
                const auto reverse = std::lower_bound(begin, end, i);
                if (reverse == end || *reverse != i) {
                    OPM_THROW(std::invalid_argument,
                              "Threshold ILU requires a structurally symmetric graph");
                }
                const int r = static_cast<int>(reverse - colIndices.begin());
                // Either direction can protect a connection. Taking the maximum
                // also avoids removing a connection strong in just one direction.
                const double weight = std::max(weights[k], weights[r]);
                if (i < j && std::isfinite(weight)) {
                    edges.push_back({weight, k, r});
                }
            }
        }
        ConnectionDropPattern result;
        result.eligibleConnections = edges.size();
        result.droppedConnections = static_cast<std::size_t>(fraction * edges.size());
        const auto less = [](const Edge& a, const Edge& b) {
            return std::tie(a.weight, a.forward) < std::tie(b.weight, b.forward);
        };
        if (result.droppedConnections > 0 && result.droppedConnections < edges.size()) {
            std::nth_element(
                edges.begin(), edges.begin() + result.droppedConnections, edges.end(), less);
        }
        std::vector<bool> keep(colIndices.size(), true);
        for (std::size_t k = 0; k < result.droppedConnections; ++k) {
            keep[edges[k].forward] = keep[edges[k].reverse] = false;
        }
        result.rows.reserve(rowOffsets.size());
        const auto retained = colIndices.size() - 2 * result.droppedConnections;
        result.columns.reserve(retained);
        result.sourceBlocks.reserve(retained);
        result.rows.push_back(0);
        for (int i = 0; i < n; ++i) {
            for (int k = rowOffsets[i]; k < rowOffsets[i + 1]; ++k) {
                if (keep[k]) {
                    result.columns.push_back(colIndices[k]);
                    result.sourceBlocks.push_back(k);
                }
            }
            result.rows.push_back(static_cast<int>(result.columns.size()));
        }
        return result;
    }
};
} // namespace Opm
#endif
