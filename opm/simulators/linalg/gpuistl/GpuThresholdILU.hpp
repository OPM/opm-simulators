/*
  Copyright 2026 SINTEF AS
  This file is part of OPM, licensed under the GNU General Public License v3
  or (at your option) any later version. See <http://www.gnu.org/licenses/>.
*/
#ifndef OPM_GPU_THRESHOLD_ILU_HPP
#define OPM_GPU_THRESHOLD_ILU_HPP

#include <cstddef>
#include <dune/common/fmatrix.hh>
#include <fmt/format.h>
#include <memory>
#include <opm/common/OpmLog/OpmLog.hpp>
#include <opm/simulators/linalg/BCRSMatrix.hpp>
#include <opm/simulators/linalg/ConnectionDropPattern.hpp>
#include <opm/simulators/linalg/PropertyTree.hpp>
#include <opm/simulators/linalg/gpuistl/GpuBuffer.hpp>
#include <opm/simulators/linalg/gpuistl/GpuDILU.hpp>
#include <opm/simulators/linalg/gpuistl/GpuJac.hpp>
#include <opm/simulators/linalg/gpuistl/OpmGpuILU0.hpp>
#include <opm/simulators/linalg/gpuistl/detail/gpu_preconditioner_utils.hpp>
#include <opm/simulators/linalg/gpuistl/detail/preconditionerKernels/ILU_variants_helper_kernels.hpp>
#include <opm/simulators/linalg/setupPropertyTree.hpp>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace Opm::gpuistl
{

/// ILU0 or DILU on a graph pruned by transmissibility before factorization.
/// The graph and level schedules are fixed for the preconditioner's lifetime.
template <class M, class X, class Y, bool diagonal>
class GpuThresholdILU : public Dune::PreconditionerWithUpdate<X, Y>
{
    using Base = std::conditional_t<diagonal, GpuDILU<M, X, Y>, OpmGpuILU0<M, X, Y>>;

public:
    using field_type = typename X::field_type;
    using matrix_type = GpuSparseMatrixWrapper<field_type>;
    using domain_type = X;
    using range_type = Y;

    GpuThresholdILU(const matrix_type& matrix,
                    double fraction,
                    bool splitMatrix,
                    bool tuneKernels,
                    int mixedPrecision,
                    bool reorder)
        : original_(matrix)
    {
        const auto& weights = matrix.connectionTransmissibilities();
        if (weights.size() != matrix.nonzeroes()) {
            OPM_THROW(std::invalid_argument,
                      "Transmissibility dropping requires physical connection transmissibilities");
        }
        const auto rows = matrix.getRowIndices().asStdVector();
        const auto columns = matrix.getColumnIndices().asStdVector();
        const auto pattern = ConnectionDropPattern::build(rows, columns, weights, fraction);
        const auto& filteredRows = pattern.droppedConnections ? pattern.rows : rows;
        const auto& filteredColumns = pattern.droppedConnections ? pattern.columns : columns;
        const auto initialize = [&](const matrix_type& input, const M& graph) {
            if (input.nonzeroes() == input.N()) {
                base_ = std::make_unique<GpuJac<matrix_type, X, Y>>(input, field_type(1));
            } else if constexpr (diagonal) {
                base_ = std::make_unique<Base>(
                    input, graph, splitMatrix, tuneKernels, mixedPrecision, reorder);
            } else {
                base_ = std::make_unique<Base>(
                    input, graph, splitMatrix, tuneKernels, mixedPrecision);
            }
        };
        M filtered(matrix.N(), matrix.N(), filteredColumns.size(), M::row_wise);
        for (auto row = filtered.createbegin(); row != filtered.createend(); ++row) {
            for (int k = filteredRows[row.index()]; k < filteredRows[row.index() + 1]; ++k) {
                row.insert(filteredColumns[k]);
            }
        }
        if (pattern.droppedConnections == 0) {
            // Preserve the original update cost when no edges are removed.
            initialize(matrix, filtered);
            return;
        }
        if constexpr (!diagonal) {
            if (filteredColumns.size() != matrix.N()) {
                base_ = std::make_unique<Base>(matrix,
                                               filtered,
                                               splitMatrix,
                                               tuneKernels,
                                               mixedPrecision,
                                               pattern.sourceBlocks);
            }
        }
        if (!base_) {
            // DILU and the diagonal-only case use a compact device matrix.
            reduced_ = std::make_unique<matrix_type>(
                GpuVector<int>(filteredRows), GpuVector<int>(filteredColumns), matrix.blockSize());
            sourceBlocks_ = std::make_unique<GpuBuffer<int>>(pattern.sourceBlocks);
            gatherValues();
            initialize(*reduced_, filtered);
        }
        OpmLog::debug(fmt::format("GPU {} transmissibility dropping: dropped {}/{} reservoir "
                                  "connections; blocks {} -> {}",
                                  diagonal ? "DILU" : "OPMILU0",
                                  pattern.droppedConnections,
                                  pattern.eligibleConnections,
                                  matrix.nonzeroes(),
                                  filteredColumns.size()));
    }

    void pre(X&, Y&) override
    {
    }
    void post(X&) override
    {
    }
    void apply(X& x, const Y& b) override
    {
        base_->apply(x, b);
    }
    void update() override
    {
        if (reduced_) {
            gatherValues();
        }
        base_->update();
    }
    Dune::SolverCategory::Category category() const override
    {
        return base_->category();
    }
    bool hasPerfectUpdate() const override
    {
        return true;
    }
    static constexpr bool shouldCallPre()
    {
        return false;
    }
    static constexpr bool shouldCallPost()
    {
        return false;
    }

private:
    void gatherValues()
    {
        detail::gatherConnectionBlocksAsync(original_.getNonZeroValues().data(),
                                            reduced_->getNonZeroValues().data(),
                                            sourceBlocks_->data(),
                                            reduced_->nonzeroes(),
                                            original_.blockSize());
    }
    const matrix_type& original_;
    std::unique_ptr<matrix_type> reduced_;
    std::unique_ptr<GpuBuffer<int>> sourceBlocks_;
    // Destroy the factorization and its graphs before their backing matrix.
    std::unique_ptr<Dune::PreconditionerWithUpdate<X, Y>> base_;
};
namespace detail
{

    template <bool diagonal, class Operator>
    auto makeGpuILUPreconditioner(const Operator& op, const PropertyTree& prm)
        -> std::shared_ptr<Dune::PreconditionerWithUpdate<typename Operator::domain_type,
                                                          typename Operator::range_type>>
    {
        using X = typename Operator::domain_type;
        using Y = typename Operator::range_type;
        using PrecPtr = std::shared_ptr<Dune::PreconditionerWithUpdate<X, Y>>;
        const auto fraction = getTransmissibilityDropFraction(prm).value_or(0.0);
        const auto splitMatrix = prm.get<bool>("split_matrix", true);
        const auto tuneKernels = prm.get<bool>("tune_gpu_kernels", true);
        const auto mixedPrecision = prm.get<int>("mixed_precision_scheme", 0);
        const auto reorder = diagonal ? prm.get<bool>("reorder", true) : true;

        return op.getmat().dispatchOnBlocksize([&](auto blockSizeVal) -> PrecPtr {
            constexpr int blockSize = decltype(blockSizeVal)::value;
            using Block = Dune::FieldMatrix<typename X::field_type, blockSize, blockSize>;
            using Matrix = BCRSMatrix<Block>;
            if (fraction > 0.0) {
                return std::make_shared<GpuThresholdILU<Matrix, X, Y, diagonal>>(
                    op.getmat(), fraction, splitMatrix, tuneKernels, mixedPrecision, reorder);
            }

            const auto cpuMatrix = makeCPUMatrix<Operator, Block>(op, false);
            if constexpr (diagonal) {
                return std::make_shared<GpuDILU<Matrix, X, Y>>(
                    op.getmat(), cpuMatrix, splitMatrix, tuneKernels, mixedPrecision, reorder);
            } else {
                return std::make_shared<OpmGpuILU0<Matrix, X, Y>>(
                    op.getmat(), cpuMatrix, splitMatrix, tuneKernels, mixedPrecision);
            }
        });
    }

} // namespace detail
} // namespace Opm::gpuistl
#endif
