/*
  Copyright 2026 SINTEF AS
  This file is part of OPM, licensed under the GNU General Public License v3
  or (at your option) any later version. See <http://www.gnu.org/licenses/>.
*/

#include <config.h>
#define BOOST_TEST_MODULE TestGpuThresholdILU
#include <algorithm>
#include <boost/test/unit_test.hpp>
#include <dune/common/fmatrix.hh>
#include <dune/istl/bcrsmatrix.hh>
#include <dune/istl/operators.hh>
#include <dune/istl/paamg/pinfo.hh>
#include <dune/istl/preconditioners.hh>
#include <limits>
#include <opm/simulators/linalg/ConnectionDropPattern.hpp>
#include <opm/simulators/linalg/DILU.hpp>
#include <opm/simulators/linalg/PreconditionerFactory.hpp>
#include <opm/simulators/linalg/PropertyTree.hpp>
#include <opm/simulators/linalg/gpuistl/GpuSparseMatrixWrapper.hpp>
#include <opm/simulators/linalg/gpuistl/GpuVector.hpp>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

using Vector = Opm::gpuistl::GpuVector<double>;
using GPU = Opm::gpuistl::GpuSparseMatrixWrapper<double>;

BOOST_AUTO_TEST_CASE(ConnectionSelection)
{
    const std::vector<int> rows {0, 3, 6, 9};
    const std::vector<int> cols {0, 1, 2, 0, 1, 2, 0, 1, 2};
    const std::vector<double> weights {0, 1, 2, 1, 0, 3, 2, 3, 0};
    const auto p = Opm::ConnectionDropPattern::build(rows, cols, weights, 0.5);
    BOOST_CHECK_EQUAL(p.droppedConnections, 1);
    BOOST_CHECK_EQUAL(p.sourceBlocks.size(), 7);
    BOOST_CHECK(std::find(p.sourceBlocks.begin(), p.sourceBlocks.end(), 1) == p.sourceBlocks.end());
    BOOST_CHECK(std::find(p.sourceBlocks.begin(), p.sourceBlocks.end(), 3) == p.sourceBlocks.end());
    BOOST_CHECK_EQUAL(Opm::ConnectionDropPattern::build(rows, cols, weights, 1).columns.size(), 3);
    // Equal-weight ties remove the lexicographically first undirected edge.
    const auto tied
        = Opm::ConnectionDropPattern::build(rows, cols, std::vector<double>(9, 1.0), 0.5);
    BOOST_CHECK(std::find(tied.sourceBlocks.begin(), tied.sourceBlocks.end(), 1)
                == tied.sourceBlocks.end());
    BOOST_CHECK_THROW(Opm::ConnectionDropPattern::build({0, 2, 3}, {0, 1, 1}, {0, 1, 0}, 0.5),
                      std::invalid_argument);
    BOOST_CHECK_THROW(Opm::ConnectionDropPattern::build({0, 1, 2}, {1, 0}, {1, 1}, 0.5),
                      std::invalid_argument);
    BOOST_CHECK_THROW(Opm::ConnectionDropPattern::build(rows, cols, {}, 0.5),
                      std::invalid_argument);
    auto negative = weights;
    negative[1] = -1;
    BOOST_CHECK_THROW(Opm::ConnectionDropPattern::build(rows, cols, negative, 0.5),
                      std::invalid_argument);
    auto protectedWeights = weights;
    protectedWeights[1] = std::numeric_limits<double>::infinity();
    BOOST_CHECK_EQUAL(
        Opm::ConnectionDropPattern::build(rows, cols, protectedWeights, 1).columns.size(), 5);
    BOOST_CHECK_THROW(Opm::ConnectionDropPattern::build(rows, cols, weights, -0.1),
                      std::invalid_argument);
    BOOST_CHECK_THROW(Opm::ConnectionDropPattern::build(rows, cols, weights, 1.1),
                      std::invalid_argument);
    BOOST_CHECK_THROW(Opm::ConnectionDropPattern::build(
                          rows, cols, weights, std::numeric_limits<double>::quiet_NaN()),
                      std::invalid_argument);
}

// Compare with an independently constructed reduced system and exercise updates
// after changing all matrix values, including discarded blocks.
template <bool diagonal, int blockSize = 1>
void
checkGpu(bool splitMatrix)
{
    using Matrix = Dune::BCRSMatrix<Dune::FieldMatrix<double, blockSize, blockSize>>;
    Matrix matrix(3, 3, 9, Matrix::row_wise);
    for (auto row = matrix.createbegin(); row != matrix.createend(); ++row) {
        for (int j = 0; j < 3; ++j) {
            row.insert(j);
        }
    }
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            for (int r = 0; r < blockSize; ++r) {
                for (int c = 0; c < blockSize; ++c) {
                    matrix[i][j][r][c] = i == j ? (r == c ? 5.0 + i : 0.02)
                                                : (r == c ? -0.25 * (i + j + 1) : -0.01);
                }
            }
        }
    }
    auto gpu = GPU::fromMatrix(matrix);
    using Operator = Dune::MatrixAdapter<GPU, Vector, Vector>;
    using Factory = Opm::PreconditionerFactory<Operator, Dune::Amg::SequentialInformation>;
    const Operator op(gpu);
    Opm::PropertyTree settings;
    settings.put<std::string>("type", diagonal ? "dilu" : "opmilu0");
    settings.put("split_matrix", splitMatrix);
    settings.put("tune_gpu_kernels", false);

    const std::optional<double> fractions[] = {std::nullopt, 0.0, 0.5, 1.0};
    for (const auto dropFraction : fractions) {
        const auto fraction = dropFraction.value_or(0.0);
        if (dropFraction) {
            settings.put("transmissibility_drop_fraction", *dropFraction);
        }
        if (fraction > 0.0) {
            gpu.setConnectionTransmissibilities({0, 1, 2, 1, 0, 3, 2, 3, 0});
        }
        const auto originalValues = gpu.getNonZeroValues().asStdVector();
        auto prec = Factory::create(op, settings);
        BOOST_CHECK(gpu.getNonZeroValues().asStdVector() == originalValues);
        Matrix reference(3, 3, Matrix::row_wise);
        for (auto row = reference.createbegin(); row != reference.createend(); ++row) {
            for (int j = 0; j < 3; ++j) {
                const bool diagonalEntry = row.index() == j;
                const bool weakestConnection
                    = (row.index() == 0 && j == 1) || (row.index() == 1 && j == 0);
                if (diagonalEntry || (fraction < 1.0 && (fraction == 0.0 || !weakestConnection))) {
                    row.insert(j);
                }
            }
        }
        for (int update = 0; update < 2; ++update) {
            if (update) {
                for (auto& row : matrix) {
                    for (auto& value : row) {
                        value *= 1.1;
                    }
                }
                gpu.updateNonzeroValues(matrix);
                const auto updatedValues = gpu.getNonZeroValues().asStdVector();
                prec->update();
                BOOST_CHECK(gpu.getNonZeroValues().asStdVector() == updatedValues);
            }
            for (auto row = reference.begin(); row != reference.end(); ++row) {
                for (auto entry = row->begin(); entry != row->end(); ++entry) {
                    *entry = matrix[row.index()][entry.index()];
                }
            }
            std::vector<double> hostRhs(3 * blockSize);
            for (int k = 0; k < 3 * blockSize; ++k) {
                hostRhs[k] = k + 1;
            }
            Vector rhs(hostRhs), actual(3 * blockSize);
            prec->apply(actual, rhs);
            const auto a = actual.asStdVector();
            BOOST_CHECK_EQUAL(gpu.nonzeroes(), 9);
            using CPUVector = Dune::BlockVector<Dune::FieldVector<double, blockSize>>;
            CPUVector cpuRhs(3), cpuResult(3);
            for (int i = 0; i < 3; ++i) {
                for (int k = 0; k < blockSize; ++k) {
                    cpuRhs[i][k] = hostRhs[i * blockSize + k];
                }
            }
            cpuResult = 0;
            if constexpr (diagonal) {
                Dune::MultithreadDILU<Matrix, CPUVector, CPUVector> cpuPrec(reference);
                cpuPrec.apply(cpuResult, cpuRhs);
            } else {
                Dune::SeqILU<Matrix, CPUVector, CPUVector> cpuPrec(reference, 1.0);
                cpuPrec.apply(cpuResult, cpuRhs);
            }
            for (int i = 0; i < 3 * blockSize; ++i) {
                BOOST_CHECK_SMALL(a[i] - cpuResult[i / blockSize][i % blockSize], 1e-12);
            }
        }
    }
    for (const auto* invalid : {"-0.01", "1.01", "nan", "ninety percent"}) {
        settings.put<std::string>("transmissibility_drop_fraction", invalid);
        BOOST_CHECK_THROW(Factory::create(op, settings), std::invalid_argument);
    }
}
BOOST_AUTO_TEST_CASE(ILU0Dropping)
{
    checkGpu<false>(true);
}
BOOST_AUTO_TEST_CASE(ILU0DroppingUnsplit)
{
    checkGpu<false, 2>(false);
}
BOOST_AUTO_TEST_CASE(DILUDropping)
{
    checkGpu<true>(true);
}
BOOST_AUTO_TEST_CASE(ILU0DroppingBlocked)
{
    checkGpu<false, 3>(true);
}
BOOST_AUTO_TEST_CASE(DILUDroppingBlocked)
{
    checkGpu<true, 3>(true);
}
