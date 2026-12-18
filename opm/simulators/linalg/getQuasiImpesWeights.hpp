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

#ifndef OPM_GET_QUASI_IMPES_WEIGHTS_HEADER_INCLUDED
#define OPM_GET_QUASI_IMPES_WEIGHTS_HEADER_INCLUDED

#include <dune/common/exceptions.hh>
#include <dune/common/fvector.hh>

#include <fmt/format.h>

#include <opm/grid/utility/ElementChunks.hpp>
#include <opm/simulators/linalg/TrueImpesWeightsOptions.hpp>
#include <opm/simulators/utils/DeferredLoggingErrorHelpers.hpp>
#include <opm/material/common/MathToolbox.hpp>
#include <opm/models/parallel/threadmanager.hpp>
#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>

#if HAVE_CUDA
#if USE_HIP
#include <opm/simulators/linalg/gpuistl_hip/detail/cpr_amg_operations.hpp>
#else
#include <opm/simulators/linalg/gpuistl/detail/cpr_amg_operations.hpp>
#endif
#endif


namespace Opm
{

namespace Details
{
    template <class DenseMatrix>
    DenseMatrix transposeDenseMatrix(const DenseMatrix& M)
    {
        DenseMatrix tmp;
        for (int i = 0; i < M.rows; ++i)
            for (int j = 0; j < M.cols; ++j)
                tmp[j][i] = M[i][j];

        return tmp;
    }

    /// Whether Model is a black-oil type model, for which the true-IMPES
    /// weights can be scaled to reservoir volume units.
    template <class Model, class ElementContext>
    constexpr bool isBlackOilTrueImpesModel =
        requires (const ElementContext& elemCtx) {
            typename Model::Indices;
            Model::Indices::conti0EqIdx;
            Model::Indices::numPhases;
            Model::Indices::enableSolvent;
            Model::Indices::contiSolventEqIdx;
            Model::Indices::enableExtbo;
            Model::Indices::contiZfracEqIdx;
            elemCtx.intensiveQuantities(0, 0).porosity();
        };

    /// Factor that scales the true-IMPES weights of a cell to reservoir volume
    /// units, i.e. such that the weighted storage of all fluid conservation
    /// equations (solvent and extbo included) equals the porosity.  The scaled
    /// weights are then the partial volumes of the stored fluid amounts.
    /// Empty for non-black-oil models and if the weighted storage is not positive.
    template <class Model, class Weights, class Storage, class ElementContext>
    std::optional<double> poreVolumeFactor(const Weights& weights,
                                           const Storage& storage,
                                           [[maybe_unused]] const ElementContext& elemCtx)
    {
        if constexpr (isBlackOilTrueImpesModel<Model, ElementContext>) {
            using Indices = typename Model::Indices;
            double weightedStorage = 0.0;
            const auto add = [&](const int eq)
            { weightedStorage += static_cast<double>(weights[eq]) * getValue(storage[eq]); };

            for (int eq = Indices::conti0EqIdx; eq < Indices::conti0EqIdx + Indices::numPhases; ++eq) {
                add(eq);
            }
            if constexpr (Indices::enableSolvent) {
                add(Indices::contiSolventEqIdx);
            }
            if constexpr (Indices::enableExtbo) {
                add(Indices::contiZfracEqIdx);
            }
            if (weightedStorage > 0.0) {
                const double factor =
                    getValue(elemCtx.intensiveQuantities(/*spaceIdx=*/0, /*timeIdx=*/0).porosity())
                    / weightedStorage;
                // Overflows if weightedStorage is subnormal.
                if (std::isfinite(factor)) {
                    return factor;
                }
            }
        }
        return std::nullopt;
    }
} // namespace Details

namespace Amg
{
    /*!
     * \brief The quasi-IMPES weight of one matrix row.
     *
     * Built from the row's diagonal block alone, so it asks nothing of the grid.
     */
    template <class VectorBlockType, class Matrix>
    VectorBlockType quasiImpesWeightForRow(const Matrix& A,
                                           const int rowIdx,
                                           const int pressureVarIndex,
                                           const bool transpose)
    {
        using MatrixBlockType = typename Matrix::block_type;

        VectorBlockType rhs(0.0);
        rhs[pressureVarIndex] = 1.0;

        MatrixBlockType diag_block(0.0);
        const auto row_it = A.begin() + rowIdx;
        const auto endj = (*row_it).end();
        for (auto j = (*row_it).begin(); j != endj; ++j) {
            if (row_it.index() == j.index()) {
                diag_block = (*j);
                break;
            }
        }

        VectorBlockType bweights;
        if (transpose) {
            diag_block.solve(bweights, rhs);
        } else {
            MatrixBlockType diag_block_transpose = Details::transposeDenseMatrix(diag_block);
            diag_block_transpose.solve(bweights, rhs);
        }

        const double abs_max =
            *std::ranges::max_element(bweights,
                                      [](double a, double b)
                                      { return std::fabs(a) < std::fabs(b); });
        bweights /= std::fabs(abs_max);

        return bweights;
    }

    /*!
     * \brief Give the auxiliary degrees of freedom a CPR weight.
     *
     * The true-IMPES weights are built by walking the grid, so they leave the auxiliary
     * degrees of freedom -- which have no element -- untouched.  That is not a small
     * inaccuracy: the weight multiplies the whole row on its way into the coarse pressure
     * system, so a zero weight deletes the row and makes that system singular.
     *
     * They get the quasi-IMPES weight instead, which needs only the assembled diagonal
     * block.  Mixing the two is a compromise on scaling, not on correctness; an auxiliary
     * cell's true-IMPES weight needs the storage term evaluated without an element
     * context, which is the same thing the TPFA linearizer does and is the natural
     * follow-up.
     */
    template <class Matrix, class Vector>
    void getAuxiliaryDofWeights(const Matrix& matrix,
                                const int firstAuxiliaryRow,
                                const int pressureVarIndex,
                                const bool transpose,
                                Vector& weights)
    {
        using VectorBlockType = typename Vector::block_type;

        for (int rowIdx = firstAuxiliaryRow; rowIdx < static_cast<int>(matrix.N()); ++rowIdx) {
            weights[rowIdx] = quasiImpesWeightForRow<VectorBlockType>(matrix, rowIdx,
                                                                     pressureVarIndex, transpose);
        }
    }

    template <class Matrix, class Vector>
    void getQuasiImpesWeights(const Matrix& matrix,
                              const int pressureVarIndex,
                              const bool transpose,
                              Vector& weights,
                              [[maybe_unused]] bool enable_thread_parallel)
    {
        using VectorBlockType = typename Vector::block_type;
        using MatrixBlockType = typename Matrix::block_type;
        const Matrix& A = matrix;

        VectorBlockType rhs(0.0);
        rhs[pressureVarIndex] = 1.0;

        // Declare variables outside the loop to avoid repetitive allocation
        MatrixBlockType diag_block;
        VectorBlockType bweights;
        MatrixBlockType diag_block_transpose;

        // Use OpenMP to parallelize over matrix rows (runtime controlled via if clause)
#ifdef _OPENMP
#pragma omp parallel for private(diag_block, bweights, diag_block_transpose) if(enable_thread_parallel)
#endif
        for (int row_idx = 0; row_idx < static_cast<int>(A.N()); ++row_idx) {
            diag_block = MatrixBlockType(0.0);
            // Find diagonal block for this row
            const auto row_it = A.begin() + row_idx;
            const auto endj = (*row_it).end();
            for (auto j = (*row_it).begin(); j != endj; ++j) {
                if (row_it.index() == j.index()) {
                    diag_block = (*j);
                    break;
                }
            }
            if (transpose) {
                diag_block.solve(bweights, rhs);
            } else {
                diag_block_transpose = Details::transposeDenseMatrix(diag_block);
                diag_block_transpose.solve(bweights, rhs);
            }

            const double abs_max =
                *std::ranges::max_element(bweights,
                                          [](double a, double b)
                                          { return std::fabs(a) < std::fabs(b); });
            bweights /= std::fabs(abs_max);
            weights[row_idx] = bweights;
        }
    }

    template <class Matrix, class Vector>
    Vector getQuasiImpesWeights(const Matrix& matrix,
                                const int pressureVarIndex,
                                const bool transpose,
                                bool enable_thread_parallel)
    {
        Vector weights(matrix.N());
        getQuasiImpesWeights(matrix, pressureVarIndex, transpose, weights, enable_thread_parallel);
        return weights;
    }

#if HAVE_CUDA
    template <typename T>
    std::vector<int> precomputeDiagonalIndices(const gpuistl::GpuSparseMatrixWrapper<T>& matrix) {
        std::vector<int> diagonalIndices(matrix.N(), -1);
        const auto rowIndices = matrix.getRowIndices().asStdVector();
        const auto colIndices = matrix.getColumnIndices().asStdVector();

        for (auto row = 0; row < Opm::gpuistl::detail::to_int(matrix.N()); ++row) {
            for (auto i = rowIndices[row]; i < rowIndices[row+1]; ++i) {
                if (colIndices[i] == row) {
                    diagonalIndices[row] = i;
                    break;
                }
            }
        }
        return diagonalIndices;
    }

    // GPU version that delegates to the GPU implementation
    template <typename T, bool transpose>
    void getQuasiImpesWeights(const gpuistl::GpuSparseMatrixWrapper<T>& matrix,
                             const int pressureVarIndex,
                             gpuistl::GpuVector<T>& weights,
                             const gpuistl::GpuVector<int>& diagonalIndices)
    {
        gpuistl::detail::getQuasiImpesWeights<T, transpose>(matrix, pressureVarIndex, weights, diagonalIndices);
    }

    template <typename T, bool transpose>
    gpuistl::GpuVector<T> getQuasiImpesWeights(const gpuistl::GpuSparseMatrixWrapper<T>& matrix,
                                              const int pressureVarIndex,
                                              const gpuistl::GpuVector<int>& diagonalIndices)
    {
        gpuistl::GpuVector<T> weights(matrix.N() * matrix.blockSize());
        getQuasiImpesWeights<T, transpose>(matrix, pressureVarIndex, weights, diagonalIndices);
        return weights;
    }
#endif

    /// True-IMPES CPR weights from the storage derivatives of each cell, with
    /// max-abs scaling, except for cells whose largest partial volume exceeds
    /// options.partial_volume_limit, which use pore volume scaling (black-oil
    /// models only).
    template<class Vector, class ElementContext, class Model, class ElementChunksType>
    void getTrueImpesWeights(int pressureVarIndex, Vector& weights,
                             const ElementContext& elemCtx,
                             const Model& model,
                             const ElementChunksType& element_chunks,
                             [[maybe_unused]] bool enable_thread_parallel,
                             const TrueImpesWeightsOptions& options = {})
    {
        using VectorBlockType = typename Vector::block_type;
        using Matrix = typename std::decay_t<decltype(model.linearizer().jacobian())>;
        using MatrixBlockType = typename Matrix::MatrixBlock;
        constexpr int numEq = VectorBlockType::size();
        using Evaluation = typename std::decay_t<decltype(model.localLinearizer(ThreadManager::threadId()).localResidual().residual(0))>
            ::block_type;

        VectorBlockType rhs(0.0);
        rhs[pressureVarIndex] = 1.0;

        // Weight of one degree of freedom from its storage term, scaled by volume/dt.
        const auto& vanguard = elemCtx.simulator().vanguard();
        const auto weightFromStorage = [pressureVarIndex, &rhs, &vanguard]
            (const Dune::FieldVector<Evaluation, numEq>& storage,
             const double storage_scale,
             const unsigned globalDofIdx)
        {
            MatrixBlockType block_transpose;
            VectorBlockType bweights;
            const double pressure_scale = 50e5;

            // Build the transposed matrix directly to avoid separate transpose step
            for (int ii = 0; ii < numEq; ++ii) {
                for (int jj = 0; jj < numEq; ++jj) {
                    block_transpose[jj][ii] = storage[ii].derivative(jj)/storage_scale;
                    if (jj == pressureVarIndex) {
                        block_transpose[jj][ii] *= pressure_scale;
                    }
                }
            }
            try {
                block_transpose.solve(bweights, rhs);
            }
            catch (const Dune::FMatrixError&) {
                // Rank-deficient storage derivatives: no combination of the
                // mass balances has a storage term that depends on pressure
                // alone, so there is no weight vector to compute here.
                //
                // Deliberately no fallback value.  bweights is indexed by
                // equation while rhs is indexed by primary variable, so
                // substituting rhs would put unit weight on whichever
                // equation happens to share the pressure variable's index -
                // an arbitrary choice that goes on to make the CPR pressure
                // system itself singular.  Name the cell instead, so the
                // cause can be found.
                throw std::runtime_error {
                    fmt::format("Singular storage matrix when forming the CPR "
                                "pressure weights for cell {} (Cartesian index "
                                "{}).  The storage derivatives of that cell are "
                                "rank deficient, so the pressure equation cannot "
                                "be formed there.",
                                globalDofIdx,
                                vanguard.cartesianIndex(globalDofIdx))
                };
            }

            const double abs_max =
                *std::ranges::max_element(bweights,
                                          [](double a, double b)
                                          { return std::fabs(a) < std::fabs(b); });
            // probably a scaling which could give approximately total compressibility would be better
            bweights /=  std::fabs(abs_max); // given normal densities this scales weights to about 1.
            return bweights;
        };

        Dune::FieldVector<Evaluation, numEq> storage;

        // As for the analytic weights, walk the degrees of freedom when the residual
        // can form their storage from intensive quantities read by index.
        if constexpr (Model::formsStorageFromIntensiveQuantities) {
            if (model.intensiveQuantityCacheEnabled()) {
                const int numDof = static_cast<int>(model.numTotalDof());
                const double dt = elemCtx.simulator().timeStepSize();
                const auto& localResidual =
                    model.localLinearizer(ThreadManager::threadId()).localResidual();
                const auto& matrix = model.linearizer().jacobian().istlMatrix();

                OPM_BEGIN_PARALLEL_TRY_CATCH();
#ifdef _OPENMP
#pragma omp parallel for private(storage) if(enable_thread_parallel)
#endif
                for (int dofIdx = 0; dofIdx < numDof; ++dofIdx) {
                    const auto& intQuants = model.intensiveQuantities(dofIdx, /*timeIdx=*/0);
                    localResidual.template computeStorage<Evaluation>(storage, intQuants);
                    const double scvVolume = model.dofTotalVolume(dofIdx) * intQuants.extrusionFactor();
                    // No volume, no accumulation to scale by: take the row's own weight.
                    if (!(scvVolume > 0.0)) {
                        weights[dofIdx] = quasiImpesWeightForRow<VectorBlockType>
                            (matrix, dofIdx, pressureVarIndex, /*transpose=*/false);
                        continue;
                    }
                    weights[dofIdx] = weightFromStorage(storage, scvVolume / dt, dofIdx);
                }
                OPM_END_PARALLEL_TRY_CATCH("getTrueImpesWeights() failed: ", vanguard.grid().comm());
                return;
            }
        }

        OPM_BEGIN_PARALLEL_TRY_CATCH();
#ifdef _OPENMP
#pragma omp parallel for private(storage) if(enable_thread_parallel)
#endif
        for (std::size_t ci = 0; ci < element_chunks.size(); ++ci) {
            const auto& chunk = element_chunks[ci];
            const std::size_t thread_id = ThreadManager::threadId();
            ElementContext localElemCtx(elemCtx.simulator());

            for (const auto& elem : chunk) {
                localElemCtx.updatePrimaryStencil(elem);
                localElemCtx.updatePrimaryIntensiveQuantities(/*timeIdx=*/0);

                model.localLinearizer(thread_id).localResidual().computeStorage(storage, localElemCtx, /*spaceIdx=*/0, /*timeIdx=*/0);

                auto extrusionFactor = localElemCtx.intensiveQuantities(0, /*timeIdx=*/0).extrusionFactor();
                auto scvVolume = localElemCtx.stencil(/*timeIdx=*/0).subControlVolume(0).volume() * extrusionFactor;
                auto storage_scale = scvVolume / localElemCtx.simulator().timeStepSize();

                const auto index = localElemCtx.globalSpaceIndex(/*spaceIdx=*/0, /*timeIdx=*/0);
                weights[index] = weightFromStorage(storage, storage_scale, index);
            }
        }
        OPM_END_PARALLEL_TRY_CATCH("getTrueImpesWeights() failed: ", elemCtx.simulator().vanguard().grid().comm());

        getAuxiliaryDofWeights(model.linearizer().jacobian().istlMatrix(),
                               static_cast<int>(model.numGridDof()),
                               pressureVarIndex, /*transpose=*/false, weights);
    }

    template <class Vector, class ElementContext, class Model, class ElementChunksType>
    void getTrueImpesWeightsAnalytic(int pressureVarIndex,
                                     Vector& weights,
                                     const ElementContext& elemCtx,
                                     const Model& model,
                                     const ElementChunksType& element_chunks,
                                     [[maybe_unused]] bool enable_thread_parallel)
    {
        // The sequential residual is a linear combination of the
        // mass balance residuals, with coefficients equal to (for
        // water, oil, gas):
        //    1/bw,
        //    (1/bo - rs/bg)/(1-rs*rv)
        //    (1/bg - rv/bo)/(1-rs*rv)
        // These coefficients must be applied for both the residual and
        // Jacobian.
        using FluidSystem = typename Model::FluidSystem;
        using LhsEval = double;

        using PrimaryVariables = typename Model::PrimaryVariables;
        using VectorBlockType = typename Vector::block_type;
        using Evaluation =
            typename std::decay_t<decltype(model.localLinearizer(ThreadManager::threadId()).localResidual().residual(0))>::block_type;
        using Toolbox = MathToolbox<Evaluation>;

        const auto& solution = model.solution(/*timeIdx*/ 0);
        const auto weightOf = [&solution](const auto& intQuants, const auto index)
        {
            VectorBlockType bweights(0.0);
            const auto& fs = intQuants.fluidState();

            if (FluidSystem::phaseIsActive(FluidSystem::waterPhaseIdx)) {
                const unsigned activeCompIdx = FluidSystem::canonicalToActiveCompIdx(
                    FluidSystem::solventComponentIndex(FluidSystem::waterPhaseIdx));
                bweights[activeCompIdx]
                    = Toolbox::template decay<LhsEval>(1 / fs.invB(FluidSystem::waterPhaseIdx));
            }

            double denominator = 1.0;
            double rs = Toolbox::template decay<double>(fs.Rs());
            double rv = Toolbox::template decay<double>(fs.Rv());
            const auto& priVars = solution[index];
            if (priVars.primaryVarsMeaningGas() == PrimaryVariables::GasMeaning::Rv) {
                rs = 0.0;
            }
            if (priVars.primaryVarsMeaningGas() == PrimaryVariables::GasMeaning::Rs) {
                rv = 0.0;
            }
            // The dissolved gas and vaporised oil terms only exist when both
            // oil and gas are active.
            const bool oilAndGas = FluidSystem::phaseIsActive(FluidSystem::oilPhaseIdx)
                && FluidSystem::phaseIsActive(FluidSystem::gasPhaseIdx);
            if (oilAndGas) {
                denominator = Toolbox::template decay<LhsEval>(1 - rs * rv);
            }

            if (FluidSystem::phaseIsActive(FluidSystem::oilPhaseIdx)) {
                const unsigned activeCompIdx = FluidSystem::canonicalToActiveCompIdx(
                    FluidSystem::solventComponentIndex(FluidSystem::oilPhaseIdx));
                auto oilWeight = 1 / fs.invB(FluidSystem::oilPhaseIdx);
                if (oilAndGas) {
                    oilWeight -= rs / fs.invB(FluidSystem::gasPhaseIdx);
                }
                bweights[activeCompIdx] = Toolbox::template decay<LhsEval>(oilWeight / denominator);
            }
            if (FluidSystem::phaseIsActive(FluidSystem::gasPhaseIdx)) {
                const unsigned activeCompIdx = FluidSystem::canonicalToActiveCompIdx(
                    FluidSystem::solventComponentIndex(FluidSystem::gasPhaseIdx));
                auto gasWeight = 1 / fs.invB(FluidSystem::gasPhaseIdx);
                if (oilAndGas) {
                    gasWeight -= rv / fs.invB(FluidSystem::oilPhaseIdx);
                }
                bweights[activeCompIdx] = Toolbox::template decay<LhsEval>(gasWeight / denominator);
            }
            return bweights;
        };

        // The weight needs no element, so walk the degrees of freedom when their
        // intensive quantities can be read by index; that also covers those without one.
        if (model.intensiveQuantityCacheEnabled()) {
            const int numDof = static_cast<int>(model.numTotalDof());
            const auto& matrix = model.linearizer().jacobian().istlMatrix();
#ifdef _OPENMP
#pragma omp parallel for if(enable_thread_parallel)
#endif
            for (int dofIdx = 0; dofIdx < numDof; ++dofIdx) {
                // A volumeless DOF holds no fluid; its own row gives the weight.
                if (!(model.dofTotalVolume(dofIdx) > 0.0)) {
                    weights[dofIdx] = quasiImpesWeightForRow<VectorBlockType>
                        (matrix, dofIdx, pressureVarIndex, /*transpose=*/false);
                    continue;
                }
                weights[dofIdx] = weightOf(model.intensiveQuantities(dofIdx, /*timeIdx=*/0), dofIdx);
            }
            return;
        }

        // Use OpenMP to parallelize over element chunks (runtime controlled via if clause)
        OPM_BEGIN_PARALLEL_TRY_CATCH();
#ifdef _OPENMP
#pragma omp parallel for if(enable_thread_parallel)
#endif
        for (std::size_t ci = 0; ci < element_chunks.size(); ++ci) {
            const auto& chunk = element_chunks[ci];

            // Each thread gets a unique copy of elemCtx
            ElementContext localElemCtx(elemCtx.simulator());

            for (const auto& elem : chunk) {
                localElemCtx.updatePrimaryStencil(elem);
                localElemCtx.updatePrimaryIntensiveQuantities(/*timeIdx=*/0);

                const auto index = localElemCtx.globalSpaceIndex(/*spaceIdx=*/0, /*timeIdx=*/0);
                weights[index] = weightOf(localElemCtx.intensiveQuantities(/*spaceIdx=*/0, /*timeIdx=*/0), index);
            }
        }
        OPM_END_PARALLEL_TRY_CATCH("getTrueImpesAnalyticWeights() failed: ", elemCtx.simulator().vanguard().grid().comm());

        getAuxiliaryDofWeights(model.linearizer().jacobian().istlMatrix(),
                               static_cast<int>(model.numGridDof()),
                               pressureVarIndex, /*transpose=*/false, weights);
    }
} // namespace Amg

} // namespace Opm

#endif // OPM_GET_QUASI_IMPES_WEIGHTS_HEADER_INCLUDED
