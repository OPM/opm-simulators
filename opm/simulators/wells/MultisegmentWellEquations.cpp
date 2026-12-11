/*
  Copyright 2017 SINTEF Digital, Mathematics and Cybernetics.
  Copyright 2017 Statoil ASA.
  Copyright 2016 - 2017 IRIS AS.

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

#include <config.h>
#include <opm/simulators/wells/MultisegmentWellEquations.hpp>

#include <dune/istl/umfpack.hh>

#include <opm/common/ErrorMacros.hpp>
#include <opm/common/TimingMacros.hpp>

#include <opm/input/eclipse/Schedule/MSW/WellSegments.hpp>

#include <opm/material/fluidsystems/BlackOilDefaultFluidSystemIndices.hpp>

#if COMPILE_GPU_BRIDGE
#include <opm/simulators/linalg/gpubridge/WellContributions.hpp>
#endif

#include <opm/simulators/linalg/istlsparsematrixadapter.hh>
#include <opm/simulators/linalg/matrixblock.hh>
#include <opm/simulators/linalg/SmallDenseMatrixUtils.hpp>
#include <opm/simulators/linalg/ISTLDirectSolverHelper.hpp>

#include <opm/simulators/wells/WellHelpers.hpp>
#include <opm/simulators/wells/MultisegmentWellGeneric.hpp>
#include <opm/simulators/wells/WellInterfaceGeneric.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace Opm {

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::
MultisegmentWellEquations(const MultisegmentWellGeneric<Scalar, IndexTraits>& well, const ParallelWellInfo<Scalar>& parallel_well_info)
    : well_(well)
    , parallel_well_info_(parallel_well_info)
    , parallelB_(duneB_, parallel_well_info)
{
}

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
void MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::
init(const int numPerfs,
     const std::vector<int>& cells,
     const std::vector<std::vector<int>>& segment_inlets,
     const std::vector<std::vector<int>>& perforations,
     const ParallelWellInfo<Scalar>& parallel_well_info)
{
    duneB_.setBuildMode(OffDiagMatWell::row_wise);
    duneC_.setBuildMode(OffDiagMatWell::row_wise);
    duneD_.setBuildMode(DiagMatWell::row_wise);

    // set the size and patterns for all the matrices and vectors
    // [A C^T    [x    =  [ res
    //  B D] x_well]      res_well]

    // calculating the NNZ for duneD_
    // NNZ = number_of_segments + 2 * (number_of_inlets / number_of_outlets)
    {
        const int nnz_d = std::accumulate(segment_inlets.begin(), segment_inlets.end(),
                                          well_.numberOfSegments(),
                                          [](const auto acc, const auto& inlets)
                                          { return acc + 2 * inlets.size(); });
        duneD_.setSize(well_.numberOfSegments(), well_.numberOfSegments(), nnz_d);
    }
    duneB_.setSize(well_.numberOfSegments(), numPerfs, numPerfs);
    duneC_.setSize(well_.numberOfSegments(), numPerfs, numPerfs);

    // we need to add the off diagonal ones
    auto endD = duneD_.createend();
    for (auto row = duneD_.createbegin(); row != endD; ++row) {
        // the number of the row corrspnds to the segment now
        const int seg = row.index();
        // adding the item related to outlet relation
        const Segment& segment = well_.segmentSet()[seg];
        const int outlet_segment_number = segment.outletSegment();
        if (outlet_segment_number > 0) { // if there is a outlet_segment
            const int outlet_segment_index = well_.segmentNumberToIndex(outlet_segment_number);
            row.insert(outlet_segment_index);
        }

        // Add nonzeros for diagonal
        row.insert(seg);

        // insert the item related to its inlets
        for (const int& inlet : segment_inlets[seg]) {
            row.insert(inlet);
        }
    }

    // make the C matrix
    auto endC = duneC_.createend();
    for (auto row = duneC_.createbegin(); row != endC; ++row) {
        // the number of the row corresponds to the segment number now.
        for (const int& perf : perforations[row.index()]) {
            const int local_perf_index = parallel_well_info.activePerfToLocalPerf(perf);
            if (local_perf_index < 0) // then the perforation is not on this process
                continue;
            row.insert(local_perf_index);
        }
    }

    // make the B^T matrix
    auto endB = duneB_.createend();
    for (auto row = duneB_.createbegin(); row != endB; ++row) {
        // the number of the row corresponds to the segment number now.
        for (const int& perf : perforations[row.index()]) {
            const int local_perf_index = parallel_well_info.activePerfToLocalPerf(perf);
            if (local_perf_index < 0) // then the perforation is not on this process
                continue;
            row.insert(local_perf_index);
        }
    }

    resWell_.resize(well_.numberOfSegments());

    // The perforations of a segment are the same on all processes sharing the well
    // (only their local indices differ), hence so is this list.
    perforated_segments_.clear();
    for (std::size_t seg = 0; seg < perforations.size(); ++seg) {
        if (!perforations[seg].empty()) {
            perforated_segments_.push_back(seg);
        }
    }

    // Store the global index of well perforated cells
    cells_ = cells;
}

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
void MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::clear()
{
    duneB_ = 0.0;
    duneC_ = 0.0;
    duneD_ = 0.0;
    resWell_ = 0.0;
    if constexpr (std::is_same_v<Scalar,double>) {
        duneDSolver_.reset();
    }
}

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
void MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::
apply(const BVector& x, BVector& Ax) const
{
    applyStart(x);
    applyFinish(Ax);
}

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
void MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::
applyStart(const BVector& x) const
{
    Bx_.resize(duneB_.N());
    // x.size() == 0 indicates that there are no active perforations on this process.
    // Then all contributions come from the communication below.
    if (x.size() > 0) {
        duneB_.mv(x, Bx_);
    } else {
        Bx_ = 0.0;
    }

    const auto& comm = parallel_well_info_.communication();
    if (comm.size() > 1 && Bx_.size() > 0) {
        // Sum the contributions from all processes of the well, completed in applyFinish()
        Bx_sum_.start(&Bx_[0][0], Bx_.size() * numWellEq, comm);
    }
}

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
void MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::
applyFinish(BVector& Ax) const
{
    Bx_sum_.wait();

    // It is ok to do this on each process instead of only on one,
    // because the other processes would remain idle while waiting for
    // the single process to complete the computation.
    // invDBx = duneD^-1 * Bx_
    if constexpr (std::is_same_v<Scalar,double>) {
        const BVectorWell invDBx = mswellhelpers::applyUMFPack(*duneDSolver_, Bx_);
        // Ax.size() == 0 indicates that there are no active perforations on this process.
        // Then, Ax does not need to be updated by the following calculation.
        if (Ax.size() > 0) {
            // Ax = Ax - duneC_^T * invDBx
            duneC_.mmtv(invDBx,Ax);
        }
    }
}

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
void MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::
apply(BVector& r) const
{
    if constexpr (std::is_same_v<Scalar,double>) {
        // r.size() == 0 indicates that there are no active perforations on this process.
        // Then, r does not need to be updated by the following calculation.
        if (r.size() > 0) {
            // It is ok to do this on each process instead of only on one,
            // because the other processes would remain idle while waiting for
            // the single process to complete the computation.
            // invDrw_ = duneD^-1 * resWell_
            const BVectorWell invDrw = mswellhelpers::applyUMFPack(*duneDSolver_, resWell_);
            // r = r - duneC_^T * invDrw
            duneC_.mmtv(invDrw, r);
        }
    }
}

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
void MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::createSolver()
{
#if HAVE_SUITESPARSE_UMFPACK
    if constexpr (std::is_same_v<Scalar,float>) {
        OPM_THROW(std::runtime_error, "MultisegmentWell support requires UMFPACK, "
                                      "and UMFPACK does not support float");
    } else {
        if (duneDSolver_) {
            return;
        }
        duneDSolver_ = std::make_shared<Opm::UMFPack<DiagMatWell,BVectorWell,BVectorWell>>(duneD_, 0);
    }
#else
    OPM_THROW(std::runtime_error, "MultisegmentWell support requires UMFPACK. "
              "Reconfigure opm-simulators with SuiteSparse/UMFPACK support and recompile.");
#endif
}

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
typename MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::BVectorWell
MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::solve() const
{
    if constexpr (std::is_same_v<Scalar,double>) {
        // It is ok to do this on each process instead of only on one,
        // because the other processes would remain idle while waiting for
        // the single process to complete the computation.
        return mswellhelpers::applyUMFPack(*duneDSolver_, resWell_);
    }
    else {
       return {};
    }
}

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
typename MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::BVectorWell
MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::solve(const BVectorWell& rhs) const
{
    if constexpr (std::is_same_v<Scalar,double>) {
        // It is ok to do this on each process instead of only on one,
        // because the other processes would remain idle while waiting for
        // the single process to complete the computation.
        return mswellhelpers::applyUMFPack(*duneDSolver_, rhs);
    }
    else {
        return {};
    }
}

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
void MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::
recoverSolutionWell(const BVector& x, BVectorWell& xw) const
{
    if constexpr (std::is_same_v<Scalar,double>) {
        BVectorWell resWell = resWell_;
        // resWell = resWell - B * x
        parallelB_.mmv(x, resWell);

        // xw = D^-1 * resWell
        // It is ok to do this on each process instead of only on one,
        // because the other processes would remain idle while waiting for
        // the single process to complete the computation.
        xw = mswellhelpers::applyUMFPack(*duneDSolver_, resWell);
    }
}

#if COMPILE_GPU_BRIDGE
template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
void MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::
extract(WellContributions<Scalar>& wellContribs) const
{
    unsigned int Mb = duneB_.N();       // number of blockrows in duneB_, duneC_ and duneD_
    unsigned int BnumBlocks = duneB_.nonzeroes();
    unsigned int DnumBlocks = duneD_.nonzeroes();

    // duneC
    std::vector<double> Cvals;
    Cvals.reserve(BnumBlocks * numEq * numWellEq);
    for (auto rowC = duneC_.begin(); rowC != duneC_.end(); ++rowC) {
        for (auto colC = rowC->begin(), endC = rowC->end(); colC != endC; ++colC) {
            for (int i = 0; i < numWellEq; ++i) {
                for (int j = 0; j < numEq; ++j) {
                    Cvals.emplace_back((*colC)[i][j]);
                }
            }
        }
    }

    // duneD
    if constexpr (std::is_same_v<Scalar,float>) {
        OPM_THROW(std::runtime_error, "Cannot use UMFPack with floats");
    } else {
        Opm::UMFPack<DiagMatWell,BVectorWell,BVectorWell> umfpackMatrix(duneD_, 0);
        double* Dvals = umfpackMatrix.getInternalMatrix().getValues();
        auto* Dcols = umfpackMatrix.getInternalMatrix().getColStart();
        auto* Drows = umfpackMatrix.getInternalMatrix().getRowIndex();

        // duneB
        std::vector<unsigned int> Bcols;
        std::vector<unsigned int> Brows;
        std::vector<double> Bvals;
        Bcols.reserve(BnumBlocks);
        Brows.reserve(Mb+1);
        Bvals.reserve(BnumBlocks * numEq * numWellEq);
        Brows.emplace_back(0);
        unsigned int sumBlocks = 0;
        for (auto rowB = duneB_.begin(); rowB != duneB_.end(); ++rowB) {
            int sizeRow = 0;
            for (auto colB = rowB->begin(), endB = rowB->end(); colB != endB; ++colB) {
                Bcols.emplace_back(cells_[colB.index()]);
                for (int i = 0; i < numWellEq; ++i) {
                    for (int j = 0; j < numEq; ++j) {
                        Bvals.emplace_back((*colB)[i][j]);
                    }
                }
                sizeRow++;
            }
            sumBlocks += sizeRow;
            Brows.emplace_back(sumBlocks);
        }

        wellContribs.addMultisegmentWellContribution(numEq,
                                                     numWellEq,
                                                     Mb,
                                                     Bvals,
                                                     Bcols,
                                                     Brows,
                                                     DnumBlocks,
                                                     Dvals,
                                                     Dcols,
                                                     Drows,
                                                     Cvals);
    }
}
#endif

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
template<class SparseMatrixAdapter>
void MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::
extract(SparseMatrixAdapter& jacobian) const
{
    if constexpr (std::is_same_v<Scalar,double>) {
        const auto invDuneD = mswellhelpers::invertWithUMFPack<BVectorWell>(duneD_.M(),
                                                                            numWellEq,
                                                                            *duneDSolver_);

        // We need to change matrix A as follows
        // A -= C^T D^-1 B
        // D is a (nseg x nseg) block matrix with (4 x 4) blocks.
        // B and C are (nseg x ncells) block matrices with (4 x 4 blocks).
        // They have nonzeros at (i, j) only if this well has a
        // perforation at cell j connected to segment i.  The code
        // assumes that no cell is connected to more than one segment,
        // i.e. the columns of B/C have no more than one nonzero.
        for (std::size_t rowC = 0; rowC < duneC_.N(); ++rowC) {
            for (auto colC = duneC_[rowC].begin(),
                      endC = duneC_[rowC].end(); colC != endC; ++colC) {
                // map the well perforated cell index to global cell index
                const auto row_index = cells_[colC.index()];
                for (std::size_t rowB = 0; rowB < duneB_.N(); ++rowB) {
                    for (auto colB = duneB_[rowB].begin(),
                              endB = duneB_[rowB].end(); colB != endB; ++colB) {
                        const auto col_index = cells_[colB.index()];
                        OffDiagMatrixBlockWellType tmp1;
                        detail::multMatrixImpl(invDuneD[rowC][rowB], (*colB), tmp1, std::true_type());
                        typename SparseMatrixAdapter::MatrixBlock tmp2;
                        detail::multMatrixTransposedImpl((*colC), tmp1, tmp2, std::false_type());
                        jacobian.addToBlock(row_index, col_index, tmp2);
                    }
                }
            }
        }
    }
}

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
template<class PressureMatrix>
void MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::
extractCPRPressureMatrix(PressureMatrix& jacobian,
                         const BVector& weights,
                         const int pressureVarIndex,
                         const bool /*use_well_weights*/,
                         const bool contract_d_diagonal,
                         const WellInterfaceGeneric<Scalar, IndexTraits>& well,
                         const int seg_pressure_var_ind,
                         const WellState<Scalar, IndexTraits>& well_state) const
{
    using BlockType = PressureMatrix::block_type;
    static_assert(BlockType::rows == 1);
    static_assert(BlockType::cols == 1);
    // Add the pressure contribution to the cpr system for the well

    // Add for coupling from well to reservoir
    const int number_cells = weights.size();
    const int welldof_ind = number_cells + well.indexOfWell();
    if (!well.isPressureControlled(well_state)) {
        for (std::size_t rowC = 0; rowC < duneC_.N(); ++rowC) {
            for (auto colC = duneC_[rowC].begin(),
                      endC = duneC_[rowC].end(); colC != endC; ++colC) {
                // map the well perforated cell index to global cell index
                const auto row_index = cells_[colC.index()];
                const auto& bw = weights[row_index];
                Scalar matel = 0.0;

                for (std::size_t i = 0; i< bw.size(); ++i) {
                    matel += bw[i]*(*colC)[seg_pressure_var_ind][i];
                }
                jacobian[row_index][welldof_ind][0][0] += matel;
            }
        }
    }

    // make cpr weights for well by pure avarage of reservoir weights of the perforations
    if (!well.isPressureControlled(well_state)) {
        auto well_weight = weights[0];
        well_weight = 0.0;
        // Sums of the pressure column of the B blocks, per equation
        auto b_sum = weights[0];
        b_sum = 0.0;
        int num_perfs = 0;
        // Whether the local perforations couple to the well at all: with all of them closed
        // (zero well index), their B and C entries are kept but all zero.
        bool local_coupling = false;
        for (std::size_t rowB = 0; rowB < duneB_.N(); ++rowB) {
            for (auto colB = duneB_[rowB].begin(),
                      endB = duneB_[rowB].end(); colB != endB; ++colB) {
                // map the well perforated cell index to global cell index
                const auto col_index = cells_[colB.index()];
                const auto& bw = weights[col_index];
                well_weight += bw;
                num_perfs += 1;
                for (std::size_t i = 0; i < std::min<std::size_t>(b_sum.size(), numWellEq); ++i) {
                    b_sum[i] += (*colB)[i][pressureVarIndex];
                    local_coupling = local_coupling || (*colB)[i][pressureVarIndex] != Scalar{0};
                }
            }
        }

        // For a distributed well, each process has a separate coarse well unknown, coupled
        // only to its local perforations. Make these fragments consistent: use weights
        // averaged over all perforations of the well, and scale a contracted diagonal
        // (computed from the full D) by the fragment's share of the pressure coupling,
        // i.e. its productivity fraction. One reduction per well and preconditioner setup.
        Scalar local_fraction = 1.0;
        const auto& comm = parallel_well_info_.communication();
        if (comm.size() > 1) {
            const std::size_t n = well_weight.size();
            std::vector<Scalar> buffer(2 * n + 1);
            for (std::size_t i = 0; i < n; ++i) {
                buffer[i] = well_weight[i];
                buffer[n + 1 + i] = b_sum[i];
            }
            buffer[n] = num_perfs;
            comm.sum(buffer.data(), buffer.size());
            Scalar s_local = 0.0;
            Scalar s_global = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
                well_weight[i] = buffer[i] / buffer[n];
                s_local += well_weight[i] * b_sum[i];
                s_global += well_weight[i] * buffer[n + 1 + i];
            }
            local_fraction = (std::abs(s_global) > std::numeric_limits<Scalar>::min())
                ? s_local / s_global
                : Scalar{1.0} / comm.size();
        } else {
            assert(num_perfs > 0);
            well_weight /= num_perfs;
        }

        // Add for coupling from reservoir to well and caclulate diag elelement corresping to incompressible standard well
        Scalar diag_ell = 0.0;
        for (std::size_t rowB = 0; rowB < duneB_.N(); ++rowB) {
            const auto& bw = well_weight;
            for (auto colB = duneB_[rowB].begin(),
                      endB = duneB_[rowB].end(); colB != endB; ++colB) {
                // map the well perforated cell index to global cell index
                const auto col_index = cells_[colB.index()];
                Scalar matel = 0.0;
                for (std::size_t i = 0; i< bw.size(); ++i) {
                    matel += bw[i] *(*colB)[i][pressureVarIndex];
                }
                jacobian[welldof_ind][col_index][0][0] += matel;
                diag_ell -= matel;
            }
        }

        // Standard wells have always contracted D for the coarse diagonal;
        // only this path was left on the row sum.
        if (contract_d_diagonal) {
            diag_ell = local_fraction *
                mswellhelpers::contractCprWellDiagonal(duneD_,
                                                       well_weight,
                                                       seg_pressure_var_ind);
        }
        if (num_perfs == 0 || (comm.size() > 1 && !local_coupling)) {
            // No perforations of the (distributed) well on this process, or none that couple
            // to the well (all closed): a decoupled unknown, in a row without other entries.
            diag_ell = 1.0;
        }

#define EXTRA_DEBUG_MSW 0
#if EXTRA_DEBUG_MSW
        if (diag_ell <= 0.0) {
            std::stringstream msg;
            msg << "Diagonal element for cprw on "
                      << this->name()
                      << " is " << diag_ell;
            OpmLog::warning(msg.str());
        }
#endif
#undef EXTRA_DEBUG_MSW
        jacobian[welldof_ind][welldof_ind][0][0] = diag_ell;
    } else {
        jacobian[welldof_ind][welldof_ind][0][0] = Scalar{1.0}; // maybe we could have used diag_ell if calculated
    }
}

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
void MultisegmentWellEquations<Scalar, IndexTraits, numWellEq, numEq>::
sumDistributed(Parallel::Communication comm, std::span<Scalar> extra)
{
    // Accumulate resWell_ and duneD_ in parallel to get effects of all perforations (might be
    // distributed). When this is called, only the perforation terms have been assembled, and
    // they only touch the diagonal block of D and the residual of the perforated segments.
    // Pack these into one buffer to use a single collective instead of one per segment.
    if (comm.size() == 1) {
        return;
    }
    constexpr std::size_t seg_size = numWellEq * numWellEq + numWellEq;
    sum_buffer_.resize(perforated_segments_.size() * seg_size + extra.size());
    auto pos = sum_buffer_.begin();
    for (const int seg : perforated_segments_) {
        const auto& d = duneD_[seg][seg];
        for (int i = 0; i < numWellEq; ++i) {
            pos = std::copy(d[i].begin(), d[i].end(), pos);
        }
        pos = std::copy(resWell_[seg].begin(), resWell_[seg].end(), pos);
    }
    std::copy(extra.begin(), extra.end(), pos);

    comm.sum(sum_buffer_.data(), sum_buffer_.size());

    std::size_t k = 0;
    for (const int seg : perforated_segments_) {
        auto& d = duneD_[seg][seg];
        for (int i = 0; i < numWellEq; ++i) {
            for (int j = 0; j < numWellEq; ++j) {
                d[i][j] = sum_buffer_[k++];
            }
        }
        for (int i = 0; i < numWellEq; ++i) {
            resWell_[seg][i] = sum_buffer_[k++];
        }
    }
    for (auto& e : extra) {
        e = sum_buffer_[k++];
    }
}

#define INSTANTIATE(T, numWellEq, numEq)                                                       \
    template class MultisegmentWellEquations<T,BlackOilDefaultFluidSystemIndices,numWellEq,numEq>;                               \
    template void MultisegmentWellEquations<T,BlackOilDefaultFluidSystemIndices,numWellEq,numEq>::                               \
        extract(Linear::IstlSparseMatrixAdapter<MatrixBlock<T,numEq,numEq>>&) const;           \
    template void MultisegmentWellEquations<T, BlackOilDefaultFluidSystemIndices, numWellEq,numEq>::                               \
        extractCPRPressureMatrix(Opm::BCRSMatrix<MatrixBlock<T,1,1>>&,                        \
                                 const MultisegmentWellEquations<T,BlackOilDefaultFluidSystemIndices,numWellEq,numEq>::BVector&, \
                                 const int,                                                    \
                                 const bool,                                                   \
                                 const bool,                                                   \
                                 const WellInterfaceGeneric<T,BlackOilDefaultFluidSystemIndices>&,                               \
                                 const int,                                                    \
                                 const WellState<T,BlackOilDefaultFluidSystemIndices>&) const;

#define INSTANTIATE_TYPE(T) \
    INSTANTIATE(T,2,1)      \
    INSTANTIATE(T,2,2)      \
    INSTANTIATE(T,2,6)      \
    INSTANTIATE(T,3,2)      \
    INSTANTIATE(T,3,3)      \
    INSTANTIATE(T,3,4)      \
    INSTANTIATE(T,4,3)      \
    INSTANTIATE(T,4,4)      \
    INSTANTIATE(T,4,5)      \
    INSTANTIATE(T,5,4)      \
    INSTANTIATE(T,5,5)

INSTANTIATE_TYPE(double)

#if FLOW_INSTANTIATE_FLOAT
INSTANTIATE_TYPE(float)
#endif

}
