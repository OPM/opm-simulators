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

#ifndef OPM_MULTISEGMENTWELL_EQUATIONS_HEADER_INCLUDED
#define OPM_MULTISEGMENTWELL_EQUATIONS_HEADER_INCLUDED

#include <opm/simulators/utils/ParallelCommunication.hpp>
#include <opm/simulators/wells/ParallelWellInfo.hpp>
#include <opm/simulators/wells/MSWellHelpers.hpp>
#include <opm/simulators/linalg/ISTLDirectSolverHelper.hpp>
#include <opm/simulators/linalg/BCRSMatrix.hpp>
#include <opm/simulators/linalg/BlockVector.hpp>
#include <opm/simulators/wells/WellHelpers.hpp>
#include <dune/common/fmatrix.hh>
#include <dune/common/fvector.hh>

#include <memory>
#include <span>
#include <type_traits>
#include <vector>

namespace Opm
{

template<class Scalar, typename IndexTraits, int numWellEq, int numEq> class MultisegmentWellEquationAccess;
template<class Scalar, typename IndexTraits> class MultisegmentWellGeneric;
#if COMPILE_GPU_BRIDGE
template<class Scalar> class WellContributions;
#endif
template<typename Scalar, typename IndexTraits> class WellInterfaceGeneric;
template<typename Scalar, typename IndexTraits> class WellState;

template<class Scalar, typename IndexTraits, int numWellEq, int numEq>
class MultisegmentWellEquations
{
public:
    // sparsity pattern for the matrices
    // [A C^T    [x       =  [ res
    //  B  D ]   x_well]      res_well]

    // the vector type for the res_well and x_well
    using VectorBlockWellType = Dune::FieldVector<Scalar,numWellEq>;
    using BVectorWell = Opm::BlockVector<VectorBlockWellType>;

    using VectorBlockType = Dune::FieldVector<Scalar,numEq>;
    using BVector = Opm::BlockVector<VectorBlockType>;

    // the matrix type for the diagonal matrix D
    using DiagMatrixBlockWellType = Dune::FieldMatrix<Scalar,numWellEq,numWellEq>;
    using DiagMatWell = Opm::BCRSMatrix<DiagMatrixBlockWellType>;

    // the matrix type for the non-diagonal matrix B and C^T
    using OffDiagMatrixBlockWellType = Dune::FieldMatrix<Scalar,numWellEq,numEq>;
    using OffDiagMatWell = Opm::BCRSMatrix<OffDiagMatrixBlockWellType>;

    MultisegmentWellEquations(const MultisegmentWellGeneric<Scalar, IndexTraits>& well, const ParallelWellInfo<Scalar>& parallel_well_info);

    //! \brief Setup sparsity pattern for the matrices.
    //! \param numPerfs Number of perforations
    //! \param cells Cell indices for perforations
    //! \param segment_inlets Cell indices for segment inlets
    //! \param segment_perforations Cell indices for segment perforations
    //! \param parallel_well_info The parallel well info for parallel wells
    void init(const int numPerfs,
              const std::vector<int>& cells,
              const std::vector<std::vector<int>>& segment_inlets,
              const std::vector<std::vector<int>>& segment_perforations,
              const ParallelWellInfo<Scalar>& parallel_well_info);

    //! \brief Set all coefficients to 0.
    void clear();

    //! \brief Apply linear operator to vector.
    void apply(const BVector& x, BVector& Ax) const;

    //! \brief Start applying the linear operator: computes the local B x and, for a
    //!        distributed well, starts its (non-blocking) reduction.
    //! \details Must be followed by applyFinish(), with no other operator application in between.
    void applyStart(const BVector& x) const;

    //! \brief Finish applying the linear operator: Ax = Ax - C^T D^-1 B x.
    void applyFinish(BVector& Ax) const;

    //! \brief Apply linear operator to vector.
    void apply(BVector& r) const;

    //! \brief Compute the LU-decomposition of D matrix.
    void createSolver();

    //! \brief Apply inverted D matrix to residual and return result.
    BVectorWell solve() const;

    //! \brief Apply inverted D matrix to rhs and return result.
    BVectorWell solve(const BVectorWell& rhs) const;

    //! \brief Recover well solution.
    //! \details xw = inv(D)*(rw - C*x)
    void recoverSolutionWell(const BVector& x, BVectorWell& xw) const;

#if COMPILE_GPU_BRIDGE
    //! \brief Add the matrices of this well to the WellContributions object.
    void extract(WellContributions<Scalar>& wellContribs) const;
#endif

    //! \brief Add the matrices of this well to the sparse matrix adapter.
    template<class SparseMatrixAdapter>
    void extract(SparseMatrixAdapter& jacobian) const;

    //! \brief Extract CPR pressure matrix.
    template<class PressureMatrix>
    void extractCPRPressureMatrix(PressureMatrix& jacobian,
                                  const BVector& weights,
                                  const int pressureVarIndex,
                                  const bool /*use_well_weights*/,
                                  const bool contract_d_diagonal,
                                  const WellInterfaceGeneric<Scalar, IndexTraits>& well,
                                  const int seg_pressure_var_ind,
                                  const WellState<Scalar, IndexTraits>& well_state) const;

    //! \brief Sum with off-process contribution.
    //! \details Only the perforation terms are summed, i.e. the diagonal blocks of D and the
    //!          residual of the segments that have perforations. All of them, and the optional
    //!          extra values, are reduced in a single collective operation.
    //! \param comm Communicator of the processes sharing the well.
    //! \param extra Additional values to sum over the processes (e.g. the energy rate).
    void sumDistributed(Parallel::Communication comm, std::span<Scalar> extra = {});

    //! \brief Returns a const reference to the residual.
    const BVectorWell& residual() const
    {
        return resWell_;
    }

    const OffDiagMatWell& getB() const { return duneB_; }
    const OffDiagMatWell& getC() const { return duneC_; }
    const DiagMatWell& getD() const { return duneD_; }
    const std::vector<int>& cells() const { return cells_; }

private:
    friend class MultisegmentWellEquationAccess<Scalar,IndexTraits,numWellEq,numEq>;
    // two off-diagonal matrices
    OffDiagMatWell duneB_;
    OffDiagMatWell duneC_;
    // "diagonal" matrix for the well. It has offdiagonal entries for inlets and outlets.
    DiagMatWell duneD_;

    /// \brief solver for diagonal matrix
    ///
    /// This is a shared_ptr as MultisegmentWell is copied in computeWellPotentials...
    struct EmptyType {};
    using UMFPackSolver = std::conditional_t<std::is_same_v<Scalar,double>,
                                             std::shared_ptr<Opm::UMFPack<DiagMatWell,BVectorWell,BVectorWell>>,
                                             EmptyType>; // TODO: c++20: add no_unique_address
    mutable UMFPackSolver duneDSolver_;

    // residuals of the well equations
    BVectorWell resWell_;

    const MultisegmentWellGeneric<Scalar, IndexTraits>& well_; //!< Reference to well

    // Store the global index of well perforated cells
    std::vector<int> cells_;

    // Segments with perforations (on any process), the only ones summed in sumDistributed
    std::vector<int> perforated_segments_;

    // Buffer for the packed reduction in sumDistributed
    std::vector<Scalar> sum_buffer_;

    // B x of the current operator application and its non-blocking reduction
    mutable BVectorWell Bx_;
    mutable wellhelpers::NonBlockingWellSum<Scalar> Bx_sum_;

    const ParallelWellInfo<Scalar>& parallel_well_info_;

    // Wrapper for the parallel application of B for distributed wells
    mswellhelpers::ParallellMSWellB<OffDiagMatWell> parallelB_;
};

}

#endif // OPM_MULTISEGMENTWELLWELL_EQUATIONS_HEADER_INCLUDED
