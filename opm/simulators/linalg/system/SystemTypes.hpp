/*
  Copyright Equinor ASA 2026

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
#ifndef OPM_SYSTEMTYPES_HEADER_INCLUDED
#define OPM_SYSTEMTYPES_HEADER_INCLUDED

#include <opm/simulators/linalg/matrixblock.hh>
#include <opm/simulators/linalg/BCRSMatrix.hpp>
#include <opm/simulators/linalg/BlockVector.hpp>

#include <opm/material/common/ConditionalStorage.hpp>

#include <dune/istl/bcrsmatrix.hh>
#include <dune/istl/bvector.hh>
#include <dune/istl/multitypeblockmatrix.hh>
#include <dune/istl/multitypeblockvector.hh>

#include <algorithm>
#include <cstddef>
#include <iterator>
#include <optional>
#include <vector>

namespace Opm
{

// NOTE: These dimensions are hardcoded for standard 3-phase blackoil models
// (3 reservoir equations, 4 well equations). Models with a different number
// of conservation equations (e.g. EnablePolymerMW which adds an extra
// equation) are NOT supported by ISTLSolverSystem. A static_assert in
// ISTLSolverSystem guards against accidental misuse.
//
// To generalise, the types below (and the entire SystemPreconditioner /
// SystemPreconditionerFactory / WellMatrixMerger stack) would need to be
// templated on the dimension pair and the corresponding explicit
// instantiations updated.
inline constexpr int numResDofs = 3;
inline constexpr int numWellDofs = 4;

template<typename Scalar>
using RRMatrix = Opm::BCRSMatrix<Opm::MatrixBlock<Scalar, numResDofs, numResDofs>>;
template<typename Scalar>
using RWMatrix = Opm::BCRSMatrix<Dune::FieldMatrix<Scalar, numResDofs, numWellDofs>>;
template<typename Scalar>
using WRMatrix = Opm::BCRSMatrix<Dune::FieldMatrix<Scalar, numWellDofs, numResDofs>>;
template<typename Scalar>
using WWMatrix = Opm::BCRSMatrix<Dune::FieldMatrix<Scalar, numWellDofs, numWellDofs>>;

template<typename Scalar>
using ResVector = Opm::BlockVector<Dune::FieldVector<Scalar, numResDofs>>;
template<typename Scalar>
using WellVector = Opm::BlockVector<Dune::FieldVector<Scalar, numWellDofs>>;
template<typename Scalar>
using SystemVector = Dune::MultiTypeBlockVector<ResVector<Scalar>, WellVector<Scalar>>;

// Reservoir operator/comm types used as template arguments.
template<typename Scalar>
using SeqResOperator = Dune::MatrixAdapter<RRMatrix<Scalar>, ResVector<Scalar>, ResVector<Scalar>>;

#if HAVE_MPI
using ParResComm = Dune::OwnerOverlapCopyCommunication<int, int>;
template<typename Scalar>
using ParResOperator = Dune::OverlappingSchwarzOperator<RRMatrix<Scalar>, ResVector<Scalar>, ResVector<Scalar>, ParResComm>;
#endif

// --------------------------------------------------------------------------
// WellDofLayout: which block rows of the merged well matrices belong to which
// well, plus the position of the pressure-like unknown inside a well block.
//
// The merged D matrix is block diagonal by well (WellMatrixMerger simply
// concatenates the per-well blocks), with one block row per standard well and
// one per segment of a multisegment well.  Everything the preconditioner needs
// in order to aggregate well DOFs back to wells is therefore a prefix sum over
// the per-well D dimensions, which the outer layer already has.
//
// This is deliberately plain data: it is filled by ISTLSolverSystem from the
// matrices it already extracted, so that nothing below that point has to know
// anything about the well model.
// --------------------------------------------------------------------------
struct WellDofLayout
{
    // Size numWells()+1, prefix sum of the per-well D_j.N().
    std::vector<std::size_t> wellBlockOffsets;

    // Index of the pressure-like unknown (bhp for a standard well, segment
    // pressure for a multisegment well) inside a well block.  numWellDofs-1 is
    // correct for the only configuration ISTLSolverSystem supports
    // (Indices::numEq == 3, no energy): StandardWellPrimaryVariables::Bhp is
    // numStaticWellEq - numWellControlEq == 3 and
    // MultisegmentWellPrimaryVariables::SPres is
    // has_wfrac + has_gfrac + 1 + enable_energy == 3.  Carried as data so that
    // generalising later is a change in the outer layer only.
    // The wells define equation indices only, not separate variable indices;
    // this relies on the two coinciding.
    int pressureVariableIndex = numWellDofs - 1;

    // Per well: is it currently on pressure (bhp/thp) control?  Filled in the
    // outer layer, which is the only place that can ask.  When
    // identityOnPressureControl is set, such a well gets a trivial coarse
    // equation instead of a contracted one -- what the classic CPRW does in
    // StandardWellEquations::extractCPRPressureMatrix, where a
    // pressure-controlled well is given a unit diagonal and its B and C
    // contributions are skipped.  Empty means "nothing is pressure
    // controlled", so the flag is safe to leave unset.
    std::vector<char> pressureControlled;
    bool identityOnPressureControl = false;

    bool isPressureControlled(const std::size_t j) const
    {
        return identityOnPressureControl
            && j < pressureControlled.size()
            && pressureControlled[j] != 0;
    }

    std::size_t numWells() const
    {
        return wellBlockOffsets.empty() ? 0 : wellBlockOffsets.size() - 1;
    }

    // First (top) block row of well j.  For a multisegment well this is the
    // top segment, whose pressure plays the role of the bhp.
    std::size_t firstBlock(const std::size_t j) const
    {
        return wellBlockOffsets[j];
    }

    std::size_t endBlock(const std::size_t j) const
    {
        return wellBlockOffsets[j + 1];
    }

    std::size_t totalWellBlocks() const
    {
        return wellBlockOffsets.empty() ? 0 : wellBlockOffsets.back();
    }

    // Merged well block row -> well index, nullopt outside the layout.
    std::optional<std::size_t> wellOfBlock(const std::size_t blockRow) const
    {
        const auto it
            = std::upper_bound(wellBlockOffsets.begin(), wellBlockOffsets.end(), blockRow);
        if (it == wellBlockOffsets.begin() || it == wellBlockOffsets.end()) {
            return std::nullopt;
        }
        return static_cast<std::size_t>(std::distance(wellBlockOffsets.begin(), it) - 1);
    }
};

// --------------------------------------------------------------------------
// SystemMatrix: a lightweight read-only view over a 2×2 block-matrix
// structure.  All four sub-blocks are stored as const pointers; the actual
// data lives elsewhere (the reservoir block in ISTLSolver::matrix_, the
// well/coupling blocks in ISTLSolverSystem's merged-matrix members).
//
// Provides the operator interface required by Dune::MatrixAdapter and
// Dune::OverlappingSchwarzOperator (mv, usmv, N, M, field_type) as well as
// sub-block access via the index syntax  S[_0][_0]  used by
// SystemPreconditioner.
//
// The block and vector types come from the Blocks traits struct.  The
// default, SystemBlockTypes, gives the CPU matrix; the GPU solver
// instantiates the same class with device matrices (see
// gpuistl/GpuSystemTypes.hpp).
// --------------------------------------------------------------------------
template <typename Scalar>
struct SystemBlockTypes {
    static constexpr bool isGpu = false;
    using RR = RRMatrix<Scalar>;
    using RW = RWMatrix<Scalar>;
    using WR = WRMatrix<Scalar>;
    using WW = WWMatrix<Scalar>;
    using Vector = SystemVector<Scalar>;
};

template<typename Scalar> struct SystemMatrixRow0;  // forward
template<typename Scalar> struct SystemMatrixRow1;

template <typename Scalar, class Blocks = SystemBlockTypes<Scalar>>
class SystemMatrix
{
public:
    using size_type  = std::size_t;
    using field_type = Scalar;
    using VectorType = typename Blocks::Vector;

    static constexpr size_type N() { return 2; }
    static constexpr size_type M() { return 2; }

    // Block pointers — set directly by the owning solver.
    const typename Blocks::RR* A = nullptr; // (0,0) reservoir
    const typename Blocks::RW* C = nullptr; // (0,1) reservoir–well coupling
    const typename Blocks::WR* B = nullptr; // (1,0) well–reservoir coupling
    const typename Blocks::WW* D = nullptr; // (1,1) well

    // Aggregation of the well block rows into wells.  Only needed by the CPRW
    // pressure stage; null when the well DOFs are not aggregated.
    const WellDofLayout* wellLayout = nullptr;

    // GPU matrices only: host copy of D, on which the well sub-solver runs.
    ConditionalStorage<Blocks::isGpu, const WWMatrix<Scalar>*> hostD;

    // Sub-block access: S[_0][_0], S[_0][_1], S[_1][_0], S[_1][_1]
    inline SystemMatrixRow0<Scalar> operator[](Dune::index_constant<0>) const;
    inline SystemMatrixRow1<Scalar> operator[](Dune::index_constant<1>) const;

    // Matrix-vector products required by Dune linear operators.  The well
    // blocks are skipped when there are no well unknowns, as in a run
    // without open wells: the products are no-ops then, and the GPU matrices
    // reject empty vectors.
    // y = S * x  =  (A*x0 + C*x1;  B*x0 + D*x1)
    // Achieved by: y0 = A*x0 (mv), then y0 += C*x1 (umv); similarly for y1.
    void mv(const VectorType& x, VectorType& y) const
    {
        using namespace Dune::Indices;
        A->mv(x[_0], y[_0]);
        if (x[_1].dim() > 0) {
            C->umv(x[_1], y[_0]);
            B->mv(x[_0], y[_1]);
            D->umv(x[_1], y[_1]);
        }
    }

    // y += S * x  =  (y0 += A*x0 + C*x1;  y1 += B*x0 + D*x1)
    void umv(const VectorType& x, VectorType& y) const
    {
        using namespace Dune::Indices;
        A->umv(x[_0], y[_0]);
        if (x[_1].dim() > 0) {
            C->umv(x[_1], y[_0]);
            B->umv(x[_0], y[_1]);
            D->umv(x[_1], y[_1]);
        }
    }

    // y += alpha * S * x  =  (y0 += alpha*(A*x0 + C*x1);  y1 += alpha*(B*x0 + D*x1))
    void usmv(field_type alpha, const VectorType& x, VectorType& y) const
    {
        using namespace Dune::Indices;
        A->usmv(alpha, x[_0], y[_0]);
        if (x[_1].dim() > 0) {
            C->usmv(alpha, x[_1], y[_0]);
            B->usmv(alpha, x[_0], y[_1]);
            D->usmv(alpha, x[_1], y[_1]);
        }
    }
};

// Row proxies for  S[row][col]  — simple aggregates, no back-pointers.
template<typename Scalar>
struct SystemMatrixRow0
{
    const RRMatrix<Scalar>& A;
    const RWMatrix<Scalar>& C;
    const RRMatrix<Scalar>& operator[](Dune::index_constant<0>) const { return A; }
    const RWMatrix<Scalar>& operator[](Dune::index_constant<1>) const { return C; }
};

template<typename Scalar>
struct SystemMatrixRow1
{
    const WRMatrix<Scalar>& B;
    const WWMatrix<Scalar>& D;
    const WRMatrix<Scalar>& operator[](Dune::index_constant<0>) const { return B; }
    const WWMatrix<Scalar>& operator[](Dune::index_constant<1>) const { return D; }
};

template <typename Scalar, class Blocks>
SystemMatrixRow0<Scalar>
SystemMatrix<Scalar, Blocks>::operator[](Dune::index_constant<0>) const
{ return {*A, *C}; }

template <typename Scalar, class Blocks>
SystemMatrixRow1<Scalar>
SystemMatrix<Scalar, Blocks>::operator[](Dune::index_constant<1>) const
{ return {*B, *D}; }

} // namespace Opm

#endif // OPM_SYSTEMTYPES_HEADER_INCLUDED
