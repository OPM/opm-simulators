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
#ifndef OPM_SYSTEMPRECONDITIONER_HEADER_INCLUDED
#define OPM_SYSTEMPRECONDITIONER_HEADER_INCLUDED

#include <opm/simulators/linalg/FlexibleSolver.hpp>
#include <opm/simulators/linalg/PreconditionerWithUpdate.hpp>
#include <opm/simulators/linalg/PropertyTree.hpp>
#include <opm/simulators/linalg/system/CpuSystemBackend.hpp>
#include <opm/simulators/linalg/system/MultiComm.hpp>
#include <opm/simulators/linalg/system/SystemCprwPressureStage.hpp>
#include <opm/simulators/linalg/system/SystemTypes.hpp>

#include <opm/material/common/ConditionalStorage.hpp>

#include <dune/istl/operators.hh>
#include <dune/istl/paamg/pinfo.hh>

#include <functional>
#include <limits>
#include <memory>
#include <type_traits>

namespace Opm {

// Preconditioner for the coupled reservoir-well system.
//
// The Backend traits struct supplies the matrix, vector and sub-solver types,
// so that sequential, parallel and GPU runs share one implementation.  It
// defaults to CpuSystemBackend<Scalar, ResOp, ResComm>; the GPU solver uses
// gpuistl::GpuSystemBackend (see gpuistl::GpuSystemPreconditioner).
// The 3-stage algorithm:
//   1. Reservoir CPR solve
//   2. Well solve + reservoir smoothing
//   3. Final well solve
//
// For parallel runs, copyOwnerToAll synchronises overlap DOFs before
// each reservoir sub-solve.
//
// On the GPU backend the reservoir sub-solvers run on the device, while the
// well sub-solver stays on the CPU: the well system is small, so the cost of
// moving its right-hand side and solution across is negligible. The CPRW
// pressure stage (add_wells) is CPU only.
template <class Scalar,
          class ResOp,
          class ResComm = Dune::Amg::SequentialInformation,
          class Backend = CpuSystemBackend<Scalar, ResOp, ResComm>>
class SystemPreconditioner : public Dune::PreconditionerWithUpdate<typename Backend::SysVector,
                                                                   typename Backend::SysVector>
{
    static_assert(std::is_same_v<typename Backend::Scalar, Scalar>);
    static_assert(std::is_same_v<typename Backend::ResComm, ResComm>);

public:
    using SysMatrix = typename Backend::SysMatrix;
    using SysVector = typename Backend::SysVector;
    using ResWork = typename Backend::ResWork;
    using WellWork = typename Backend::WellWork;

    static constexpr bool isGpu = Backend::isGpu;
    static constexpr bool isParallel = Backend::isParallel;

    using ResFlexibleSolverType = typename Backend::ResSolver;
    using WellOperator = Dune::MatrixAdapter<WWMatrix<Scalar>, WellVector<Scalar>, WellVector<Scalar>>;
    using WellFlexibleSolverType = Dune::FlexibleSolver<WellOperator>;

    static constexpr auto _0 = Dune::Indices::_0;
    static constexpr auto _1 = Dune::Indices::_1;

    // Sequential constructor (enabled only for non-parallel specializations).
    SystemPreconditioner(const SysMatrix& S,
                         const std::function<SysVector()>& weightsCalculator,
                         int pressureIndex,
                         const Opm::PropertyTree& prm)
        requires(!isParallel);

    // Parallel constructor (enabled only for parallel specializations).
    SystemPreconditioner(const SysMatrix& S,
                         const std::function<SysVector()>& weightsCalculator,
                         int pressureIndex,
                         const Opm::PropertyTree& prm,
                         const ResComm& resComm)
        requires(isParallel);

    void pre(SysVector&, SysVector&) override
    {
    }

    void post(SysVector&) override
    {
    }

    Dune::SolverCategory::Category category() const override
    {
        if constexpr (isParallel)
            return Dune::SolverCategory::overlapping;
        else
            return Dune::SolverCategory::sequential;
    }

    void update() override;

    void updateForChangedWellStructure();

    bool hasPerfectUpdate() const override
    {
        return Backend::hasPerfectUpdate;
    }

//   System matrix block structure:
//
//       [ A  C ] [ x_res ]   [ resRes ]
//   S = [ B  D ] [ x_well ] = [ wRes  ]
//
//   A = reservoir-reservoir (top-left)
//   C = reservoir-well coupling (top-right)
//   B = well-reservoir coupling (bottom-left)
//   D = well-well (bottom-right)
    void apply(SysVector& v, const SysVector& d) override;

private:
    const SysMatrix& S_;
    const ResComm* resComm_ = nullptr;
    int pressureIndex_ = 0;
    static constexpr int dummyWellPressureIndex = std::numeric_limits<int>::min();
    Opm::PropertyTree wellprm_;

    // Only used on the CPU: the GPU reservoir sub-solvers build their own operator.
    std::unique_ptr<typename Backend::ResOperator> rop_;
    std::unique_ptr<WellOperator> wop_;
    std::unique_ptr<ResFlexibleSolverType> resSolver_;
    std::unique_ptr<ResFlexibleSolverType> resSmoother_;
    std::unique_ptr<WellFlexibleSolverType> wellSolver_;

    // Non-null when the pressure stage includes the well unknowns (CPRW).
    // Then resSolver_ is not built and stage 1 goes through cprwStage_.
    // CPU only.
    using CprwStage = SystemCprwPressureStage<Scalar, ResComm>;
    std::unique_ptr<CprwStage> cprwStage_;
    std::function<SysVector()> weightsCalculator_;
    SysVector weights_;

    WellWork wSol_;
    ResWork resSol_;
    ResWork dresSol_;
    WellWork dwSol_;
    ResWork tmp_resRes_;
    WellWork tmp_wRes_;
    ResWork resRes_;
    WellWork wRes_;

    // GPU backend only: host-side copies of the well right-hand side and
    // correction, used to run the CPU well sub-solver.
    ConditionalStorage<isGpu, WellVector<Scalar>> hostWRes_;
    ConditionalStorage<isGpu, WellVector<Scalar>> hostDwSol_;

    template <class MatA, class MatB, class MatC, class MatD>
    void applyPressureStage(const MatA& A, const MatB& B, const MatC& C, const MatD& D);

    void updatePressureStage();

    // Solve with the well sub-solver.  The solver may modify its right-hand
    // side, so it always works on a copy.
    void applyWellSolver(WellWork& sol, const WellWork& rhs);

    void syncResVector(ResWork& v);

    void initWellSolver();

    void initSubSolvers(const Opm::PropertyTree& prm,
                        const std::function<SysVector()>& weightsCalculator);

    void initWorkVectors();

    void resizeReservoirWorkVectors();

    void resizeWellWorkVectors();
};

} // namespace Opm

#endif // OPM_SYSTEMPRECONDITIONER_HEADER_INCLUDED
