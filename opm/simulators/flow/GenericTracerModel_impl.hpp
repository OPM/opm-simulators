// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 2 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.

  Consult the COPYING file in the top-level source directory of this
  module for the precise wording of the license and the list of
  copyright holders.
*/
/**
 * \file
 *
 * \copydoc Opm::TracerModel
 */
#ifndef OPM_GENERIC_TRACER_MODEL_IMPL_HPP
#define OPM_GENERIC_TRACER_MODEL_IMPL_HPP

#include <dune/istl/operators.hh>
#include <dune/istl/solvers.hh>
#include <dune/istl/schwarz.hh>
#include <dune/istl/preconditioners.hh>

#include <opm/common/OpmLog/OpmLog.hpp>
#include <opm/common/TimingMacros.hpp>

#include <opm/grid/CpGrid.hpp>

#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/EclipseState/Tables/TracerVdTable.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Schedule/Well/WellTracerProperties.hpp>

#include <opm/simulators/flow/GenericTracerModel.hpp>
#include <opm/simulators/linalg/ilufirstelement.hh>
#include <opm/simulators/linalg/PropertyTree.hpp>
#include <opm/simulators/linalg/FlexibleSolver.hpp>
#include <opm/simulators/utils/UpwindTransportSolver.hpp>
#include <opm/simulators/utils/VectorVectorDataHandle.hpp>

#include <fmt/format.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace Opm {

#if HAVE_MPI
template<class M, class V>
struct TracerSolverSelector
{
    using Comm = Dune::OwnerOverlapCopyCommunication<int, int>;
    using TracerOperator = Dune::OverlappingSchwarzOperator<M, V, V, Comm>;
    using type = Dune::FlexibleSolver<TracerOperator>;
};

template<class Vector, class Grid, class Matrix>
std::tuple<std::unique_ptr<Dune::OverlappingSchwarzOperator<Matrix,Vector,Vector,
                                                            Dune::OwnerOverlapCopyCommunication<int,int>>>,
           std::unique_ptr<typename TracerSolverSelector<Matrix,Vector>::type>>
createParallelFlexibleSolver(const Grid&, const Matrix&, const PropertyTree&)
{
    OPM_THROW(std::logic_error, "Grid not supported for parallel Tracers.");
    return {nullptr, nullptr};
}

template<class Vector, class Matrix>
std::tuple<std::unique_ptr<Dune::OverlappingSchwarzOperator<Matrix,Vector,Vector,
                                                            Dune::OwnerOverlapCopyCommunication<int,int>>>,
           std::unique_ptr<typename TracerSolverSelector<Matrix,Vector>::type>>
createParallelFlexibleSolver(const Dune::CpGrid& grid, const Matrix& M, const PropertyTree& prm)
{
        using TracerOperator = Dune::OverlappingSchwarzOperator<Matrix,Vector,Vector,
                                                                Dune::OwnerOverlapCopyCommunication<int,int>>;
        using TracerSolver = Dune::FlexibleSolver<TracerOperator>;
        const auto& cellComm = grid.cellCommunication();
        auto op = std::make_unique<TracerOperator>(M, cellComm);
        auto dummyWeights = [](){ return Vector();};
        return {std::move(op), std::make_unique<TracerSolver>(*op, cellComm, prm, dummyWeights, 0)};
}
#endif

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
GenericTracerModel(const GridView& gridView,
                   const EclipseState& eclState,
                   const CartesianIndexMapper& cartMapper,
                   const DofMapper& dofMapper,
                   const std::function<std::array<double,dimWorld>(int)> centroids)
    : gridView_(gridView)
    , eclState_(eclState)
    , cartMapper_(cartMapper)
    , dofMapper_(dofMapper)
    , centroids_(centroids)
{
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
Scalar GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
freeTracerConcentration(int tracerIdx, int globalDofIdx) const
{
    if (freeTracerConcentration_.empty()) {
        return 0.0;
    }

    return freeTracerConcentration_[tracerIdx][globalDofIdx][0];
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
Scalar GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
solTracerConcentration(int tracerIdx, int globalDofIdx) const
{
    if (solTracerConcentration_.empty()) {
        return 0.0;
    }

    return solTracerConcentration_[tracerIdx][globalDofIdx][0];
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
void GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
setFreeTracerConcentration(int tracerIdx, int globalDofIdx, Scalar value)
{
    this->freeTracerConcentration_[tracerIdx][globalDofIdx][0] = value;
    this->tracerConcentration_[tracerIdx][globalDofIdx][0] = value;
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
void GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
setSolTracerConcentration(int tracerIdx, int globalDofIdx, Scalar value)
{
    this->solTracerConcentration_[tracerIdx][globalDofIdx][0] = value;
    this->tracerConcentration_[tracerIdx][globalDofIdx][1] = value;
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
void GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
setEnableSolTracers(int tracerIdx, bool enableSolTracer)
{
    this->enableSolTracers_[tracerIdx] = enableSolTracer;
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
int GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
numTracers() const
{
    return this->eclState_.tracer().size();
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
std::string GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
fname(int tracerIdx) const
{
    return this->eclState_.tracer()[tracerIdx].fname();
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
std::string GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
sname(int tracerIdx) const
{
    return this->eclState_.tracer()[tracerIdx].sname();
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
std::string GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
wellfname(int tracerIdx) const
{
    return this->eclState_.tracer()[tracerIdx].wellfname();
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
std::string GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
wellsname(int tracerIdx) const
{
    return this->eclState_.tracer()[tracerIdx].wellsname();
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
Phase GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
phase(int tracerIdx) const
{
    return this->eclState_.tracer()[tracerIdx].phase;
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
const std::vector<bool>& GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
enableSolTracers() const
{
    return this->enableSolTracers_;
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
Scalar GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
currentConcentration_(const Well& eclWell, const std::string& trName, const SummaryState& summaryState) const
{
    return eclWell.getTracerProperties().getConcentration(WellTracerProperties::Well { eclWell.name() },
                                                          WellTracerProperties::Tracer { trName },
                                                          summaryState);
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
const std::string& GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
name(int tracerIdx) const
{
    return this->eclState_.tracer()[tracerIdx].name;
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
void GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
doInit(bool rst, std::size_t numGridDof,
       std::size_t gasPhaseIdx, std::size_t oilPhaseIdx, std::size_t waterPhaseIdx)
{
    const auto& tracers = eclState_.tracer();

    if (tracers.size() == 0) {
        return; // tracer treatment is supposed to be disabled
    }

    // retrieve the number of tracers from the deck
    const std::size_t numTracers = tracers.size();
    enableSolTracers_.resize(numTracers);
    tracerConcentration_.resize(numTracers);
    freeTracerConcentration_.resize(numTracers);
    solTracerConcentration_.resize(numTracers);

    // the phase where the tracer is
    tracerPhaseIdx_.resize(numTracers);
    for (std::size_t tracerIdx = 0; tracerIdx < numTracers; tracerIdx++) {
        const auto& tracer = tracers[tracerIdx];

        if (tracer.phase == Phase::WATER)
            tracerPhaseIdx_[tracerIdx] = waterPhaseIdx;
        else if (tracer.phase == Phase::OIL)
            tracerPhaseIdx_[tracerIdx] = oilPhaseIdx;
        else if (tracer.phase == Phase::GAS)
            tracerPhaseIdx_[tracerIdx] = gasPhaseIdx;

        tracerConcentration_[tracerIdx].resize(numGridDof);
        freeTracerConcentration_[tracerIdx].resize(numGridDof);
        solTracerConcentration_[tracerIdx].resize(numGridDof);

        if (rst)
            continue;


        // TBLKF keyword
        if (tracer.free_concentration.has_value()){
            const auto& free_concentration = tracer.free_concentration.value();
            int tblkDatasize = free_concentration.size();
            if (tblkDatasize < cartMapper_.cartesianSize()){
                throw std::runtime_error("Wrong size of TBLKF for" + tracer.name);
            }
            for (std::size_t globalDofIdx = 0; globalDofIdx < numGridDof; ++globalDofIdx) {
                int cartDofIdx = cartMapper_.cartesianIndex(globalDofIdx);
                tracerConcentration_[tracerIdx][globalDofIdx][0] = free_concentration[cartDofIdx];
                freeTracerConcentration_[tracerIdx][globalDofIdx] = free_concentration[cartDofIdx];
            }
        }
        // TVDPF keyword
        else if (tracer.free_tvdp.has_value()) {
            const auto& free_tvdp = tracer.free_tvdp.value();
            for (std::size_t globalDofIdx = 0; globalDofIdx < numGridDof; ++globalDofIdx) {
                tracerConcentration_[tracerIdx][globalDofIdx][0] =
                    free_tvdp.evaluate("TRACER_CONCENTRATION",
                                       centroids_(globalDofIdx)[2]);
                freeTracerConcentration_[tracerIdx][globalDofIdx] =
                    free_tvdp.evaluate("TRACER_CONCENTRATION",
                                       centroids_(globalDofIdx)[2]);
            }
        }
        else {
            OpmLog::warning(fmt::format("No TBLKF or TVDPF given for free tracer {}. "
                                        "Initial values set to zero. ", tracer.name));
            for (std::size_t globalDofIdx = 0; globalDofIdx < numGridDof; ++globalDofIdx) {
                tracerConcentration_[tracerIdx][globalDofIdx][0] = 0.0;
                freeTracerConcentration_[tracerIdx][globalDofIdx] = 0.0;
            }
        }

        // Solution tracer initialization only needed for gas/oil tracers with DISGAS/VAPOIL active
        if (tracer.phase != Phase::WATER &&
            ((tracer.phase == Phase::GAS && FluidSystem::enableDissolvedGas()) ||
             (tracer.phase == Phase::OIL && FluidSystem::enableVaporizedOil()))) {
            // TBLKS keyword
            if (tracer.solution_concentration.has_value()){
                enableSolTracers_[tracerIdx] = true;
                const auto& solution_concentration = tracer.solution_concentration.value();
                int tblkDatasize = solution_concentration.size();
                if (tblkDatasize < cartMapper_.cartesianSize()){
                    throw std::runtime_error("Wrong size of TBLKS for" + tracer.name);
                }
                for (std::size_t globalDofIdx = 0; globalDofIdx < numGridDof; ++globalDofIdx) {
                    int cartDofIdx = cartMapper_.cartesianIndex(globalDofIdx);
                    tracerConcentration_[tracerIdx][globalDofIdx][1] = solution_concentration[cartDofIdx];
                    solTracerConcentration_[tracerIdx][globalDofIdx] = solution_concentration[cartDofIdx];
                }
            }
            // TVDPS keyword
            else if (tracer.solution_tvdp.has_value()) {
                enableSolTracers_[tracerIdx] = true;
                const auto& solution_tvdp = tracer.solution_tvdp.value();
                for (std::size_t globalDofIdx = 0; globalDofIdx < numGridDof; ++globalDofIdx) {
                    tracerConcentration_[tracerIdx][globalDofIdx][1] =
                        solution_tvdp.evaluate("TRACER_CONCENTRATION",
                                            centroids_(globalDofIdx)[2]);
                    solTracerConcentration_[tracerIdx][globalDofIdx] =
                        solution_tvdp.evaluate("TRACER_CONCENTRATION",
                                            centroids_(globalDofIdx)[2]);
                }
            }
            else {
                // No solution tracers, default to zero
                enableSolTracers_[tracerIdx] = false;
                OpmLog::warning(fmt::format("No TBLKS or TVDPS given for solution tracer {}. "
                                            "Initial values set to zero. ", tracer.name));
                for (std::size_t globalDofIdx = 0; globalDofIdx < numGridDof; ++globalDofIdx) {
                        tracerConcentration_[tracerIdx][globalDofIdx][1] = 0.0;
                        solTracerConcentration_[tracerIdx][globalDofIdx] = 0.0;
                }
            }
        }
        else {
            // No solution tracers, default to zero
            enableSolTracers_[tracerIdx] = false;
            for (std::size_t globalDofIdx = 0; globalDofIdx < numGridDof; ++globalDofIdx) {
                tracerConcentration_[tracerIdx][globalDofIdx][1] = 0.0;
                solTracerConcentration_[tracerIdx][globalDofIdx] = 0.0;
            }
        }
    }

    // find the sparsity pattern and the face neighbors of the tracer matrices
    tracerConnectivity_ = buildCellConnectivity<Stencil>(gridView_, dofMapper_, numGridDof);
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
bool GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
linearSolve_(const TracerMatrix& M, TracerVector& x, TracerVector& b)
{
    x = 0.0;
    Scalar tolerance = 1e-2;
    int maxIter = 100;

    int verbosity = 0;
    PropertyTree prm;
    prm.put("maxiter", maxIter);
    prm.put("tol", tolerance);
    prm.put("verbosity", verbosity);
    prm.put("solver", std::string("bicgstab"));
    prm.put("preconditioner.type", std::string("paroverilu0"));

#if HAVE_MPI
    if(gridView_.grid().comm().size() > 1)
    {
        auto [tracerOperator, solver] =
            createParallelFlexibleSolver<TracerVector>(gridView_.grid(), M, prm);
        (void) tracerOperator;

        Dune::InverseOperatorResult result;
        solver->apply(x, b, result);

        // return the result of the solver
        return result.converged;
    }
    else
    {
#endif
        using TracerSolver = Dune::BiCGSTABSolver<TracerVector>;
        using TracerOperator = Dune::MatrixAdapter<TracerMatrix,TracerVector,TracerVector>;
        using TracerScalarProduct = Dune::SeqScalarProduct<TracerVector>;
        using TracerPreconditioner = Dune::SeqILU< TracerMatrix,TracerVector,TracerVector>;

        TracerOperator tracerOperator(M);
        TracerScalarProduct tracerScalarProduct;
        TracerPreconditioner tracerPreconditioner(M, 0, 1); // results in ILU0

        TracerSolver solver (tracerOperator, tracerScalarProduct,
                             tracerPreconditioner, tolerance, maxIter,
                             verbosity);

        Dune::InverseOperatorResult result;
        solver.apply(x, b, result);

        // return the result of the solver
        return result.converged;
#if HAVE_MPI
    }
#endif
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
bool GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
linearSolveBatchwise_(const TracerMatrix& M, std::vector<TracerVector>& x, std::vector<TracerVector>& b)
{
    OPM_TIMEBLOCK(tracerSolve);
    const Scalar tolerance = 1e-2;
    const int maxIter = 100;
    const int verbosity = 0;

#if HAVE_MPI
    if (gridView_.grid().comm().size() > 1)
    {
        PropertyTree prm;
        prm.put("maxiter", maxIter);
        prm.put("tol", tolerance);
        prm.put("verbosity", verbosity);
        prm.put("solver", std::string("bicgstab"));
        prm.put("preconditioner.type", std::string("paroverilu0"));
        auto [tracerOperator, solver] =
            createParallelFlexibleSolver<TracerVector>(gridView_.grid(), M, prm);
        (void) tracerOperator;
        bool converged = true;
        for (std::size_t nrhs = 0; nrhs < b.size(); ++nrhs) {
            x[nrhs] = 0.0;
            Dune::InverseOperatorResult result;
            solver->apply(x[nrhs], b[nrhs], result);
            converged = (converged && result.converged);
        }
        return converged;
    }
    else
#endif
    {
        using TracerSolver = Dune::BiCGSTABSolver<TracerVector>;
        using TracerOperator = Dune::MatrixAdapter<TracerMatrix,TracerVector,TracerVector>;
        using TracerScalarProduct = Dune::SeqScalarProduct<TracerVector>;
        using TracerPreconditioner = Dune::SeqILU<TracerMatrix,TracerVector,TracerVector>;

        if (std::ranges::all_of(b, [](const auto& v) { return v.infinity_norm() == 0.0; }))
        {
            return true;
        }

        TracerOperator tracerOperator(M);
        TracerScalarProduct tracerScalarProduct;
        TracerPreconditioner tracerPreconditioner(M, 0, 1); // results in ILU0

        TracerSolver solver (tracerOperator, tracerScalarProduct,
                             tracerPreconditioner, tolerance, maxIter,
                             verbosity);

        bool converged = true;
        for (std::size_t nrhs = 0; nrhs < b.size(); ++nrhs) {
            x[nrhs] = 0.0;
            Dune::InverseOperatorResult result;
            solver.apply(x[nrhs], b[nrhs], result);
            converged = (converged && result.converged);
        }

        // return the result of the solver
        return converged;
    }
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
bool GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
linearSolveReorder_(const TracerMatrix& M, std::vector<TracerVector>& x, std::vector<TracerVector>& b)
{
    OPM_TIMEBLOCK(tracerSolveReorder);
    for (auto& v : x) {
        v = 0.0;
    }

    // Solve reorder system with UpwindTransportSolver (in parallel or serial)
    if (gridView_.comm().size() > 1) {
        return linearSolveReorderParallel_(M, x, b);
    }
    return linearSolveReorderSerial_(M, x, b);
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
bool GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
linearSolveReorderSerial_(const TracerMatrix& M, std::vector<TracerVector>& x,
                          std::vector<TracerVector>& b)
{
    try {
        const UpwindTransportSolver<TracerMatrix> solver(M);
        const auto statistics = solver.solve(b, x);
        OpmLog::debug(fmt::format("Tracer reorder solver: {} components, {} loops, "
                                  "largest component {} cells, {} Gauss-Seidel sweeps",
                                  statistics.numComponents,
                                  statistics.numLoops,
                                  statistics.largestComponent,
                                  statistics.maxIterations));
        return true;
    }
    catch (const std::runtime_error& e) {
        OpmLog::warning(fmt::format("Tracer reorder solver failed: {}", e.what()));
        return false;
    }
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
bool GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
linearSolveReorderParallel_(const TracerMatrix& M, std::vector<TracerVector>& x,
                            std::vector<TracerVector>& b)
{
    // Each rank solves its own cells, with the inflow from other ranks from the previous pass.
    // Passes repeat until that inflow stops changing; later passes re-solve only affected cells.
    const auto& comm = gridView_.comm();
    constexpr int blockSize = TracerVector::block_type::dimension;
    const std::size_t numValues = blockSize * b.size();

    // The right-hand side of a pass: b with the overlap values of the previous pass. b itself is
    // kept unchanged, since the ISTL fallback uses it.
    std::vector<TracerVector> rhs = b;

    // Reduced over the ranks after each pass: whether any rank failed, then per value (right-hand
    // side and block component) the largest change of the feeding rows and the largest value
    std::vector<Scalar> reduced(1 + 2 * numValues);
    const auto change = [&](const std::size_t i) -> Scalar& { return reduced[1 + i]; };
    const auto scale = [&](const std::size_t i) -> Scalar& { return reduced[1 + numValues + i]; };

    // For the passes after the first: per cell the values that the cells depending on it were
    // last solved with, the overlap rows to re-solve from, and the changes that are not passed on
    std::vector<TracerVector> propagated;
    std::vector<int> changedRows;
    std::vector<Scalar> thresholds(numValues);
    const auto movedBeyondThreshold = [&](const int row) {
        for (std::size_t q = 0; q < b.size(); ++q) {
            for (int a = 0; a < blockSize; ++a) {
                const Scalar delta = std::abs(x[q][row][a] - propagated[q][row][a]);
                if (delta > thresholds[q * blockSize + a]) {
                    return true;
                }
            }
        }
        return false;
    };

    // The cells are ordered once, for all passes: the matrix does not change between them. A
    // failure is handled like a failed solve, so that all ranks still take part in every pass.
    std::optional<UpwindTransportSolver<TracerMatrix>> solver;
    try {
        solver.emplace(M);
    }
    catch (const std::runtime_error& e) {
        OpmLog::warning(fmt::format("Tracer reorder solver failed: {}", e.what()));
    }

    // The overlap rows that flow into owned cells ("feeding" rows): only these affect the owned
    // cells, so only they are checked for changes. Empty if the solver failed, as then all ranks
    // stop after the first pass.
    std::vector<int> feedingRows;
    if (solver) {
        feedingRows = solver->rowsWithDependents(overlapRows_);
    }

    // Outer block Jacobi loop between the ranks: one local solve and overlap exchange per pass
    UpwindTransportStatistics statistics;
    std::size_t numResolvedCells = 0;
    int passes = 1;
    for (int pass = 1; pass <= reorderMaxOuterIterations_; ++pass) {
        for (std::size_t q = 0; q < b.size(); ++q) {
            for (const int row : overlapRows_) {
                rhs[q][row] = x[q][row];
            }
        }

        // A failure on one rank must not leave the other ranks waiting, so all ranks agree on
        // the result before they return
        bool solved = solver.has_value();
        if (solved) {
            try {
                if (pass == 1) {
                    statistics = solver->solve(rhs, x);
                    propagated = x;
                } else {
                    // The values of x on entry are the initial guess of the Gauss-Seidel sweeps
                    // over large flow loops: the solution of the previous pass
                    changedRows.clear();
                    for (const int row : feedingRows) {
                        if (movedBeyondThreshold(row)) {
                            changedRows.push_back(row);
                        }
                    }
                    const auto passStatistics
                        = solver->solveChanged(rhs, x, propagated, changedRows, thresholds);
                    numResolvedCells += passStatistics.numSolvedCells;
                    statistics.maxIterations = std::max(statistics.maxIterations,
                                                        passStatistics.maxIterations);
                }
            }
            catch (const std::runtime_error& e) {
                OpmLog::warning(fmt::format("Tracer reorder solver failed: {}", e.what()));
                solved = false;
            }
        }

        // Sync solution on the overlap cells
        syncOverlap_(x);

        // Local failure flag, change of the feeding rows and solution scale, then max over ranks
        std::ranges::fill(reduced, Scalar{0});
        reduced[0] = solved ? 0 : 1;
        for (std::size_t q = 0; q < b.size(); ++q) {
            for (int a = 0; a < blockSize; ++a) {
                const std::size_t i = q * blockSize + a;
                for (const int row : feedingRows) {
                    change(i) = std::max(change(i), std::abs(x[q][row][a] - rhs[q][row][a]));
                }
                for (const auto& block : x[q]) {
                    scale(i) = std::max(scale(i), std::abs(block[a]));
                }
            }
        }
        comm.max(reduced.data(), static_cast<int>(reduced.size()));

        // Any rank failed: all ranks fall back to ISTL together
        if (reduced[0] != 0) {
            return false;
        }

        // Converged when the feeding rows changed by at most the tolerance relative to the scale
        bool converged = true;
        for (std::size_t i = 0; i < numValues; ++i) {
            converged = converged && change(i) <= reorderOuterTolerance_ * scale(i);
        }
        if (converged) {
            passes = pass;
            break;
        }
        // Smaller changes are not passed on in the next pass
        for (std::size_t i = 0; i < numValues; ++i) {
            thresholds[i] = reorderOuterTolerance_ * scale(i);
        }

        // Give up at the pass limit
        if (pass == reorderMaxOuterIterations_) {
            Scalar largestRelativeChange = 0;
            for (std::size_t i = 0; i < numValues; ++i) {
                if (scale(i) > 0) {
                    largestRelativeChange = std::max(largestRelativeChange, change(i) / scale(i));
                }
            }
            OpmLog::warning(fmt::format("Tracer reorder solver: the overlap cells did not converge "
                                        "in {} passes, the largest relative change in the last "
                                        "pass is {:.2e}",
                                        reorderMaxOuterIterations_, largestRelativeChange));
            return false;
        }
    }

    // Output statistics on the reorder solve
    OpmLog::debug(fmt::format("Tracer reorder solver: {} components, {} loops, "
                              "largest component {} cells, {} Gauss-Seidel sweeps, {} passes, "
                              "{:.2f}x the cells re-solved after the first pass",
                              statistics.numComponents,
                              statistics.numLoops,
                              statistics.largestComponent,
                              statistics.maxIterations,
                              passes,
                              M.N() > 0 ? static_cast<double>(numResolvedCells) / M.N() : 0.0));
    return true;
}

template<class Grid, class GridView, class DofMapper, class Stencil, class FluidSystem, class Scalar>
void GenericTracerModel<Grid,GridView,DofMapper,Stencil,FluidSystem,Scalar>::
syncOverlap_(std::vector<TracerVector>& x) const
{
    // The overlap cells get the solution of the rank that owns them
    if (gridView_.comm().size() > 1) {
        auto handle = VectorVectorDataHandle<GridView, std::vector<TracerVector>>(x, gridView_);
        gridView_.communicate(handle, Dune::InteriorBorder_All_Interface,
                              Dune::ForwardCommunication);
    }
}

} // namespace Opm

#endif // OPM_GENERIC_TRACER_MODEL_IMPL_HPP
