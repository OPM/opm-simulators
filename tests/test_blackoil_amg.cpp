/*
  Copyright 2017 Dr. Blatt - HPC-Simulation-Software & Services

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
#if HAVE_MPI
#define BOOST_TEST_MODULE BlackoilAmgTest
#define BOOST_TEST_NO_MAIN
#include <boost/test/unit_test.hpp>
#include <opm/simulators/linalg/PreconditionerFactory.hpp>
#include <opm/simulators/linalg/FlexibleSolver.hpp>
#include <opm/simulators/linalg/GraphColoring.hpp>
#include <opm/simulators/linalg/ParallelOverlappingILU0.hpp>
#include <opm/simulators/linalg/PropertyTree.hpp>
#include <opm/simulators/linalg/BCRSMatrix.hpp>
#include <opm/simulators/linalg/BlockVector.hpp>
#include <opm/simulators/linalg/amgcpr.hh>
#include <opm/simulators/linalg/getQuasiImpesWeights.hpp>
#include <opm/simulators/linalg/matrixblock.hh>

#include <dune/common/parallel/mpihelper.hh>
#include <dune/common/fmatrix.hh>
#include <dune/common/parallel/indexset.hh>
#include <dune/common/parallel/plocalindex.hh>
#include <dune/common/parallel/communication.hh>
#include <dune/istl/owneroverlapcopy.hh>
#include <dune/istl/paamg/graph.hh>
#include <dune/istl/schwarz.hh>

#include <array>
#include <cstddef>
#include <exception>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

class MPIError : public std::exception {
public:
    /** @brief Constructor. */
    MPIError(std::string s, int e) : errorstring(s), errorcode(e){}

    const char* what() const noexcept override
    { return errorstring.c_str(); }

    /** @brief The error string. */
    std::string errorstring;
    /** @brief The mpi error code. */
    int errorcode;
};

void MPI_err_handler(MPI_Comm *, int *err_code, ...){
    char *err_string=new char[MPI_MAX_ERROR_STRING];
    int err_length;
    MPI_Error_string(*err_code, err_string, &err_length);
    std::string s(err_string, err_length);
    std::cerr << "An MPI Error ocurred:"<<std::endl<<s<<std::endl;
    delete[] err_string;
    throw MPIError(s, *err_code);
}

typedef Dune::OwnerOverlapCopyAttributeSet GridAttributes;
typedef GridAttributes::AttributeSet GridFlag;
typedef Dune::ParallelLocalIndex<GridFlag> LocalIndex;

template<class M, class G, class L, int n>
void setupPattern(int N, M& mat, Dune::ParallelIndexSet<G,L,n>& indices, int overlapStart, int overlapEnd,
                  int start, int end);

template<class M>
void fillValues(int N, M& mat, int overlapStart, int overlapEnd, int start, int end);


template<class M, class G, class L, class C, int n>
M setupAnisotropic2d(int N, Dune::ParallelIndexSet<G,L,n>& indices,
                     const C& p, int *nout, typename M::block_type::value_type eps=1.0);


template<class M, class G, class L, int s>
void setupPattern(int N, M& mat, Dune::ParallelIndexSet<G,L,s>& indices, int overlapStart, int overlapEnd,
                  int start, int end)
{
    int n = overlapEnd - overlapStart;

    typename M::CreateIterator iter = mat.createbegin();
    indices.beginResize();

    auto flag = [N, start, end](int i)
    {
        return (i < start && i > 0) || (i >= end && i < N - 1)
            ? GridAttributes::copy
            : GridAttributes::owner;
    };

    auto insertIf = [&iter](int val, int ival, int ofs, int istart, int iend)
    {
        if (val > istart) {
            iter.insert(ival - ofs);
        }
        if (val < iend - 1) {
            iter.insert(ival + ofs);
        }
    };

    for(int j = 0; j < N; ++j)
        for(int i = overlapStart; i < overlapEnd; ++i, ++iter) {
            const int global = j * N + i;

            if (i < start + 1 || i >= end - 1) {
                indices.add(global, LocalIndex(iter.index(), flag(i), true));
            }

            iter.insert(iter.index());
            insertIf(i, iter.index(), 1, overlapStart, overlapEnd);

            // j direction
            // Overlap is a dirichlet border, discard neighbours
            if (flag(i) != GridAttributes::copy) {
                insertIf(j, iter.index(), n, 0, N);
            }
        }
    indices.endResize();
}

template<class M, class T>
void fillValues([[maybe_unused]] int N, M& mat, int overlapStart, int overlapEnd, int start, int end, T eps)
{
    typedef typename M::block_type Block;
    Block dval(0), bone(0), bmone(0), beps(0);

    for(typename Block::RowIterator b = dval.begin(); b !=  dval.end(); ++b)
        b->operator[](b.index())=2.0+2.0*eps;

    for(typename Block::RowIterator b=bone.begin(); b !=  bone.end(); ++b)
        b->operator[](b.index())=1.0;

    for(typename Block::RowIterator b=bmone.begin(); b !=  bmone.end(); ++b)
        b->operator[](b.index())=-1.0;

    for(typename Block::RowIterator b=beps.begin(); b !=  beps.end(); ++b)
        b->operator[](b.index())=-eps;

    int n = overlapEnd-overlapStart;
    typedef typename M::ColIterator ColIterator;
    typedef typename M::RowIterator RowIterator;

    for (RowIterator i = mat.begin(); i != mat.end(); ++i) {
        // calculate coordinate
        int y = i.index() / n;
        int x = overlapStart + i.index() - y * n;

        ColIterator endi = (*i).end();

        if(x<start || x >= end) { // || x==0 || x==N-1 || y==0 || y==N-1){
            // overlap node is dirichlet border
            ColIterator j = (*i).begin();

            for(; j.index() < i.index(); ++j)
                *j=0;

            *j = bone;

            for(++j; j != endi; ++j)
                *j=0;
        }else{
            for(ColIterator j = (*i).begin(); j != endi; ++j)
                if(j.index() == i.index())
                    *j=dval;
                else if(j.index()+1==i.index() || j.index()-1==i.index())
                    *j=beps;
                else
                    *j=bmone;
        }
    }
}

template<class V, class G, class L, int s>
void setBoundary(V& lhs, V& rhs, const G& n, Dune::ParallelIndexSet<G,L,s>& indices)
{
    typedef typename Dune::ParallelIndexSet<G,L,s>::const_iterator Iter;
    for(Iter i=indices.begin(); i != indices.end(); ++i) {
        G x = i->global()/n;
        G y = i->global()%n;

        if(x==0 || y ==0 || x==n-1 || y==n-1) {
            //double h = 1.0 / ((double) (n-1));
            lhs[i->local()]=rhs[i->local()]=0; //((double)x)*((double)y)*h*h;
        }
    }
}

template<class V, class G>
void setBoundary(V& lhs, V& rhs, const G& N)
{
    typedef typename V::block_type Block;
    typedef typename Block::value_type T;
    for(int j=0; j < N; ++j)
        for(int i=0; i < N; i++)
            if(i==0 || j ==0 || i==N-1 || j==N-1) {
                T h = 1.0 / ((double) (N-1));
                T x, y;
                if(i==N-1)
                    x=1;
                else
                    x = ((T) i)*h;
                if(j==N-1)
                    y = 1;
                else
                    y = ((T) j)*h;

                lhs[j*N+i]=rhs[j*N+i]=0; //x*y;
            }
}

template<class M, class G, class L, class C, int s>
M setupAnisotropic2d(int N, Dune::ParallelIndexSet<G,L,s>& indices, const C& p, int *nout, typename M::block_type::value_type eps)
{
    int procs=p.size(), rank=p.rank();

    typedef M BCRSMat;

    // calculate size of local matrix in the distributed direction
    int start, end, overlapStart, overlapEnd;

    int n = N/procs; // number of unknowns per process
    int bigger = N%procs; // number of process with n+1 unknows

    // Compute owner region
    if(rank<bigger) {
        start = rank*(n+1);
        end   = start+(n+1);
    }else{
        start = bigger*(n+1) + (rank-bigger) * n;
        end   = start+n;
    }

    // Compute overlap region
    if(start>0)
        overlapStart = start - 1;
    else
        overlapStart = start;

    if(end<N)
        overlapEnd = end + 1;
    else
        overlapEnd = end;

    int noKnown = overlapEnd-overlapStart;

    *nout = noKnown;

    BCRSMat mat(noKnown*N, noKnown*N, noKnown*N*5, BCRSMat::row_wise);

    setupPattern(N, mat, indices, overlapStart, overlapEnd, start, end);
    fillValues(N, mat, overlapStart, overlapEnd, start, end, eps);

    //  Dune::printmatrix(std::cout,mat,"aniso 2d","row",9,1);

    return mat;
}


//BOOST_AUTO_TEST_CASE(runBlackoilAmgLaplace)
void runBlackoilAmgLaplace()
{
    constexpr int BS=2, N=100;
    typedef Dune::FieldMatrix<double,BS,BS> MatrixBlock;
    typedef Opm::BCRSMatrix<MatrixBlock> BCRSMat;
    typedef Dune::FieldVector<double,BS> VectorBlock;
    typedef Opm::BlockVector<VectorBlock> Vector;
    typedef int GlobalId;
    typedef Dune::OwnerOverlapCopyCommunication<GlobalId> Communication;
    typedef Dune::OverlappingSchwarzOperator<BCRSMat,Vector,Vector,Communication> Operator;

    const auto& ccomm = Dune::MPIHelper::getCommunication();

    Communication comm(ccomm);
    int n=0;
    BCRSMat mat = setupAnisotropic2d<BCRSMat>(N, comm.indexSet(), comm.communicator(), &n, 1);


    comm.remoteIndices().template rebuild<false>();

    Vector b(mat.N()), x(mat.M());

    b=0;
    x=100;
    setBoundary(x, b, N, comm.indexSet());

    Operator fop(mat, comm);
    Dune::OverlappingSchwarzScalarProduct<Vector,Communication> sp(comm);
    Dune::InverseOperatorResult r;

    using namespace std::string_literals;
    Opm::PropertyTree prm;
    prm.put("type", "amg"s);
    std::function<Vector()> weights = [&mat]() {
        return Opm::Amg::getQuasiImpesWeights<BCRSMat, Vector>(mat, 0, false, false);
    };
    auto amg = Opm::PreconditionerFactory<Operator, Communication>::create(fop, prm, weights, comm);

    Dune::CGSolver<Vector> amgCG(fop, sp, *amg, 10e-8, 300, (ccomm.rank()==0) ? 2 : 0);

    amgCG.apply(x,b,r);

}

BOOST_AUTO_TEST_CASE(TransposedCprKeepsCopiesConsistent)
{
    const auto& ccomm = Dune::MPIHelper::getCommunication();
    if (ccomm.size() > 2) {
        BOOST_TEST_MESSAGE("This test uses one or two MPI processes.");
        return;
    }

    using Matrix = Opm::BCRSMatrix<Dune::FieldMatrix<double, 2, 2>>;
    using Vector = Opm::BlockVector<Dune::FieldVector<double, 2>>;
    using Communication = Dune::OwnerOverlapCopyCommunication<int, int>;
    using Operator = Dune::OverlappingSchwarzOperator<Matrix, Vector, Vector, Communication>;

    // A chain of four cells, each process owning two. The other two are
    // copies with identity rows, as the linear solver leaves them, so their
    // quasi-IMPES weights hold pressure only.
    constexpr int numRows = 4;
    auto isOwner = [&ccomm](int row) { return ccomm.size() == 1 || row / 2 == ccomm.rank(); };

    Communication comm(ccomm);
    auto& indices = comm.indexSet();
    indices.beginResize();
    for (int row = 0; row < numRows; ++row) {
        indices.add(
            row,
            LocalIndex(row, isOwner(row) ? GridAttributes::owner : GridAttributes::copy, true));
    }
    indices.endResize();
    comm.remoteIndices().template rebuild<false>();

    Matrix matrix(numRows, numRows, Matrix::row_wise);
    for (auto row = matrix.createbegin(); row != matrix.createend(); ++row) {
        row.insert(row.index());
        if (row.index() > 0) {
            row.insert(row.index() - 1);
        }
        if (row.index() + 1 < numRows) {
            row.insert(row.index() + 1);
        }
    }
    matrix = 0.0;
    for (int row = 0; row < numRows; ++row) {
        auto& diag = matrix[row][row];
        if (!isOwner(row)) {
            diag[0][0] = 1.0;
            diag[1][1] = 1.0;
            continue;
        }
        diag[0][0] = 2.0;
        diag[0][1] = 0.5;
        diag[1][0] = 1.0;
        diag[1][1] = 3.0;
        for (const int col : {row - 1, row + 1}) {
            if (col >= 0 && col < numRows) {
                matrix[row][col][0][0] = -1.0;
                matrix[row][col][1][1] = -0.5;
            }
        }
    }

    const auto prm = Opm::PropertyTree::fromJsonString(R"({
        "type": "cprt",
        "pre_smooth": 0,
        "post_smooth": 1,
        "finesmoother": {"type": "paroverilu0"},
        "coarsesolver": {
            "solver": "loopsolver",
            "maxiter": 1,
            "tol": 0.1,
            "preconditioner": {"type": "paroverilu0"}
        }
    })");
    const std::function<Vector()> weights = [&matrix]() {
        return Opm::Amg::getQuasiImpesWeights<Matrix, Vector>(matrix, 0, true, false);
    };
    Operator op(matrix, comm);
    auto cpr
        = Opm::PreconditionerFactory<Operator, Communication>::create(op, prm, weights, comm, 0);

    Vector v(numRows), d(numRows);
    v = 0.0;
    d = 0.0;
    for (int row = 0; row < numRows; ++row) {
        if (isOwner(row)) {
            d[row] = 1.0;
        }
    }
    cpr->pre(v, d);
    cpr->apply(v, d);
    cpr->post(v);

    Vector owned = v;
    comm.copyOwnerToAll(owned, owned);
    for (int row = 0; row < numRows; ++row) {
        for (int var = 0; var < 2; ++var) {
            BOOST_CHECK_EQUAL(v[row][var], owned[row][var]);
        }
    }
}

BOOST_AUTO_TEST_CASE(IsolatedRowsHaveConsistentInitialSolution)
{
    const auto& ccomm = Dune::MPIHelper::getCommunication();
    if (ccomm.size() > 2) {
        BOOST_TEST_MESSAGE("This test uses one or two MPI processes.");
        return;
    }

    using Matrix = Opm::BCRSMatrix<Dune::FieldMatrix<double, 1, 1>>;
    using Vector = Opm::BlockVector<Dune::FieldVector<double, 1>>;
    using Communication = Dune::OwnerOverlapCopyCommunication<int, int>;
    using Operator = Dune::OverlappingSchwarzOperator<Matrix, Vector, Vector, Communication>;
    using Smoother = Opm::ParallelOverlappingILU0<Matrix, Vector, Vector, Communication>;
    using Criterion = Dune::Amg::CoarsenCriterion<
        Dune::Amg::UnSymmetricCriterion<Matrix, Dune::Amg::FirstDiagonal>>;

    constexpr int numRows = 6;
    const std::array<std::array<int, 2>, numRows> neighbours
        = {{{1, -1}, {0, 2}, {1, 5}, {4, -1}, {3, 5}, {2, 4}}};
    auto isOwner = [&ccomm](int row) { return ccomm.size() == 1 || row / 3 == ccomm.rank(); };

    Communication comm(ccomm);
    auto& indices = comm.indexSet();
    indices.beginResize();
    for (int row = 0; row < numRows; ++row) {
        indices.add(
            row,
            LocalIndex(row, isOwner(row) ? GridAttributes::owner : GridAttributes::copy, true));
    }
    indices.endResize();
    comm.remoteIndices().template rebuild<false>();

    Matrix matrix(numRows, numRows, Matrix::row_wise);
    for (auto row = matrix.createbegin(); row != matrix.createend(); ++row) {
        row.insert(row.index());
        for (const auto neighbour : neighbours[row.index()]) {
            if (neighbour >= 0) {
                row.insert(neighbour);
            }
        }
    }
    matrix = 0.0;
    for (int row = 0; row < numRows; ++row) {
        matrix[row][row] = isOwner(row) ? (row == 0 ? 2.0 : 4.0) : 1.0;
        if (isOwner(row) && row != 0 && row != 3) {
            for (const auto neighbour : neighbours[row]) {
                if (neighbour >= 0) {
                    matrix[row][neighbour] = -1.0;
                }
            }
        }
    }

    Criterion criterion;
    criterion.setMaxLevel(2);
    criterion.setCoarsenTarget(2);
    criterion.setMinAggregateSize(2);
    criterion.setMaxAggregateSize(3);
    criterion.setAccumulate(false);
    criterion.setSkipIsolated(false);
    criterion.setDebugLevel(0);
    Operator op(matrix, comm);
    Opm::ParallelOverlappingILU0Args<double> smootherArgs;
    Dune::Amg::AMGCPR<Operator, Vector, Smoother, Communication> amg(
        op, criterion, smootherArgs, comm);

    // A one-level hierarchy has no smoother, which the isolated rows rely on
    // without the pre-solve.
    BOOST_REQUIRE_GE(ccomm.min(amg.levels()), 2u);
    Vector x(numRows), rhs(numRows);
    x = 1.0;
    rhs = 0.0;
    if (isOwner(0)) {
        rhs[0] = 14.0;
    }
    if (isOwner(3)) {
        rhs[3] = 44.0;
    }

    // Owner rows 0 and 3 are isolated and become 7 and 11. The pre-solve sets
    // their identity copy rows, which have zero right hand sides, to zero
    // locally, so AMG must copy the owners' values afterwards.
    amg.setDirichletPresolve(true);
    amg.pre(x, rhs);
    const std::array<double, numRows> expected = {7.0, 1.0, 1.0, 11.0, 1.0, 1.0};
    for (int row = 0; row < numRows; ++row) {
        BOOST_CHECK_EQUAL(x[row][0], expected[row]);
    }
    amg.post(x);

    // The factory turns the pre-solve off. Then pre() leaves x alone and the
    // ILU0 smoothing in apply() solves the isolated rows on every rank.
    amg.setDirichletPresolve(false);
    x = 0.0;
    amg.pre(x, rhs);
    BOOST_CHECK_EQUAL(x.infinity_norm(), 0.0);
    amg.apply(x, rhs);
    for (const int row : {0, 3}) {
        BOOST_CHECK_EQUAL(x[row][0], expected[row]);
    }
    amg.post(x);
}

BOOST_AUTO_TEST_CASE(RedBlackIlu0MatchesIlu0OfReorderedMatrix)
{
    // A grid of 12 x 4 cells. Each process owns nx / size columns and holds
    // copies of the neighbouring columns of the other processes. As in the
    // simulator, the owned cells come first in the local numbering, and the
    // copy rows keep their couplings.
    constexpr int nx = 12;
    constexpr int ny = 4;
    const auto& ccomm = Dune::MPIHelper::getCommunication();
    if (nx % ccomm.size() != 0) {
        BOOST_TEST_MESSAGE("This test needs a number of MPI processes that divides 12.");
        return;
    }

    using Matrix = Opm::BCRSMatrix<Dune::FieldMatrix<double, 2, 2>>;
    using Vector = Opm::BlockVector<Dune::FieldVector<double, 2>>;
    using Communication = Dune::OwnerOverlapCopyCommunication<int, int>;
    using Operator = Dune::OverlappingSchwarzOperator<Matrix, Vector, Vector, Communication>;
    using SequentialIlu0
        = Opm::ParallelOverlappingILU0<Matrix, Vector, Vector, Dune::Amg::SequentialInformation>;

    auto isOwner = [&ccomm](int x) { return x / (nx / ccomm.size()) == ccomm.rank(); };
    auto isLocal = [&isOwner](int x) {
        return isOwner(x) || (x > 0 && isOwner(x - 1)) || (x + 1 < nx && isOwner(x + 1));
    };
    std::vector<int> globalIndex;
    std::vector<int> localIndex(nx * ny, -1);
    for (const bool owned : {true, false}) {
        for (int cell = 0; cell < nx * ny; ++cell) {
            if (isLocal(cell % nx) && isOwner(cell % nx) == owned) {
                localIndex[cell] = static_cast<int>(globalIndex.size());
                globalIndex.push_back(cell);
            }
        }
    }
    const int numRows = static_cast<int>(globalIndex.size());

    Communication comm(ccomm);
    auto& indices = comm.indexSet();
    indices.beginResize();
    for (int row = 0; row < numRows; ++row) {
        const bool owned = isOwner(globalIndex[row] % nx);
        indices.add(globalIndex[row],
                    LocalIndex(row, owned ? GridAttributes::owner : GridAttributes::copy, true));
    }
    indices.endResize();
    comm.remoteIndices().template rebuild<false>();

    std::vector<std::vector<int>> neighbours(numRows);
    for (int row = 0; row < numRows; ++row) {
        const int x = globalIndex[row] % nx;
        const int y = globalIndex[row] / nx;
        const std::array<std::array<int, 2>, 4> cells{{{x - 1, y}, {x + 1, y}, {x, y - 1}, {x, y + 1}}};
        for (const auto& [i, j] : cells) {
            if (i >= 0 && i < nx && j >= 0 && j < ny && localIndex[j * nx + i] >= 0) {
                neighbours[row].push_back(localIndex[j * nx + i]);
            }
        }
    }
    Matrix matrix(numRows, numRows, Matrix::row_wise);
    for (auto row = matrix.createbegin(); row != matrix.createend(); ++row) {
        row.insert(row.index());
        for (const int col : neighbours[row.index()]) {
            row.insert(col);
        }
    }
    matrix = 0.0;
    Vector d(numRows);
    for (int row = 0; row < numRows; ++row) {
        const int cell = globalIndex[row];
        auto& diag = matrix[row][row];
        diag[0][0] = 6.0 + 0.1 * cell;
        diag[0][1] = 0.5;
        diag[1][0] = 0.2;
        diag[1][1] = 5.0;
        for (const int col : neighbours[row]) {
            matrix[row][col][0][0] = globalIndex[col] < cell ? -1.0 : -0.8;
            matrix[row][col][1][0] = 0.1;
            matrix[row][col][1][1] = -0.5;
        }
        d[row][0] = 1.0 + cell;
        d[row][1] = 2.5 - 0.1 * cell;
    }

    Operator op(matrix, comm);
    using Graph = Dune::Amg::MatrixGraph<const Matrix>;
    const Graph graph(matrix);
    const auto [colors, numColors, verticesPerColor] = Opm::colorVerticesWelshPowell(graph);
    for (const bool reorderSpheres : {false, true}) {
        auto prm = Opm::PropertyTree::fromJsonString(R"({"type": "paroverilu0", "redblack": true})");
        prm.put("reorder_spheres", reorderSpheres);
        auto ilu = Opm::PreconditionerFactory<Operator, Communication>::create(op, prm, comm);
        Vector v(numRows);
        v = 0.0;
        ilu->apply(v, d);

        // The expected result: plain ILU0 of the owned rows, taken in the
        // order of the colouring of all local rows, then the owners' values
        // copied to the copies.
        const auto ordering = reorderSpheres
            ? Opm::reorderVerticesSpheres(colors, numColors, verticesPerColor, graph, 0)
            : Opm::reorderVerticesPreserving(colors, numColors, verticesPerColor, graph);
        std::vector<int> colourOrder(numRows);
        for (int row = 0; row < numRows; ++row) {
            colourOrder[ordering[row]] = row;
        }
        std::vector<int> ownedRows;
        std::vector<int> ownedIndex(numRows, -1);
        for (const int row : colourOrder) {
            if (isOwner(globalIndex[row] % nx)) {
                ownedIndex[row] = static_cast<int>(ownedRows.size());
                ownedRows.push_back(row);
            }
        }
        const int numOwned = static_cast<int>(ownedRows.size());
        Matrix reordered(numOwned, numOwned, Matrix::row_wise);
        for (auto row = reordered.createbegin(); row != reordered.createend(); ++row) {
            const auto& originalRow = matrix[ownedRows[row.index()]];
            for (auto col = originalRow.begin(); col != originalRow.end(); ++col) {
                if (ownedIndex[col.index()] >= 0) {
                    row.insert(ownedIndex[col.index()]);
                }
            }
        }
        Vector reorderedD(numOwned);
        for (int index = 0; index < numOwned; ++index) {
            const int row = ownedRows[index];
            for (auto col = matrix[row].begin(); col != matrix[row].end(); ++col) {
                if (ownedIndex[col.index()] >= 0) {
                    reordered[index][ownedIndex[col.index()]] = *col;
                }
            }
            reorderedD[index] = d[row];
        }
        SequentialIlu0 reorderedIlu(reordered, 1.0, Opm::MILU_VARIANT::ILU);
        Vector reorderedV(numOwned);
        reorderedV = 0.0;
        reorderedIlu.apply(reorderedV, reorderedD);
        Vector expected(numRows);
        expected = 0.0;
        for (int index = 0; index < numOwned; ++index) {
            expected[ownedRows[index]] = reorderedV[index];
        }
        comm.copyOwnerToAll(expected, expected);

        for (int row = 0; row < numRows; ++row) {
            for (int var = 0; var < 2; ++var) {
                BOOST_CHECK_CLOSE(v[row][var], expected[row][var], 1e-10);
            }
        }
    }
}

#if HAVE_SUITESPARSE_UMFPACK
BOOST_AUTO_TEST_CASE(UmfpackRequiresSequentialSolve)
{
    using Matrix = Opm::BCRSMatrix<Opm::MatrixBlock<double, 1, 1>>;
    using Vector = Opm::BlockVector<Dune::FieldVector<double, 1>>;
    using Communication = Dune::OwnerOverlapCopyCommunication<int, int>;
    using ParallelOperator = Dune::OverlappingSchwarzOperator<Matrix, Vector, Vector, Communication>;
    using SequentialOperator = Dune::MatrixAdapter<Matrix, Vector, Vector>;

    Communication comm(Dune::MPIHelper::getCommunicator());
    Matrix matrix(1, 1, Matrix::row_wise);
    for (auto row = matrix.createbegin(); row != matrix.createend(); ++row) {
        row.insert(row.index());
    }
    matrix[0][0] = 2.0;
    const auto prm = Opm::PropertyTree::fromJsonString(R"({"solver":"umfpack"})");

    auto checkSolution = [](auto& solver) {
        Vector x(1), rhs(1);
        x = 0.0;
        rhs = 4.0;
        Dune::InverseOperatorResult result;
        solver.apply(x, rhs, result);
        BOOST_CHECK(result.converged);
        BOOST_CHECK_EQUAL(x[0][0], 2.0);
    };

    ParallelOperator parallelOp(matrix, comm);
    if (comm.communicator().size() > 1) {
        BOOST_CHECK_EXCEPTION(
            (Dune::FlexibleSolver<ParallelOperator>(parallelOp, comm, prm, {}, 0)),
            std::invalid_argument,
            [](const auto& error) {
                return std::string{error.what()}.find("UMFPACK is only supported for sequential linear solves")
                    != std::string::npos;
            });
    } else {
        Dune::FlexibleSolver<ParallelOperator> solver(parallelOp, comm, prm, {}, 0);
        checkSolution(solver);
    }

    // A sequential solve remains available on each rank of an MPI run.
    SequentialOperator sequentialOp(matrix);
    Dune::FlexibleSolver<SequentialOperator> solver(sequentialOp, prm, {}, 0);
    checkSolution(solver);
}
#endif

bool init_unit_test_func()
{
    return true;
}

int main(int argc, char** argv)
{
    [[maybe_unused]] const auto& helper = Dune::MPIHelper::instance(argc, argv);
    return boost::unit_test::unit_test_main(&init_unit_test_func, argc, argv);
}
#else
int main () { return 0; }
#endif // #if HAVE_MPI
