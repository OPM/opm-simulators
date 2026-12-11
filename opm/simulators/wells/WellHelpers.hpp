/*
  Copyright 2016 SINTEF ICT, Applied Mathematics.
  Copyright 2016 Statoil ASA.
  Copyright 2020 OPM-OP AS.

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


#ifndef OPM_WELLHELPERS_HEADER_INCLUDED
#define OPM_WELLHELPERS_HEADER_INCLUDED

#include <dune/common/dynmatrix.hh>

#include <opm/simulators/linalg/BCRSMatrix.hpp>

#include <opm/simulators/utils/ParallelCommunication.hpp>

#if HAVE_MPI
#include <mpi.h>
#endif

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace Opm {

template<class Scalar> class ParallelWellInfo;
struct WellProductionControls;
struct WellInjectionControls;
enum class WellProducerCMode : std::uint16_t;
enum class WellInjectorCMode : std::uint16_t;

namespace wellhelpers {

/// \brief A non-blocking, in-place sum over the processes sharing a distributed well.
///
/// Used to overlap the reduction of B x for distributed wells with other work
/// (the reservoir part of the operator application). Copies never take over a
/// pending reduction.
template<typename Scalar>
class NonBlockingWellSum
{
public:
    NonBlockingWellSum() = default;
    NonBlockingWellSum(const NonBlockingWellSum&) {}
    NonBlockingWellSum& operator=(const NonBlockingWellSum&)
    {
        wait();
        return *this;
    }
    ~NonBlockingWellSum() { wait(); }

    //! \brief Start summing data[0..size) over comm. The data must not be accessed until wait().
    void start(Scalar* data, std::size_t size, const Parallel::Communication& comm);

    //! \brief Wait for the reduction started by start(), if any.
    void wait();

private:
#if HAVE_MPI
    MPI_Request request_ = MPI_REQUEST_NULL;
#endif
};

/// \brief A wrapper around the B matrix for distributed wells
///
/// For standard wells the B matrix, is basically a multiplication
/// of the equation of the perforated cells followed by a reduction
/// (summation) of these to the well equations.
///
/// This class does that in the functions mv and mmv (from the DUNE
/// matrix interface.
///
/// \tparam Scalar The scalar used for the computation.
template<typename Scalar>
class ParallelStandardWellB
{
public:
    using Block = Dune::DynamicMatrix<Scalar>;
    using Matrix = Opm::BCRSMatrix<Block>;

    ParallelStandardWellB(const Matrix& B,
                          const ParallelWellInfo<Scalar>& parallel_well_info);

    //! y = A x
    template<class X, class Y>
    void mv (const X& x, Y& y) const;

    //! y = A x
    template<class X, class Y>
    void mmv (const X& x, Y& y) const;

private:
    const Matrix& B_;
    const ParallelWellInfo<Scalar>& parallel_well_info_;
};

template<class Scalar>
Scalar computeHydrostaticCorrection(const Scalar well_ref_depth,
                                    const Scalar vfp_ref_depth,
                                    const Scalar rho,
                                    const Scalar gravity);

/// \brief Sums entries of the diagonal Matrix for distributed wells
template<typename MatrixType, typename VectorType, typename Comm>
void sumDistributedWellEntries(MatrixType& mat,
                               VectorType& vec,
                               const Comm& comm);


// explicit transpose of a dense matrix due to compilation problems
// used for calculating quasiimpes well weights
template <class DenseMatrix>
DenseMatrix transposeDenseDynMatrix(const DenseMatrix& M);

/// Helper to check whether the well is under zero production rate control
bool rateControlWithZeroProdTarget(const WellProductionControls& controls,
                                   WellProducerCMode mode);

/// Helper to check whether the well is under zero injection rate control
bool rateControlWithZeroInjTarget(const WellInjectionControls& controls,
                                  WellInjectorCMode mode);

/// Status of a well on a process, ordered from the most closed (shut: not in the
/// well container) to the most open.
enum class LocalWellStatus : int { Shut = 0, Stopped = 1, Open = 2 };

/// \brief The most closed status in which the processes sharing a distributed well hold it.
///
/// \param status For distributed wells on this process: the index of the well in the
///               schedule (Well::seqIndex()) and its status on this process.
/// \param num_wells Number of wells in the schedule.
/// \param comm Communicator of all processes.
/// \return The agreed status for each entry of \p status.
/// Collective over \p comm, to be called by all processes, also those without distributed wells.
std::vector<LocalWellStatus>
agreeDistributedWellStatus(const std::vector<std::pair<std::size_t, LocalWellStatus>>& status,
                           std::size_t num_wells,
                           const Parallel::Communication& comm);

} // namespace wellhelpers
} // namespace Opm

#endif
