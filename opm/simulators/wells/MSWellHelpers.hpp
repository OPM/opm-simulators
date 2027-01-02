/*
  Copyright 2017 SINTEF Digital, Mathematics and Cybernetics.
  Copyright 2017 Statoil ASA.
  Copyright 2020 Equinor ASA.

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


#ifndef OPM_MSWELLHELPERS_HEADER_INCLUDED
#define OPM_MSWELLHELPERS_HEADER_INCLUDED

#include <opm/simulators/linalg/ISTLDirectSolverHelper.hpp>

#include <dune/istl/matrix.hh>

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <vector>

namespace Opm {

template<class Scalar> class ParallelWellInfo;
class DeferredLogger;
class SICD;

namespace mswellhelpers
{

    /// \brief A wrapper around the B matrix for distributed MS wells
    ///
    /// For wells the B matrix, is basically a multiplication
    /// of the equation of the perforated cells followed by a reduction
    /// (summation) of these to the well equations.
    ///
    /// This class does that in the functions mv and mmv (from the DUNE
    /// matrix interface.
    ///
    /// \tparam MatrixType The MatrixType of the Matrix B. From this, we
    ///                    deduce the Scalar used for the computation.
    template<class MatrixType>
    class ParallellMSWellB
    {
    public:
        using Scalar = typename MatrixType::field_type;
        ParallellMSWellB(const MatrixType& B,
                         const ParallelWellInfo<Scalar>& parallel_well_info);

        //! y = A x
        template<class X, class Y>
        void mv (const X& x, Y& y) const;

        //! y = A x
        template<class X, class Y>
        void mmv (const X& x, Y& y) const;

    private:
        const MatrixType& B_;
        const ParallelWellInfo<Scalar>& parallel_well_info_;
    };

    /// Applies umfpack and checks for singularity
    template <typename MatrixType, typename VectorType>
    VectorType
    applyUMFPack(Opm::UMFPack<MatrixType, VectorType, VectorType>& linsolver,
                 VectorType x);

    /// Coarse CPRW diagonal for a multisegment well: lambda' D(:,p), summed
    /// over every segment row and every column of D.
    ///
    /// In an augmented reservoir-well system this is R_w D P_w, where R_w
    /// applies lambda to each segment's conservation rows and P_w injects one
    /// coarse value into every segment pressure. This matches the pressure
    /// column used to assemble the coarse matrix. Classic CPRW eliminates
    /// wells from its fine vectors and does not prolong a coarse correction
    /// into segment pressures. Unlike the historical row-sum diagonal, this
    /// picks up the accumulation and perforation pressure derivatives in D.
    ///
    /// \param D                  the well's diagonal block, segment rows by segment columns
    /// \param lambda             reservoir weights; any beyond the well's conservation rows are ignored
    /// \param pressureColumn     the segment-pressure column of a D block
    ///
    /// Returns 1 on exact cancellation to avoid a zero coarse diagonal.
    ///
    /// SystemCprwPressureStage::assembleCoarseMatrix runs the same inner
    /// kernel over its merged matrix, but distributes into a whole coarse row
    /// with per-block weights instead of accumulating one well's D into a
    /// single scalar, so the two are not one function.
    template <class DiagMatWell, class WellWeight>
    typename DiagMatWell::field_type
    contractCprWellDiagonal(const DiagMatWell& D,
                            const WellWeight& lambda,
                            const int pressureColumn)
    {
        using Scalar = typename DiagMatWell::field_type;
        using Block = typename DiagMatWell::block_type;

        // Conservation rows come first and the segment pressure is last; a
        // reordering of the well variables must update this. Extra reservoir
        // weights (e.g. EXTBO) have no well row, as in StandardWellEquations.
        assert(pressureColumn == Block::cols - 1);
        const std::size_t numConservationRows =
            std::min(lambda.size(), static_cast<std::size_t>(Block::rows - 1));

        Scalar diag = 0.0;
        for (std::size_t row = 0; row < D.N(); ++row) {
            for (auto col = D[row].begin(), end = D[row].end(); col != end; ++col) {
                for (std::size_t i = 0; i < numConservationRows; ++i) {
                    diag += lambda[i] * (*col)[i][pressureColumn];
                }
            }
        }
        return (diag == 0.0) ? Scalar{1.0} : diag;
    }



    /// Applies umfpack and checks for singularity
    template <typename VectorType, typename MatrixType>
    Dune::Matrix<typename MatrixType::block_type>
    invertWithUMFPack(const int size,
                      const int bsize,
                      Opm::UMFPack<MatrixType, VectorType, VectorType>& linsolver);



    // obtain y = D^-1 * x with a BICSSTAB iterative solver
    template <typename MatrixType, typename VectorType>
    VectorType
    invDX(const MatrixType& D, VectorType x, DeferredLogger& deferred_logger);

    // calculating the friction pressure loss
    // l is the segment length
    // area is the segment cross area
    // diameter is the segment inner diameter
    // w is mass flow rate through the segment
    // density is density
    // roughness is the absolute roughness
    // mu is the average phase viscosity
    template <typename ValueType, typename Scalar>
    ValueType frictionPressureLoss(const Scalar l, const Scalar diameter,
                                   const Scalar area, const Scalar roughness,
                                   const ValueType& density,
                                   const ValueType& w, const ValueType& mu);


    template <typename ValueType, typename Scalar>
    ValueType valveContrictionPressureLoss(const ValueType& mass_rate,
                                           const ValueType& density,
                                           const Scalar area_con, const Scalar cv);


    template <typename ValueType, typename Scalar>
    ValueType velocityHead(const Scalar area, const ValueType& mass_rate,
                           const ValueType& density);


    // calculating the viscosity of oil-water emulsion at local conditons
    template <typename ValueType, typename Scalar>
    ValueType emulsionViscosity(const ValueType& water_fraction,
                                const ValueType& water_viscosity,
                                const ValueType& oil_fraction,
                                const ValueType& oil_viscosity,
                                const SICD& sicd);

    //! \brief Period of a cycle at the end of a history, e.g. of the residual measure of
    //!        the inner iterations of a well.
    //! \details The shortest period p from 2 to \p max_period for which each of the last
    //!          p values equals the value p entries before it, within the relative
    //!          tolerance \p rel_tol, and the last p values vary by more than \p rel_tol,
    //!          so stagnation and monotone progress are not cycles. Zero if there is no
    //!          such period.
    template <typename Scalar>
    int cyclePeriod(const std::vector<Scalar>& history,
                    const int max_period,
                    const Scalar rel_tol);

} // namespace mswellhelpers
} // namespace Opm

#endif
