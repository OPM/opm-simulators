/*
  Copyright 2026 Equinor ASA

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

#ifndef HYSTERESIS_CONSISTENCY_CHECKS_HPP_INCLUDED
#define HYSTERESIS_CONSISTENCY_CHECKS_HPP_INCLUDED

#include <opm/input/eclipse/EclipseState/Grid/GridDims.hpp>
#include <opm/input/eclipse/EclipseState/Grid/SatfuncPropertyInitializers.hpp>

#include <opm/material/fluidmatrixinteractions/EclEpsGridProperties.hpp>
#include <opm/material/fluidmatrixinteractions/EclEpsScalingPoints.hpp>

#include <opm/simulators/utils/ParallelCommunication.hpp>

#include <opm/simulators/utils/satfunc/PhaseCheckBase.hpp>
#include <opm/simulators/utils/satfunc/SatfuncCheckPointInterface.hpp>
#include <opm/simulators/utils/satfunc/SatfuncConsistencyChecks.hpp>

#include <dune/grid/common/partitionset.hh>
#include <dune/grid/common/rangegenerators.hh>

#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <string>

namespace Opm {
    class EclipseState;
} // namespace Opm

namespace Opm::Satfunc::PhaseChecks::Hysteresis {

    /// Base class for checks comparing the imbibition end-points of a cell
    /// with its drainage end-points.
    ///
    /// The imbibition end-points are passed to test(), while the drainage
    /// end-points of the same cell are read from a shared object which the
    /// caller populates before calling test().
    template <typename Scalar>
    class DrainageImbibitionCheckBase : public PhaseCheckBase<Scalar>
    {
    public:
        explicit DrainageImbibitionCheckBase(std::shared_ptr<const EclEpsScalingPointsInfo<Scalar>> drainage)
            : drainage_ { std::move(drainage) }
        {}

    protected:
        const EclEpsScalingPointsInfo<Scalar>& drainage() const
        { return *this->drainage_; }

    private:
        std::shared_ptr<const EclEpsScalingPointsInfo<Scalar>> drainage_;
    };

    /// Killough hysteresis in the gas-oil system: the critical non-wetting
    /// saturation of the imbibition curve, ISGCR + ISWL, must not be less
    /// than that of the drainage curve, SGCR + SWL.  Otherwise Land's
    /// trapping constant is negative, the trapped gas saturation may become
    /// negative or unbounded, and the gas relative permeability positive at
    /// zero gas saturation.
    template <typename Scalar>
    class CriticalGasGO : public DrainageImbibitionCheckBase<Scalar>
    {
    public:
        using DrainageImbibitionCheckBase<Scalar>::DrainageImbibitionCheckBase;

        std::size_t numExportedCheckValues() const override { return 4; }

        void exportCheckValues(Scalar* exportedCheckValues) const override
        {
            exportedCheckValues[0] = this->swl_;
            exportedCheckValues[1] = this->sgcr_;
            exportedCheckValues[2] = this->iswl_;
            exportedCheckValues[3] = this->isgcr_;
        }

        std::string description() const override
        {
            return { "Killough hysteresis, gas-oil: imbibition critical gas "
                     "saturation not below drainage (both including connate water)" };
        }

        std::string condition() const override
        {
            return { "SGCR + SWL <= ISGCR + ISWL" };
        }

        void columnNames(std::string* headers) const override
        {
            headers[0] = "SWL";
            headers[1] = "SGCR";
            headers[2] = "ISWL";
            headers[3] = "ISGCR";
        }

    private:
        Scalar swl_{};
        Scalar sgcr_{};
        Scalar iswl_{};
        Scalar isgcr_{};

        void testImpl(const EclEpsScalingPointsInfo<Scalar>& imbibition) override;
    };

    /// Killough hysteresis in the oil-water system: the critical oil
    /// saturation of the imbibition curve, ISOWCR, must not be less than
    /// that of the drainage curve, SOWCR.
    template <typename Scalar>
    class CriticalOilOW : public DrainageImbibitionCheckBase<Scalar>
    {
    public:
        using DrainageImbibitionCheckBase<Scalar>::DrainageImbibitionCheckBase;

        std::size_t numExportedCheckValues() const override { return 2; }

        void exportCheckValues(Scalar* exportedCheckValues) const override
        {
            exportedCheckValues[0] = this->sowcr_;
            exportedCheckValues[1] = this->isowcr_;
        }

        std::string description() const override
        {
            return { "Killough hysteresis, oil-water: imbibition critical oil "
                     "saturation not below drainage" };
        }

        std::string condition() const override
        {
            return { "SOWCR <= ISOWCR" };
        }

        void columnNames(std::string* headers) const override
        {
            headers[0] = "SOWCR";
            headers[1] = "ISOWCR";
        }

    private:
        Scalar sowcr_{};
        Scalar isowcr_{};

        void testImpl(const EclEpsScalingPointsInfo<Scalar>& imbibition) override;
    };

    /// Killough hysteresis in the gas-water system: the critical gas
    /// saturation of the imbibition curve, ISGCR, must not be less than
    /// that of the drainage curve, SGCR.
    template <typename Scalar>
    class CriticalGasGW : public DrainageImbibitionCheckBase<Scalar>
    {
    public:
        using DrainageImbibitionCheckBase<Scalar>::DrainageImbibitionCheckBase;

        std::size_t numExportedCheckValues() const override { return 2; }

        void exportCheckValues(Scalar* exportedCheckValues) const override
        {
            exportedCheckValues[0] = this->sgcr_;
            exportedCheckValues[1] = this->isgcr_;
        }

        std::string description() const override
        {
            return { "Killough hysteresis, gas-water: imbibition critical gas "
                     "saturation not below drainage" };
        }

        std::string condition() const override
        {
            return { "SGCR <= ISGCR" };
        }

        void columnNames(std::string* headers) const override
        {
            headers[0] = "SGCR";
            headers[1] = "ISGCR";
        }

    private:
        Scalar sgcr_{};
        Scalar isgcr_{};

        void testImpl(const EclEpsScalingPointsInfo<Scalar>& imbibition) override;
    };

} // namespace Opm::Satfunc::PhaseChecks::Hysteresis

namespace Opm::Satfunc::PhaseChecks {

    /// Consistency checks between the drainage and the imbibition
    /// saturation function end-points of each cell, for runs with Killough
    /// hysteresis.
    ///
    /// The end-points are those of the SATNUM and IMBNUM tables, scaled by
    /// the drainage and imbibition end-point arrays.  The material law
    /// uses these end-points for the hysteresis parameters (e.g., Land's
    /// trapping constant) also with directional relative permeabilities
    /// (KRNUMX, IMBNUMX, ...).
    ///
    /// Violations which make Land's trapping constant negative are
    /// critical.  An imbibition connate water saturation which differs
    /// from the drainage one is reported as a compact warning (first cell
    /// and number of further cells).
    ///
    /// \tparam Scalar Element type.  Typically \c float or \c double.
    template <typename Scalar>
    class HysteresisConsistencyCheckManager
    {
    public:
        /// Callback for translating active cell index to globally unique
        /// point ID.
        using LocalToGlobal = std::function<std::size_t(int)>;

        /// Call-back function type for outputting a single record of a
        /// consistency condition violation report.
        using ReportRecordOutput = typename
            SatfuncConsistencyChecks<Scalar>::ReportRecordOutput;

        /// Whether or not the run uses Killough hysteresis for the
        /// non-wetting phase relative permeability or for the capillary
        /// pressure, i.e., whether or not these checks apply.
        static bool isApplicable(const EclipseState& eclipseState);

        /// Constructor
        ///
        /// \param[in] numSamplePoints Upper bound on the number of
        /// violations to preserve for reporting purposes.
        ///
        /// \param[in] eclipseState Container of static properties such as
        /// the scaled saturation function end-points.
        ///
        /// \param[in] localToGlobal Callback for translating active cell
        /// indices to globally unique point IDs.
        explicit HysteresisConsistencyCheckManager(const std::size_t    numSamplePoints,
                                                   const EclipseState&  eclipseState,
                                                   const LocalToGlobal& localToGlobal);

        // The check points refer to the end-point tables of this object.
        HysteresisConsistencyCheckManager(const HysteresisConsistencyCheckManager&) = delete;
        HysteresisConsistencyCheckManager(HysteresisConsistencyCheckManager&&) = delete;
        HysteresisConsistencyCheckManager& operator=(const HysteresisConsistencyCheckManager&) = delete;
        HysteresisConsistencyCheckManager& operator=(HysteresisConsistencyCheckManager&&) = delete;

        /// Set rank to which failure reports should be collected.
        HysteresisConsistencyCheckManager& collectFailuresTo(const int root)
        {
            this->root_ = root;
            return *this;
        }

        /// Run the checks for all interior cells of a grid view, and
        /// collect the failures on the root rank.
        ///
        /// \param[in] gv Grid view.
        ///
        /// \param[in] getCellIndex Callback for computing the numeric
        /// field property lookup index of an interior element.
        template <typename GridView, typename GetCellIndex>
        void run(const GridView& gv, GetCellIndex&& getCellIndex)
        {
            this->isRoot_ = gv.comm().rank() == this->root_;

            for (const auto& elem : elements(gv, Dune::Partitions::interior)) {
                this->runCellChecks(getCellIndex(elem));
            }

            gv.comm().barrier();

            this->collectFailures(gv.comm());
        }

        /// Whether or not any critical checks failed.  Same result on all
        /// ranks.
        bool anyFailedCriticalChecks() const
        { return this->checks_.anyFailedCriticalChecks(); }

        /// Whether or not there are any warnings.  Same result on all
        /// ranks.
        bool anyWarnings() const
        { return this->connateCount_ > 0; }

        /// Tabulated report of the failed critical checks.  Does nothing
        /// on ranks other than the root.
        void reportFailures(const ReportRecordOutput& emitReportRecord) const;

        /// Compact report of the warnings: the first cell and the number
        /// of further cells.  Does nothing on ranks other than the root.
        void reportWarnings(const ReportRecordOutput& emitReportRecord) const;

        /// Suggested deck change resolving the reported failures and
        /// warnings without causing new failures.  Empty if there are
        /// none.  Same result on all ranks.
        std::string suggestedFix() const;

    private:
        LocalToGlobal localToGlobal_;
        GridDims gridDims_;
        satfunc::RawTableEndPoints rtep_{};
        satfunc::RawFunctionValues rfunc_{};

        /// Grid properties of the drainage and imbibition end-points.  Null
        /// if end-point scaling is not active.
        std::unique_ptr<EclEpsGridProperties> drainageProps_{};
        std::unique_ptr<EclEpsGridProperties> imbibitionProps_{};

        std::unique_ptr<SatfuncCheckPointInterface<Scalar>> drainagePoint_{};
        std::unique_ptr<SatfuncCheckPointInterface<Scalar>> imbibitionPoint_{};

        /// Drainage end-points of the cell being checked.  Shared with the
        /// individual checks.
        std::shared_ptr<EclEpsScalingPointsInfo<Scalar>> drainage_{};

        /// Critical checks.
        SatfuncConsistencyChecks<Scalar> checks_;

        bool gasOil_{false};
        bool oilWater_{false};
        bool gasWater_{false};

        /// Properties of the end-points in any cell, for selecting the
        /// suggested corrections (Flag bits).  Combined over all ranks.
        unsigned flags_{0};

        /// Cells with an imbibition connate water saturation which
        /// differs from the drainage one: number, and the first cell
        /// (smallest point ID) with its end-points.
        std::size_t connateCount_{0};
        std::size_t connateFirst_{std::numeric_limits<std::size_t>::max()};
        Scalar connateSwl_{};
        Scalar connateIswl_{};

        int root_{0};
        bool isRoot_{false};

        void runCellChecks(const int cellIdx);

        void collectFailures(const Parallel::Communication& comm);

        std::string formatCell(const std::size_t globalCell) const;
    };

} // namespace Opm::Satfunc::PhaseChecks

#endif // HYSTERESIS_CONSISTENCY_CHECKS_HPP_INCLUDED
