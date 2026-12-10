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
/*!
 * \file
 *
 * \copydoc Opm::FIBlackOilModel
 */
#ifndef FI_BLACK_OIL_MODEL_HPP
#define FI_BLACK_OIL_MODEL_HPP

#include <opm/models/blackoil/blackoilmodel.hh>
#include <opm/models/utils/propertysystem.hh>

#include <opm/common/ErrorMacros.hpp>

#include <opm/grid/CpGrid.hpp>
#include <opm/grid/utility/ElementChunks.hpp>

#include <opm/models/parallel/threadmanager.hpp>
#include <opm/simulators/utils/DeferredLoggingErrorHelpers.hpp>

#include <opm/material/fluidmatrixinteractions/EclMultiplexerMaterialParams.hpp>

#if HAVE_CUDA
#include <opm/simulators/linalg/TrueImpesWeights.hpp>
#if USE_HIP
#include <opm/simulators/linalg/gpuistl_hip/GpuBlackoilIntensiveQuantitiesDispatcher.hpp>
#include <opm/simulators/linalg/gpuistl_hip/GpuBlackoilNohystIntensiveQuantities.hpp>
#include <opm/simulators/linalg/gpuistl_hip/GpuFlowGasWaterEnergyBridge.hpp>
#else
#include <opm/simulators/linalg/gpuistl/GpuBlackoilIntensiveQuantitiesDispatcher.hpp>
#include <opm/simulators/linalg/gpuistl/GpuBlackoilNohystIntensiveQuantities.hpp>
#include <opm/simulators/linalg/gpuistl/GpuFlowGasWaterEnergyBridge.hpp>
#endif
#include <memory>
#include <mutex>
#include <string>
#include <variant>
#endif

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <optional>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace Opm::Parameters {

struct ExperimentalAssembleReservoirOnGpu {
    static constexpr bool value = false;
};

} // namespace Opm::Parameters

namespace Opm {

template <typename TypeTag>
class FIBlackOilModel : public BlackOilModel<TypeTag>
{
    using ParentType = BlackOilModel<TypeTag>;
    using Simulator = GetPropType<TypeTag, Properties::Simulator>;
    using IntensiveQuantities = GetPropType<TypeTag, Properties::IntensiveQuantities>;
    using BlockPrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using ElementContext = GetPropType<TypeTag, Properties::ElementContext>;
    using ThreadManager = GetPropType<TypeTag, Properties::ThreadManager>;
    using GridView = GetPropType<TypeTag, Properties::GridView>;
    using Element = typename GridView::template Codim<0>::Entity;
    using ElementIterator = typename GridView::template Codim<0>::Iterator;
    enum {
        numEq = getPropValue<TypeTag, Properties::NumEq>(),
        historySize = getPropValue<TypeTag, Properties::TimeDiscHistorySize>(),
    };

    // The chunked and threaded iteration over elements in this class assumes that the number
    // and order of elements is fixed, and is therefore constrained to only work with CpGrid.
    // For example, ALUGrid supports refinement and can not assume that.
    static constexpr bool gridIsUnchanging =
        std::is_same_v<GetPropType<TypeTag, Properties::Grid>, Dune::CpGrid>;

    static constexpr bool avoidElementContext = getPropValue<TypeTag, Properties::AvoidElementContext>();

public:
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;

    explicit FIBlackOilModel(Simulator& simulator)
        : BlackOilModel<TypeTag>(simulator)
        , element_chunks_(this->gridView_,
                          Dune::Partitions::all,
                          ThreadManager::maxThreads())
    {
        if constexpr (gridIsUnchanging) {
            interior_element_chunks_.emplace(this->gridView_,
                                             Dune::Partitions::interior,
                                             ThreadManager::maxThreads());
        }
#if HAVE_CUDA
        const bool computePropertiesOnGpu =
            Parameters::Get<Parameters::ExperimentalComputePropertiesOnGpu>(
                /*errorIfNotRegistered=*/false);
        if constexpr (gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value) {
            useGpuReservoirAssembly_ = Parameters::Get<Parameters::ExperimentalAssembleReservoirOnGpu>();
            if (useGpuReservoirAssembly_ && !computePropertiesOnGpu) {
                OPM_THROW(std::invalid_argument,
                          "GPU reservoir assembly requires --experimental-compute-properties-on-gpu=true");
            }
        } else if (Parameters::Get<Parameters::ExperimentalAssembleReservoirOnGpu>(
                       /*errorIfNotRegistered=*/false)) {
            OPM_THROW(std::invalid_argument,
                      "--experimental-assemble-reservoir-on-gpu is only supported for non-hysteretic three-phase black oil");
        }
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value
                      || gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value) {
            useGpuIntensiveQuantitiesDispatcher_ = computePropertiesOnGpu;
            if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
                OPM_ERROR_IF(useGpuIntensiveQuantitiesDispatcher_ && this->enableThermodynamicHints_,
                             "--enable-thermodynamic-hints=true is unsupported with "
                             "--experimental-compute-properties-on-gpu=true.");
            }
            // NLDD updates the intensive quantities per domain on the CPU,
            // which would mix CPU and GPU results within one run.
            if (useGpuIntensiveQuantitiesDispatcher_
                && Parameters::Get<Parameters::NonlinearSolver>() == std::string("nldd")) {
                OPM_THROW(std::invalid_argument,
                          "--experimental-compute-properties-on-gpu=true is not supported "
                          "with --nonlinear-solver=nldd");
            }
        }
        else if (computePropertiesOnGpu) {
            OPM_THROW(std::invalid_argument,
                      "--experimental-compute-properties-on-gpu=true is not supported "
                      "by the model this deck selects");
        }
#endif

        // Without the cache, only a model whose intensiveQuantities() returns by value works.
        using Model = GetPropType<TypeTag, Properties::Model>;
        using Result = decltype(std::declval<const Model&>().intensiveQuantities(0u, 0u));
        if (std::is_reference_v<Result> && !this->enableIntensiveQuantityCache_) {
            OPM_THROW(std::invalid_argument,
                      "--enable-intensive-quantity-cache=false is not supported "
                      "by this simulator.");
        }
    }

    static void registerParameters()
    {
        ParentType::registerParameters();
#if HAVE_CUDA
        // Registered for every TypeTag: flow parses the command line with a
        // placeholder TypeTag before it selects the model, and aborts on
        // parameters that TypeTag does not know.
        Parameters::Register<Parameters::ExperimentalAssembleReservoirOnGpu>
            ("Experimental: assemble the non-hysteretic three-phase reservoir on the GPU.");
        Parameters::Register<Parameters::ExperimentalComputePropertiesOnGpu>
            ("Experimental: compute the intensive quantities on the GPU. Supported "
             "for CO2STORE (gas-water with energy) and for three-phase black-oil "
             "with live oil (PVTO), dry gas (PVDG) or wet gas (PVTG with VAPOIL), "
             "and PVTW water on one MPI process. Three-phase black-oil supports "
             "endpoint scaling (ENDSCALE, SCALECRS) and SWATINIT, but not "
             "hysteresis. Other decks are rejected at initialization.");
#endif
    }

    bool useGpuReservoirAssembly() const
    {
#if HAVE_CUDA
        if constexpr (gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value) {
            return useGpuReservoirAssembly_;
        }
#endif
        return getPropValue<TypeTag, Properties::RunAssemblyOnGpu>();
    }

#if HAVE_CUDA
    const auto& nohystGpuProperties() const
        requires gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value
    {
        if (!gpuNohystIntensiveQuantities_) {
            OPM_THROW(std::logic_error, "GPU reservoir assembly requires initialized properties");
        }
        return *gpuNohystIntensiveQuantities_;
    }
#endif

    // Publish host mirrors once before a read-only output traversal.
    // The callback must join all workers before returning.
    template <class Func>
    void withHostStateForOutput(unsigned timeIdx, Func&& func) const
    {
#if HAVE_CUDA
        if constexpr (gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value) {
            ensureHostIntensiveQuantities(timeIdx);
        }
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (gpuIntensiveQuantitiesDispatcher_ && gpuIntensiveQuantitiesDispatcher_->hasBridge()
                && gpuIntensiveQuantitiesDispatcher_->bridge().hasPrimaryVariables(timeIdx)
                && gpuIntensiveQuantitiesDispatcher_->bridge().hasIntensiveQuantities(timeIdx)) {
                assert(!hostOutputTimeIdx_);
                ensureHostPrimaryVariables(timeIdx);
                prepareHostIntensiveQuantities(timeIdx);
                struct Scope {
                    std::optional<unsigned>& slot;
                    ~Scope() { slot.reset(); }
                } scope{hostOutputTimeIdx_};
                hostOutputTimeIdx_ = timeIdx;
                std::forward<Func>(func)();
                return;
            }
        }
#endif
        std::forward<Func>(func)();
    }

    using ParentType::globalResidual;

    auto globalResidual(GetPropType<TypeTag, Properties::GlobalEqVector>& destination,
                        const GetPropType<TypeTag, Properties::SolutionVector>& value) const
    {
#if HAVE_CUDA
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (gpuIntensiveQuantitiesDispatcher_ && gpuIntensiveQuantitiesDispatcher_->hasBridge()) {
                const auto original = this->solution(0);
                this->mutableSolution(0) = value;
                markHostPrimaryVariablesModified(0);
                const auto restore = [&]() {
                    this->mutableSolution(0) = original;
                    markHostPrimaryVariablesModified(0);
                    invalidateAndUpdateIntensiveQuantities(0);
                };
                try {
                    invalidateAndUpdateIntensiveQuantities(0);
                    const auto result = ParentType::globalResidual(destination);
                    restore();
                    return result;
                } catch (...) {
                    restore();
                    throw;
                }
            }
        }
#endif
        return ParentType::globalResidual(destination, value);
    }

    // Reuse interior iterators on the fixed CpGrid. Rebuild them for grids
    // whose element iterators can be invalidated by adaptation.
    template <class Func>
    void withInteriorElementChunks(Func&& func) const
    {
        if constexpr (gridIsUnchanging) {
            std::forward<Func>(func)(*interior_element_chunks_);
        } else {
            // A changing grid invalidates stored element iterators.
            const auto chunks = ElementChunks(this->simulator_.gridView(),
                                              Dune::Partitions::interior,
                                              ThreadManager::maxThreads());
            std::forward<Func>(func)(chunks);
        }
    }

    template <class Func>
    bool withSparseHostStateForBlockOutput(unsigned timeIdx,
                                           const std::vector<unsigned>& cells,
                                           Func&& func) const
    {
#if HAVE_CUDA
        if constexpr (gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value) {
            if (timeIdx == 0 && useGpuReservoirAssembly_ && gpuNohystIntensiveQuantities_) {
                for (const auto cell : cells) {
                    ensureHostIntensiveQuantities(timeIdx, cell);
                }
                std::forward<Func>(func)();
                return true;
            }
        }
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (timeIdx == 0 && gpuIntensiveQuantitiesDispatcher_
                && gpuIntensiveQuantitiesDispatcher_->hasIntensiveQuantities(timeIdx)) {
                assert(!hostOutputTimeIdx_);
                std::vector<BlockPrimaryVariables*> primaryDestinations;
                std::vector<IntensiveQuantities*> intensiveDestinations;
                primaryDestinations.reserve(cells.size());
                intensiveDestinations.reserve(cells.size());
                for (const unsigned cell : cells) {
                    primaryDestinations.push_back(&this->mutableSolution(timeIdx)[cell]);
                    intensiveDestinations.push_back(&this->intensiveQuantityCache_[timeIdx][cell]);
                }
                gpuIntensiveQuantitiesDispatcher_->materializeHostBlockState(
                    timeIdx, cells.data(), primaryDestinations.data(),
                    intensiveDestinations.data(), cells.size());
                for (const unsigned cell : cells) {
                    this->setIntensiveQuantitiesCacheEntryValidity(cell, timeIdx, true);
                }
                struct Scope {
                    std::optional<unsigned>& slot;
                    ~Scope() { slot.reset(); }
                } scope{hostOutputTimeIdx_};
                hostOutputTimeIdx_ = timeIdx;
                std::forward<Func>(func)();
                return true;
            }
        }
#endif
        return false;
    }

    template <class Func>
    bool withBlackoilReportCells(bool dryReport, Func&& func) const
    {
#if HAVE_CUDA
        if constexpr (gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value) {
            if (nohystHostIqPending_[0].load(std::memory_order_acquire)) {
                if (dryReport) {
                    std::forward<Func>(func)(gpuNohystIntensiveQuantities_->dryReportCells());
                } else {
                    std::forward<Func>(func)(gpuNohystIntensiveQuantities_->reportCells());
                }
                return true;
            }
        }
#endif
        return false;
    }

    template <class Func>
    bool withCompactFipForOutput(Func&& func) const
    {
#if HAVE_CUDA
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
            if (FluidSystem::phaseIsActive(FluidSystem::oilPhaseIdx)) {
                return false;
            }
            if (gpuIntensiveQuantitiesDispatcher_ && gpuIntensiveQuantitiesDispatcher_->hasIntensiveQuantities(0)) {
                auto records = gpuIntensiveQuantitiesDispatcher_->compactFipCells();
                std::forward<Func>(func)(records);
                return true;
            }
        }
#endif
        return false;
    }

    void invalidateAndUpdateIntensiveQuantities(unsigned timeIdx) const
    {
        if (!this->enableIntensiveQuantityCache_) {
            return;
        }
        this->invalidateIntensiveQuantitiesCache(timeIdx);
        if constexpr (gridIsUnchanging) {
#if HAVE_CUDA
            // Before the avoidElementContext branch, which returns. The GPU
            // problem only holds the current time level, so timeIdx != 0
            // (restart load) stays on the CPU.
            if constexpr (gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value) {
                if (timeIdx == 1 && useGpuReservoirAssembly_ && gpuNohystIntensiveQuantities_) {
                    nohystHostIqPending_[1].store(false, std::memory_order_release);
                    gpuNohystIntensiveQuantities_->invalidatePrevious();
                }
                if (useGpuIntensiveQuantitiesDispatcher_ && timeIdx == 0) {
                    if (!gpuNohystIntensiveQuantities_) {
                        gpuNohystIntensiveQuantities_ =
                            std::make_unique<gpuistl::GpuBlackoilNohystIntensiveQuantities<TypeTag>>();
                    }
                    auto& cache = this->intensiveQuantityCache_[timeIdx];
                    nohystHostIqPending_[0].store(false, std::memory_order_release);
                    nohystSparseReads_[0] = 0;
                    const bool resident = useGpuReservoirAssembly_ && !cache.empty();
                    gpuNohystIntensiveQuantities_->update(this->simulator_.problem(),
                                                          this->solution(timeIdx),
                                                          resident ? std::span<IntensiveQuantities>{}
                                                                   : std::span<IntensiveQuantities>{cache},
                                                          timeIdx);
                    if (resident) {
                        // Well assembly consumes full IQs at scattered completions. Publish
                        // those cells together before the first per-cell cache lookup.
                        std::vector<unsigned> cells;
                        for (const auto& well : this->simulator_.problem().wellModel().localWellPerforations()) {
                            for (const auto& perf : well) {
                                cells.push_back(perf.cell_index);
                            }
                        }
                        gpuNohystIntensiveQuantities_->materializeWellCells(cells, cache);
                        for (const auto cell : cells) {
                            this->intensiveQuantityCacheUpToDate_[0][cell] = 1;
                        }
                    }
                    nohystHostIqPending_[0].store(resident, std::memory_order_release);
                    if (!resident) {
                        std::ranges::fill(this->intensiveQuantityCacheUpToDate_[timeIdx], 1);
                    }
                    return;
                }
            }
            if constexpr (Opm::gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value)
            {
                if (useGpuIntensiveQuantitiesDispatcher_ && timeIdx == 0) {
                    if constexpr (getPropValue<TypeTag, Properties::EnableDiffusion>()
                        || getPropValue<TypeTag, Properties::EnableDispersion>()) {
                        OPM_THROW(std::logic_error,
                                  "GPU intensive quantities dispatcher does not support diffusion or dispersion");
                    }
                    hostDownload_.at(timeIdx).reset();
                    runGpuIntensiveQuantitiesDispatcher_(timeIdx);
                    resetHostDownload_(timeIdx);
                    // Without a device model view, assembly consumes the host cache.
                    if (!getPropValue<TypeTag, Properties::RunAssemblyOnGpu>() || !hasGpuPropertyAssemblyBridge()) {
                        prepareHostIntensiveQuantities(timeIdx);
                    }
                    return;
                }
            }
#endif
            if constexpr (avoidElementContext) {
                updateCachedIntQuants(timeIdx);
                return;
            }
            OPM_BEGIN_PARALLEL_TRY_CATCH();
#ifdef _OPENMP
#pragma omp parallel for
#endif
            for (std::size_t ci = 0; ci < element_chunks_.size(); ++ci) {
                const auto& chunk = element_chunks_[ci];
                ElementContext elemCtx(this->simulator_);
                for (const auto& elem : chunk) {
                    elemCtx.updatePrimaryStencil(elem);
                    elemCtx.updatePrimaryIntensiveQuantities(timeIdx);
                }
            }
            OPM_END_PARALLEL_TRY_CATCH("invalidateAndUpdateIntensiveQuantities: state error",
                                       this->simulator_.vanguard().grid().comm());
        } else {
            // Grid is possibly refined or otherwise changed between calls.
            ElementContext elemCtx(this->simulator_);
            for (const auto& elem : elements(this->gridView_)) {
                elemCtx.updatePrimaryStencil(elem);
                elemCtx.updatePrimaryIntensiveQuantities(timeIdx);
            }
        }
    }

    void invalidateAndUpdateIntensiveQuantitiesOverlap(unsigned timeIdx) const
    {
        if (!this->enableIntensiveQuantityCache_) {
            return;
        }
        // loop over all elements
        ThreadedEntityIterator<GridView, /*codim=*/0> threadedElemIt(this->gridView_);
        OPM_BEGIN_PARALLEL_TRY_CATCH()
#ifdef _OPENMP
#pragma omp parallel
#endif
        {
            ElementContext elemCtx(this->simulator_);
            auto elemIt = threadedElemIt.beginParallel();
            for (; !threadedElemIt.isFinished(elemIt); elemIt = threadedElemIt.increment()) {
                if (elemIt->partitionType() != Dune::OverlapEntity) {
                    continue;
                }
                const Element& elem = *elemIt;
                elemCtx.updatePrimaryStencil(elem);
                // Mark cache for this element as invalid.
                const std::size_t numPrimaryDof = elemCtx.numPrimaryDof(timeIdx);
                for (unsigned dofIdx = 0; dofIdx < numPrimaryDof; ++dofIdx) {
                    const unsigned globalIndex = elemCtx.globalSpaceIndex(dofIdx, timeIdx);
                    this->setIntensiveQuantitiesCacheEntryValidity(globalIndex, timeIdx, false);
                }
                // Update for this element.
                elemCtx.updatePrimaryIntensiveQuantities(/*timeIdx=*/0);
            }
        }
        OPM_END_PARALLEL_TRY_CATCH("InvalideAndUpdateIntensiveQuantitiesOverlap: state error",
                                   this->simulator_.vanguard().grid().comm());
    }

    template <class GridSubDomain>
    void invalidateAndUpdateIntensiveQuantities(unsigned timeIdx, const GridSubDomain& gridSubDomain) const
    {
        if (!this->enableIntensiveQuantityCache_) {
            return;
        }
        // loop over all elements in the subdomain
        using GridViewType = decltype(gridSubDomain.view);
        ThreadedEntityIterator<GridViewType, /*codim=*/0> threadedElemIt(gridSubDomain.view);
#ifdef _OPENMP
#pragma omp parallel
#endif
        {
            ElementContext elemCtx(this->simulator_);
            auto elemIt = threadedElemIt.beginParallel();
            for (; !threadedElemIt.isFinished(elemIt); elemIt = threadedElemIt.increment()) {
                if (elemIt->partitionType() != Dune::InteriorEntity) {
                    continue;
                }
                const Element& elem = *elemIt;
                elemCtx.updatePrimaryStencil(elem);
                // Mark cache for this element as invalid.
                const std::size_t numPrimaryDof = elemCtx.numPrimaryDof(timeIdx);
                for (unsigned dofIdx = 0; dofIdx < numPrimaryDof; ++dofIdx) {
                    const unsigned globalIndex = elemCtx.globalSpaceIndex(dofIdx, timeIdx);
                    this->setIntensiveQuantitiesCacheEntryValidity(globalIndex, timeIdx, false);
                }
                // Update for this element.
                elemCtx.updatePrimaryIntensiveQuantities(/*timeIdx=*/0);
            }
        }
    }

    /*!
     * \brief Called by the update() method if it was
     *        unsuccessful. This is primary a hook which the actual
     *        model can overload.
     */
    void updateFailed()
    {
#if HAVE_CUDA
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (gpuIntensiveQuantitiesDispatcher_ && gpuIntensiveQuantitiesDispatcher_->hasBridge()
                && gpuIntensiveQuantitiesDispatcher_->bridge().hasPrimaryVariables(1)) {
                gpuIntensiveQuantitiesDispatcher_->bridge().restorePreviousSolution();
                evaluateResidentProperties(0);
                return;
            }
        }
#endif
        // Prevent the CPU rollback from reloading IQs from the rejected step.
        this->markHostPrimaryVariablesModified(/*timeIdx=*/0);
        ParentType::updateFailed();
    }

    // standard flow
    const IntensiveQuantities& intensiveQuantities(unsigned globalIdx, unsigned timeIdx) const
    {
        if (!this->enableIntensiveQuantityCache_) [[unlikely]] {
            throwIntensiveQuantityError_(true);
        }

        assert(timeIdx < this->cachedIntensiveQuantityHistorySize());
        const auto* intquant = this->cachedIntensiveQuantities(globalIdx, timeIdx);
        if (!intquant) [[unlikely]] {
            throwIntensiveQuantityError_(false);
        }
        return *intquant;
    }

    // Sparse source evaluation should not materialize the entire device cache.
    // Ordinary grid traversals retain the bulk materialization path below.
    const IntensiveQuantities& intensiveQuantitiesForSource(unsigned globalIdx,
                                                           unsigned timeIdx) const
    {
#if HAVE_CUDA
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (timeIdx < hostDownload_.size() && hostDownload_[timeIdx]) {
                if (!ParentType::cachedIntensiveQuantities(globalIdx, timeIdx)) {
                    gpuIntensiveQuantitiesDispatcher_->materializeHostIntensiveQuantity(
                        timeIdx, globalIdx, this->intensiveQuantityCache_[timeIdx][globalIdx]);
                    this->setIntensiveQuantitiesCacheEntryValidity(globalIdx, timeIdx, true);
                }
                return *ParentType::cachedIntensiveQuantities(globalIdx, timeIdx);
            }
        }
#endif
        return intensiveQuantities(globalIdx, timeIdx);
    }

#if HAVE_CUDA
    void prepareHostIntensiveQuantitiesForSources(unsigned timeIdx,
                                                  const std::vector<unsigned>& indices) const
    {
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (indices.empty() || timeIdx >= hostDownload_.size() || !hostDownload_[timeIdx]) {
                return;
            }
            std::vector<unsigned> missing;
            std::vector<IntensiveQuantities*> destinations;
            missing.reserve(indices.size());
            destinations.reserve(indices.size());
            for (const unsigned cell : indices) {
                if (ParentType::cachedIntensiveQuantities(cell, timeIdx) == nullptr) {
                    missing.push_back(cell);
                    destinations.push_back(&this->intensiveQuantityCache_[timeIdx][cell]);
                }
            }
            if (missing.empty()) { return; }
            gpuIntensiveQuantitiesDispatcher_->materializeHostSourceIntensiveQuantities(
                timeIdx, missing.data(), destinations.data(), missing.size());
            for (const unsigned cell : missing) {
                this->setIntensiveQuantitiesCacheEntryValidity(cell, timeIdx, true);
            }
        }
    }
#endif

private:
    // Out of line so the accessor above stays small enough to inline in the assembly loop.
    [[noreturn]] static void throwIntensiveQuantityError_(bool cacheDisabled)
    {
        if (cacheDisabled) {
            OPM_THROW(std::logic_error,
                      "Intensive quantity cache is disabled; "
                      "use --enable-intensive-quantity-cache=true");
        }
        OPM_THROW(std::logic_error, "Intensive quantites need to be updated in code");
    }

public:
#if HAVE_CUDA
    const IntensiveQuantities* thermodynamicHint(unsigned globalIdx, unsigned timeIdx) const
    {
        if constexpr (gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value) {
            if (this->enableThermodynamicHints_) {
                ensureHostIntensiveQuantities(timeIdx, globalIdx);
            }
        }
        return ParentType::thermodynamicHint(globalIdx, timeIdx);
    }

    const auto& intensiveQuantityCache() const
    {
        if constexpr (gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value) {
            for (unsigned slot = 0; slot < this->cachedIntensiveQuantityHistorySize(); ++slot) {
                ensureHostIntensiveQuantities(slot);
            }
        }
        return ParentType::intensiveQuantityCache();
    }

    const auto& intensiveQuantityCache(unsigned timeIdx) const
        requires gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value
    {
        ensureHostIntensiveQuantities(timeIdx);
        return this->intensiveQuantityCache_[timeIdx];
    }

    const IntensiveQuantities* cachedIntensiveQuantities(unsigned globalIdx, unsigned timeIdx) const
    {
        if (hostOutputTimeIdx_ != timeIdx) {
            ensureHostIntensiveQuantities(timeIdx, globalIdx);
            downloadHostIntensiveQuantities_(timeIdx);
        }
        return ParentType::cachedIntensiveQuantities(globalIdx, timeIdx);
    }

    // Called before a host traversal, while the caller has exclusive access.
    // Finish any pending download here so workers only read the host cache.
    void prepareHostIntensiveQuantities(unsigned timeIdx) const
    {
        ensureHostIntensiveQuantities(timeIdx);
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (timeIdx < hostDownload_.size() && hostDownload_[timeIdx]) {
                downloadHostIntensiveQuantities_(timeIdx);
                hostDownload_[timeIdx].reset();
            }
        }
    }

    void ensureHostIntensiveQuantities(unsigned timeIdx,
                                      std::optional<unsigned> globalIdx = std::nullopt) const
    {
        if (hostOutputTimeIdx_ == timeIdx) {
            return;
        }
        if constexpr (gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value) {
            if (timeIdx >= nohystHostIqPending_.size() || !nohystHostIqPending_[timeIdx].load(std::memory_order_acquire)) {
                return;
            }
            std::lock_guard<std::mutex> lock(gpuHostIntensiveQuantitiesMutex_);
            auto& valid = this->intensiveQuantityCacheUpToDate_[timeIdx];
            auto cache = std::span<IntensiveQuantities>{this->intensiveQuantityCache_[timeIdx]};
            // Wells generally touch only their perforations. A short contiguous
            // download amortizes a copy for nearby cells. Output requests all cells.
            constexpr std::size_t tile = 64;
            if (globalIdx && valid[*globalIdx]) { return; }
            // Some optional consumers traverse the grid one cell at a time.
            // Switch to bulk publication once a traversal has missed the
            // host cache across at least 1/64 of the tiles (at least 64 calls).
            const bool sparse = globalIdx && ++nohystSparseReads_[timeIdx]
                <= std::max<std::size_t>(64, cache.size() / (64 * tile));
            const auto first = sparse ? (*globalIdx / tile) * tile : 0;
            const auto last = sparse ? std::min(first + tile, cache.size()) : cache.size();
            // When most cells are missing, one contiguous transfer avoids many
            // short copies around scattered perforations. Preserve valid host entries.
            if (!sparse && std::ranges::count(valid, 0) > static_cast<std::ptrdiff_t>(cache.size() / 2)) {
                gpuNohystIntensiveQuantities_->materialize(0, cache, timeIdx, valid);
                std::ranges::fill(valid, 1);
                nohystHostIqPending_[timeIdx].store(false, std::memory_order_release);
                return;
            }
            for (auto cell = first; cell < last;) {
                if (valid[cell]) { ++cell; continue; }
                const auto begin = cell;
                while (cell < last && !valid[cell]) { ++cell; }
                gpuNohystIntensiveQuantities_->materialize(begin, cache.subspan(begin, cell - begin), timeIdx);
                std::fill(valid.begin() + begin, valid.begin() + cell, 1);
            }
            if (!sparse) {
                nohystHostIqPending_[timeIdx].store(false, std::memory_order_release);
            }
            return;
        }
    }

    bool gpuIntensiveQuantitiesEnabled() const
    {
        return useGpuIntensiveQuantitiesDispatcher_;
    }

    void ensureHostPrimaryVariables(unsigned timeIdx) const
    {
        if (hostOutputTimeIdx_ == timeIdx) {
            return;
        }
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (!gpuIntensiveQuantitiesDispatcher_ || !gpuIntensiveQuantitiesDispatcher_->hasBridge()) {
                return;
            }
            std::lock_guard<std::mutex> lock(gpuHostPrimaryVariablesMutex_);
            auto& bridge = gpuIntensiveQuantitiesDispatcher_->bridge();
            if (bridge.hasPrimaryVariables(timeIdx)) {
                bridge.materializeHostPrimaryVariables(timeIdx, this->mutableSolution(timeIdx));
            }
        }
    }

    void markHostPrimaryVariablesModified(unsigned timeIdx) const
    {
        assert(!hostOutputTimeIdx_);
        if constexpr (gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value) {
            if (timeIdx < nohystHostIqPending_.size()) {
                // Rollback and restart edits supersede the respective device generation.
                nohystHostIqPending_[timeIdx].store(false, std::memory_order_release);
                if (timeIdx == 1 && gpuNohystIntensiveQuantities_) {
                    gpuNohystIntensiveQuantities_->invalidatePrevious();
                }
            }
        }
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (gpuIntensiveQuantitiesDispatcher_ && gpuIntensiveQuantitiesDispatcher_->hasBridge()) {
                gpuIntensiveQuantitiesDispatcher_->bridge().invalidateHostEditedPrimaryVariables(timeIdx);
            }
        }
    }

    template<class T = TypeTag>
    auto& gpuNewtonDispatcher()
    {
        static_assert(gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<T>::value);
        return *gpuIntensiveQuantitiesDispatcher_;
    }

    void evaluateResidentProperties(unsigned timeIdx) const
    {
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            this->invalidateIntensiveQuantitiesCache(timeIdx);
            gpuIntensiveQuantitiesDispatcher_->evaluateResident(timeIdx);
            resetHostDownload_(timeIdx);
        }
    }

    void reportGpuNewtonTransfers() const
    {
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (gpuIntensiveQuantitiesDispatcher_) {
                gpuIntensiveQuantitiesDispatcher_->reportTransferCounters();
            }
        }
    }

    bool hasGpuPropertyAssemblyBridge() const
    {
        if constexpr (Opm::gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            return useGpuIntensiveQuantitiesDispatcher_ && gpuIntensiveQuantitiesDispatcher_
                   && gpuIntensiveQuantitiesDispatcher_->hasDeviceModelView();
        }
        return false;
    }

    bool computeGpuTrueImpesWeights(gpuistl::GpuVector<Scalar>& weights,
                                    Amg::TrueImpesMethod method, Scalar timeStepSize) const
    {
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (useGpuIntensiveQuantitiesDispatcher_) {
                if (this->gridView_.comm().size() != 1) {
                    OPM_THROW(std::logic_error, "Resident true-IMPES weights require a single MPI rank");
                }
                if (!hasGpuPropertyAssemblyBridge()) {
                    OPM_THROW(std::logic_error, "Resident true-IMPES weights require a current GPU property bridge");
                }
                if (method == Amg::TrueImpesMethod::Analytic) {
                    gpuIntensiveQuantitiesDispatcher_->computeAnalyticWeights(weights);
                } else {
                    gpuIntensiveQuantitiesDispatcher_->computeTrueImpesWeights(weights, timeStepSize);
                }
                return true;
            }
        }
        if constexpr (gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value) {
            if (method == Amg::TrueImpesMethod::Analytic && useGpuIntensiveQuantitiesDispatcher_
                && gpuNohystIntensiveQuantities_) {
                return gpuNohystIntensiveQuantities_->analyticWeights(weights.data(), weights.dim());
            }
        }
        return false;
    }

    template <class T = TypeTag>
    std::enable_if_t<Opm::gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<T>::value,
                     const typename Opm::gpuistl::GpuBlackoilIntensiveQuantitiesDispatcher<T>::Bridge&>
    gpuPropertyAssemblyBridge() const
    {
        if (!hasGpuPropertyAssemblyBridge()) {
            OPM_THROW(std::logic_error, "GPU property/assembly bridge has no valid device IQ model");
        }
        return gpuIntensiveQuantitiesDispatcher_->bridge();
    }
#endif

    void shiftIntensiveQuantityCache(unsigned numSlots = 1)
    {
#if HAVE_CUDA
        if constexpr (gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value) {
            if (numSlots == 1 && useGpuReservoirAssembly_ && gpuNohystIntensiveQuantities_) {
                const bool copyHistory = this->cachedIntensiveQuantityHistorySize() > 1 &&
                    !(this->enableStorageCache() && this->simulator_.problem().recycleFirstIterationStorage());
                const bool defer = copyHistory && this->cachedIntensiveQuantityHistorySize() == 2 &&
                    nohystHostIqPending_[0].load(std::memory_order_acquire);
                if (!copyHistory) {
                    // The host slot survives a recycling step; release its device backing first.
                    ensureHostIntensiveQuantities(1);
                }
                gpuNohystIntensiveQuantities_->advanceTimeLevel(defer);
                if (defer) {
                    // The accepted device generation now owns the previous state. Keep
                    // primary-variable and storage shifts in the usual parent implementation.
                    this->invalidateIntensiveQuantitiesCache(1);
                    nohystSparseReads_[1] = 0;
                    nohystHostIqPending_[1].store(true, std::memory_order_release);
                    return;
                }
                if (copyHistory) {
                    ensureHostIntensiveQuantities(0);
                    nohystHostIqPending_[1].store(false, std::memory_order_release);
                }
            }
        }
#endif
        ParentType::shiftIntensiveQuantityCache(numSlots);
    }

    void advanceTimeLevel()
    {
#if HAVE_CUDA
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (gpuIntensiveQuantitiesDispatcher_ && gpuIntensiveQuantitiesDispatcher_->hasBridge()
                && gpuIntensiveQuantitiesDispatcher_->bridge().hasPrimaryVariables(0)) {
                gpuIntensiveQuantitiesDispatcher_->bridge().advanceTimeLevel();
                this->shiftStorageCache(1);
                this->shiftIntensiveQuantityCache(1);
                resetHostDownload_(/*timeIdx=*/1);
                return;
            }
        }
#endif
        ParentType::advanceTimeLevel();
#if HAVE_CUDA
        if constexpr (Opm::gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (gpuIntensiveQuantitiesDispatcher_) {
                gpuIntensiveQuantitiesDispatcher_->advanceTimeLevel();
                resetHostDownload_(/*timeIdx=*/1);
            }
        }
#endif
    }

protected:

    template <EclMultiplexerApproach ApproachArg>
    using EMD = EclMultiplexerDispatch<ApproachArg>;

    void updateCachedIntQuants(const unsigned timeIdx) const
    {
        // Runtime dispatch on three-phase approach to compile-time fixed approach.
        switch (this->simulator_.problem().materialLawManager().threePhaseApproach()) {
        case EclMultiplexerApproach::Stone1:
            updateCachedIntQuants1<EclMultiplexerDispatch<EclMultiplexerApproach::Stone1>>(timeIdx);
            break;

        case EclMultiplexerApproach::Stone2:
            updateCachedIntQuants1<EMD<EclMultiplexerApproach::Stone2>>(timeIdx);
            break;

        case EclMultiplexerApproach::Default:
            updateCachedIntQuants1<EMD<EclMultiplexerApproach::Default>>(timeIdx);
            break;

        case EclMultiplexerApproach::TwoPhase:
            updateCachedIntQuants1<EMD<EclMultiplexerApproach::TwoPhase>>(timeIdx);
            break;

        case EclMultiplexerApproach::OnePhase:
            updateCachedIntQuants1<EMD<EclMultiplexerApproach::OnePhase>>(timeIdx);
            break;
        }
    }

    template <class EMDArg>
    void updateCachedIntQuants1(const unsigned timeIdx) const
    {
        // Runtime dispatch on using piecewise linear saturation curves to compile-time fixed approach.
        if (this->simulator_.problem().materialLawManager().satCurveIsAllPiecewiseLinear()) {
            using PL = SatCurveMultiplexerDispatch<SatCurveMultiplexerApproach::PiecewiseLinear>;
            updateCachedIntQuantsLoop<EMDArg, PL>(timeIdx);
        } else {
            // TODO: Might want to set LET here, but need to check if partial use of LET is possible.
            updateCachedIntQuantsLoop<EMDArg>(timeIdx);
        }
    }


    template <class ...Args>
    void updateCachedIntQuantsLoop(const unsigned timeIdx) const
    {
        const auto& elementMapper = this->simulator_.model().elementMapper();
#ifdef _OPENMP
#pragma omp parallel for
#endif
        for (std::size_t ci = 0; ci < element_chunks_.size(); ++ci) {
            const auto& chunk = element_chunks_[ci];
            for (const auto& elem : chunk) {
                this->template updateSingleCachedIntQuantUnchecked<Args...>(elementMapper.index(elem), timeIdx);
            }
        }
    }

    template <class ...Args>
    void updateSingleCachedIntQuantUnchecked(const unsigned globalIdx, const unsigned timeIdx) const
    {
        // Get the cached data.
        auto& intquant = this->intensiveQuantityCache_[timeIdx][globalIdx];
        // Update it.
        intquant.template update<Args...>(this->simulator_.problem(), this->solution(timeIdx)[globalIdx], globalIdx, timeIdx);
        // Set the up-to-date flag.
        this->intensiveQuantityCacheUpToDate_[timeIdx][globalIdx] = 1;
    }

    ElementChunks<GridView, Dune::Partitions::All> element_chunks_;
    std::optional<ElementChunks<GridView, Dune::Partitions::Interior>> interior_element_chunks_;

#if HAVE_CUDA
    bool useGpuReservoirAssembly_ = false;
    bool useGpuIntensiveQuantitiesDispatcher_{false};
    using GpuDispatcherStorage = std::conditional_t<
        Opm::gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value,
        std::unique_ptr<Opm::gpuistl::GpuBlackoilIntensiveQuantitiesDispatcher<TypeTag>>,
        std::monostate>;
    mutable GpuDispatcherStorage gpuIntensiveQuantitiesDispatcher_{};
    // A device update or history shift starts a new generation while there are
    // no readers. Direct host reads can then race to request the same download.
    mutable std::array<std::optional<std::once_flag>, historySize> hostDownload_{};

    void resetHostDownload_(unsigned timeIdx) const
    {
        auto& download = hostDownload_[timeIdx];
        download.reset();
        if (timeIdx < this->cachedIntensiveQuantityHistorySize()
            && !this->intensiveQuantityCache_[timeIdx].empty()
            && std::ranges::any_of(this->intensiveQuantityCacheUpToDate_[timeIdx],
                                   [](auto valid) { return !valid; })
            && gpuIntensiveQuantitiesDispatcher_->hasIntensiveQuantities(timeIdx)) {
            download.emplace();
        }
    }

    void downloadHostIntensiveQuantities_(unsigned timeIdx) const
    {
        if constexpr (gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (timeIdx < hostDownload_.size() && hostDownload_[timeIdx]) {
                std::call_once(*hostDownload_[timeIdx], [&] {
                    gpuIntensiveQuantitiesDispatcher_->materializeHostIntensiveQuantities(
                        timeIdx, this->intensiveQuantityCache_[timeIdx]);
                    std::ranges::fill(this->intensiveQuantityCacheUpToDate_[timeIdx], 1);
                });
            }
        }
    }
    using GpuNohystStorage = std::conditional_t<
        gpuistl::GpuBlackoilNohystIntensiveQuantitiesSupport<TypeTag>::value,
        std::unique_ptr<gpuistl::GpuBlackoilNohystIntensiveQuantities<TypeTag>>,
        std::monostate>;
    [[no_unique_address]] mutable GpuNohystStorage gpuNohystIntensiveQuantities_{};
    mutable std::array<std::atomic<bool>, 2> nohystHostIqPending_{};
    mutable std::array<std::size_t, 2> nohystSparseReads_{};
    mutable std::mutex gpuHostIntensiveQuantitiesMutex_;
    mutable std::mutex gpuHostPrimaryVariablesMutex_;
    mutable std::optional<unsigned> hostOutputTimeIdx_;

    void runGpuIntensiveQuantitiesDispatcher_(const unsigned timeIdx) const
    {
        if constexpr (Opm::gpuistl::GpuBlackoilIntensiveQuantitiesDispatcherSupport<TypeTag>::value) {
            if (!gpuIntensiveQuantitiesDispatcher_) {
                gpuIntensiveQuantitiesDispatcher_ =
                    std::make_unique<
                        Opm::gpuistl::GpuBlackoilIntensiveQuantitiesDispatcher<TypeTag>>();
            }
            const auto& sol = this->solution(timeIdx);
            gpuIntensiveQuantitiesDispatcher_->update(this->simulator_.problem(), sol, timeIdx);
        }
    }
#endif
};

} // namespace Opm

#endif // FI_BLACK_OIL_MODEL_HPP
