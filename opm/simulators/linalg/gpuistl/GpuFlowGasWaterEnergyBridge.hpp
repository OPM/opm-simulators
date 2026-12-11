// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 Equinor ASA

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.
*/
/*!
 * \file
 *
 * \brief Typed owner for the GPU property-evaluation to TPFA-assembly handoff.
 */
#ifndef OPM_GPU_FLOW_GASWATER_ENERGY_BRIDGE_HPP
#define OPM_GPU_FLOW_GASWATER_ENERGY_BRIDGE_HPP

#if HAVE_CUDA

#include <opm/models/blackoil/blackoilintensivequantities.hh>
#include <opm/models/utils/propertysystem.hh>

#include <opm/material/fluidsystems/BlackOilFluidSystem.hpp>
#include <opm/simulators/flow/SimpleFIBlackOilModel.hpp>
#include <opm/simulators/linalg/gpuistl/GpuFlowGasWaterEnergyContract.hpp>
#include <opm/simulators/linalg/gpuistl/detail/gpu_constants.hpp>
#include <opm/simulators/linalg/gpuistl/detail/gpu_memcpy.hpp>
#include <opm/simulators/linalg/gpuistl/gpu_resources.hpp>

#include <array>
#include <memory>
#include <span>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace Opm::gpuistl {

#if OPM_IS_COMPILING_WITH_GPU_COMPILER
template <class T>
__global__ void gatherSourceIntensiveQuantitiesKernel(const T* source,
                                                       const unsigned* indices,
                                                       T* gathered,
                                                       std::size_t count)
{
    const auto i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < count) {
        gathered[i] = source[indices[i]];
    }
}

#endif



/*!
 * \brief Owns the persistent, typed device state shared by GPU IQ evaluation
 *        and TPFA assembly.
 *
 * The bridge retains all allocations backing its views.  It is deliberately
 * model-owned (through the dispatcher) so assembly cannot outlive the IQ
 * cache, fluid-system object, or problem data it consumes.
 */
template <class CpuTypeTag, class DeviceTypeTag>
class GpuFlowGasWaterEnergyBridge
{
    static constexpr unsigned numTimeSlots = 2;

    using CpuPrototypeTypeTag = Properties::TTag::FlowGasWaterEnergyCpuDeviceContract<CpuTypeTag>;
    using Scalar = GetPropType<CpuTypeTag, Properties::Scalar>;
    using Problem = GetPropType<CpuTypeTag, Properties::Problem>;
    using SolutionVector = GetPropType<CpuTypeTag, Properties::SolutionVector>;
    using HostIntensiveQuantities = GetPropType<CpuTypeTag, Properties::IntensiveQuantities>;
    using CpuFluidSystem = GetPropType<CpuTypeTag, Properties::FluidSystem>;

    using DevicePrimaryVariables = GetPropType<DeviceTypeTag, Properties::PrimaryVariables>;
    using DeviceIntensiveQuantities = BlackOilIntensiveQuantities<DeviceTypeTag>;
    using DeviceFluidSystem = GetPropType<DeviceTypeTag, Properties::FluidSystem>;
    using DeviceProblem = GetPropType<DeviceTypeTag, Properties::Problem>;
    using DeviceModelView = SimpleFIBlackOilModel<DeviceTypeTag, gpuistl::GpuView>;

    using DynamicCpuFluidSystem =
        std::remove_reference_t<decltype(CpuFluidSystem::getNonStaticInstance())>;
    using FluidSystemBuffer =
        decltype(::Opm::gpuistl::copy_to_gpu<typename DeviceFluidSystem::PvtApproachesType>(
            std::declval<DynamicCpuFluidSystem&>()));
    using MaterialLawManager =
        typename GetProp<DeviceTypeTag, Properties::MaterialLaw>::EclMaterialLawManager;
    using GpuMaterialLawManager =
        EclMaterialLaw::GpuManager<typename MaterialLawManager::Traits,
                                   typename MaterialLawManager::GasOilLaw,
                                   typename MaterialLawManager::OilWaterLaw,
                                   gpuistl::GpuBuffer,
                                   typename MaterialLawManager::MaterialLaw>;
    using GpuThermalLawManager =
        EclThermalLaw::GpuManager<Scalar, DeviceFluidSystem, gpuistl::GpuBuffer, gpuistl::GpuView>;
    using GpuProblemBuffer =
        GpuFlowProblem<Scalar, GpuMaterialLawManager, gpuistl::GpuBuffer, GpuThermalLawManager>;
    using GpuProblemView = decltype(::Opm::gpuistl::make_view(std::declval<GpuProblemBuffer&>()));

    static_assert(std::is_same_v<DeviceIntensiveQuantities,
                                 GetPropType<DeviceTypeTag, Properties::IntensiveQuantities>>);
    static_assert(std::is_same_v<DeviceProblem, GpuProblemView>);

public:
    struct SourceTransferCounters {
        std::uint64_t intensiveQuantityDownloads{0}, intensiveQuantityDownloadBytes{0};
        std::uint64_t sourceIntensiveQuantityDownloads{0}, sourceIntensiveQuantityDownloadBytes{0};
    };
    const SourceTransferCounters& sourceTransferCounters() const { return sourceCounters_; }
    using DeviceTypeTagPublic = DeviceTypeTag;
    using DeviceIntensiveQuantitiesView = gpuistl::GpuView<DeviceIntensiveQuantities>;
    using DevicePrimaryVariablesView = gpuistl::GpuView<const DevicePrimaryVariables>;
    using DeviceModelViewPublic = DeviceModelView;

    GpuFlowGasWaterEnergyBridge() = default;

    GpuFlowGasWaterEnergyBridge(const GpuFlowGasWaterEnergyBridge&) = delete;
    GpuFlowGasWaterEnergyBridge& operator=(const GpuFlowGasWaterEnergyBridge&) = delete;

    ~GpuFlowGasWaterEnergyBridge()
    {
        // Also cover a failed update that queued work before recording its event.
        waitForLastWriter_();
    }

    void invalidateIntensiveQuantities(unsigned timeIdx)
    {
        validateTimeIdx_(timeIdx);
        deviceIqValid_[timeIdx] = false;
    }

    void updatePrimaryVariables(const Problem& cpuProblem,
                                const SolutionVector& solution,
                                unsigned timeIdx)
    {
        validateTimeIdx_(timeIdx);
        ensureInitialized_(cpuProblem, timeIdx, solution.size());

        if (solution.size() != numDof_) {
            OPM_THROW(std::invalid_argument,
                      "GPU property bridge received a solution with a mismatched number of DoFs");
        }

        // Reuse staging storage only after its preceding upload completes.
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
        auto& hostPrimaryVariables = hostPrimaryVariables_[timeIdx];
        for (std::size_t i = 0; i < numDof_; ++i) {
            hostPrimaryVariables[i] = DevicePrimaryVariables(solution[i]);
        }

        detail::gpuMemcpyHostToDeviceAsync(primaryVariablesBuffer_[timeIdx]->data(),
                                           hostPrimaryVariables.data(), numDof_, stream_.get());
        deviceIqValid_[timeIdx] = false;
        lastWriterTimeIdx_ = timeIdx;
    }

    auto stream() const
    {
        return stream_.get();
    }

    DevicePrimaryVariablesView primaryVariablesView(unsigned timeIdx) const
    {
        validateReadySlot_(timeIdx);
        return DevicePrimaryVariablesView(primaryVariablesBuffer_[timeIdx]->data(), numDof_);
    }

    DeviceIntensiveQuantitiesView intensiveQuantitiesView(unsigned timeIdx) const
    {
        validateReadySlot_(timeIdx);
        return DeviceIntensiveQuantitiesView(intensiveQuantitiesBuffer_[timeIdx]->data(), numDof_);
    }

    void recordPropertyReady(unsigned timeIdx)
    {
        validateReadySlot_(timeIdx);
        recordEvent(propertyReady_, stream_.get());
        deviceIqValid_[timeIdx] = true;
        lastWriterTimeIdx_ = timeIdx;
    }

    /*!
     * \brief Order default-stream TPFA kernels after the requested IQ writer.
     *
     * No host wait or device-wide synchronize is performed here.
     */
    void waitForAssembly(unsigned timeIdx) const
    {
        validateValidSlot_(timeIdx);
        if (lastWriterTimeIdx_ != invalidTimeIdx) {
            waitForEventAsync(detail::DEFAULT_STREAM, propertyReady_);
        }
    }

    DeviceModelView modelView() const
    {
        validateValidSlot_(0);
        validateValidSlot_(1);
        return DeviceModelView(::Opm::gpuistl::make_view(*intensiveQuantitiesBuffer_[0]),
                               ::Opm::gpuistl::make_view(*intensiveQuantitiesBuffer_[1]),
                               ::Opm::gpuistl::make_view(*volumesBuffer_));
    }

    GpuProblemView flowProblemView() const
    {
        if (!problemBuffer_) {
            OPM_THROW(std::logic_error, "GPU property bridge has not been initialized");
        }
        return ::Opm::gpuistl::make_view(*problemBuffer_);
    }

    /*!
     * \brief Returns the device-resident fluid-system object used by all IQs.
     *
     * This reference is only passed to typed conversion helpers.  It is never
     * dereferenced on the host; the resulting IQ stores its device address.
     */
    const DeviceFluidSystem& deviceFluidSystem() const
    {
        if (!deviceFluidSystem_) {
            OPM_THROW(std::logic_error, "GPU property bridge has not been initialized");
        }
        return *deviceFluidSystem_;
    }

    bool hasModelView() const
    {
        return deviceIqValid_[0] && deviceIqValid_[1];
    }

    bool hasIntensiveQuantities(unsigned timeIdx) const
    {
        return timeIdx < numTimeSlots && deviceIqValid_[timeIdx];
    }

    /*!
     * \brief Explicit CPU-boundary materialization of one IQ time slot.
     */
    void materializeHostIntensiveQuantity(unsigned timeIdx, unsigned globalIdx,
                                         HostIntensiveQuantities& destination)
    {
        validateValidSlot_(timeIdx);
        if (globalIdx >= numDof_) {
            OPM_THROW(std::out_of_range, "GPU source cell index is outside the IQ cache");
        }
        DeviceIntensiveQuantities value = *prototype_;
        // Property writers and this read share stream_. Keep the local staging
        // object alive until the copy completes, then publish the CPU fields.
        copyDeviceToHost_(&value, intensiveQuantitiesBuffer_[timeIdx]->data() + globalIdx,
                          sizeof(value));
        synchronizeStream_();
        ++sourceCounters_.intensiveQuantityDownloads;
        sourceCounters_.intensiveQuantityDownloadBytes += sizeof(value);
        ++sourceCounters_.sourceIntensiveQuantityDownloads;
        sourceCounters_.sourceIntensiveQuantityDownloadBytes += sizeof(value);
        destination.overlayBlackOilFieldsFrom(value);
    }

#if OPM_IS_COMPILING_WITH_GPU_COMPILER
    void materializeHostSourceIntensiveQuantities(
        unsigned timeIdx, const unsigned* indices,
        HostIntensiveQuantities* const* destination, std::size_t count)
    {
        validateValidSlot_(timeIdx);
        if (count == 0) { return; }
        if (!indices || !destination) {
            OPM_THROW(std::invalid_argument, "Invalid GPU source IQ gather arguments");
        }
        for (std::size_t i = 0; i < count; ++i) {
            if (indices[i] >= numDof_ || destination[i] == nullptr) {
                OPM_THROW(std::out_of_range, "Invalid GPU source IQ gather cell");
            }
        }
        if (sourceIqCapacity_ < count) {
            sourceIqIndices_ = std::make_unique<gpuistl::GpuBuffer<unsigned>>(count);
            sourceIqGathered_ = std::make_unique<gpuistl::GpuBuffer<DeviceIntensiveQuantities>>(count);
            sourceIqCapacity_ = count;
        }
        hostSourceIntensiveQuantities_.resize(count, *prototype_);
        copyHostToDevice_(sourceIqIndices_->data(), indices, count * sizeof(unsigned));
        constexpr unsigned blockSize = 128;
        gatherSourceIntensiveQuantitiesKernel<<<(count + blockSize - 1) / blockSize,
                                                blockSize, 0, stream_.get()>>>(
            intensiveQuantitiesBuffer_[timeIdx]->data(), sourceIqIndices_->data(),
            sourceIqGathered_->data(), count);
#if USE_HIP
        OPM_GPU_SAFE_CALL(hipGetLastError());
#else
        OPM_GPU_SAFE_CALL(cudaGetLastError());
#endif
        copyDeviceToHost_(hostSourceIntensiveQuantities_.data(), sourceIqGathered_->data(),
                          count * sizeof(DeviceIntensiveQuantities));
        synchronizeStream_();
        ++sourceCounters_.intensiveQuantityDownloads;
        sourceCounters_.intensiveQuantityDownloadBytes += count * sizeof(DeviceIntensiveQuantities);
        ++sourceCounters_.sourceIntensiveQuantityDownloads;
        sourceCounters_.sourceIntensiveQuantityDownloadBytes += count * sizeof(DeviceIntensiveQuantities);
        for (std::size_t i = 0; i < count; ++i) {
            destination[i]->overlayBlackOilFieldsFrom(hostSourceIntensiveQuantities_[i]);
        }
    }

#endif

    void materializeHostIntensiveQuantities(unsigned timeIdx,
                                            std::span<HostIntensiveQuantities> destination)
    {
        validateValidSlot_(timeIdx);
        if (destination.size() != numDof_) {
            OPM_THROW(std::invalid_argument,
                      "GPU property bridge received an invalid host IQ materialization destination");
        }
        if (lastWriterTimeIdx_ != invalidTimeIdx) {
            synchronizeEvent(propertyReady_);
        }
        auto& staging = hostIntensiveQuantities_[timeIdx];
        if (staging.size() != numDof_) {
            staging.assign(numDof_, *prototype_);
        }
        intensiveQuantitiesBuffer_[timeIdx]->copyToHost(staging);
        for (std::size_t i = 0; i < numDof_; ++i) {
            destination[i].overlayBlackOilFieldsFrom(staging[i]);
        }
    }

    /*!
     * \brief Mirrors FvBaseDiscretization's time-level shift for device IQs.
     */
    void advanceTimeLevel()
    {
        if (!deviceIqValid_[0]) {
            deviceIqValid_[1] = false;
            return;
        }
        detail::gpuMemcpyDeviceToDeviceAsync(intensiveQuantitiesBuffer_[1]->data(),
                                             intensiveQuantitiesBuffer_[0]->data(),
                                             numDof_, stream_.get());
        recordPropertyReady(/*timeIdx=*/1);
    }

private:
    static constexpr unsigned invalidTimeIdx = numTimeSlots;

    void ensureInitialized_(const Problem& cpuProblem, unsigned currentTimeIdx, std::size_t numDof)
    {
        if (numDof == 0u) {
            OPM_THROW(std::invalid_argument, "GPU property bridge cannot be initialized with zero DoFs");
        }
        if (numDof_ == numDof && problemBuffer_) {
            return;
        }

        waitForLastWriter_();
        reset_();
        numDof_ = numDof;

        auto fluidSystemBuffer =
            ::Opm::gpuistl::copy_to_gpu<typename DeviceFluidSystem::PvtApproachesType>(
                CpuFluidSystem::getNonStaticInstance());
        fluidSystemBuffer_ = std::make_unique<FluidSystemBuffer>(std::move(fluidSystemBuffer));
        const auto fluidSystemView = ::Opm::gpuistl::make_view(*fluidSystemBuffer_);
        deviceFluidSystem_ = ::Opm::gpuistl::make_gpu_shared_ptr<DeviceFluidSystem>(fluidSystemView);

        BlackOilIntensiveQuantities<CpuPrototypeTypeTag> cpuPrototype;
        prototype_ =
            cpuPrototype.template withOtherFluidSystem<DeviceTypeTag>(deviceFluidSystem());

        std::vector<DeviceIntensiveQuantities> initialIq(numDof_, *prototype_);
        for (unsigned timeIdx = 0; timeIdx < numTimeSlots; ++timeIdx) {
            hostPrimaryVariables_[timeIdx].resize(numDof_);
            primaryVariablesBuffer_[timeIdx] =
                std::make_unique<gpuistl::GpuBuffer<DevicePrimaryVariables>>(numDof_);
            intensiveQuantitiesBuffer_[timeIdx] =
                std::make_unique<gpuistl::GpuBuffer<DeviceIntensiveQuantities>>(initialIq);
        }

        std::vector<Scalar> volumes(numDof_);
        for (std::size_t i = 0; i < numDof_; ++i) {
            volumes[i] = cpuProblem.model().dofTotalVolume(static_cast<unsigned>(i));
        }
        volumesBuffer_ = std::make_unique<gpuistl::GpuBuffer<Scalar>>(volumes);
        problemBuffer_ = std::make_unique<GpuProblemBuffer>(cpuProblem);

        // The first device update overwrites currentTimeIdx.  The previous slot
        // can be seeded once from an already-valid CPU history cache, avoiding
        // any IQ transfer in steady-state GPU/GPU iterations.
        initializePreviousSlot_(cpuProblem, currentTimeIdx);
    }

    void initializePreviousSlot_(const Problem& cpuProblem, unsigned currentTimeIdx)
    {
        const unsigned previousTimeIdx = currentTimeIdx == 0 ? 1 : 0;
        const auto& cpuModel = cpuProblem.model();
        if (cpuModel.intensiveQuantityCache().size() <= previousTimeIdx) {
            return;
        }

        if constexpr (!getPropValue<CpuTypeTag, Properties::EnableDiffusion>()
                      && !getPropValue<CpuTypeTag, Properties::EnableDispersion>()) {
            std::vector<DeviceIntensiveQuantities> initialIq;
            initialIq.reserve(numDof_);
            for (std::size_t i = 0; i < numDof_; ++i) {
                const auto* cached =
                    cpuModel.cachedIntensiveQuantities(static_cast<unsigned>(i), previousTimeIdx);
                if (cached == nullptr) {
                    return;
                }
                initialIq.emplace_back(
                    cached->template withOtherFluidSystem<DeviceTypeTag>(deviceFluidSystem()));
            }
            intensiveQuantitiesBuffer_[previousTimeIdx]->copyFromHost(initialIq);
            deviceIqValid_[previousTimeIdx] = true;
        }
    }

    void validateTimeIdx_(unsigned timeIdx) const
    {
        if (timeIdx >= numTimeSlots) {
            OPM_THROW(std::invalid_argument,
                      "GPU property bridge supports only current and previous IQ time slots");
        }
    }

    void validateReadySlot_(unsigned timeIdx) const
    {
        validateTimeIdx_(timeIdx);
        if (!intensiveQuantitiesBuffer_[timeIdx] || !primaryVariablesBuffer_[timeIdx]) {
            OPM_THROW(std::logic_error, "GPU property bridge has not been initialized");
        }
    }

    void validateValidSlot_(unsigned timeIdx) const
    {
        validateReadySlot_(timeIdx);
        if (!deviceIqValid_[timeIdx]) {
            OPM_THROW(std::logic_error,
                      "GPU property bridge attempted to consume an invalid intensive-quantity slot");
        }
    }

    void synchronizeStream_() const
    {
#if USE_HIP
        OPM_GPU_SAFE_CALL(hipStreamSynchronize(stream_.get()));
#else
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
#endif
    }

    void copyHostToDevice_(void* destination, const void* source, std::size_t bytes)
    {
#if USE_HIP
        OPM_GPU_SAFE_CALL(hipMemcpyAsync(destination, source, bytes, hipMemcpyHostToDevice, stream_.get()));
#else
        OPM_GPU_SAFE_CALL(cudaMemcpyAsync(destination, source, bytes, cudaMemcpyHostToDevice, stream_.get()));
#endif
    }

    void copyDeviceToHost_(void* destination, const void* source, std::size_t bytes)
    {
#if USE_HIP
        OPM_GPU_SAFE_CALL(hipMemcpyAsync(destination, source, bytes, hipMemcpyDeviceToHost, stream_.get()));
#else
        OPM_GPU_SAFE_CALL(cudaMemcpyAsync(destination, source, bytes, cudaMemcpyDeviceToHost, stream_.get()));
#endif
    }

    void waitForLastWriter_() const
    {
        synchronizeStreamNoThrow(stream_.get());
    }

    void reset_()
    {
        sourceIqIndices_.reset();
        sourceIqGathered_.reset();
        hostSourceIntensiveQuantities_.clear();
        sourceIqCapacity_ = 0;
        for (unsigned timeIdx = 0; timeIdx < numTimeSlots; ++timeIdx) {
            primaryVariablesBuffer_[timeIdx].reset();
            intensiveQuantitiesBuffer_[timeIdx].reset();
            hostPrimaryVariables_[timeIdx].clear();
            hostIntensiveQuantities_[timeIdx].clear();
            deviceIqValid_[timeIdx] = false;
        }
        volumesBuffer_.reset();
        problemBuffer_.reset();
        deviceFluidSystem_.reset();
        fluidSystemBuffer_.reset();
        prototype_.reset();
        lastWriterTimeIdx_ = invalidTimeIdx;
        numDof_ = 0;
    }

    // Construct the stream first so event-construction failure releases it.
    GPUStream stream_;
    GPUEvent propertyReady_;
    SourceTransferCounters sourceCounters_{};
    std::size_t numDof_{0};
    std::array<std::unique_ptr<gpuistl::GpuBuffer<DevicePrimaryVariables>>, numTimeSlots>
        primaryVariablesBuffer_{};
    std::array<std::unique_ptr<gpuistl::GpuBuffer<DeviceIntensiveQuantities>>, numTimeSlots>
        intensiveQuantitiesBuffer_{};
    std::array<std::vector<DevicePrimaryVariables>, numTimeSlots> hostPrimaryVariables_{};
    std::array<std::vector<DeviceIntensiveQuantities>, numTimeSlots> hostIntensiveQuantities_{};
    std::unique_ptr<gpuistl::GpuBuffer<unsigned>> sourceIqIndices_;
    std::unique_ptr<gpuistl::GpuBuffer<DeviceIntensiveQuantities>> sourceIqGathered_;
    std::vector<DeviceIntensiveQuantities> hostSourceIntensiveQuantities_{};
    std::size_t sourceIqCapacity_{0};

    std::optional<DeviceIntensiveQuantities> prototype_;
    std::unique_ptr<gpuistl::GpuBuffer<Scalar>> volumesBuffer_;
    std::unique_ptr<FluidSystemBuffer> fluidSystemBuffer_;
    std::shared_ptr<DeviceFluidSystem> deviceFluidSystem_;
    std::unique_ptr<GpuProblemBuffer> problemBuffer_;
    std::array<bool, numTimeSlots> deviceIqValid_{false, false};
    mutable unsigned lastWriterTimeIdx_{invalidTimeIdx};
};

} // namespace Opm::gpuistl

#endif // HAVE_CUDA

#endif // OPM_GPU_FLOW_GASWATER_ENERGY_BRIDGE_HPP
