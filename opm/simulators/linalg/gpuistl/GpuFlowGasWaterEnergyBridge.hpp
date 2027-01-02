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
#include <opm/simulators/linalg/gpuistl/GpuVector.hpp>
#include <opm/simulators/linalg/gpuistl/detail/gpu_constants.hpp>
#include <opm/simulators/linalg/gpuistl/detail/gpu_memcpy.hpp>
#include <opm/simulators/linalg/gpuistl/gpu_resources.hpp>

#include <array>
#include <cstdint>
#include <memory>
#include <mutex>
#include <span>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace Opm {
template<class TypeTag> class FIBlackOilModel;
}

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
public:
    using Scalar = GetPropType<CpuTypeTag, Properties::Scalar>;

private:
    using Problem = GetPropType<CpuTypeTag, Properties::Problem>;
    using SolutionVector = GetPropType<CpuTypeTag, Properties::SolutionVector>;
    using HostPrimaryVariables = GetPropType<CpuTypeTag, Properties::PrimaryVariables>;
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
    // Cumulative over the bridge lifetime. Each download counts one transfer
    // regardless of batch size. Byte counts cover the IQ payload only.
    // Totals include both bulk and source transfers.
    struct SourceTransferCounters {
        std::uint64_t intensiveQuantityDownloads{0}, intensiveQuantityDownloadBytes{0};
        std::uint64_t sourceIntensiveQuantityDownloads{0}, sourceIntensiveQuantityDownloadBytes{0};
    };
    SourceTransferCounters sourceTransferCounters() const
    {
        std::lock_guard lock(counterMutex_);
        return sourceCounters_;
    }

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
        iqGeneration_[timeIdx] = 0;
    }

    struct TransferCounters {
        std::uint64_t primaryVariableUploads{0};
        std::uint64_t primaryVariableDownloads{0};
        std::uint64_t correctionDownloads{0};
        std::uint64_t successfulNewtonUpdates{0};
    };

    TransferCounters transferCounters() const { return counters_; }

    void recordCompatibilityCorrectionDownload() { ++counters_.correctionDownloads; }

    bool hasInitialized() const { return problemBuffer_ != nullptr; }
    bool initializedFor(std::size_t numDof) const { return hasInitialized() && numDof_ == numDof; }

    bool hasPrimaryVariables(unsigned timeIdx) const
    { return timeIdx < numTimeSlots && primaryGeneration_[timeIdx] != 0; }

    std::uint64_t primaryVariablesGeneration(unsigned timeIdx) const
    { validateTimeIdx_(timeIdx); return primaryGeneration_[timeIdx]; }

    bool hostPrimaryVariablesCurrent(unsigned timeIdx) const
    { return hasPrimaryVariables(timeIdx) && hostPrimaryGeneration_[timeIdx] == primaryGeneration_[timeIdx]; }

    // Only an explicit CPU mutation invalidates resident state. Taking a
    // non-const solution reference or refreshing its mirror does not.
    void invalidateHostEditedPrimaryVariables(unsigned timeIdx)
    {
        validateTimeIdx_(timeIdx);
        primaryGeneration_[timeIdx] = hostPrimaryGeneration_[timeIdx] = 0;
        deviceIqValid_[timeIdx] = false;
        iqGeneration_[timeIdx] = 0;
    }

    void updatePrimaryVariables(const Problem& cpuProblem,
                                const SolutionVector& solution,
                                unsigned timeIdx)
    {
        validateTimeIdx_(timeIdx);
        ensureInitialized_(cpuProblem, timeIdx, solution.size());
        importSlot_(solution, timeIdx);
    }

    gpuistl::GpuVector<Scalar>& correction() { return *correction_; }
    gpuistl::GpuVector<Scalar>& previousCorrection() { return *previousCorrection_; }
    gpuistl::GpuView<DevicePrimaryVariables> scratchPrimaryVariablesView()
    { return {scratchPrimaryVariables_->data(), numDof_}; }
    gpuistl::GpuView<std::uint8_t> switchedLastIterationView()
    { return {switchHistory_->data(), numDof_}; }
    gpuistl::GpuView<std::uint8_t> scratchSwitchHistoryView()
    { return {scratchSwitchHistory_->data(), numDof_}; }
    gpuistl::GpuView<std::uint32_t> updateStatusView()
    { return {updateStatus_->data(), 4}; }

    void clearUpdateStatus()
    {
        updateStatusChecked_ = false;
        zeroAsync_(updateStatus_->data(), 4 * sizeof(std::uint32_t));
    }

    std::array<std::uint32_t, 4> readUpdateStatus()
    {
        std::array<std::uint32_t, 4> status{};
        detail::gpuMemcpyDeviceToHostAsync(status.data(), updateStatus_->data(),
                                           status.size(), stream_.get());
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
        lastUpdateStatus_ = status;
        updateStatusChecked_ = true;
        return status;
    }

    // The solver uses its existing default stream. Both handoffs use events,
    // including the reset writes queued before the next solve.
    void orderSolverAfterProperties()
    {
        recordEvent(primaryReady_, stream_.get());
        waitForEventAsync(detail::DEFAULT_STREAM, primaryReady_);
    }

    void orderUpdateAfterSolver()
    {
        recordEvent(solverReady_, detail::DEFAULT_STREAM);
        waitForEventAsync(stream_.get(), solverReady_);
    }

    // Call only after checking readUpdateStatus(). Scratch data is never
    // visible to properties or CPU consumers on a failed update.
    void commitDeviceUpdate(unsigned timeIdx = 0)
    {
        validatePrimarySlot_(timeIdx);
        if (!updateStatusChecked_ || lastUpdateStatus_[0] != 0) {
            OPM_THROW(std::logic_error, "Cannot publish an unchecked or failed GPU Newton update");
        }
        primaryVariablesBuffer_[timeIdx].swap(scratchPrimaryVariables_);
        switchHistory_.swap(scratchSwitchHistory_);
        primaryGeneration_[timeIdx] = ++generation_;
        deviceIqValid_[timeIdx] = false;
        iqGeneration_[timeIdx] = 0;
        recordPrimaryReady_();
        updateStatusChecked_ = false;
        ++counters_.successfulNewtonUpdates;
    }

    void resetCorrectionHistory()
    {
        if (previousCorrection_) {
            zeroAsync_(previousCorrection_->data(), previousCorrection_->dim() * sizeof(Scalar));
            recordPrimaryReady_();
        }
    }

    // Explicit activation/fallback boundary. CPU stabilization may have
    // advanced dx_old_ while the resident path was inactive, including SOR.
    template<class HostVector>
    void importPreviousCorrection(const HostVector& source)
    {
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
        previousCorrection_->copyFromHost(source);
    }

    template<class HostVector>
    void materializeHostCorrection(HostVector& destination)
    {
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
        correction_->copyToHost(destination);
        ++counters_.correctionDownloads;
    }

    template<class HostVector>
    void materializeHostPreviousCorrection(HostVector& destination)
    {
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
        previousCorrection_->copyToHost(destination);
        ++counters_.correctionDownloads;
    }

    void materializeCandidatePrimaryVariables(SolutionVector& destination)
    {
        if (destination.size() != numDof_) {
            OPM_THROW(std::invalid_argument, "Invalid shadow primary-variable destination size");
        }
        std::vector<DevicePrimaryVariables> values(numDof_);
        detail::gpuMemcpyDeviceToHostAsync(values.data(), scratchPrimaryVariables_->data(),
                                           numDof_, stream_.get());
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
        for (std::size_t i = 0; i < numDof_; ++i) {
            destination[i] = HostPrimaryVariables(values[i]);
        }
        ++counters_.primaryVariableDownloads;
    }

    std::vector<std::uint8_t> materializeCandidateSwitchHistory()
    {
        std::vector<std::uint8_t> result(numDof_);
        detail::gpuMemcpyDeviceToHostAsync(result.data(), scratchSwitchHistory_->data(),
                                           numDof_, stream_.get());
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
        return result;
    }

    std::vector<std::uint8_t> materializeSwitchHistory()
    {
        std::vector<std::uint8_t> result(numDof_);
        detail::gpuMemcpyDeviceToHostAsync(result.data(), switchHistory_->data(),
                                           numDof_, stream_.get());
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
        return result;
    }

    void importSwitchHistory(const std::vector<std::uint8_t>& values)
    {
        if (values.size() != numDof_) {
            OPM_THROW(std::invalid_argument, "Invalid GPU Newton switch-history size");
        }
        detail::gpuMemcpyHostToDeviceAsync(switchHistory_->data(), values.data(),
                                           numDof_, stream_.get());
        // The caller owns this staging vector, so consume it before returning.
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
    }

    auto stream() const
    {
        return stream_.get();
    }

    DevicePrimaryVariablesView primaryVariablesView(unsigned timeIdx) const
    {
        validatePrimarySlot_(timeIdx);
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
        iqGeneration_[timeIdx] = primaryGeneration_[timeIdx];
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
        return hasIntensiveQuantities(0) && hasIntensiveQuantities(1);
    }

    bool hasIntensiveQuantities(unsigned timeIdx) const
    {
        return timeIdx < numTimeSlots && deviceIqValid_[timeIdx]
               && iqGeneration_[timeIdx] == primaryGeneration_[timeIdx];
    }

    /*!
     * \brief Explicit CPU-boundary materialization of one IQ time slot.
     */
    void materializeHostIntensiveQuantity(unsigned timeIdx, unsigned globalIdx,
                                         HostIntensiveQuantities& destination)
    {
        validateValidSlot_(timeIdx);
        if (globalIdx >= numDof_) {
            OPM_THROW(std::out_of_range, "GPU cell index is outside the IQ cache");
        }
        DeviceIntensiveQuantities value = *prototype_;
        // Property writers and this read share stream_. Keep the local staging
        // object alive until the copy completes, then publish the CPU fields.
        detail::gpuMemcpyDeviceToHostAsync(&value, intensiveQuantitiesBuffer_[timeIdx]->data() + globalIdx,
                                           1, stream_.get());
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
        recordDownload_(1, Download::Source);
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
            if (indices[i] >= numDof_) {
                OPM_THROW(std::out_of_range, "GPU source cell index is outside the IQ cache");
            }
            if (destination[i] == nullptr) {
                OPM_THROW(std::invalid_argument, "Null destination for GPU source IQ gather");
            }
        }
        if (sourceIqCapacity_ < count) {
            sourceIqIndices_ = std::make_unique<gpuistl::GpuBuffer<unsigned>>(count);
            sourceIqGathered_ = std::make_unique<gpuistl::GpuBuffer<DeviceIntensiveQuantities>>(count);
            sourceIqCapacity_ = count;
        }
        hostSourceIntensiveQuantities_.resize(count, *prototype_);
        sourceIqIndices_->copyFromHostAsync(indices, count, stream_.get());
        constexpr unsigned blockSize = 128;
        gatherSourceIntensiveQuantitiesKernel<<<(count + blockSize - 1) / blockSize,
                                                blockSize, 0, stream_.get()>>>(
            intensiveQuantitiesBuffer_[timeIdx]->data(), sourceIqIndices_->data(),
            sourceIqGathered_->data(), count);
        OPM_GPU_SAFE_CALL(cudaGetLastError());
        // The allocated gather buffer can be larger than the current batch.
        detail::gpuMemcpyDeviceToHostAsync(hostSourceIntensiveQuantities_.data(),
                                           sourceIqGathered_->data(), count, stream_.get());
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
        recordDownload_(count, Download::Source);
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
        recordDownload_(numDof_, Download::Bulk);
        for (std::size_t i = 0; i < numDof_; ++i) {
            destination[i].overlayBlackOilFieldsFrom(staging[i]);
        }
    }

    /*!
     * \brief Mirrors FvBaseDiscretization's time-level shift for device IQs.
     */
    void advanceTimeLevel()
    {
        if (!hasInitialized()) { return; }
        orderUpdateAfterSolver();
        if (hasPrimaryVariables(0)) {
            detail::gpuMemcpyDeviceToDeviceAsync(primaryVariablesBuffer_[1]->data(), primaryVariablesBuffer_[0]->data(),
                                                 numDof_, stream_.get());
            primaryGeneration_[1] = primaryGeneration_[0];
            hostPrimaryGeneration_[1] = 0;
            recordPrimaryReady_();
        }
        else {
            primaryGeneration_[1] = hostPrimaryGeneration_[1] = 0;
        }
        deviceIqValid_[1] = false;
        iqGeneration_[1] = 0;
        if (hasIntensiveQuantities(0)) {
            detail::gpuMemcpyDeviceToDeviceAsync(intensiveQuantitiesBuffer_[1]->data(), intensiveQuantitiesBuffer_[0]->data(),
                                                 numDof_, stream_.get());
            recordPropertyReady(1);
        }
    }

    void restorePreviousSolution()
    {
        validatePrimarySlot_(1);
        orderUpdateAfterSolver();
        detail::gpuMemcpyDeviceToDeviceAsync(primaryVariablesBuffer_[0]->data(), primaryVariablesBuffer_[1]->data(),
                                             numDof_, stream_.get());
        primaryGeneration_[0] = ++generation_;
        hostPrimaryGeneration_[0] = 0;
        deviceIqValid_[0] = false;
        iqGeneration_[0] = 0;
        recordPrimaryReady_();
        // Switch history deliberately survives rollback, like CPU wasSwitched_.
        resetCorrectionHistory();
    }

private:
    friend class Opm::FIBlackOilModel<CpuTypeTag>;

    // Refresh only the model solution associated with this slot. Its host
    // generation covers that vector alone. Repeated readers must not rewrite it.
    void refreshHostSolution(unsigned timeIdx, SolutionVector& destination)
    {
        validatePrimarySlot_(timeIdx);
        if (destination.size() != numDof_) {
            OPM_THROW(std::invalid_argument, "Invalid host primary-variable destination size");
        }
        if (hostPrimaryVariablesCurrent(timeIdx)) {
            return;
        }
        auto& mirror = hostPrimaryVariables_[timeIdx];
        detail::gpuMemcpyDeviceToHostAsync(mirror.data(), primaryVariablesBuffer_[timeIdx]->data(),
                                           numDof_, stream_.get());
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
        for (std::size_t i = 0; i < numDof_; ++i) {
            destination[i] = HostPrimaryVariables(mirror[i]);
        }
        hostPrimaryGeneration_[timeIdx] = primaryGeneration_[timeIdx];
        ++counters_.primaryVariableDownloads;
    }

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

        scratchPrimaryVariables_ = std::make_unique<gpuistl::GpuBuffer<DevicePrimaryVariables>>(numDof_);
        switchHistory_ = std::make_unique<gpuistl::GpuBuffer<std::uint8_t>>(numDof_);
        scratchSwitchHistory_ = std::make_unique<gpuistl::GpuBuffer<std::uint8_t>>(numDof_);
        updateStatus_ = std::make_unique<gpuistl::GpuBuffer<std::uint32_t>>(4);
        constexpr unsigned numEq = getPropValue<CpuTypeTag, Properties::NumEq>();
        correction_ = std::make_unique<gpuistl::GpuVector<Scalar>>(numDof_ * numEq);
        previousCorrection_ = std::make_unique<gpuistl::GpuVector<Scalar>>(numDof_ * numEq);
        zeroAsync_(switchHistory_->data(), numDof_);
        zeroAsync_(scratchSwitchHistory_->data(), numDof_);
        resetCorrectionHistory();

        std::vector<Scalar> volumes(numDof_);
        for (std::size_t i = 0; i < numDof_; ++i) {
            volumes[i] = cpuProblem.model().dofTotalVolume(static_cast<unsigned>(i));
        }
        volumesBuffer_ = std::make_unique<gpuistl::GpuBuffer<Scalar>>(volumes);
        problemBuffer_ = std::make_unique<GpuProblemBuffer>(cpuProblem);

        // The first device update overwrites currentTimeIdx.  The previous slot
        // can be seeded once from an already-valid CPU history cache, avoiding
        // any IQ transfer in steady-state GPU/GPU iterations.
        const unsigned previousTimeIdx = currentTimeIdx == 0 ? 1 : 0;
        importSlot_(cpuProblem.model().solution(previousTimeIdx), previousTimeIdx);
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
            iqGeneration_[previousTimeIdx] = primaryGeneration_[previousTimeIdx];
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
        if (!hasIntensiveQuantities(timeIdx)) {
            OPM_THROW(std::logic_error,
                      "GPU property bridge attempted to consume an invalid intensive-quantity slot");
        }
    }

    enum class Download { Source, Bulk };

    void recordDownload_(std::size_t count, Download kind)
    {
        // Readers of different time slots can complete concurrently.
        const auto bytes = static_cast<std::uint64_t>(count) * sizeof(DeviceIntensiveQuantities);
        std::lock_guard lock(counterMutex_);
        ++sourceCounters_.intensiveQuantityDownloads;
        sourceCounters_.intensiveQuantityDownloadBytes += bytes;
        if (kind == Download::Source) {
            ++sourceCounters_.sourceIntensiveQuantityDownloads;
            sourceCounters_.sourceIntensiveQuantityDownloadBytes += bytes;
        }
    }

    void validatePrimarySlot_(unsigned timeIdx) const
    {
        validateReadySlot_(timeIdx);
        if (!hasPrimaryVariables(timeIdx)) {
            OPM_THROW(std::logic_error, "GPU bridge attempted to consume invalid primary variables");
        }
    }

    void importSlot_(const SolutionVector& solution, unsigned timeIdx)
    {
        if (solution.size() != numDof_) {
            OPM_THROW(std::invalid_argument, "GPU bridge received a mismatched solution size");
        }
        orderUpdateAfterSolver();
        // Host import is an explicit compatibility boundary. Wait before
        // rewriting staging memory that may still back an earlier upload.
        OPM_GPU_SAFE_CALL(cudaStreamSynchronize(stream_.get()));
        auto& mirror = hostPrimaryVariables_[timeIdx];
        for (std::size_t i = 0; i < numDof_; ++i) {
            mirror[i] = DevicePrimaryVariables(solution[i]);
        }
        detail::gpuMemcpyHostToDeviceAsync(primaryVariablesBuffer_[timeIdx]->data(), mirror.data(),
                                           numDof_, stream_.get());
        primaryGeneration_[timeIdx] = ++generation_;
        hostPrimaryGeneration_[timeIdx] = primaryGeneration_[timeIdx];
        deviceIqValid_[timeIdx] = false;
        iqGeneration_[timeIdx] = 0;
        recordPrimaryReady_();
        ++counters_.primaryVariableUploads;
    }

    void recordPrimaryReady_()
    {
        recordEvent(primaryReady_, stream_.get());
    }

    void zeroAsync_(void* destination, std::size_t bytes)
    {
        OPM_GPU_SAFE_CALL(cudaMemsetAsync(destination, 0, bytes, stream_.get()));
    }

    void waitForLastWriter_() const
    {
        // Capture default-stream assembly readers as well as bridge writers
        // before replacing owners. This is a lifetime boundary, not a stage
        // transition, and does not synchronize unrelated device streams.
        OPM_GPU_WARN_IF_ERROR(cudaEventRecord(solverReady_.get(), detail::DEFAULT_STREAM));
        OPM_GPU_WARN_IF_ERROR(cudaStreamWaitEvent(stream_.get(), solverReady_.get(), 0));
        OPM_GPU_WARN_IF_ERROR(cudaStreamSynchronize(stream_.get()));
    }

    void reset_()
    {
        sourceIqIndices_.reset();
        sourceIqGathered_.reset();
        hostSourceIntensiveQuantities_.clear();
        sourceIqCapacity_ = 0;
        scratchPrimaryVariables_.reset();
        correction_.reset();
        previousCorrection_.reset();
        switchHistory_.reset();
        scratchSwitchHistory_.reset();
        updateStatus_.reset();
        for (unsigned timeIdx = 0; timeIdx < numTimeSlots; ++timeIdx) {
            primaryVariablesBuffer_[timeIdx].reset();
            intensiveQuantitiesBuffer_[timeIdx].reset();
            hostPrimaryVariables_[timeIdx].clear();
            hostIntensiveQuantities_[timeIdx].clear();
            deviceIqValid_[timeIdx] = false;
            primaryGeneration_[timeIdx] = hostPrimaryGeneration_[timeIdx] = iqGeneration_[timeIdx] = 0;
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
    GPUEvent primaryReady_;
    GPUEvent solverReady_;
    GPUEvent propertyReady_;
    mutable std::mutex counterMutex_;
    SourceTransferCounters sourceCounters_{};
    std::size_t numDof_{0};
    TransferCounters counters_{};
    std::array<std::uint32_t, 4> lastUpdateStatus_{};
    bool updateStatusChecked_{false};
    std::uint64_t generation_{0};
    std::array<std::uint64_t, numTimeSlots> primaryGeneration_{}, hostPrimaryGeneration_{}, iqGeneration_{};
    std::unique_ptr<gpuistl::GpuBuffer<DevicePrimaryVariables>> scratchPrimaryVariables_;
    std::unique_ptr<gpuistl::GpuVector<Scalar>> correction_, previousCorrection_;
    std::unique_ptr<gpuistl::GpuBuffer<std::uint8_t>> switchHistory_, scratchSwitchHistory_;
    std::unique_ptr<gpuistl::GpuBuffer<std::uint32_t>> updateStatus_;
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
