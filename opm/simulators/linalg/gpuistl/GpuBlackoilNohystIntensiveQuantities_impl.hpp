// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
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
/*!
 * \file
 *
 * The GPU side of \c GpuBlackoilNohystIntensiveQuantities, shared by the
 * per-configuration translation units
 * (\c GpuBlackoilNohystIntensiveQuantities<Configuration>.cu).
 *
 * Only to be included from \c .cu files. Each of them specializes
 * \c GpuDispatcherTraits for its (CPU TypeTag, PVT approaches) pairs and
 * explicitly instantiates \c makeImpl for them. Keeping one configuration per
 * translation unit keeps the nvcc compile time and memory of each unit to a
 * single \c FlowProblemBlackoil instantiation.
 */
#ifndef OPM_GPU_BLACKOIL_NOHYST_INTENSIVE_QUANTITIES_IMPL_HPP
#define OPM_GPU_BLACKOIL_NOHYST_INTENSIVE_QUANTITIES_IMPL_HPP

#include <cuda_runtime.h>
#include <opm/simulators/linalg/TrueImpesWeights.hpp>

#include <opm/common/ErrorMacros.hpp>
#include <opm/common/utility/gpuDecorators.hpp>

#include <opm/input/eclipse/Schedule/Events.hpp>
#include <opm/input/eclipse/Schedule/OilVaporizationProperties.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>

#include <opm/material/fluidmatrixinteractions/EclMultiplexerMaterialParams.hpp>
#include <opm/material/fluidmatrixinteractions/GpuEclMaterialLawManager.hpp>
#include <opm/material/fluidsystems/BlackOilFluidSystem.hpp>
#include <opm/material/fluidsystems/BlackOilFluidSystemNonStatic.hpp>
#include <opm/material/fluidsystems/blackoilpvt/BlackOilPvtApproaches.hpp>
#include <opm/material/thermal/GpuEclThermalLawManager.hpp>

#include <opm/models/blackoil/blackoilintensivequantities.hh>
#include <opm/models/blackoil/blackoilprimaryvariables.hh>
#include <opm/models/discretization/common/tpfalinearizergpukernels.hh>
#include <opm/models/utils/propertysystem.hh>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/flow/FlowProblemBlackoilProperties.hpp>
#include <opm/simulators/flow/GpuFlowProblem.hpp>
#include <opm/simulators/linalg/gpuistl/GpuBlackoilNohystIntensiveQuantities.hpp>
#include <opm/simulators/linalg/gpuistl/GpuBuffer.hpp>
#include <opm/simulators/linalg/gpuistl/GpuView.hpp>
#include <opm/simulators/linalg/gpuistl/detail/gpu_safe_call.hpp>
#include <opm/simulators/linalg/gpuistl/gpu_smart_pointer.hpp>
#include <opm/simulators/linalg/gpuistl/gpu_resources.hpp>

#include <opm/simulators/wells/RateConverter.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace Opm::gpuistl {

/*!
 * \brief The GPU types and the deck validation of one configuration that the
 *        dispatcher supports, keyed on the CPU \c TypeTag of the simulator and
 *        the PVT approaches of the GPU fluid system.
 *
 * A specialization provides:
 *  - \c CpuTag: the CPU TypeTag that the GPU intensive-quantities prototype is
 *    converted from. Its intensive quantities must have the same module layout
 *    as those of \c GpuTag.
 *  - \c GpuTag: the TypeTag of the intensive quantities on the GPU. Its
 *    \c Problem is the \c GpuView-backed \c GpuFlowProblem.
 *  - \c FluidSystemView: the \c GpuView-backed fluid system of \c GpuTag.
 *  - \c GpuPrimaryVariables, \c GpuIntensiveQuantities.
 *  - \c GpuFlowProblemBuf: the owning (\c GpuBuffer) problem whose view is the
 *    \c Problem of \c GpuTag.
 *  - \c static void validate(const Problem&): rejects decks that the GPU
 *    types do not support, with an error that names the feature. The facade
 *    has already checked that the PVT approaches of the deck are \p PvtApproaches.
 *  - \c static constexpr const char* name: shown in the log at initialization.
 *
 * The specializations live in the \c .cu file that instantiates \c makeImpl
 * for that configuration.
 */
template <class CpuTypeTag, class PvtApproaches>
struct GpuDispatcherTraits;

namespace dispatcher_detail {

template <class ThermalLawManagerView>
struct ThermalLawManagerBuffer;

template <>
struct ThermalLawManagerBuffer<::Opm::NoThermalLawManager>
{
    using type = ::Opm::NoThermalLawManager;
};

template <class Scalar, class FluidSystem>
struct ThermalLawManagerBuffer<
    ::Opm::EclThermalLaw::GpuManager<Scalar, FluidSystem, GpuView, GpuView>>
{
    using type = ::Opm::EclThermalLaw::GpuManager<Scalar, FluidSystem, GpuBuffer, GpuView>;
};

template <class GpuProblemView>
struct GpuFlowProblemBuffer;

/// The owning \c GpuBuffer counterpart of a \c GpuView-backed \c GpuFlowProblem.
template <class Scalar, class MaterialLawManagerView, class ThermalLawManagerView>
struct GpuFlowProblemBuffer<
    ::Opm::GpuFlowProblem<Scalar, MaterialLawManagerView, GpuView, ThermalLawManagerView>>
{
    using MaterialLawManagerBuffer = ::Opm::EclMaterialLaw::GpuManager<
        typename MaterialLawManagerView::Traits,
        typename MaterialLawManagerView::GasOilLaw,
        typename MaterialLawManagerView::OilWaterLaw,
        GpuBuffer,
        typename MaterialLawManagerView::MaterialLaw>;

    using type = ::Opm::GpuFlowProblem<
        Scalar,
        MaterialLawManagerBuffer,
        GpuBuffer,
        typename ThermalLawManagerBuffer<ThermalLawManagerView>::type>;
};

/// The \c GpuBuffer-backed problem whose view is the \c Problem of \p GpuTag.
template <class GpuTag>
using GpuFlowProblemBufferFor =
    typename GpuFlowProblemBuffer<GetPropType<GpuTag, Properties::Problem>>::type;

// ---------------------------------------------------------------------------
// Validation shared by the configurations.
// ---------------------------------------------------------------------------

template <class Problem>
void rejectGeoModifier(const Problem& problem)
{
    const auto& schedule = problem.simulator().vanguard().schedule();
    for (std::size_t reportStep = 0; reportStep < schedule.size(); ++reportStep) {
        if (schedule[reportStep].events().hasEvent(ScheduleEvents::GEO_MODIFIER)) {
            OPM_THROW(std::logic_error,
                      "GPU intensive-quantities evaluation does not support GEO_MODIFIER");
        }
    }
}

/// The \c EclMaterialLaw::GpuManager of the material law of \p GpuTag. The
/// configurations call its static, host-only \c validate() on the CPU
/// manager. The converting constructor of the GPU manager runs the same check,
/// but only once the GPU problem is being built; calling it from \c validate
/// of the traits rejects the deck before anything is allocated on the GPU.
template <class GpuTag>
using GpuManagerFor = typename GetProp<GpuTag, Properties::MaterialLaw>::EclMaterialLawManager;

/// Validation shared by the three-phase black-oil configurations of
/// \c FlowProblemNohyst. The PVT approaches are checked by the facade, and
/// VAPOIL by \c BlackoilNohystDispatcherTraits.
template <class GpuTag, class FluidSystem, class Problem>
void validateBlackoilNohyst(const Problem& problem)
{
    // The dispatcher assumes one entry per local grid DoF, and the overlap
    // and ghost cells of a parallel run have not been verified.
    if (problem.simulator().vanguard().grid().comm().size() > 1) {
        OPM_THROW(std::logic_error,
                  "GPU intensive quantities for three-phase black-oil are only "
                  "supported on a single MPI process");
    }

    rejectGeoModifier(problem);

    if (!FluidSystem::phaseIsActive(FluidSystem::waterPhaseIdx)
        || !FluidSystem::phaseIsActive(FluidSystem::oilPhaseIdx)
        || !FluidSystem::phaseIsActive(FluidSystem::gasPhaseIdx)) {
        OPM_THROW(std::logic_error,
                  "GPU intensive quantities for black-oil require water, oil and gas "
                  "to be active");
    }
    if (FluidSystem::enableDissolvedGasInWater()) {
        OPM_THROW(std::logic_error,
                  "DISGASW (gas dissolved in water) is not supported on the GPU");
    }
    if (FluidSystem::enableVaporizedWater()) {
        OPM_THROW(std::logic_error,
                  "VAPWAT (vaporized water) is not supported on the GPU");
    }

    const auto& materialLawManager = problem.materialLawManager();
    if (materialLawManager.threePhaseApproach() != EclMultiplexerApproach::Default) {
        OPM_THROW(std::logic_error,
                  "GPU property evaluation requires the default three-phase relative "
                  "permeability model; STONE1 and STONE2 are not supported");
    }
    GpuManagerFor<GpuTag>::validate(materialLawManager);

    // DRSDTCON needs the convective-mixing quantities, which the GPU
    // intensive quantities do not compute.
    const auto& schedule = problem.simulator().vanguard().schedule();
    for (std::size_t reportStep = 0; reportStep < schedule.size(); ++reportStep) {
        const auto& oilVaporization = schedule[reportStep].oilvap();
        if (oilVaporization.drsdtConvective()) {
            OPM_THROW(std::logic_error,
                      "DRSDTCON (convective DRSDT) is not supported on the GPU");
        }
    }
}

template <class GpuTag>
constexpr void assertNoDiffusionOrDispersion()
{
    // The GPU intensive quantities intentionally do not implement these modules.
    static_assert(!getPropValue<GpuTag, Properties::EnableDiffusion>());
    static_assert(!getPropValue<GpuTag, Properties::EnableDispersion>());
}

/// The \c GpuDispatcherTraits of the three-phase black-oil configurations of
/// \c FlowProblemNohyst, except \c name. They differ only in the GPU TypeTag,
/// whose fluid system fixes the PVT approaches: wet gas requires VAPOIL, dry gas
/// rejects it.
///
/// \c CpuTagT is a template parameter so that its properties are looked up only
/// on instantiation: this header is also included where \c FlowProblemNohyst is
/// only declared.
template <class GpuTagT, class CpuTagT = Properties::TTag::FlowProblemNohyst>
struct BlackoilNohystDispatcherTraits
{
    using CpuTag = CpuTagT;
    using GpuTag = GpuTagT;

    using FluidSystemView = GetPropType<GpuTag, Properties::FluidSystem>;
    using GpuPrimaryVariables = GetPropType<GpuTag, Properties::PrimaryVariables>;
    using GpuIntensiveQuantities = BlackOilIntensiveQuantities<GpuTag>;
    using GpuFlowProblemBuf = GpuFlowProblemBufferFor<GpuTag>;

    static constexpr bool wetGas
        = FluidSystemView::PvtApproachesType::gas == GasPvtApproach::WetGas;

    template <class Problem>
    static void validate(const Problem& problem)
    {
        using FluidSystem = GetPropType<CpuTag, Properties::FluidSystem>;
        assertNoDiffusionOrDispersion<GpuTag>();
        validateBlackoilNohyst<GpuTag, FluidSystem>(problem);

        // PVDG with VAPOIL is a valid CPU combination, but no deck uses it.
        // PVTG without VAPOIL is probably handled (Rv = 0 in every branch), but
        // no deck or test has verified it. Lift either check together with such
        // a test.
        if (FluidSystem::enableVaporizedOil() != wetGas) {
            const std::string message = wetGas
                ? "Wet gas (PVTG) without VAPOIL is not supported on the GPU"
                : "VAPOIL (vaporized oil) with dry gas (PVDG) is not supported on the GPU; "
                  "VAPOIL is supported with wet gas (PVTG)";
            OPM_THROW(std::logic_error, message);
        }
    }
};

template<class IQ, class PV, class Scalar>
__global__ void analyticWeightsKernel(const IQ* quantities, const PV* variables,
                                      Scalar* weights, std::size_t cells)
{
    const std::size_t cell = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (cell < cells) {
        const auto& iq = quantities[cell];
        Amg::detail::analyticWeights(iq.getFluidSystem(), iq.fluidState(), variables[cell],
                                     weights + 3 * cell);
    }
}

template<class IQ, class Scalar>
__global__ void nohystConvergenceFactorsKernel(const IQ* quantities, Scalar* factors,
                                               std::size_t cells)
{
    const std::size_t cell = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (cell >= cells) { return; }
    const auto& fs = quantities[cell].fluidState();
    const auto& fluidSystem = fs.fluidSystem();
    for (unsigned phase = 0; phase < 3; ++phase) {
        const auto eq = fluidSystem.canonicalToActiveCompIdx(fluidSystem.solventComponentIndex(phase));
        factors[cell * 3 + eq] = Scalar(1) / fs.invB(phase).value();
    }
}

// Each block contributes one triplet. Its fixed tree and the subsequent
// host fold in increasing block order are independent of GPU scheduling.
template<unsigned Threads, class IQ, class Scalar>
__global__ void convergenceFactorBlockSums(const IQ* quantities, Scalar* partials, std::size_t cells)
{
    __shared__ Scalar sums[3][Threads];
    const unsigned lane = threadIdx.x;
    const auto cell = static_cast<std::size_t>(blockIdx.x) * Threads + lane;
    if (cell < cells) {
        const auto& fs = quantities[cell].fluidState();
        const auto& system = fs.fluidSystem();
        for (unsigned phase = 0; phase < 3; ++phase) {
            const auto eq = system.canonicalToActiveCompIdx(system.solventComponentIndex(phase));
            sums[eq][lane] = Scalar(1) / fs.invB(phase).value();
        }
    } else {
        for (unsigned eq = 0; eq < 3; ++eq) {
            sums[eq][lane] = 0;
        }
    }
    __syncthreads();
    for (unsigned stride = Threads / 2; stride > 0; stride /= 2) {
        if (lane < stride) {
            for (unsigned eq = 0; eq < 3; ++eq) {
                sums[eq][lane] += sums[eq][lane + stride];
            }
        }
        __syncthreads();
    }
    if (lane < 3) {
        partials[3 * blockIdx.x + lane] = sums[lane][0];
    }
}

template<class IQ, class Scalar>
__global__ void compositionHistoryKernel(const IQ* quantities, Scalar* values,
                                         std::size_t cells, bool drsdt, bool drvdt)
{
    const std::size_t cell = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (cell >= cells) { return; }
    const auto& fs = quantities[cell].fluidState();
    if (drsdt) {
        values[cell] = fs.Rs().value();
        values[cells + cell] = fs.saturation(fs.gasPhaseIdx).value();
    }
    if (drvdt) {
        values[(drsdt ? 2 * cells : 0) + cell] = fs.Rv().value();
    }
}

template<class IQ, class Scalar>
__global__ void rateConversionStateKernel(const IQ* quantities, RateConverter::CellState<Scalar>* values,
                                          std::size_t cells)
{
    const std::size_t cell = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (cell >= cells) { return; }
    const auto& iq = quantities[cell];
    const auto& fs = iq.fluidState();
    values[cell] = {iq.porosity().value(),
                    fs.saturation(fs.waterPhaseIdx).value(), fs.saturation(fs.oilPhaseIdx).value(),
                    fs.saturation(fs.gasPhaseIdx).value(), fs.pressure(fs.oilPhaseIdx).value(),
                    fs.temperature(fs.oilPhaseIdx).value(), fs.Rs().value(), fs.Rv().value()};
}

template<class IQ, class Record>
__global__ void reportCellsKernel(const IQ* quantities, Record* cells,
                                  std::size_t count)
{
    const auto i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= count) { return; }
    const auto& iq = quantities[i];
    const auto& fs = iq.fluidState();
    auto& cell = cells[i];
    cell.poreFraction = iq.porosity().value();
    for (unsigned phase = 0; phase < 3; ++phase) {
        cell.phaseSat[phase] = fs.saturation(phase).value();
        cell.phaseInvB[phase] = fs.invB(phase).value();
    }
    cell.rs = fs.Rs().value();
    if constexpr (requires { cell.oilPressure; }) {
        cell.oilPressure = fs.pressure(fs.oilPhaseIdx).value();
        cell.oilDensity = fs.density(fs.oilPhaseIdx).value();
        cell.gasDensity = fs.density(fs.gasPhaseIdx).value();
    } else {
        cell.referencePoreFraction = iq.referencePorosity();
        for (unsigned phase = 0; phase < 3; ++phase) {
            cell.phasePressure[phase] = fs.pressure(phase).value();
            cell.phaseDensity[phase] = fs.density(phase).value();
        }
        cell.rv = fs.Rv().value();
        cell.rsw = fs.Rsw().value();
        cell.rvw = fs.Rvw().value();
        cell.salt = fs.saltConcentration().value();
        cell.gasRelperm = iq.relativePermeability(fs.gasPhaseIdx).value();
        cell.region = fs.pvtRegionIndex();
    }
}

// The GPU kernel that runs the IQ update for each cell
template <class GpuProblem, class PrimaryVariablesT, class IntensiveQuantitiesT>
__global__ void
dispatcherUpdateAllCellsKernel(GpuProblem problem,
                               IntensiveQuantitiesT prototype,
                               GpuView<const PrimaryVariablesT> primaryVariables,
                               GpuView<IntensiveQuantitiesT> outIntensiveQuantities,
                               std::size_t numCells)
{
    const std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= numCells) {
        return;
    }
    prototype.update(problem, primaryVariables[i], static_cast<unsigned>(i), 0);
    outIntensiveQuantities[i] = prototype;
}

// Decode the typed host primary variables at the point of use, avoiding an
// intermediate array write and read for every cell in the direct-transfer path.
template<class GpuPV, bool Ranged = false, class Problem, class IQ, class CpuPV, class Scalar>
__global__ void fusedTypedPropertyKernel(Problem problem, IQ prototype, const CpuPV* transferred,
                                        GpuView<IQ> output, std::size_t end, Scalar scale, std::size_t first)
{
    const auto localCell = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    const auto cell = Ranged ? first + localCell : localCell;
    if (cell < end) {
        const auto variables = GpuPV::fromTransferredCpu(transferred[cell], scale);
        prototype.update(problem, variables, static_cast<unsigned>(cell), 0);
        output[cell] = prototype;
    }
}

// =============================================================================
// ImplFor: the GPU state and the kernel launch of one configuration
// =============================================================================
template<class IQ>
__global__ void gatherWellIQKernel(const IQ* source, const unsigned* cells, IQ* gathered, std::size_t count)
{
    const auto i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < count) {
        gathered[i] = source[cells[i]];
    }
}

template <class CpuTypeTag, class PvtApproaches>
struct ImplFor final : GpuBlackoilNohystIntensiveQuantities<CpuTypeTag>::Impl
{
    using Dispatcher = GpuBlackoilNohystIntensiveQuantities<CpuTypeTag>;
    using Problem = typename Dispatcher::Problem;
    using SolutionVector = typename Dispatcher::SolutionVector;
    using IntensiveQuantities = typename Dispatcher::IntensiveQuantities;

    using Traits = GpuDispatcherTraits<CpuTypeTag, PvtApproaches>;
    using CpuTag = typename Traits::CpuTag;
    using GpuTag = typename Traits::GpuTag;
    using FluidSystemView = typename Traits::FluidSystemView;
    using GpuPrimaryVariables = typename Traits::GpuPrimaryVariables;
    using GpuIntensiveQuantities = typename Traits::GpuIntensiveQuantities;
    using GpuFlowProblemBuf = typename Traits::GpuFlowProblemBuf;
    using GpuFlowProblemView = decltype(::Opm::gpuistl::make_view(std::declval<GpuFlowProblemBuf&>()));

    static_assert(std::is_same_v<GpuFlowProblemView, GetPropType<GpuTag, Properties::Problem>>,
                  "the view of GpuFlowProblemBuf must be the Problem of the GPU TypeTag");
    static_assert(std::is_same_v<FluidSystemView, GetPropType<GpuTag, Properties::FluidSystem>>);
    static_assert(std::is_same_v<typename FluidSystemView::PvtApproachesType, PvtApproaches>,
                  "the GPU fluid system must have the PVT approaches of the configuration");

    using CpuFluidSystem = GetPropType<CpuTypeTag, Properties::FluidSystem>;
    using DynamicCpuFluidSystem
        = std::remove_reference_t<decltype(CpuFluidSystem::getNonStaticInstance())>;
    using FluidSystemBuffer
        = decltype(::Opm::gpuistl::copy_to_gpu<PvtApproaches>(
            std::declval<DynamicCpuFluidSystem&>()));
    using ManagedFluidSystemView
        = std::unique_ptr<FluidSystemView, GpuManagedDeleter<FluidSystemView>>;

    std::unique_ptr<GpuFlowProblemBuf> problemBuf;
    GpuFlowProblemView problemView{};
    std::unique_ptr<FluidSystemBuffer> fluidSystemBuffer;
    ManagedFluidSystemView managedFluidSystemView;
    std::optional<GpuIntensiveQuantities> prototype;
    std::size_t lastMixingRateRevision = 0;
    unsigned lastMixingTimeIdx = 0;
    std::optional<OilVaporizationProperties> lastOilVaporizationControl;
    using Scalar = GetPropType<CpuTypeTag, Properties::Scalar>;
    using CpuPV = GetPropType<CpuTypeTag, Properties::PrimaryVariables>;
    using Coordinates = Dune::FieldVector<Scalar, getPropValue<CpuTypeTag, Properties::NumEq>()>;
    static constexpr bool typedUploadAvailable =
        std::is_same_v<SolutionVector, Dune::BlockVector<CpuPV>>
        && std::is_same_v<CpuPV, BlackOilPrimaryVariables<CpuTypeTag, Dune::FieldVector>>
        && std::is_trivially_copyable_v<CpuPV> && std::is_trivially_copyable_v<Coordinates>
        && sizeof(Coordinates) == sizeof(Scalar) * getPropValue<CpuTypeTag, Properties::NumEq>()
        && std::is_empty_v<CpuFluidSystem>; // All cells share the configured host pressure scale.
    GpuBuffer<CpuPV> transferredCpuPV;
    bool usingTransferredCpuPV = false;
    std::vector<Scalar> lastGasDissolution;
    std::vector<Scalar> lastOilVaporization;
    std::vector<Scalar> lastMaxOilSaturation;
    std::pair<Scalar, Scalar> vaporizationParameters{};
    std::vector<GpuPrimaryVariables> hostPriVars;
    GpuBuffer<unsigned> wellCells;
    GpuBuffer<GpuIntensiveQuantities> wellIQ;
    std::vector<GpuIntensiveQuantities> hostIQ;
    GpuBuffer<GpuPrimaryVariables> devicePriVars;
    GpuBuffer<GpuIntensiveQuantities> deviceIQ;
    GpuBuffer<GpuIntensiveQuantities> previousDeviceIQ;
    GpuBuffer<Scalar> deviceVolumes;
    GpuBuffer<Scalar> deviceConvergenceFactors;
    std::vector<Scalar> hostConvergenceFactors;
    bool serialInteriorGrid = false;
    std::optional<std::array<Scalar, 3>> formationFactorSums;
    GpuBuffer<Scalar> deviceFactorBlocks;
    std::vector<Scalar> hostFactorBlocks;
    using DryReportCell = typename Dispatcher::DryReportCell;
    GpuBuffer<DryReportCell> deviceDryReportCells;
    std::vector<DryReportCell> hostDryReportCells;
    using ReportCell = typename Dispatcher::ReportCell;
    GpuBuffer<ReportCell> deviceReportCells;
    std::vector<ReportCell> hostReportCells;
    using RateConversionCell = typename Dispatcher::RateConversionCell;
    GpuBuffer<RateConversionCell> deviceRateState;
    std::vector<RateConversionCell> hostRateState;
    bool previousIqValid = false;


    explicit ImplFor(const Problem& cpuProblem)
    {
        // Build the GPU FlowProblem from the CPU FlowProblem (one-time setup).
        // The GPU material law manager is a snapshot of the CPU manager, so
        // every change to the scaled endpoints must come before this point:
        // applySwatinit() during equilibration and applyRestartSwatInit() on
        // restart. Both run in FlowProblemBlackoil::finishInit(), and the
        // first update() comes from Model::applyInitialSolution(), after it.
        // Hysteresis is the first state that will need a refresh after
        // construction (see GpuFlowProblem::refreshMixingLimits()).
        problemBuf = std::make_unique<GpuFlowProblemBuf>(cpuProblem);
        problemView = ::Opm::gpuistl::make_view(*problemBuf);

        // Place the FluidSystemView in unified memory so its device pointer
        // dereferences are valid both on host and device (mirrors the test).
        auto& dynamicCpuFluidSystem = CpuFluidSystem::getNonStaticInstance();
        // Keep the owning buffer with this dispatcher. A process-wide static
        // would retain the first deck's PVT tables across later simulations.
        fluidSystemBuffer = std::make_unique<FluidSystemBuffer>(
            ::Opm::gpuistl::copy_to_gpu<PvtApproaches>(dynamicCpuFluidSystem));
        auto fsView = ::Opm::gpuistl::make_view(*fluidSystemBuffer);

        managedFluidSystemView = make_gpu_managed_unique_ptr<FluidSystemView>(fsView);

        // Build a default IntensiveQuantities prototype for the GPU side.
        BlackOilIntensiveQuantities<CpuTag> cpuPrototype;
        prototype = cpuPrototype.template withOtherFluidSystem<GpuTag>(*managedFluidSystemView);

        const auto numDof = cpuProblem.model().numGridDof();
        if constexpr (typedUploadAvailable) {
            if (numDof >= 2 * uploadChunkCells) {
                int device = 0, copyEngines = 0;
                OPM_GPU_SAFE_CALL(cudaGetDevice(&device));
                OPM_GPU_SAFE_CALL(cudaDeviceGetAttribute(&copyEngines, cudaDevAttrAsyncEngineCount, device));
                if (copyEngines > 0) {
                    chunkedUpload = std::make_unique<ChunkedUpload>(
                        (numDof + uploadChunkCells - 1) / uploadChunkCells);
                }
            }
        }
        deviceIQ = GpuBuffer<GpuIntensiveQuantities>(numDof);
        const auto& gridView = cpuProblem.simulator().gridView();
        if (gridView.comm().size() == 1) {
            std::size_t expected = 0;
            for (const auto& element : elements(gridView, Dune::Partitions::interior)) {
                if (cpuProblem.model().elementMapper().index(element) != expected) {
                    break;
                }
                ++expected;
            }
            serialInteriorGrid = expected == numDof && numDof != 0;
        }
    }

    const char* name() const override
    {
        return Traits::name;
    }

    bool analyticWeights(Scalar* weights, std::size_t size) const override
    {
        const auto cells = deviceIQ.size();
        if (size != 3 * cells) {
            OPM_THROW(std::logic_error, "Three-phase analytic CPR weight dimension mismatch");
        }
        constexpr unsigned threads = 128;
        const auto launch = [&](const auto* variables) {
            analyticWeightsKernel<<<(cells + threads - 1) / threads, threads>>>(
                deviceIQ.data(), variables, weights, cells);
            OPM_GPU_SAFE_CALL(cudaGetLastError());
        };
        if constexpr (typedUploadAvailable) {
            if (usingTransferredCpuPV) {
                // Analytic weights read only the gas primary-variable meaning,
                // which is available directly on the transferred CPU type.
                launch(transferredCpuPV.data());
                return true;
            }
        }
        launch(devicePriVars.data());
        return true;
    }

    void invalidatePrevious() override
    {
        previousIqValid = false;
    }

    void advanceTimeLevel(bool retainForHost) override
    {
        if (retainForHost && previousDeviceIQ.size() != deviceIQ.size()) {
            previousDeviceIQ = GpuBuffer<GpuIntensiveQuantities>(deviceIQ.size());
        }
        if (previousDeviceIQ.size() != 0) {
            publishPrevious();
        }
    }

    void publishPrevious()
    {
        OPM_GPU_SAFE_CALL(cudaMemcpyAsync(previousDeviceIQ.data(), deviceIQ.data(),
                                         deviceIQ.size() * sizeof(GpuIntensiveQuantities),
                                         cudaMemcpyDeviceToDevice));
        previousIqValid = true;
    }

    void assemble(TpfaLinearizerGpuParams<CpuTypeTag>& buffers,
                  const Problem& cpuProblem, Scalar dt) override
    {
        const auto& model = cpuProblem.model();
        const auto numDof = deviceIQ.size();
        if (deviceVolumes.size() == 0) {
            std::vector<Scalar> volumes(numDof);
            for (std::size_t cell = 0; cell < numDof; ++cell) {
                volumes[cell] = model.dofTotalVolume(cell);
            }
            deviceVolumes = GpuBuffer<Scalar>(volumes);
            if (previousDeviceIQ.size() != numDof) {
                previousDeviceIQ = GpuBuffer<GpuIntensiveQuantities>(numDof);
            }
        }

        if (model.enableStorageCache() && cpuProblem.recycleFirstIterationStorage()
            && cpuProblem.iterationContext().isFirstGlobalIteration()) {
            // A schedule change can enable recycling after a non-recycled step.
            // Preserve a pending historical cache before reusing its device buffer.
            model.ensureHostIntensiveQuantities(1);
            publishPrevious();
        } else if (!previousIqValid) {
            const auto& previous = model.intensiveQuantityCache(1);
            hostIQ.resize(numDof, *prototype);
#ifdef _OPENMP
#pragma omp parallel for if(numDof >= 16384)
#endif
            for (std::size_t cell = 0; cell < numDof; ++cell) {
                hostIQ[cell] = previous[cell]
                    .template withOtherFluidSystem<GpuTag>(*managedFluidSystemView);
            }
            previousDeviceIQ.copyFromHost(hostIQ);
            previousIqValid = true;
        }

        const SimpleFIBlackOilModel<GpuTag, GpuView> modelView(
            make_view(deviceIQ), make_view(previousDeviceIQ), make_view(deviceVolumes));
        ThermalGasWaterFlowProblem<Scalar, GpuView> fluxProblem{};
        fluxProblem.moduleParams().saturationWeightedDensity =
            cpuProblem.moduleParams().saturationWeightedDensity;
        constexpr unsigned blockSize = 256;
        kernel_linearize<TpfaLinearizer<CpuTypeTag>, decltype(modelView),
                         BlackOilLocalResidualTPFA<GpuTag>>
            <<<(numDof + blockSize - 1) / blockSize, blockSize>>>(
                numDof, buffers.domainView(), buffers.neighborInfoView(),
                buffers.diagMatAddressView(), buffers.residualView(), modelView, dt, fluxProblem);
        OPM_GPU_SAFE_CALL(cudaGetLastError());
    }

    template <class Scalar, class ReadLimit>
    static void refreshLimit(GpuBuffer<Scalar>& device, std::vector<Scalar>& previous,
                             std::size_t count, ReadLimit readLimit)
    {
        bool changed = previous.size() != count;
        previous.resize(count);
#ifdef _OPENMP
#pragma omp parallel for reduction(||:changed) if(count >= 16384)
#endif
        for (std::size_t cell = 0; cell < count; ++cell) {
            const Scalar value = readLimit(static_cast<unsigned>(cell));
            changed |= previous[cell] != value;
            previous[cell] = value;
        }
        if (changed) {
            device.copyFromHost(previous);
        }
    }


    // The two streams share only the typed primary-variable and IQ arrays.
    // Each chunk writes a disjoint range at the original global cell indices.
    OPM_CREATE_GPU_RESOURCE(UploadStream, cudaStream_t, cudaStreamCreateWithFlags,
                            cudaStreamDestroy, cudaStreamNonBlocking);
    OPM_CREATE_GPU_RESOURCE(UploadEvent, cudaEvent_t, cudaEventCreateWithFlags,
                            cudaEventDestroy, cudaEventDisableTiming);

    struct ChunkedUpload {
        explicit ChunkedUpload(std::size_t chunks) : copied(chunks) {}
        void drain() const noexcept
        {
            synchronizeStreamNoThrow(transfer.get());
            synchronizeStreamNoThrow(compute.get());
        }
        ~ChunkedUpload() { drain(); }
        UploadStream transfer, compute;
        UploadEvent ready, finished;
        std::vector<UploadEvent> copied;
    };

    static constexpr std::size_t uploadChunkCells = 262144;
    std::unique_ptr<ChunkedUpload> chunkedUpload;

    void evaluatePropertyChunks(const SolutionVector& solution)
    {
        auto& streams = *chunkedUpload;
        const auto count = solution.size();
        constexpr unsigned threads = 64;
        OPM_GPU_SAFE_CALL(cudaEventRecord(streams.ready.get(), nullptr));
        OPM_GPU_SAFE_CALL(cudaStreamWaitEvent(streams.transfer.get(), streams.ready.get(), 0));
        try {
            for (std::size_t first = 0, part = 0; first < count; first += uploadChunkCells, ++part) {
                const auto length = std::min(uploadChunkCells, count - first);
                OPM_GPU_SAFE_CALL(cudaMemcpyAsync(transferredCpuPV.data() + first, &solution[first],
                    length * sizeof(CpuPV), cudaMemcpyHostToDevice, streams.transfer.get()));
                OPM_GPU_SAFE_CALL(cudaEventRecord(streams.copied[part].get(), streams.transfer.get()));
                OPM_GPU_SAFE_CALL(cudaStreamWaitEvent(streams.compute.get(), streams.copied[part].get(), 0));
                fusedTypedPropertyKernel<GpuPrimaryVariables, true>
                    <<<(length + threads - 1) / threads, threads, 0, streams.compute.get()>>>(
                        problemView, *prototype, transferredCpuPV.data(), make_view(deviceIQ),
                        first + length, solution[0].pressureScale(), first);
                OPM_GPU_SAFE_CALL(cudaGetLastError());
            }
            // The update completes on the default stream. A subsequent assembly,
            // host read or PV edit therefore observes all of this generation.
            OPM_GPU_SAFE_CALL(cudaEventRecord(streams.finished.get(), streams.compute.get()));
            OPM_GPU_SAFE_CALL(cudaStreamWaitEvent(nullptr, streams.finished.get(), 0));
        } catch (...) {
            // The caller owns the pageable solution used by queued host-to-device copies.
            streams.drain();
            throw;
        }
    }

    void evaluateProperties(const SolutionVector& solution)
    {
        const auto count = solution.size();
        constexpr unsigned blockSize = 64;
        const auto blocks = (count + blockSize - 1) / blockSize;
        usingTransferredCpuPV = false;
        if (count == 0) {
            return;
        }
        if constexpr (typedUploadAvailable) {
            // BlockVector owns a std::vector<CpuPV>. Transfer that exact type;
            // its Dune coordinate base and metadata are decoded separately.
            const auto& coordinates = static_cast<const Coordinates&>(solution[0]);
            if (static_cast<const void*>(coordinates.data()) == static_cast<const void*>(&coordinates)) {
                if (transferredCpuPV.size() != count) {
                    transferredCpuPV = GpuBuffer<CpuPV>(count);
                }
                if (chunkedUpload && count == deviceIQ.size()) {
                    evaluatePropertyChunks(solution);
                } else {
                    transferredCpuPV.copyFromHost(&solution[0], count);
                    fusedTypedPropertyKernel<GpuPrimaryVariables><<<blocks, blockSize>>>(
                        problemView, *prototype, transferredCpuPV.data(), make_view(deviceIQ),
                        count, solution[0].pressureScale(), 0);
                }
                OPM_GPU_SAFE_CALL(cudaGetLastError());
                usingTransferredCpuPV = true;
                return;
            }
        }
        hostPriVars.resize(count);
#ifdef _OPENMP
#pragma omp parallel for if(count >= 16384)
#endif
        for (std::size_t cell = 0; cell < count; ++cell) {
            hostPriVars[cell] = GpuPrimaryVariables(solution[cell]);
        }
        if (devicePriVars.size() != count) {
            devicePriVars = GpuBuffer<GpuPrimaryVariables>(count);
        }
        devicePriVars.copyFromHost(hostPriVars);
        dispatcherUpdateAllCellsKernel<<<blocks, blockSize>>>(
            problemView, *prototype, GpuView<const GpuPrimaryVariables>(devicePriVars.data(), count),
            make_view(deviceIQ), count);
        OPM_GPU_SAFE_CALL(cudaGetLastError());
    }

    void update(const Problem& cpuProblem,
                const SolutionVector& solution,
                std::span<IntensiveQuantities> outIQ,
                unsigned timeIdx) override
    {
        const auto numDof = solution.size();
        const auto episode = std::max(0, cpuProblem.episodeIndex());
        const auto& oilVap = cpuProblem.simulator().vanguard().schedule()[episode].oilvap();
        const bool useVappars = oilVap.getType() == OilVaporizationProperties::OilVaporization::VAPPARS;
        const std::pair<Scalar, Scalar> parameters =
            useVappars ? std::pair<Scalar, Scalar>{oilVap.vap1(), oilVap.vap2()}
                       : std::pair<Scalar, Scalar>{};
        if (parameters != vaporizationParameters) {
            // The fluid-system view owns these scalars. Its PVT table views
            // still point at the original device allocations.
            managedFluidSystemView->setVapPars(parameters.first, parameters.second);
            vaporizationParameters = parameters;
        }
        // The constructor initialized the device saturation limit. While VAPPARS
        // is active it can change each update. Leaving VAPPARS resets it once.
        const bool previouslyUsedVappars = lastOilVaporizationControl &&
            lastOilVaporizationControl->getType() == OilVaporizationProperties::OilVaporization::VAPPARS;
        if (lastOilVaporizationControl && (useVappars || previouslyUsedVappars)) {
            refreshLimit(problemBuf->maxOilSaturationStorage(), lastMaxOilSaturation,
                         numDof, [&](unsigned cell) { return cpuProblem.maxOilSaturation(cell); });
        }
        const auto revision = cpuProblem.mixingRateRevision();
        if (!lastOilVaporizationControl || revision != lastMixingRateRevision ||
            timeIdx != lastMixingTimeIdx || oilVap != *lastOilVaporizationControl) {
            const auto updateLimit = [&]<bool DissolvedGas>(auto& device, auto& previous, auto original) {
                const auto uniform = cpuProblem.template uniformMixingLimit<DissolvedGas>(timeIdx, oilVap);
                if (uniform) {
                    refreshLimit(device, previous, numDof, *uniform);
                } else {
                    refreshLimit(device, previous, numDof, original);
                }
            };
            if (CpuFluidSystem::enableDissolvedGas()) {
                updateLimit.template operator()<true>(problemBuf->maxGasDissolutionFactorStorage(),
                    lastGasDissolution, [&](unsigned cell) {
                        return cpuProblem.maxGasDissolutionFactor(timeIdx, cell);
                    });
            }
            if (CpuFluidSystem::enableVaporizedOil()) {
                updateLimit.template operator()<false>(problemBuf->maxOilVaporizationFactorStorage(),
                    lastOilVaporization, [&](unsigned cell) {
                        return cpuProblem.maxOilVaporizationFactor(timeIdx, cell);
                    });
            }
            lastMixingRateRevision = revision;
            lastMixingTimeIdx = timeIdx;
            lastOilVaporizationControl = oilVap;
        }
        formationFactorSums.reset();
        evaluateProperties(solution);
        if (!outIQ.empty()) {
            materialize(0, outIQ, 0);
        } else {
            // Complete property evaluation at its normal call boundary and propagate
            // kernel failures here even when the next consumer is on the device.
            OPM_GPU_SAFE_CALL(cudaStreamSynchronize(0));
        }
    }

    std::span<const Scalar> convergenceFactorSums() override
    {
        if (!serialInteriorGrid) { return {}; }
        if (!formationFactorSums) {
            constexpr unsigned threads = 128;
            const auto cells = deviceIQ.size();
            const auto blocks = (cells + threads - 1) / threads;
            if (hostFactorBlocks.size() != 3 * blocks) {
                hostFactorBlocks.resize(3 * blocks);
                deviceFactorBlocks = GpuBuffer<Scalar>(3 * blocks);
            }
            convergenceFactorBlockSums<threads><<<blocks, threads>>>(
                deviceIQ.data(), deviceFactorBlocks.data(), cells);
            OPM_GPU_SAFE_CALL(cudaGetLastError());
            deviceFactorBlocks.copyToHost(hostFactorBlocks);
            std::array<Scalar, 3> sum{};
            for (std::size_t block = 0; block < blocks; ++block) {
                for (unsigned eq = 0; eq < 3; ++eq) {
                    sum[eq] += hostFactorBlocks[3 * block + eq];
                }
            }
            formationFactorSums = sum;
        }
        return *formationFactorSums;
    }

    std::span<const Scalar> compactConvergenceFactors() override
    {
        const auto cells = deviceIQ.size();
        if (deviceConvergenceFactors.size() != 3 * cells) {
            deviceConvergenceFactors = GpuBuffer<Scalar>(3 * cells);
            hostConvergenceFactors.resize(3 * cells);
        }
        constexpr unsigned threads = 128;
        nohystConvergenceFactorsKernel<<<(cells + threads - 1) / threads, threads>>>(
            deviceIQ.data(), deviceConvergenceFactors.data(), cells);
        OPM_GPU_SAFE_CALL(cudaGetLastError());
        deviceConvergenceFactors.copyToHost(hostConvergenceFactors);

        return hostConvergenceFactors;
    }

    typename Dispatcher::CompositionHistory compositionHistory(bool drsdt, bool drvdt) override
    {
        const auto cells = deviceIQ.size();
        const auto size = cells * ((drsdt ? 2 : 0) + (drvdt ? 1 : 0));
        if (!size) { return {}; }
        // Convergence and composition consumers run sequentially. Reuse the
        // three-field scratch allocation, and copy only the active planes.
        if (deviceConvergenceFactors.size() != 3 * cells) {
            deviceConvergenceFactors = GpuBuffer<Scalar>(3 * cells);
            hostConvergenceFactors.resize(3 * cells);
        }
        constexpr unsigned threads = 128;
        compositionHistoryKernel<<<(cells + threads - 1) / threads, threads>>>(
            deviceIQ.data(), deviceConvergenceFactors.data(), cells, drsdt, drvdt);
        OPM_GPU_SAFE_CALL(cudaGetLastError());
        OPM_GPU_SAFE_CALL(cudaMemcpy(hostConvergenceFactors.data(), deviceConvergenceFactors.data(),
                                    size * sizeof(Scalar), cudaMemcpyDeviceToHost));
        const std::span<const Scalar> fields{hostConvergenceFactors};
        return {drsdt ? fields.first(cells) : std::span<const Scalar>{},
                drsdt ? fields.subspan(cells, cells) : std::span<const Scalar>{},
                drvdt ? fields.subspan(drsdt ? 2 * cells : 0, cells) : std::span<const Scalar>{}};
    }

    std::span<const ReportCell> reportCells() override
    { return extractReportCells(deviceReportCells, hostReportCells); }

    std::span<const DryReportCell> dryReportCells() override
    { return extractReportCells(deviceDryReportCells, hostDryReportCells); }

    template<class Record>
    std::span<const Record> extractReportCells(GpuBuffer<Record>& device, std::vector<Record>& host)
    {
        const auto count = deviceIQ.size();
        if (count == 0) { return {}; }
        if (device.size() != count) {
            device = GpuBuffer<Record>(count);
            host.resize(count);
        }
        constexpr unsigned threads = 128;
        reportCellsKernel<<<(count + threads - 1) / threads, threads>>>(
            deviceIQ.data(), device.data(), count);
        OPM_GPU_SAFE_CALL(cudaGetLastError());
        device.copyToHost(host);
        return host;
    }

    std::span<const RateConversionCell> rateConversionState() override
    {
        const auto cells = deviceIQ.size();
        if (deviceRateState.size() != cells) {
            deviceRateState = GpuBuffer<RateConversionCell>(cells);
            hostRateState.resize(cells);
        }
        constexpr unsigned threads = 128;
        rateConversionStateKernel<<<(cells + threads - 1) / threads, threads>>>(
            deviceIQ.data(), deviceRateState.data(), cells);
        OPM_GPU_SAFE_CALL(cudaGetLastError());
        deviceRateState.copyToHost(hostRateState);
        return hostRateState;
    }

    void materializeWellCells(std::span<const unsigned> cells, std::span<IntensiveQuantities> cache) override
    {
        if (cells.empty()) {
            return;
        }
        if (std::ranges::any_of(cells, [&](unsigned cell) { return cell >= deviceIQ.size() || cell >= cache.size(); })) {
            OPM_THROW(std::out_of_range, "Invalid well perforation in device property cache");
        }
        if (wellCells.size() != cells.size()) {
            wellCells = GpuBuffer<unsigned>(cells.size());
            wellIQ = GpuBuffer<GpuIntensiveQuantities>(cells.size());
        }
        wellCells.copyFromHost(cells.data(), cells.size());
        constexpr unsigned threads = 128;
        gatherWellIQKernel<<<(cells.size() + threads - 1) / threads, threads>>>(
            deviceIQ.data(), wellCells.data(), wellIQ.data(), cells.size());
        OPM_GPU_SAFE_CALL(cudaGetLastError());
        if (hostIQ.size() < cells.size()) {
            hostIQ.resize(cells.size(), *prototype);
        }
        wellIQ.copyToHost(hostIQ.data(), cells.size());
        for (std::size_t i = 0; i < cells.size(); ++i) {
            cache[cells[i]].overlayBlackOilFieldsFrom(hostIQ[i]);
        }
    }

    void materialize(std::size_t first, std::span<IntensiveQuantities> outIQ, unsigned timeIdx,
                     std::span<const unsigned char> valid = {}) override
    {
        const auto numDof = outIQ.size();
        if (timeIdx > 1 || (timeIdx == 1 && !previousIqValid)) {
            OPM_THROW(std::logic_error, "Missing device intensive quantity history");
        }
        const auto& source = timeIdx == 0 ? deviceIQ : previousDeviceIQ;
        if ((!valid.empty() && valid.size() != numDof) || first > source.size() || numDof > source.size() - first) {
            OPM_THROW(std::out_of_range, "Host intensive quantity materialization exceeds the grid");
        }
        if (hostIQ.size() < numDof) {
            hostIQ.resize(numDof, *prototype);
        }
        OPM_GPU_SAFE_CALL(cudaMemcpy(hostIQ.data(), source.data() + first,
                                    numDof * sizeof(GpuIntensiveQuantities),
                                    cudaMemcpyDeviceToHost));

#ifdef _OPENMP
#pragma omp parallel for if(numDof >= 16384)
#endif
        for (std::size_t cell = 0; cell < numDof; ++cell) {
            if (valid.empty() || !valid[cell]) {
                outIQ[cell].overlayBlackOilFieldsFrom(hostIQ[cell]);
            }
        }

    }
};

} // namespace dispatcher_detail

template <class CpuTypeTag>
template <class PvtApproaches>
std::unique_ptr<typename GpuBlackoilNohystIntensiveQuantities<CpuTypeTag>::Impl>
GpuBlackoilNohystIntensiveQuantities<CpuTypeTag>::makeImpl(const Problem& cpuProblem)
{
    // The first call comes from the initial solution, so an unsupported
    // deck is rejected before the first time step.
    GpuDispatcherTraits<CpuTypeTag, PvtApproaches>::validate(cpuProblem);
    return std::make_unique<dispatcher_detail::ImplFor<CpuTypeTag, PvtApproaches>>(cpuProblem);
}

} // namespace Opm::gpuistl

#endif // OPM_GPU_BLACKOIL_NOHYST_INTENSIVE_QUANTITIES_IMPL_HPP
