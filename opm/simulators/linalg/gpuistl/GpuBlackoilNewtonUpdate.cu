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
#include <config.h>

// Tricks for older versions of ROCm that do not support alugrid or dune-fem
// (mirrors test_blackoilintensivequantities_gpu.cu).
#ifdef HAVE_DUNE_ALUGRID
#undef HAVE_DUNE_ALUGRID
#endif
#define HAVE_DUNE_ALUGRID 0
#ifdef HAVE_DUNE_FEM
#undef HAVE_DUNE_FEM
#endif
#define HAVE_DUNE_FEM 0

#include <cuda_runtime.h>

#include <cmath>
#include <cstdint>

#include <opm/common/utility/gpuDecorators.hpp>
#include <opm/input/eclipse/Schedule/Events.hpp>
#include <opm/input/eclipse/Schedule/Action/Actions.hpp>
#include <opm/material/common/ResetLocale.hpp>
#include <opm/material/fluidmatrixinteractions/EclDefaultMaterial.hpp>

#include <opm/material/fluidmatrixinteractions/EclMaterialLawTwoPhaseTypes.hpp>
#include <opm/material/fluidmatrixinteractions/EclTwoPhaseMaterial.hpp>
#include <opm/material/fluidmatrixinteractions/PiecewiseLinearTwoPhaseMaterial.hpp>
#include <opm/material/fluidmatrixinteractions/PiecewiseLinearTwoPhaseMaterialParams.hpp>

#include <opm/material/fluidsystems/BlackOilFluidSystem.hpp>
#include <opm/material/fluidsystems/BlackOilFluidSystemNonStatic.hpp>

#include <opm/models/blackoil/blackoilintensivequantities.hh>
#include <opm/models/blackoil/blackoillocalresidualtpfa.hh>
#include <opm/models/blackoil/blackoilmodel.hh>
#include <opm/models/blackoil/blackoilprimaryvariables.hh>
#include <opm/models/discretization/common/fvbaseprimaryvariables.hh>
#include <opm/models/discretization/common/tpfalinearizer.hh>

#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/flow/FlowProblemBlackoilProperties.hpp>
#include <opm/material/fluidmatrixinteractions/GpuEclMaterialLawManager.hpp>
#include <opm/material/thermal/GpuEclThermalLawManager.hpp>
#include <opm/simulators/flow/GpuFlowProblem.hpp>
#include <opm/simulators/linalg/gpuistl/GpuBuffer.hpp>
#include <opm/simulators/linalg/gpuistl/GpuView.hpp>
#include <opm/simulators/linalg/gpuistl/gpu_smart_pointer.hpp>
#include <opm/simulators/linalg/gpuistl/detail/gpu_safe_call.hpp>

#include <opm/simulators/linalg/gpuistl/GpuBlackoilIntensiveQuantitiesDispatcher.hpp>

#include <opm/simulators/flow/FlowGasWaterEnergyTypeTag.hpp>
#include <opm/simulators/linalg/gpuistl/GpuFlowGasWaterEnergyBridge.hpp>
#include <opm/simulators/linalg/gpuistl/GpuFlowGasWaterEnergyContract.hpp>
#include <opm/simulators/linalg/gpuistl/GpuBlackoilNewtonUpdate.hpp>
#include <opm/simulators/linalg/gpuistl/MiniVector.hpp>

namespace Opm::gpuistl {

// status = {first failing cell + 1, failure code, switched count, reserved}.
// Failure codes: 1 = nonfinite correction; 2 = nonfinite resulting variable.
// Only candidate buffers are written: a failure never publishes partial PVs
// or switch history. Correction history stores the unrelaxed correction, as in
// detail::stabilizeNonlinearUpdate(), even when the relaxation factor is one.
template<class TypeTag, class Problem, class FluidSystem, class PrimaryVariables, class Scalar>
__global__ void blackoilNewtonUpdateKernel(
    Problem problem, const FluidSystem* fluidSystem,
    GpuView<const PrimaryVariables> current, GpuView<PrimaryVariables> candidate,
    Scalar* correction, Scalar* previousCorrection,
    GpuView<std::uint8_t> previousSwitch, GpuView<std::uint8_t> candidateSwitch,
    std::uint32_t* status, BlackoilNewtonParams<Scalar> params,
    Scalar relaxation, bool useSOR, bool stabilize)
{
    const std::size_t cell = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (cell >= current.size()) {
        return;
    }
    constexpr unsigned numEq = getPropValue<TypeTag, Properties::NumEq>();
    MiniVector<Scalar, numEq> update;
    for (unsigned eq = 0; eq < numEq; ++eq) {
        const std::size_t index = cell * numEq + eq;
        const Scalar unrelaxed = correction[index];
        Scalar delta = unrelaxed;
        if (stabilize) {
            const Scalar old = previousCorrection[index];
            previousCorrection[index] = unrelaxed;
            if (relaxation != Scalar{1}) {
                delta *= relaxation;
                if (useSOR) {
                    delta += (Scalar{1} - relaxation) * old;
                }
            }
        }
        correction[index] = delta;
        update[eq] = delta;
        if (!std::isfinite(delta)) {
            if (atomicCAS(status, 0u, static_cast<unsigned>(cell + 1)) == 0u) {
                status[1] = 1u;
            }
            return;
        }
    }
    candidate[cell] = current[cell];
    const bool switched = BlackOilNewtonUpdate<TypeTag>::update(
        problem, *fluidSystem, static_cast<unsigned>(cell), candidate[cell],
        current[cell], update, params, previousSwitch[cell] != 0);
    for (unsigned eq = 0; eq < numEq; ++eq) {
        if (!std::isfinite(candidate[cell][eq])) {
            if (atomicCAS(status, 0u, static_cast<unsigned>(cell + 1)) == 0u) {
                status[1] = 2u;
            }
            return;
        }
    }
    candidateSwitch[cell] = switched;
    if (switched) {
        atomicAdd(status + 2, 1u);
    }
}

// The caller orders solver completion before this operation, then reads the
// compact status and commits the candidate only on success. There is no bulk
// transfer, allocation, or device-wide synchronization in this launch helper.
template<class DeviceTypeTag, class Bridge>
void launchBlackoilNewtonUpdate(Bridge& bridge,
                               const BlackoilNewtonParams<typename Bridge::Scalar>& params,
                               typename Bridge::Scalar relaxation,
                               bool useSOR, bool stabilize)
{
    bridge.clearUpdateStatus();
    const auto current = bridge.primaryVariablesView(0);
    if (current.size() == 0) {
        return;
    }
    constexpr unsigned blockSize = 128;
    const unsigned gridSize = static_cast<unsigned>((current.size() + blockSize - 1) / blockSize);
    blackoilNewtonUpdateKernel<DeviceTypeTag><<<gridSize, blockSize, 0, bridge.stream()>>>(
        bridge.flowProblemView(), &bridge.deviceFluidSystem(), current,
        bridge.scratchPrimaryVariablesView(), bridge.correction().data(),
        bridge.previousCorrection().data(), bridge.switchedLastIterationView(),
        bridge.scratchSwitchHistoryView(), bridge.updateStatusView().data(),
        params, relaxation, useSOR, stabilize);
    OPM_GPU_SAFE_CALL(cudaGetLastError());
}

// Keep the Newton kernel (including its PVT and material-law call graph) in
// this translation unit. CMake disables FP contraction only for this source;
// GPU property evaluation retains its existing compiler settings.
using NewtonDeviceTag = Properties::TTag::FlowGasWaterEnergyDeviceTypeTag<GpuView>;
using NewtonCpuTag = Properties::TTag::FlowGasWaterEnergyProblem;
using NewtonCpuAssemblyTag = Properties::TTag::FlowGasWaterEnergyProblemGPU;
using NewtonBridge = GpuFlowGasWaterEnergyBridge<NewtonCpuTag, NewtonDeviceTag>;
using NewtonAssemblyBridge = GpuFlowGasWaterEnergyBridge<NewtonCpuAssemblyTag, NewtonDeviceTag>;

template void launchBlackoilNewtonUpdate<NewtonDeviceTag, NewtonBridge>(
    NewtonBridge&, const BlackoilNewtonParams<NewtonBridge::Scalar>&,
    NewtonBridge::Scalar, bool, bool);
template void launchBlackoilNewtonUpdate<NewtonDeviceTag, NewtonAssemblyBridge>(
    NewtonAssemblyBridge&, const BlackoilNewtonParams<NewtonAssemblyBridge::Scalar>&,
    NewtonAssemblyBridge::Scalar, bool, bool);

} // namespace Opm::gpuistl
