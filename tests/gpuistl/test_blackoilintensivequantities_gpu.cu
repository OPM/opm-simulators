/*
  Copyright 2025 Equinor ASA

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

// Tricks for older versions of ROCm that do not support alugrid
// or dune fem. Note that these changes are only valid for this test file.
#ifdef HAVE_DUNE_ALUGRID
#undef HAVE_DUNE_ALUGRID
#endif
#define HAVE_DUNE_ALUGRID 0
#ifdef HAVE_DUNE_FEM
#undef HAVE_DUNE_FEM
#endif
#define HAVE_DUNE_FEM 0

#include <flow/flow_gpu.hpp>

#include <opm/common/utility/gpuDecorators.hpp>
#include <opm/material/common/ResetLocale.hpp>
#include <opm/material/fluidmatrixinteractions/EclDefaultMaterial.hpp>
#define HAVE_ECL_INPUT 1


#define BOOST_TEST_MODULE TestBlackOilIntensiveQuantitiesGPU

#include <boost/test/unit_test.hpp>
#include <cuda.h>
#include <cuda_runtime.h>
#include <opm/common/ErrorMacros.hpp>
#include <opm/models/blackoil/blackoilmodel.hh>
#include <opm/models/blackoil/blackoilprimaryvariables.hh>
#include <opm/models/discretization/common/fvbaseprimaryvariables.hh>
#include <opm/models/discretization/common/tpfalinearizer.hh>
#include <opm/models/io/dgfvanguard.hh>
#include <opm/models/utils/start.hh>
#include <opm/simulators/flow/Main.hpp>
#include <opm/simulators/linalg/gpuistl/detail/gpu_safe_call.hpp>
#include <opm/simulators/linalg/gpuistl/gpu_smart_pointer.hpp>
#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/EclipseState/EclipseState.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>
#include <opm/input/eclipse/Python/Python.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/material/fluidsystems/BlackOilFluidSystem.hpp>
#include <opm/material/fluidsystems/BlackOilFluidSystemNonStatic.hpp>
#include <opm/models/blackoil/blackoilintensivequantities.hh>
#include <opm/models/nonlinear/newtonmethodparams.hpp>
#include <opm/simulators/flow/equil/EquilibrationHelpers.hpp>
#include <opm/simulators/flow/equil/InitStateEquil.hpp>
#include <opm/simulators/linalg/gpuistl/GpuBuffer.hpp>
#include <opm/simulators/linalg/gpuistl/GpuVector.hpp>
#include <opm/simulators/linalg/gpuistl/GpuView.hpp>
#include <opm/simulators/linalg/gpuistl/detail/gpu_constants.hpp>
#include <opm/material/densead/Evaluation.hpp>
#include <opm/models/utils/simulator.hh>
#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/flow/FlowProblemBlackoilProperties.hpp>
#include <opm/simulators/utils/moduleVersion.hpp>
#include <opm/simulators/flow/BlackoilModelParameters.hpp>
#include <opm/simulators/flow/FlowGenericVanguard.hpp>
#include <opm/simulators/linalg/parallelbicgstabbackend.hh>
#include <opm/simulators/wells/BlackoilWellModel.hpp>

#include <opm/material/fluidmatrixinteractions/EclMaterialLawTwoPhaseTypes.hpp>
#include <opm/material/fluidmatrixinteractions/EclTwoPhaseMaterial.hpp>
#include <opm/material/fluidmatrixinteractions/PiecewiseLinearTwoPhaseMaterial.hpp>
#include <opm/material/fluidmatrixinteractions/PiecewiseLinearTwoPhaseMaterialParams.hpp>
#include <opm/models/blackoil/blackoillocalresidualtpfa.hh>

#include <opm/material/fluidmatrixinteractions/GpuEclMaterialLawManager.hpp>
#include <opm/material/thermal/GpuEclThermalLawManager.hpp>
#include <opm/simulators/flow/GpuFlowProblem.hpp>

#include <opm/simulators/flow/FlowGasWaterEnergyTypeTag.hpp>
#include <opm/simulators/linalg/gpuistl/GpuBlackoilIntensiveQuantitiesDispatcher.hpp>
#include <opm/simulators/linalg/gpuistl/GpuFlowGasWaterEnergyTypeTags.hpp>

#include "GpuTestHelpers.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <future>
#include <iostream>
#include <limits>
#include <memory>
#include <new>
#include <string>
#include <string_view>
#include <sstream>
#include <type_traits>
#include <vector>

namespace Opm {
    // Definition to resolve linking error in test
    std::string moduleVersionName() { return "test-version"; }
}


/// Build a CO2STORE WATER+GAS deck with the requested DIMENS. The grid is
/// a uniform unit-cube grid; PERMX/PORO are constant. EQUIL gives the
/// pressure profile so different cells (different depths) get different
/// fluid states, exercising the per-cell update on both CPU and GPU.
static std::string makeDeckString(int nx, int ny, int nz)
{
    const long total = static_cast<long>(nx) * ny * nz;
    const long areal = static_cast<long>(nx) * ny;
    std::ostringstream o;
    o << "RUNSPEC\n"
      << "DIMENS\n" << nx << ' ' << ny << ' ' << nz << " /\n"
      << "EQLDIMS\n/\n"
      << "TABDIMS\n/\n"
      << "WATER\nGAS\nCO2STORE\nTHERMAL\nMETRIC\n"
      << "GRID\n"
      << "GRIDFILE\n0 0 /\n"
      << "DX\n" << total << "*1 /\n"
      << "DY\n" << total << "*1 /\n"
      << "DZ\n" << total << "*1 /\n"
      << "BOX\n1 " << nx << " 1 " << ny << " 1 1 /\n"
      << "TOPS\n" << areal << "*0 /\n"
      << "ENDBOX\n"
      << "PERMX\n" << total << "*1013.25 /\n"
      << "PORO\n" << total << "*0.25 /\n"
      << "COPY\nPERMX PERMY /\nPERMX PERMZ /\n/\n"
      << "THCONR\n" << total << "*1.5 /\n"
      << "PROPS\n"
      << "SGWFN\n"
      << "0.000000E+00 0.000000E+00 1.000000E+00 3.060000E-02\n"
      << "1.000000E+00 1.000000E+00 0.000000E+00 3.060000E-01 /\n"
      << "SPECROCK\n20 2125.0  100 2125.0 /\n"
      << "SOLUTION\n"
      << "RPTRST\n'BASIC=0' /\n"
      << "EQUIL\n0 300 100 0 0 0 1 1 0 /\n"
      << "RTEMPVD\n0 36.12\n1000 70.0 /\n"
      << "SCHEDULE\n"
      << "RPTRST\n'BASIC=0' /\n"
      << "TSTEP\n1 /";
    return o.str();
}


static constexpr const char* deckString1 = "-- =============== RUNSPEC\n"
                                           "RUNSPEC\n"
                                           "DIMENS\n"
                                           "3 3 3 /\n"
                                           "EQLDIMS\n"
                                           "/\n"
                                           "TABDIMS\n"
                                           "/\n"
                                           "WATER\n"
                                           "GAS\n"
                                           "CO2STORE\n"
                                           "THERMAL\n"
                                           "METRIC\n"
                                           "-- =============== GRID\n"
                                           "GRID\n"
                                           "GRIDFILE\n"
                                           "0 0 /\n"
                                           "DX\n"
                                           "27*1 /\n"
                                           "DY\n"
                                           "27*1 /\n"
                                           "DZ\n"
                                           "27*1 /\n"
                                           "BOX\n"
                                           "1 3 1 3 1 1 /\n"
                                           "TOPS\n"
                                           "9*0 /\n"
                                           "ENDBOX\n"
                                           "PERMX\n"
                                           "27*1013.25 /\n"
                                           "PORO\n"
                                           "27*0.25 /\n"
                                           "COPY\n"
                                           "PERMX PERMY /\n"
                                           "PERMX PERMZ /\n"
                                           "/\n"
                                           "THCONR\n"
                                           "27*1.5 /\n"
                                           "-- =============== PROPS\n"
                                           "PROPS\n"
                                           "SGWFN\n"
                                           "0.000000E+00 0.000000E+00 1.000000E+00 3.060000E-02\n"
                                           "1.000000E+00 1.000000E+00 0.000000E+00 3.060000E-01 /\n"
                                           "SPECROCK\n"
                                           "20 2125.0  100 2125.0 /\n"
                                           "-- =============== SOLUTION\n"
                                           "SOLUTION\n"
                                           "RPTRST\n"
                                           "'BASIC=0' /\n"
                                           "EQUIL\n"
                                           "0 300 100 0 0 0 1 1 0 /\n"
                                           "RTEMPVD\n"
                                           "0 36.12\n"
                                           "1000 70.0 /\n"
                                           "-- =============== SCHEDULE\n"
                                           "SCHEDULE\n"
                                           "RPTRST\n"
                                           "'BASIC=0' /\n"
                                           "TSTEP\n"
                                           "1 /";

using ScalarToUse = Opm::GetPropType<Opm::Properties::TTag::FlowProblem, Opm::Properties::Scalar>;

using FluidSystem = Opm::BlackOilFluidSystem<ScalarToUse>;

template <class Value>
OPM_HOST_DEVICE double asDouble(const Value& value)
{
    if constexpr (requires { value.value(); }) {
        return static_cast<double>(value.value());
    }
    else {
        return static_cast<double>(value);
    }
}

/// Compare two scalar-or-Evaluation quantities. Always compares the value
/// part. When \p checkDerivatives is true and both operands are
/// `DenseAd::Evaluation`s, also checks every partial derivative using
/// \c BOOST_CHECK_CLOSE with the supplied tolerance and increments
/// \p derivativeComparisons by the number of partial derivatives compared.
/// If \p checkDerivatives is true but the operands are not Evaluations,
/// the test fails with \c BOOST_FAIL so a misconfigured derivative test
/// cannot silently pass on plain scalars.
template <class CpuValue, class GpuValue>
void checkValueAndDerivatives(const CpuValue& cpuValue,
                              const GpuValue& gpuValue,
                              double tol,
                              bool checkDerivatives,
                              const char* label,
                              std::size_t& derivativeComparisons)
{
    BOOST_CHECK_CLOSE(asDouble(cpuValue), asDouble(gpuValue), tol);

    if (!checkDerivatives) {
        return;
    }

    if constexpr (requires {
                      CpuValue::numVars;
                      cpuValue.derivative(0);
                      GpuValue::numVars;
                      gpuValue.derivative(0);
                  })
    {
        static_assert(static_cast<int>(CpuValue::numVars)
                          == static_cast<int>(GpuValue::numVars),
                      "CPU and GPU Evaluation types must have the same numVars");
        static_assert(static_cast<int>(CpuValue::numVars) > 0,
                      "Derivative comparison requires at least one partial derivative");
        for (int derivIdx = 0; derivIdx < CpuValue::numVars; ++derivIdx) {
            const double cpuDerivative = static_cast<double>(cpuValue.derivative(derivIdx));
            const double gpuDerivative = static_cast<double>(gpuValue.derivative(derivIdx));
            BOOST_CHECK_MESSAGE(std::abs(cpuDerivative - gpuDerivative)
                                    <= tol * (1.0 + std::abs(cpuDerivative)),
                                label << " derivative[" << derivIdx
                                      << "] cpu=" << cpuDerivative
                                      << " gpu=" << gpuDerivative);
            ++derivativeComparisons;
        }
    }
    else {
        BOOST_FAIL(std::string("checkDerivatives=true but ") + label
                   + " is not a DenseAd::Evaluation");
    }
}

namespace Opm
{
namespace Properties
{
namespace TTag
{

/// CPU side mirror of the simulation TypeTag, with diffusion/dispersion
/// disabled because the simpler \c BlackOilIntensiveQuantities::update()
/// overload used in this test does not support them. All other property
/// bindings (Indices, MaterialLaw, FluidSystem, etc.) are inherited as-is
/// from \c FlowGasWaterEnergyProblem.
struct FlowGasWaterEnergyProblemTest {
    using InheritsFrom = std::tuple<FlowGasWaterEnergyProblem>;
};

/// CPU TypeTag used by the real-deck test: identical to the production
/// \c FlowGasWaterEnergyProblem (does not force-disable diffusion or
/// dispersion) so that decks enabling those keywords can construct the
/// simulator successfully.
struct FlowGasWaterEnergyProblemTestRealDeck {
    using InheritsFrom = std::tuple<FlowGasWaterEnergyProblem>;
};

template <template <class> class Storage>
struct to_gpu_type<FlowGasWaterEnergyProblemTest, Storage> {
    using type = FlowGasWaterEnergyDeviceTypeTag<Storage>;
};

template <template <class> class Storage>
struct to_gpu_type<FlowGasWaterEnergyProblemTestRealDeck, Storage> {
    using type = FlowGasWaterEnergyDeviceTypeTag<Storage>;
};

} // namespace TTag

template <class TypeTag>
struct EnableDiffusion<TypeTag, TTag::FlowGasWaterEnergyProblemTestRealDeck>
{ static constexpr bool value = false; };

template <class TypeTag>
struct EnableDispersion<TypeTag, TTag::FlowGasWaterEnergyProblemTestRealDeck>
{ static constexpr bool value = false; };

template <class TypeTag>
struct EnableDiffusion<TypeTag, TTag::FlowGasWaterEnergyProblemTest>
{ static constexpr bool value = false; };

template <class TypeTag>
struct EnableDispersion<TypeTag, TTag::FlowGasWaterEnergyProblemTest>
{ static constexpr bool value = false; };

} // namespace Properties

} // namespace Opm

using TypeTag = Opm::Properties::TTag::FlowGasWaterEnergyProblemTest;
using TypeNacht = Opm::Properties::TTag::FlowGasWaterEnergyDummyProblemGPU;

template <class GpuProblem, class PrimaryVariables, class IntensiveQuantities>
__global__ void
updateAllCellsKernel(GpuProblem problem,
                     Opm::gpuistl::GpuView<const PrimaryVariables> primaryVariables,
                     Opm::gpuistl::GpuView<IntensiveQuantities> outIntensiveQuantities,
                     std::size_t numCells)
{
    const std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= numCells) {
        return;
    }
    IntensiveQuantities intensiveQuantities = outIntensiveQuantities[i];
    intensiveQuantities.update(problem, primaryVariables[i], static_cast<unsigned>(i), 0);
    intensiveQuantities.updateEnergyQuantities_(problem, static_cast<unsigned>(i), 0u);
    outIntensiveQuantities[i] = intensiveQuantities;
}

template <class T>
class ManagedGpuObject
{
public:
    explicit ManagedGpuObject(const T& value)
        : object_(Opm::gpuistl::make_gpu_managed_unique_ptr<T>(value))
    {}

    T& operator*() { return *object_; }
    const T& operator*() const { return *object_; }
    T* operator->() { return object_.get(); }
    const T* operator->() const { return object_.get(); }

private:
    std::unique_ptr<T, Opm::gpuistl::GpuManagedDeleter<T>> object_;
};

/// One-shot global initialization of MPI, communicator, and parameter
/// registration. Safe to call from multiple BOOST test cases; only the
/// first call performs the work.
static void initSimulatorOnce()
{
    static bool done = false;
    if (done) {
        return;
    }
    using namespace Opm;
    int argc1 = boost::unit_test::framework::master_test_suite().argc;
    char** argv1 = boost::unit_test::framework::master_test_suite().argv;
#if HAVE_DUNE_FEM
    Dune::Fem::MPIManager::initialize(argc1, argv1);
#else
    Dune::MPIHelper::instance(argc1, argv1);
#endif
    FlowGenericVanguard::setCommunication(std::make_unique<Opm::Parallel::Communication>());
    Opm::ThreadManager::registerParameters();
    Opm::NewtonMethodParams<double>::registerParameters();
    BlackoilModelParameters<ScalarToUse>::registerParameters();
    AdaptiveTimeStepping<TypeTag>::registerParameters();
    Parameters::Register<Parameters::EnableTerminalOutput>(
        "Dummy added for the well model to compile.");
    registerAllParameters_<TypeTag>(/*finalizeRegistration=*/false);
    // Also register parameters for the RealDeck TypeTag here so that all
    // tests in the same process share a single (still-open) registration
    // pass. Once endRegistration() (called via setupParameters_) closes
    // registration, no further parameters can be added globally.
    using RealDeckTypeTag = Opm::Properties::TTag::FlowGasWaterEnergyProblemTestRealDeck;
    AdaptiveTimeStepping<RealDeckTypeTag>::registerParameters();
    registerAllParameters_<RealDeckTypeTag>(/*finalizeRegistration=*/false);
    using ProductionTypeTag = Opm::Properties::TTag::FlowGasWaterEnergyProblem;
    AdaptiveTimeStepping<ProductionTypeTag>::registerParameters();
    registerAllParameters_<ProductionTypeTag>(/*finalizeRegistration=*/false);
    using GpuAssemblyTypeTag = Opm::Properties::TTag::FlowGasWaterEnergyProblemGPU;
    AdaptiveTimeStepping<GpuAssemblyTypeTag>::registerParameters();
    registerAllParameters_<GpuAssemblyTypeTag>(/*finalizeRegistration=*/false);
    Parameters::endRegistration();
    done = true;
}

/// Run the per-cell intensive quantities update on both GPU and CPU for the
/// deck stored at \p deckPath, optionally measuring wall-clock time on both
/// sides.
///
/// Correctness is checked by comparing CPU vs GPU intensive quantities
/// cell-by-cell at indices \p i = 0, \p sampleStride, 2*\p sampleStride, ...
///
/// \param deckPath        path to a CO2STORE WATER+GAS deck written to disk
/// \param expectedNumCells number of grid cells the deck describes
/// \param sampleStride    stride for sampled correctness; 1 means full check
/// \param measureTiming   if true, prints CPU and GPU wall-clock to stdout
static void runIntensiveQuantitiesTestForDeck(const std::string& deckPath,
                                              std::size_t expectedNumCells,
                                              std::size_t sampleStride,
                                              bool measureTiming,
                                              bool checkDerivatives = false)
{
    Opm::resetLocale();
    initSimulatorOnce();

    using namespace Opm;
    using Simulator = Opm::GetPropType<TypeTag, Opm::Properties::Simulator>;

    const auto filenameArg = std::string{"--ecl-deck-file-name="} + deckPath;
    const char* argv2[] = {
        "test_gpuflowproblem",
        filenameArg.c_str(),
    };
    Opm::setupParameters_<TypeTag>(/*argc=*/sizeof(argv2) / sizeof(argv2[0]),
                                   argv2,
                                   /*registerParams=*/false,
                                   /*allowUnused=*/true,
                                   /*handleHelp=*/false,
                                   /*myRank=*/0);

    Opm::FlowGenericVanguard::readDeck(deckPath, /*ignoredKeywords=*/"");
    auto sim = std::make_unique<Simulator>();
    sim->model().applyInitialSolution();

    auto& cpuProblem = sim->problem();
    auto& dynamicFluidSystem = FluidSystem::getNonStaticInstance();

    auto dynamicGpuFluidSystemBuffer  = ::Opm::gpuistl::copy_to_gpu<Opm::Co2StorePvtApproaches>(dynamicFluidSystem);
    auto dynamicGpuFluidSystemView = ::Opm::gpuistl::make_view(dynamicGpuFluidSystemBuffer);

    // Place the FluidSystemView in unified memory so that the device-side
    // BlackOilFluidState pointer dereference is valid both on host and on
    // device.
    using FluidSystemViewType = std::decay_t<decltype(dynamicGpuFluidSystemView)>;
    ManagedGpuObject<FluidSystemViewType> managedFluidSystemView(dynamicGpuFluidSystemView);

    using CpuMaterialLawManager = typename Opm::GetProp<TypeTag, Opm::Properties::MaterialLaw>::EclMaterialLawManager;
    using Traits = typename CpuMaterialLawManager::MaterialLaw::Traits;
    using TwoPhaseTraits = Opm::TwoPhaseMaterialTraits<ScalarToUse,
                                                       Traits::wettingPhaseIdx,
                                                       Traits::nonWettingPhaseIdx>;
    using GpuPiecewiseLinearParams = Opm::PiecewiseLinearTwoPhaseMaterialParams<
        TwoPhaseTraits, Opm::gpuistl::GpuView<const ScalarToUse>>;
    using GpuPiecewiseLinearLaw = Opm::PiecewiseLinearTwoPhaseMaterial<TwoPhaseTraits, GpuPiecewiseLinearParams>;
    using GpuMaterialLawParams = Opm::EclTwoPhaseMaterialParams<
        Traits, GpuPiecewiseLinearParams, GpuPiecewiseLinearParams, GpuPiecewiseLinearParams,
        Opm::gpuistl::ValueAsPointer>;
    using GpuMaterialLaw = Opm::EclTwoPhaseMaterial<
        Traits, GpuPiecewiseLinearLaw, GpuPiecewiseLinearLaw, GpuPiecewiseLinearLaw,
        GpuMaterialLawParams>;
    using GpuManagerBuffer = Opm::EclMaterialLaw::GpuManager<
        Traits, GpuPiecewiseLinearLaw, GpuPiecewiseLinearLaw,
        Opm::gpuistl::GpuBuffer, GpuMaterialLaw>;
    using GpuThermalManagerBuffer = Opm::EclThermalLaw::GpuManager<
        ScalarToUse, FluidSystemViewType,
        Opm::gpuistl::GpuBuffer, Opm::gpuistl::GpuView>;
    using GpuProblemBuffer = Opm::GpuFlowProblem<ScalarToUse, GpuManagerBuffer, Opm::gpuistl::GpuBuffer, GpuThermalManagerBuffer>;

    GpuProblemBuffer gpuProblemBuffer(cpuProblem);
    auto gpuProblemView = Opm::gpuistl::make_view(gpuProblemBuffer);

    const std::size_t numCells = cpuProblem.model().numGridDof();
    BOOST_REQUIRE_EQUAL(numCells, expectedNumCells);
    BOOST_REQUIRE_GT(numCells, 0u);

    using PrimaryVariablesGpu = Opm::BlackOilPrimaryVariables<TypeNacht, Opm::gpuistl::MiniVector>;
    using IntensiveQuantitiesCpu = Opm::BlackOilIntensiveQuantities<TypeTag>;
    using IntensiveQuantitiesGpu = Opm::BlackOilIntensiveQuantities<TypeNacht>;
    static_assert(std::is_trivially_copyable_v<typename IntensiveQuantitiesGpu::FluidState>,
                  "the fluid state is copied byte-wise to and from the device");

    const auto& cpuSolution = cpuProblem.model().solution(/*timeIdx=*/0);
    BOOST_REQUIRE_EQUAL(cpuSolution.size(), numCells);
    std::vector<PrimaryVariablesGpu> hostPrimaryVariablesGpu;
    hostPrimaryVariablesGpu.reserve(numCells);
    for (std::size_t i = 0; i < numCells; ++i) {
        hostPrimaryVariablesGpu.emplace_back(cpuSolution[i]);
    }
    Opm::gpuistl::GpuBuffer<PrimaryVariablesGpu> primaryVariablesBuffer(hostPrimaryVariablesGpu);

    IntensiveQuantitiesCpu cpuIntensiveQuantitiesPrototype;
    IntensiveQuantitiesGpu gpuIntensiveQuantitiesPrototype = cpuIntensiveQuantitiesPrototype.template withOtherFluidSystem<TypeNacht>(*managedFluidSystemView);
    if (measureTiming) {
        std::cout << std::format("[timing] sizeof(IntensiveQuantitiesGpu)={}  sizeof(IntensiveQuantitiesCpu)={}  "
                                 "sizeof(PrimaryVariablesGpu)={}  cells={}  "
                                 "approx GPU mem for IQ buffer={:.2f} MiB\n",
                                 sizeof(IntensiveQuantitiesGpu), sizeof(IntensiveQuantitiesCpu),
                                 sizeof(PrimaryVariablesGpu), numCells,
                                 (sizeof(IntensiveQuantitiesGpu) * numCells) / (1024.0 * 1024.0));
    }
    std::vector<IntensiveQuantitiesGpu> hostIntensiveQuantities(numCells, gpuIntensiveQuantitiesPrototype);
    Opm::gpuistl::GpuBuffer<IntensiveQuantitiesGpu> intensiveQuantitiesBuffer(hostIntensiveQuantities);

    const unsigned blockSize = 64u;
    const int gridSize = Opm::gpuistl::test::numBlocks(numCells, blockSize);

    // Time the GPU kernel using CUDA events (excludes the host-to-device
    // setup and device-to-host copy already done via GpuBuffer ctors above).
    cudaEvent_t eventStart{}, eventStop{};
    OPM_GPU_SAFE_CALL(cudaEventCreate(&eventStart));
    OPM_GPU_SAFE_CALL(cudaEventCreate(&eventStop));
    OPM_GPU_SAFE_CALL(cudaEventRecord(eventStart));
    updateAllCellsKernel<<<gridSize, blockSize>>>(
        gpuProblemView,
        Opm::gpuistl::GpuView<const PrimaryVariablesGpu>(primaryVariablesBuffer.data(), primaryVariablesBuffer.size()),
        Opm::gpuistl::GpuView<IntensiveQuantitiesGpu>(intensiveQuantitiesBuffer.data(), intensiveQuantitiesBuffer.size()),
        numCells);
    OPM_GPU_SAFE_CALL(cudaEventRecord(eventStop));
    OPM_GPU_SAFE_CALL(cudaEventSynchronize(eventStop));
    OPM_GPU_SAFE_CALL(cudaGetLastError());
    float gpuMilliseconds = 0.0f;
    OPM_GPU_SAFE_CALL(cudaEventElapsedTime(&gpuMilliseconds, eventStart, eventStop));
    OPM_GPU_SAFE_CALL(cudaEventDestroy(eventStart));
    OPM_GPU_SAFE_CALL(cudaEventDestroy(eventStop));

    // CPU reference: same per-cell update on the host side using the full
    // CPU problem; time it with std::chrono.
    std::vector<IntensiveQuantitiesCpu> cpuIntensiveQuantities(numCells);
    const auto cpuT0 = std::chrono::steady_clock::now();
    for (std::size_t i = 0; i < numCells; ++i) {
        cpuIntensiveQuantities[i].update(cpuProblem,
                                         cpuSolution[i],
                                         static_cast<unsigned>(i),
                                         0);
    }
    const auto cpuT1 = std::chrono::steady_clock::now();
    const double cpuMilliseconds =
        std::chrono::duration<double, std::milli>(cpuT1 - cpuT0).count();

    if (measureTiming) {
        std::cout << std::format("[timing] cells={}  CPU={:.3f} ms  GPU(kernel)={:.3f} ms  "
                                 "speedup={:.2f}x\n",
                                 numCells, cpuMilliseconds, gpuMilliseconds,
                                 cpuMilliseconds / gpuMilliseconds);
    }

    // Bring GPU intensive quantities back and compare cells (sampled by sampleStride).
    std::vector<IntensiveQuantitiesGpu> gpuIntensiveQuantitiesHost(numCells, gpuIntensiveQuantitiesPrototype);
    Opm::gpuistl::detail::gpuMemcpyDeviceToHost(
        gpuIntensiveQuantitiesHost.data(), intensiveQuantitiesBuffer.data(), numCells);
    BOOST_REQUIRE_EQUAL(gpuIntensiveQuantitiesHost.size(), numCells);

    constexpr double tol = 1e-6;
    // Active phase indices for CO2STORE WATER+GAS (oil disabled).
    constexpr unsigned waterPhaseIdx = FluidSystem::waterPhaseIdx;
    constexpr unsigned gasPhaseIdx   = FluidSystem::gasPhaseIdx;
    const unsigned activePhases[] = {waterPhaseIdx, gasPhaseIdx};

    std::size_t checked = 0;
    std::size_t derivativeComparisons = 0;
    for (std::size_t i = 0; i < numCells; i += sampleStride) {
        const auto& cpuIQ = cpuIntensiveQuantities[i];
        const auto& gpuIQ = gpuIntensiveQuantitiesHost[i];
        const auto& cpuFluidState = cpuIQ.fluidState();
        const auto& gpuFluidState = gpuIQ.fluidState();

        // Per-phase fluid state quantities for the active phases. Restricted
        // to fields that are stored directly on the FluidState (no call into
        // the underlying FluidSystem), since the GPU-side FluidState's
        // FluidSystem holds device pointers (GpuView) that are not
        // dereferenceable on the host.
        for (unsigned p : activePhases) {
            checkValueAndDerivatives(cpuFluidState.saturation(p),
                                     gpuFluidState.saturation(p),
                                     tol, checkDerivatives, "saturation",
                                     derivativeComparisons);
            checkValueAndDerivatives(cpuFluidState.pressure(p),
                                     gpuFluidState.pressure(p),
                                     tol, checkDerivatives, "pressure",
                                     derivativeComparisons);
            checkValueAndDerivatives(cpuFluidState.density(p),
                                     gpuFluidState.density(p),
                                     tol, checkDerivatives, "density",
                                     derivativeComparisons);
            checkValueAndDerivatives(cpuFluidState.invB(p),
                                     gpuFluidState.invB(p),
                                     tol, checkDerivatives, "invB",
                                     derivativeComparisons);
            // Mobility now goes through the opm-common EclTwoPhaseMaterial
            // (relativePermeabilities) on both CPU and GPU, so the values
            // must agree to the same tolerance as the rest of the IQ.
            checkValueAndDerivatives(cpuIQ.mobility(p),
                                     gpuIQ.mobility(p),
                                     tol, checkDerivatives, "mobility",
                                     derivativeComparisons);
        }

        // Scalar / per-cell quantities. Both CPU and GPU FluidState configs
        // have enableVapwat=true and enableDisgasInWater=true so Rsw/Rvw are
        // stored on both sides.
        checkValueAndDerivatives(cpuFluidState.Rsw(), gpuFluidState.Rsw(),
                                 tol, checkDerivatives, "Rsw",
                                 derivativeComparisons);
        checkValueAndDerivatives(cpuFluidState.Rvw(), gpuFluidState.Rvw(),
                                 tol, checkDerivatives, "Rvw",
                                 derivativeComparisons);
        BOOST_CHECK_EQUAL(static_cast<unsigned>(cpuFluidState.pvtRegionIndex()),
                          static_cast<unsigned>(gpuFluidState.pvtRegionIndex()));

        checkValueAndDerivatives(cpuIQ.porosity(), gpuIQ.porosity(),
                                 tol, checkDerivatives, "porosity",
                                 derivativeComparisons);
        BOOST_CHECK_CLOSE(static_cast<double>(cpuIQ.referencePorosity()),
                          static_cast<double>(gpuIQ.referencePorosity()), tol);
        checkValueAndDerivatives(cpuIQ.rockCompTransMultiplier(),
                                 gpuIQ.rockCompTransMultiplier(),
                                 tol, checkDerivatives, "rockCompTransMultiplier",
                                 derivativeComparisons);

        ++checked;
    }
    BOOST_TEST_MESSAGE("Per-cell GPU vs CPU IQ comparison: checked "
                       << checked << " / " << numCells << " cells");
    if (checkDerivatives) {
        BOOST_TEST_MESSAGE("Derivative comparisons performed: " << derivativeComparisons);
        // Guard against silent regressions: if checkDerivatives is requested
        // but the helper never actually compared a derivative (e.g. because
        // the IQ types degraded to plain scalars), fail loudly.
        BOOST_REQUIRE_GT(derivativeComparisons, 0u);
    }
}

/// RAII wrapper around a temporary file. The file is deleted when the
/// object goes out of scope.
struct TemporaryFile {
    std::filesystem::path path;
    explicit TemporaryFile(std::string_view filename)
        : path(std::filesystem::temp_directory_path() / filename) {}
    ~TemporaryFile() { std::filesystem::remove(path); }
    TemporaryFile(const TemporaryFile&) = delete;
    TemporaryFile& operator=(const TemporaryFile&) = delete;
};

using ProductionTypeTag = Opm::Properties::TTag::FlowGasWaterEnergyProblem;

template <class IQ>
__global__ void makeFirstStorageBlockSingular(Opm::gpuistl::GpuView<IQ> iq)
{
    using Evaluation = std::remove_cvref_t<decltype(iq[0].porosity())>;
    const_cast<Evaluation&>(iq[0].porosity()) = Evaluation(0.0);
}

template <class SimulatorTypeTag = ProductionTypeTag>
static auto makeProductionSimulator(const std::string& deckPath, bool gpuProperties = false,
                                    bool thermodynamicHints = false)
{
    Opm::resetLocale();
    initSimulatorOnce();

    const auto filenameArg = std::string{"--ecl-deck-file-name="} + deckPath;
    const char* argv[] = {
        "test_gpu_blackoil_dispatcher",
        filenameArg.c_str(),
        gpuProperties ? "--experimental-compute-properties-on-gpu=true"
                      : "--experimental-compute-properties-on-gpu=false",
        thermodynamicHints ? "--enable-thermodynamic-hints=true" : "--enable-thermodynamic-hints=false",
        "--enable-storage-cache=false",
    };
    Opm::setupParameters_<SimulatorTypeTag>(sizeof(argv) / sizeof(argv[0]),
                                              argv,
                                              /*registerParams=*/false,
                                              /*allowUnused=*/true,
                                              /*handleHelp=*/false,
                                              /*myRank=*/0);

    Opm::FlowGenericVanguard::readDeck(deckPath, /*ignoredKeywords=*/"");
    using Simulator = Opm::GetPropType<SimulatorTypeTag, Opm::Properties::Simulator>;
    auto sim = std::make_unique<Simulator>();
    sim->model().applyInitialSolution();
    sim->model().invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);
    return sim;
}

static void runProductionDispatcherTest(const std::string& deckPath)
{
    using IntensiveQuantities =
        Opm::GetPropType<ProductionTypeTag, Opm::Properties::IntensiveQuantities>;
    const auto sim = makeProductionSimulator(deckPath);

    const auto& problem = sim->problem();
    const auto solution = problem.model().solution(/*timeIdx=*/0);
    const std::size_t numCells = problem.model().numGridDof();
    BOOST_REQUIRE_EQUAL(solution.size(), numCells);

    auto intensiveQuantities = problem.model().intensiveQuantityCache()[0];
    std::vector<double> mobilityBefore(numCells * 2u);
    std::vector<double> waterDensityBefore(numCells);
    constexpr unsigned activePhases[] = {FluidSystem::waterPhaseIdx,
                                         FluidSystem::gasPhaseIdx};
    for (std::size_t i = 0; i < numCells; ++i) {
        for (unsigned phaseOffset = 0; phaseOffset < 2u; ++phaseOffset) {
            mobilityBefore[2u * i + phaseOffset]
                = asDouble(intensiveQuantities[i].mobility(activePhases[phaseOffset]));
        }
        waterDensityBefore[i]
            = asDouble(intensiveQuantities[i].fluidState().density(FluidSystem::waterPhaseIdx));

        // Ensure the density assertion below proves that the dispatcher
        // writes the GPU result instead of merely leaving the cache alone.
        intensiveQuantities[i].fluidState().setDensity(FluidSystem::waterPhaseIdx, -1.0);
    }

    Opm::gpuistl::GpuBlackoilIntensiveQuantitiesDispatcher<ProductionTypeTag> dispatcher;
    dispatcher.update(problem, solution, /*timeIdx=*/0);
    BOOST_CHECK(dispatcher.bridge().hasIntensiveQuantities(/*timeIdx=*/0));
    BOOST_CHECK(dispatcher.bridge().hostPrimaryVariablesCurrent(0));
    const auto firstGeneration = dispatcher.bridge().primaryVariablesGeneration(0);
    // The allocation/upload diagnostic must observe actual owner construction.
    const auto initialTransfers = dispatcher.bridge().transferCounters();
    BOOST_CHECK_GT(initialTransfers.ownedBufferAllocations, 0u);
    BOOST_CHECK_GT(initialTransfers.ownedBufferAllocationBytes, 0u);
    BOOST_CHECK_GT(initialTransfers.staticUploadCalls, 0u);
    BOOST_CHECK_GT(initialTransfers.staticUploadBytes, 0u);
    dispatcher.materializeHostIntensiveQuantities(/*timeIdx=*/0, intensiveQuantities);

    // Compact records must carry the same physical values as a full IQ copy.
    const auto records = dispatcher.compactFipCells();
    BOOST_REQUIRE_EQUAL(records.size(), numCells);
    for (std::size_t i = 0; i < numCells; ++i) {
        const auto& full = intensiveQuantities[i];
        const auto compact = records[i].fluidState();
        BOOST_CHECK_CLOSE(records[i].porosity().value(), asDouble(full.porosity()), 1e-6);
        BOOST_CHECK_CLOSE(records[i].referencePorosity(), full.referencePorosity(), 1e-6);
        for (const unsigned phase : activePhases) {
            BOOST_CHECK_CLOSE(compact.saturation(phase), asDouble(full.fluidState().saturation(phase)), 1e-6);
            BOOST_CHECK_CLOSE(compact.pressure(phase), asDouble(full.fluidState().pressure(phase)), 1e-6);
            BOOST_CHECK_CLOSE(compact.density(phase), asDouble(full.fluidState().density(phase)), 1e-6);
            BOOST_CHECK_CLOSE(compact.invB(phase), asDouble(full.fluidState().invB(phase)), 1e-6);
        }
    }
    BOOST_CHECK_EQUAL(dispatcher.bridge().outputTransferCounters().compactFipDownloads, 1u);
    BOOST_CHECK_EQUAL(dispatcher.bridge().outputTransferCounters().compactFipDownloadBytes,
                      numCells * sizeof(records.front()));

    // Request sparse cells in reversed order to check explicit gather indexing.
    BOOST_REQUIRE_GT(numCells, 2u);
    const unsigned blockCells[] = {static_cast<unsigned>(numCells - 1), 0u};
    using PrimaryVariables = Opm::GetPropType<ProductionTypeTag, Opm::Properties::PrimaryVariables>;
    std::vector<PrimaryVariables> blockPrimary(2);
    std::vector<IntensiveQuantities> blockIntensive(2, intensiveQuantities[0]);
    PrimaryVariables* primaryDestinations[] = {&blockPrimary[0], &blockPrimary[1]};
    IntensiveQuantities* intensiveDestinations[] = {&blockIntensive[0], &blockIntensive[1]};
    dispatcher.materializeHostBlockState(0, blockCells, primaryDestinations,
                                         intensiveDestinations, 2);
    for (unsigned i = 0; i < 2; ++i) {
        for (unsigned pv = 0; pv < blockPrimary[i].size(); ++pv) {
            BOOST_CHECK_EQUAL(asDouble(blockPrimary[i][pv]), asDouble(solution[blockCells[i]][pv]));
        }
        BOOST_CHECK_CLOSE(asDouble(blockIntensive[i].fluidState().density(FluidSystem::waterPhaseIdx)),
                          waterDensityBefore[blockCells[i]], 1e-6);
    }
    BOOST_CHECK_EQUAL(dispatcher.bridge().outputTransferCounters().blockStateDownloads, 1u);
    BOOST_CHECK_THROW(dispatcher.materializeHostBlockState(0, nullptr, primaryDestinations,
                                                           intensiveDestinations, 1), std::invalid_argument);

    // Compare two distinct states so slot aliasing or overwriting history fails.
    auto changedSolution = solution;
    using Indices = Opm::GetPropType<ProductionTypeTag, Opm::Properties::Indices>;
    std::vector<IntensiveQuantities> changedReference(numCells);
    for (std::size_t i = 0; i < numCells; ++i) {
        changedSolution[i][Indices::pressureSwitchIdx] *= 1.1;
    }
    // Use the production CPU update, including its element-context path.
    sim->model().solution(/*timeIdx=*/0) = changedSolution;
    sim->model().invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);
    for (std::size_t i = 0; i < numCells; ++i) {
        changedReference[i] = *sim->model().cachedIntensiveQuantities(static_cast<unsigned>(i), 0);
    }
    BOOST_REQUIRE_GT(std::abs(asDouble(changedReference[0].fluidState().density(
                                FluidSystem::waterPhaseIdx)) - waterDensityBefore[0]),
                     1e-6 * std::abs(waterDensityBefore[0]));

    // Both allocations must remain stable while current B replaces current A.
    const auto* currentIqData = dispatcher.bridge().intensiveQuantitiesView(0).data();
    const auto* previousIqData = dispatcher.bridge().intensiveQuantitiesView(1).data();
    BOOST_CHECK(currentIqData != previousIqData);
    dispatcher.advanceTimeLevel();
    BOOST_REQUIRE(dispatcher.hasDeviceModelView());
    dispatcher.update(problem, changedSolution, /*timeIdx=*/0);
    BOOST_CHECK(currentIqData == dispatcher.bridge().intensiveQuantitiesView(0).data());
    BOOST_CHECK(previousIqData == dispatcher.bridge().intensiveQuantitiesView(1).data());
    BOOST_CHECK_GT(dispatcher.bridge().primaryVariablesGeneration(0), firstGeneration);
    BOOST_CHECK_EQUAL(dispatcher.bridge().transferCounters().ownedBufferAllocations,
                      initialTransfers.ownedBufferAllocations);
    BOOST_CHECK_EQUAL(dispatcher.bridge().transferCounters().staticUploadCalls,
                      initialTransfers.staticUploadCalls);
    BOOST_CHECK(dispatcher.bridge().hostPrimaryVariablesCurrent(0));
    dispatcher.bridge().waitForAssembly(/*timeIdx=*/0);
    dispatcher.materializeHostIntensiveQuantities(/*timeIdx=*/0, intensiveQuantities);
    for (std::size_t i = 0; i < numCells; ++i) {
        for (const unsigned phaseIdx : activePhases) {
            BOOST_CHECK_CLOSE(asDouble(changedReference[i].mobility(phaseIdx)),
                              asDouble(intensiveQuantities[i].mobility(phaseIdx)), 1e-6);
            BOOST_CHECK_CLOSE(asDouble(changedReference[i].fluidState().density(phaseIdx)),
                              asDouble(intensiveQuantities[i].fluidState().density(phaseIdx)), 1e-6);
        }
    }

    // Compare the production resident CPR weights with an independent host
    // storage-matrix solve on the same state, including normalization.
    using Evaluation = Opm::GetPropType<ProductionTypeTag, Opm::Properties::Evaluation>;
    constexpr int numEq = Opm::getPropValue<ProductionTypeTag, Opm::Properties::NumEq>();
    constexpr int pressureIndex = Indices::pressureSwitchIdx;
    Opm::gpuistl::GpuVector<double> weights(numCells * numEq);
    constexpr double dt = 86400.0;
    dispatcher.computeTrueImpesWeights(weights, dt);
    std::vector<double> hostWeights(numCells * numEq);
    weights.copyToHost(hostWeights);
    for (std::size_t cell = 0; cell < numCells; ++cell) {
        Dune::FieldVector<Evaluation, numEq> storage;
        Opm::BlackOilLocalResidualTPFA<ProductionTypeTag>::template computeStorage<Evaluation>(
            storage, changedReference[cell]);
        Dune::FieldMatrix<double, numEq, numEq> transpose;
        Dune::FieldVector<double, numEq> rhs(0.0), expected;
        rhs[pressureIndex] = 1.0;
        const double scale = sim->model().dofTotalVolume(cell)
            * changedReference[cell].extrusionFactor() / dt;
        for (int eq = 0; eq < numEq; ++eq) {
            for (int pv = 0; pv < numEq; ++pv) {
                transpose[pv][eq] = storage[eq].derivative(pv) / scale;
                if (pv == pressureIndex) {
                    transpose[pv][eq] *= 50e5;
                }
            }
        }
        transpose.solve(expected, rhs);
        expected /= expected.infinity_norm();
        for (int eq = 0; eq < numEq; ++eq) {
            BOOST_CHECK_SMALL(hostWeights[cell * numEq + eq] - expected[eq], 1e-10);
        }
    }
    BOOST_CHECK_THROW(dispatcher.computeTrueImpesWeights(weights, 0.0), std::invalid_argument);
    BOOST_CHECK_THROW(dispatcher.computeTrueImpesWeights(weights, -dt), std::invalid_argument);
    BOOST_CHECK_THROW(dispatcher.computeTrueImpesWeights(
                          weights, std::numeric_limits<double>::infinity()), std::invalid_argument);
    BOOST_CHECK_THROW(dispatcher.computeTrueImpesWeights(
                          weights, std::numeric_limits<double>::quiet_NaN()), std::invalid_argument);
    Opm::gpuistl::GpuVector<double> wrongSize(1);
    BOOST_CHECK_THROW(dispatcher.computeTrueImpesWeights(wrongSize, dt), std::invalid_argument);

    // Use the CPU IQs from the changed current state. In this water/gas
    // thermal model the analytic pressure residual has no energy contribution.
    weights = -1.0;
    dispatcher.computeAnalyticWeights(weights);
    weights.copyToHost(hostWeights);
    for (std::size_t cell = 0; cell < numCells; ++cell) {
        for (const auto phase : activePhases) {
            const auto component = FluidSystem::canonicalToActiveCompIdx(
                FluidSystem::solventComponentIndex(phase));
            const double expected = 1.0 / asDouble(changedReference[cell].fluidState().invB(phase));
            BOOST_CHECK_CLOSE(hostWeights[cell * numEq + component], expected, 1e-8);
        }
        BOOST_CHECK_EQUAL(hostWeights[cell * numEq + Indices::contiEnergyEqIdx], 0.0);
    }
    BOOST_CHECK_THROW(dispatcher.computeAnalyticWeights(wrongSize), std::invalid_argument);

    // Zero porosity and its derivatives remove both mass-storage rows, making
    // this cell's storage block singular. The error must identify the device cell.
    makeFirstStorageBlockSingular<<<1, 1, 0, Opm::gpuistl::detail::DEFAULT_STREAM>>>(
        dispatcher.bridge().intensiveQuantitiesView(0));
    OPM_GPU_SAFE_CALL(cudaGetLastError());
    BOOST_CHECK_EXCEPTION(dispatcher.computeTrueImpesWeights(weights, dt), std::runtime_error,
                          [](const std::runtime_error& error) {
                              return std::string_view{error.what()}.find("GPU true-IMPES pressure weights for cell 0:")
                                  != std::string_view::npos;
                          });
    dispatcher.update(problem, changedSolution, /*timeIdx=*/0);
    dispatcher.computeTrueImpesWeights(weights, dt);

    for (std::size_t i = 0; i < numCells; ++i) {
        intensiveQuantities[i].fluidState().setDensity(FluidSystem::waterPhaseIdx, -1.0);
    }
    dispatcher.materializeHostIntensiveQuantities(/*timeIdx=*/1, intensiveQuantities);

    for (std::size_t i = 0; i < numCells; ++i) {
        for (unsigned phaseOffset = 0; phaseOffset < 2u; ++phaseOffset) {
            BOOST_CHECK_CLOSE(mobilityBefore[2u * i + phaseOffset],
                              asDouble(intensiveQuantities[i].mobility(
                                  activePhases[phaseOffset])),
                              1e-6);
        }
        BOOST_CHECK_CLOSE(waterDensityBefore[i],
                          asDouble(intensiveQuantities[i].fluidState().density(
                              FluidSystem::waterPhaseIdx)),
                          1e-6);
    }
    // Compact records must match their full host counterparts without another
    // IQ/PV download, and retain the accepted previous solution for changes.
    dispatcher.update(problem, solution, 0);
    const auto iqDownloads = dispatcher.bridge().transferCounters().intensiveQuantityDownloads;
    const auto pvDownloads = dispatcher.bridge().transferCounters().primaryVariableDownloads;
    const auto factors = dispatcher.compactConvergenceFactors();
    const auto rockState = dispatcher.compactRockCompactionState();
    const auto unchanged = dispatcher.compactRelativeChange();
    constexpr unsigned compactNumEq = Opm::getPropValue<ProductionTypeTag, Opm::Properties::NumEq>();
    BOOST_REQUIRE_EQUAL(factors.size(), numCells * compactNumEq);
    BOOST_REQUIRE_EQUAL(rockState.size(), numCells * 2);
    for (std::size_t cell = 0; cell < numCells; ++cell) {
        const auto& fs = intensiveQuantities[cell].fluidState();
        for (const unsigned phase : activePhases) {
            const auto component = FluidSystem::canonicalToActiveCompIdx(
                FluidSystem::solventComponentIndex(phase));
            BOOST_CHECK_CLOSE(factors[cell * compactNumEq + component], 1.0 / asDouble(fs.invB(phase)), 1e-6);
        }
        BOOST_CHECK_EQUAL(factors[cell * compactNumEq + Indices::contiEnergyEqIdx], 1.0);
        BOOST_CHECK_CLOSE(rockState[cell * 2], asDouble(fs.pressure(FluidSystem::gasPhaseIdx)), 1e-6);
        BOOST_CHECK_CLOSE(rockState[cell * 2 + 1], asDouble(fs.saturation(FluidSystem::waterPhaseIdx)), 1e-6);
        BOOST_CHECK_EQUAL(unchanged[cell * 2], 0.0);
    }
    auto perturbedSolution = solution;
    perturbedSolution[0][Indices::pressureSwitchIdx] += 100.0;
    dispatcher.update(problem, perturbedSolution, 0);
    const auto changed = dispatcher.compactRelativeChange();
    BOOST_CHECK_CLOSE(changed[0], 10000.0, 1e-6);
    const auto pressure = perturbedSolution[0][Indices::pressureSwitchIdx];
    const auto water = perturbedSolution[0].primaryVarsMeaningWater() == Opm::BlackOil::WaterMeaning::Sw
        ? perturbedSolution[0][Indices::waterSwitchIdx] : 0.0;
    BOOST_CHECK_CLOSE(changed[1], pressure * pressure + water * water, 1e-6);
    BOOST_CHECK_EQUAL(dispatcher.bridge().transferCounters().intensiveQuantityDownloads, iqDownloads);
    BOOST_CHECK_EQUAL(dispatcher.bridge().transferCounters().primaryVariableDownloads, pvDownloads);

    dispatcher.update(problem, solution, 0);
    // Sparse reads publish only the requested entries, including reordered
    // batches, while leaving other host entries untouched.
    BOOST_REQUIRE_GE(numCells, 3u);
    for (auto& iq : intensiveQuantities) {
        iq.fluidState().setDensity(FluidSystem::waterPhaseIdx, -1.0);
    }
    dispatcher.materializeHostIntensiveQuantity(0, 1u, intensiveQuantities[1]);
    BOOST_CHECK_CLOSE(waterDensityBefore[1],
        asDouble(intensiveQuantities[1].fluidState().density(FluidSystem::waterPhaseIdx)), 1e-6);
    BOOST_CHECK_EQUAL(asDouble(intensiveQuantities[0].fluidState().density(FluidSystem::waterPhaseIdx)), -1.0);
    const unsigned selected[] = {2u, 0u};
    IntensiveQuantities* selectedDestinations[] = {&intensiveQuantities[2], &intensiveQuantities[0]};
    dispatcher.materializeHostSourceIntensiveQuantities(0, selected, selectedDestinations, 2u);
    for (const auto cell : selected) {
        BOOST_CHECK_CLOSE(waterDensityBefore[cell],
            asDouble(intensiveQuantities[cell].fluidState().density(FluidSystem::waterPhaseIdx)), 1e-6);
    }
    for (std::size_t cell = 3; cell < numCells; ++cell) {
        BOOST_CHECK_EQUAL(asDouble(intensiveQuantities[cell].fluidState().density(
            FluidSystem::waterPhaseIdx)), -1.0);
    }
    const auto transfers = dispatcher.bridge().sourceTransferCounters();
    BOOST_CHECK_EQUAL(transfers.sourceIntensiveQuantityDownloads, 2u);
    dispatcher.materializeHostSourceIntensiveQuantities(0, nullptr, nullptr, 0u);
    BOOST_CHECK_EQUAL(dispatcher.bridge().sourceTransferCounters().sourceIntensiveQuantityDownloads, 2u);
    BOOST_CHECK_THROW(dispatcher.materializeHostIntensiveQuantity(0, numCells, intensiveQuantities[0]), std::out_of_range);
    BOOST_CHECK_THROW(dispatcher.materializeHostSourceIntensiveQuantities(0, nullptr, selectedDestinations, 2u), std::invalid_argument);

    // A declared host edit invalidates only that slot; merely reading host
    // state and downloading IQs above preserves the resident generation.
    dispatcher.bridge().invalidateHostEditedPrimaryVariables(0);
    BOOST_CHECK(!dispatcher.bridge().hasPrimaryVariables(0));
    BOOST_CHECK(!dispatcher.bridge().hasIntensiveQuantities(0));
    BOOST_CHECK(dispatcher.bridge().hasIntensiveQuantities(1));

    dispatcher.advanceTimeLevel();
    BOOST_CHECK(!dispatcher.bridge().hasPrimaryVariables(1));
    BOOST_CHECK(!dispatcher.bridge().hasIntensiveQuantities(1));

    dispatcher.update(problem, solution, 0);
    BOOST_CHECK(dispatcher.bridge().hasIntensiveQuantities(0));
    BOOST_CHECK(!dispatcher.hasDeviceModelView());
    dispatcher.advanceTimeLevel();
    BOOST_CHECK(dispatcher.hasDeviceModelView());
}

/// Check that the production dispatcher refuses \p deckPath before it does
/// any work on the GPU.
static void runProductionDispatcherRejectionTest(const std::string& deckPath,
                                                 std::string_view expectedMessage)
{
    const auto sim = makeProductionSimulator(deckPath);

    Opm::gpuistl::GpuBlackoilIntensiveQuantitiesDispatcher<ProductionTypeTag> dispatcher;
    BOOST_CHECK_EXCEPTION(dispatcher.update(sim->problem(),
                                            sim->model().solution(/*timeIdx=*/0),
                                            /*timeIdx=*/0),
                          std::logic_error,
                          [expectedMessage](const std::logic_error& e) {
                              return std::string_view{e.what()}.find(expectedMessage)
                                  != std::string_view::npos;
                          });
}

/// Variant of \c runIntensiveQuantitiesTestForDeck that takes the per-cell
/// primary variables from the simulator's initial (EQUIL-driven) solution
/// vector instead of using a single uniform prototype. This exercises the
/// exact code path used by the dispatcher in production:
/// \c BlackOilPrimaryVariables<TypeNacht>(cpuPrimaryVariables[i]) -> GPU
/// kernel update -> compare CPU vs GPU IQ field-by-field. \p sampleStride
/// controls how often we check (1 means every cell).
static void runIntensiveQuantitiesTestFromSimulatorSolution(const std::string& deckPath,
                                                            std::size_t sampleStride)
{
    Opm::resetLocale();

    using namespace Opm;
    using LocalTypeTag    = Opm::Properties::TTag::FlowGasWaterEnergyProblemTestRealDeck;
    using LocalGpuTypeTag = Opm::Properties::TTag::FlowGasWaterEnergyDummyProblemGPU;
    using Simulator = Opm::GetPropType<LocalTypeTag, Opm::Properties::Simulator>;

    // Reuse the global init: it registers parameters for both TypeTags so
    // this test works whether it runs first or after another test in the
    // same process (parameter registration is closed after the first
    // setupParameters_ call).
    initSimulatorOnce();

    const auto filenameArg = std::string{"--ecl-deck-file-name="} + deckPath;
    const char* argv2[] = {
        "test_gpuflowproblem",
        filenameArg.c_str(),
        "--check-satfunc-consistency=false",
        "--enable-tuning=false",
    };
    Opm::setupParameters_<LocalTypeTag>(/*argc=*/sizeof(argv2) / sizeof(argv2[0]),
                                        argv2,
                                        /*registerParams=*/false,
                                        /*allowUnused=*/true,
                                        /*handleHelp=*/false,
                                        /*myRank=*/0);

    Opm::FlowGenericVanguard::readDeck(deckPath, /*ignoredKeywords=*/"");
    auto sim = std::make_unique<Simulator>();

    // The Simulator constructor only calls finishInit; the solution vector
    // is not yet EQUIL-populated. Trigger initial-solution application so
    // model().solution(0)[i] holds the real per-cell primary variables.
    sim->model().applyInitialSolution();

    auto& cpuProblem = sim->problem();
    auto& dynamicFluidSystem = FluidSystem::getNonStaticInstance();

    BOOST_TEST_MESSAGE(std::format(
        "FluidSystem phase activation: static[O={}, W={}, G={}]  dynamic[O={}, W={}, G={}]",
        FluidSystem::phaseIsActive(FluidSystem::oilPhaseIdx),
        FluidSystem::phaseIsActive(FluidSystem::waterPhaseIdx),
        FluidSystem::phaseIsActive(FluidSystem::gasPhaseIdx),
        dynamicFluidSystem.phaseIsActive(FluidSystem::oilPhaseIdx),
        dynamicFluidSystem.phaseIsActive(FluidSystem::waterPhaseIdx),
        dynamicFluidSystem.phaseIsActive(FluidSystem::gasPhaseIdx)));

    auto dynamicGpuFluidSystemBuffer  = ::Opm::gpuistl::copy_to_gpu<Opm::Co2StorePvtApproaches>(dynamicFluidSystem);
    auto dynamicGpuFluidSystemView = ::Opm::gpuistl::make_view(dynamicGpuFluidSystemBuffer);

    using FluidSystemViewType = std::decay_t<decltype(dynamicGpuFluidSystemView)>;
    ManagedGpuObject<FluidSystemViewType> managedFluidSystemView(dynamicGpuFluidSystemView);

    BOOST_TEST_MESSAGE(std::format(
        "GPU fluid-system view phase activation: O={} W={} G={}",
        managedFluidSystemView->phaseIsActive(FluidSystem::oilPhaseIdx),
        managedFluidSystemView->phaseIsActive(FluidSystem::waterPhaseIdx),
        managedFluidSystemView->phaseIsActive(FluidSystem::gasPhaseIdx)));

    using CpuMaterialLawManager = typename Opm::GetProp<LocalTypeTag, Opm::Properties::MaterialLaw>::EclMaterialLawManager;
    using Traits = typename CpuMaterialLawManager::MaterialLaw::Traits;
    using TwoPhaseTraits = Opm::TwoPhaseMaterialTraits<ScalarToUse,
                                                       Traits::wettingPhaseIdx,
                                                       Traits::nonWettingPhaseIdx>;
    using GpuPiecewiseLinearParams = Opm::PiecewiseLinearTwoPhaseMaterialParams<
        TwoPhaseTraits, Opm::gpuistl::GpuView<const ScalarToUse>>;
    using GpuPiecewiseLinearLaw = Opm::PiecewiseLinearTwoPhaseMaterial<TwoPhaseTraits, GpuPiecewiseLinearParams>;
    using GpuMaterialLawParams = Opm::EclTwoPhaseMaterialParams<
        Traits, GpuPiecewiseLinearParams, GpuPiecewiseLinearParams, GpuPiecewiseLinearParams,
        Opm::gpuistl::ValueAsPointer>;
    using GpuMaterialLaw = Opm::EclTwoPhaseMaterial<
        Traits, GpuPiecewiseLinearLaw, GpuPiecewiseLinearLaw, GpuPiecewiseLinearLaw,
        GpuMaterialLawParams>;
    using GpuManagerBuffer = Opm::EclMaterialLaw::GpuManager<
        Traits, GpuPiecewiseLinearLaw, GpuPiecewiseLinearLaw,
        Opm::gpuistl::GpuBuffer, GpuMaterialLaw>;
    using GpuThermalManagerBuffer = Opm::EclThermalLaw::GpuManager<
        ScalarToUse, FluidSystemViewType,
        Opm::gpuistl::GpuBuffer, Opm::gpuistl::GpuView>;
    using GpuProblemBuffer = Opm::GpuFlowProblem<ScalarToUse, GpuManagerBuffer, Opm::gpuistl::GpuBuffer, GpuThermalManagerBuffer>;

    GpuProblemBuffer gpuProblemBuffer(cpuProblem);
    auto gpuProblemView = Opm::gpuistl::make_view(gpuProblemBuffer);

    const std::size_t numCells = cpuProblem.model().numGridDof();
    BOOST_REQUIRE_GT(numCells, 0u);
    BOOST_TEST_MESSAGE("Real-deck test: numCells=" << numCells);

    using PrimaryVariablesCpu = Opm::GetPropType<LocalTypeTag, Opm::Properties::PrimaryVariables>;
    using PrimaryVariablesGpu = Opm::BlackOilPrimaryVariables<LocalGpuTypeTag, Opm::gpuistl::MiniVector>;
    using IntensiveQuantitiesCpu = Opm::BlackOilIntensiveQuantities<LocalTypeTag>;
    using IntensiveQuantitiesGpu = Opm::BlackOilIntensiveQuantities<LocalGpuTypeTag>;
    static_assert(std::is_trivially_copyable_v<typename IntensiveQuantitiesGpu::FluidState>,
                  "the fluid state is copied byte-wise to and from the device");

    // Pull the EQUIL-initialized per-cell primary variables straight from
    // the simulator's solution vector and convert them to the GPU
    // PrimaryVariables type cell-by-cell.
    const auto& cpuSolution = cpuProblem.model().solution(/*timeIdx=*/0);
    BOOST_REQUIRE_EQUAL(cpuSolution.size(), numCells);
    std::vector<PrimaryVariablesCpu> cpuPrimaryVariables(numCells);
    std::vector<PrimaryVariablesGpu> hostPrimaryVariablesGpu;
    hostPrimaryVariablesGpu.reserve(numCells);
    for (std::size_t i = 0; i < numCells; ++i) {
        cpuPrimaryVariables[i] = cpuSolution[i];
        hostPrimaryVariablesGpu.emplace_back(cpuPrimaryVariables[i]);
    }
    Opm::gpuistl::GpuBuffer<PrimaryVariablesGpu> primaryVariablesBuffer(hostPrimaryVariablesGpu);

    // Diagnostic: distribution of pressure-meaning values across cells.
    {
        std::array<std::size_t, 3> meaningCounts{0, 0, 0};
        for (std::size_t i = 0; i < numCells; ++i) {
            const auto m = cpuPrimaryVariables[i].primaryVarsMeaningPressure();
            switch (m) {
                case Opm::BlackOil::PressureMeaning::Pg: ++meaningCounts[0]; break;
                case Opm::BlackOil::PressureMeaning::Po: ++meaningCounts[1]; break;
                case Opm::BlackOil::PressureMeaning::Pw: ++meaningCounts[2]; break;
                default: break;
            }
        }
        BOOST_TEST_MESSAGE(std::format(
            "PressureMeaning distribution (cells={}): Pg={} Po={} Pw={}",
            numCells, meaningCounts[0], meaningCounts[1], meaningCounts[2]));
    }
    if (numCells > 0) {
        const auto& pv0 = cpuPrimaryVariables[0];
        BOOST_TEST_MESSAGE(std::format(
            "Cell 0 PV: meaning(P={},W={},G={}) pvtRegion={}",
            static_cast<int>(pv0.primaryVarsMeaningPressure()),
            static_cast<int>(pv0.primaryVarsMeaningWater()),
            static_cast<int>(pv0.primaryVarsMeaningGas()),
            pv0.pvtRegionIndex()));
        for (unsigned k = 0; k < pv0.size(); ++k) {
            BOOST_TEST_MESSAGE(std::format("  pv[{}] = {}", k, double(pv0[k])));
        }
    }


    IntensiveQuantitiesCpu cpuIntensiveQuantitiesPrototype;
    IntensiveQuantitiesGpu gpuIntensiveQuantitiesPrototype =
        cpuIntensiveQuantitiesPrototype.template withOtherFluidSystem<TypeNacht>(*managedFluidSystemView);
    std::vector<IntensiveQuantitiesGpu> hostIntensiveQuantities(numCells, gpuIntensiveQuantitiesPrototype);
    Opm::gpuistl::GpuBuffer<IntensiveQuantitiesGpu> intensiveQuantitiesBuffer(hostIntensiveQuantities);

    const unsigned blockSize = 64u;
    const int gridSize = Opm::gpuistl::test::numBlocks(numCells, blockSize);

    updateAllCellsKernel<<<gridSize, blockSize>>>(
        gpuProblemView,
        Opm::gpuistl::GpuView<const PrimaryVariablesGpu>(
            primaryVariablesBuffer.data(), primaryVariablesBuffer.size()),
        Opm::gpuistl::GpuView<IntensiveQuantitiesGpu>(
            intensiveQuantitiesBuffer.data(), intensiveQuantitiesBuffer.size()),
        numCells);
    Opm::gpuistl::test::checkLaunchAndSynchronize();

    // CPU reference: use the IntensiveQuantities the simulator itself
    // computed during invalidateAndUpdateIntensiveQuantities(0). This is the
    // exact CPU value that the production dispatcher path would overlay
    // GPU-computed BlackOil fields onto, so it is a meaningful reference for
    // the GPU comparison without requiring the (diffusion-incompatible)
    // simpler IQ::update overload to compile here.
    sim->model().invalidateAndUpdateIntensiveQuantities(/*timeIdx=*/0);
    std::vector<IntensiveQuantitiesCpu> cpuIntensiveQuantities(numCells);
    for (std::size_t i = 0; i < numCells; ++i) {
        const auto* cached = sim->model().cachedIntensiveQuantities(static_cast<unsigned>(i), 0);
        BOOST_REQUIRE(cached != nullptr);
        cpuIntensiveQuantities[i] = *cached;
    }

    std::vector<IntensiveQuantitiesGpu> gpuIntensiveQuantitiesHost(numCells, gpuIntensiveQuantitiesPrototype);
    Opm::gpuistl::detail::gpuMemcpyDeviceToHost(
        gpuIntensiveQuantitiesHost.data(), intensiveQuantitiesBuffer.data(), numCells);

    constexpr double tol = 1e-6;
    constexpr unsigned waterPhaseIdx = FluidSystem::waterPhaseIdx;
    constexpr unsigned gasPhaseIdx   = FluidSystem::gasPhaseIdx;
    const unsigned activePhases[] = {waterPhaseIdx, gasPhaseIdx};

    std::size_t checked = 0;
    std::size_t derivativeComparisons = 0;
    std::size_t firstBadCell = static_cast<std::size_t>(-1);
    for (std::size_t i = 0; i < numCells; i += sampleStride) {
        const auto& cpuIQ = cpuIntensiveQuantities[i];
        const auto& gpuIQ = gpuIntensiveQuantitiesHost[i];
        const auto& cpuFs = cpuIQ.fluidState();
        const auto& gpuFs = gpuIQ.fluidState();

        // Probe non-finite values explicitly; report the first offender so
        // we can debug the production simulator failure mode.
        for (unsigned p : activePhases) {
            const double cpuRho = asDouble(cpuFs.density(p));
            const double gpuRho = asDouble(gpuFs.density(p));
            const double cpuP   = asDouble(cpuFs.pressure(p));
            const double gpuP   = asDouble(gpuFs.pressure(p));
            const double cpuS   = asDouble(cpuFs.saturation(p));
            const double gpuS   = asDouble(gpuFs.saturation(p));
            if (!std::isfinite(gpuRho) || !std::isfinite(gpuP) || !std::isfinite(gpuS)) {
                if (firstBadCell == static_cast<std::size_t>(-1)) {
                    firstBadCell = i;
                    BOOST_TEST_MESSAGE(std::format(
                        "First non-finite GPU IQ at cell {} (phase {}): "
                        "S(cpu={}, gpu={}) P(cpu={}, gpu={}) rho(cpu={}, gpu={})",
                        i, p, cpuS, gpuS, cpuP, gpuP, cpuRho, gpuRho));
                }
            }
        }

        for (unsigned p : activePhases) {
            checkValueAndDerivatives(cpuFs.saturation(p), gpuFs.saturation(p),
                                     tol, /*checkDerivatives=*/false, "saturation",
                                     derivativeComparisons);
            checkValueAndDerivatives(cpuFs.pressure(p), gpuFs.pressure(p),
                                     tol, /*checkDerivatives=*/false, "pressure",
                                     derivativeComparisons);
            checkValueAndDerivatives(cpuFs.density(p), gpuFs.density(p),
                                     tol, /*checkDerivatives=*/false, "density",
                                     derivativeComparisons);
            checkValueAndDerivatives(cpuFs.invB(p), gpuFs.invB(p),
                                     tol, /*checkDerivatives=*/false, "invB",
                                     derivativeComparisons);
            // mobility is intentionally NOT compared: the GPU dispatcher
            // does not overlay it (left to the CPU-computed value in
            // production).
        }
        checkValueAndDerivatives(cpuFs.Rsw(), gpuFs.Rsw(),
                                 tol, /*checkDerivatives=*/false, "Rsw",
                                 derivativeComparisons);
        checkValueAndDerivatives(cpuFs.Rvw(), gpuFs.Rvw(),
                                 tol, /*checkDerivatives=*/false, "Rvw",
                                 derivativeComparisons);
        BOOST_CHECK_EQUAL(static_cast<unsigned>(cpuFs.pvtRegionIndex()),
                          static_cast<unsigned>(gpuFs.pvtRegionIndex()));
        checkValueAndDerivatives(cpuIQ.porosity(), gpuIQ.porosity(),
                                 tol, /*checkDerivatives=*/false, "porosity",
                                 derivativeComparisons);
        BOOST_CHECK_CLOSE(static_cast<double>(cpuIQ.referencePorosity()),
                          static_cast<double>(gpuIQ.referencePorosity()), tol);

        // Thermal IQ fields: temperature in the fluid state, and the three
        // BlackOilEnergyIntensiveQuantities scalars (rockInternalEnergy,
        // totalThermalConductivity, rockFraction). For FullyImplicitThermal
        // the GPU dispatcher writes all of these via overlayBlackOilFieldsFrom,
        // so they should match the CPU value field-by-field.
        checkValueAndDerivatives(cpuFs.temperature(/*phaseIdx=*/0),
                                 gpuFs.temperature(/*phaseIdx=*/0),
                                 tol, /*checkDerivatives=*/false, "temperature",
                                 derivativeComparisons);
        checkValueAndDerivatives(cpuIQ.rockInternalEnergy(),
                                 gpuIQ.rockInternalEnergy(),
                                 tol, /*checkDerivatives=*/false, "rockInternalEnergy",
                                 derivativeComparisons);
        checkValueAndDerivatives(cpuIQ.totalThermalConductivity(),
                                 gpuIQ.totalThermalConductivity(),
                                 tol, /*checkDerivatives=*/false, "totalThermalConductivity",
                                 derivativeComparisons);
        BOOST_CHECK_CLOSE(static_cast<double>(cpuIQ.rockFraction()),
                          static_cast<double>(gpuIQ.rockFraction()), tol);
        for (unsigned p : activePhases) {
            checkValueAndDerivatives(cpuFs.enthalpy(p), gpuFs.enthalpy(p),
                                     tol, /*checkDerivatives=*/false, "enthalpy",
                                     derivativeComparisons);
        }
        ++checked;
    }
    BOOST_TEST_MESSAGE("Real-deck per-cell GPU vs CPU IQ comparison: checked "
                       << checked << " / " << numCells << " cells");
}

BOOST_AUTO_TEST_CASE(TestRealDeckGpuVsCpuFromSimulatorSolution)
{
    // Drive the per-cell IQ update with EQUIL-initialized primary variables
    // from a minimal thermal CO2STORE deck with DISGASW and VAPWAT enabled.
    // This reproduces the production dispatcher code path (per-cell
    // PrimaryVariables upload + GPU update + readback) and compares every IQ
    // field against a CPU reference, so we can identify which field becomes
    // non-finite.
    //
    // NOTE: this test must run BEFORE the synthetic-deck tests because the
    // BlackOilFluidSystem singleton is global state that gets re-set by
    // every readDeck call; running this after the synthetic tests in the
    // same process leaves the static FluidSystem in a state that is
    // inconsistent with the per-cell GPU FluidSystem copy taken here.
    const auto deckPath = std::string{"blackoilintensivequantities_gpu.DATA"};
    BOOST_REQUIRE_MESSAGE(std::filesystem::exists(deckPath),
                          "Required test deck not found at " << deckPath);
    runIntensiveQuantitiesTestFromSimulatorSolution(deckPath, /*sampleStride=*/1u);
}

BOOST_AUTO_TEST_CASE(TestProductionGpuDispatcherContract)
{
    const TemporaryFile tempFile("test_blackoil_dispatcher.DATA");
    {
        std::ofstream f(tempFile.path);
        f << deckString1;
    }
    runProductionDispatcherTest(tempFile.path.string());
}

static void checkWaterProperties(const std::array<double, 2>& actual, const std::array<double, 2>& expected)
{
    BOOST_CHECK_CLOSE(actual[0], expected[0], 1e-6);
    BOOST_CHECK_CLOSE(actual[1], expected[1], 1e-6);
}

BOOST_AUTO_TEST_CASE(TestModelOwnedGpuIntensiveQuantities)
{
    using GpuAssemblyTypeTag = Opm::Properties::TTag::FlowGasWaterEnergyProblemGPU;
    using Indices = Opm::GetPropType<GpuAssemblyTypeTag, Opm::Properties::Indices>;
    const TemporaryFile deck("test_model_owned_gpu_intensive_quantities.DATA");
    {
        std::ofstream file(deck.path);
        file << deckString1;
    }

    const auto changePressure = [](auto& model, double factor) {
        for (auto& pv : model.solution(0)) {
            pv[Indices::pressureSwitchIdx] *= factor;
        }
        model.invalidateAndUpdateIntensiveQuantities(0);
    };
    const auto waterProperties = [](const auto& iq) {
        return std::array{asDouble(iq.fluidState().density(FluidSystem::waterPhaseIdx)),
                          asDouble(iq.mobility(FluidSystem::waterPhaseIdx))};
    };

    BOOST_CHECK_EXCEPTION(makeProductionSimulator<GpuAssemblyTypeTag>(deck.path.string(),
                                                                      /*gpuProperties=*/true,
                                                                      /*thermodynamicHints=*/true),
                          std::logic_error, [](const std::logic_error& error) {
                              const std::string_view message{error.what()};
                              return message.find("--enable-thermodynamic-hints=true") != std::string_view::npos
                                  && message.find("--experimental-compute-properties-on-gpu=true") != std::string_view::npos;
                          });

    // Use the same production TypeTag and deck for the CPU reference.
    const auto [initial, changed] = [&] {
        const auto sim = makeProductionSimulator<GpuAssemblyTypeTag>(deck.path.string(),
                                                                     /*gpuProperties=*/false,
                                                                     /*thermodynamicHints=*/true);
        auto& model = sim->model();
        const auto initial = waterProperties(model.intensiveQuantities(0, 0));
        changePressure(model, 1.1);
        return std::pair{initial, waterProperties(model.intensiveQuantities(0, 0))};
    }();
    BOOST_REQUIRE_GT(std::abs(changed[0] - initial[0]), 1e-6 * std::abs(initial[0]));

    const auto sim = makeProductionSimulator<GpuAssemblyTypeTag>(deck.path.string(), true);
    auto& model = sim->model();
    // The base accessor checks the host cache without triggering a download.
    const auto& hostCache = static_cast<const Opm::FvBaseDiscretization<GpuAssemblyTypeTag>&>(model);
    model.advanceTimeLevel();
    BOOST_REQUIRE(model.hasGpuPropertyAssemblyBridge());
    changePressure(model, 1.1);
    BOOST_REQUIRE(hostCache.cachedIntensiveQuantities(0, 0) == nullptr);
    checkWaterProperties(waterProperties(model.intensiveQuantities(0, 0)), changed);
    BOOST_CHECK(hostCache.cachedIntensiveQuantities(0, 0) != nullptr);
    checkWaterProperties(waterProperties(model.intensiveQuantities(0, 1)), initial);

    model.updateFailed();
    checkWaterProperties(waterProperties(model.intensiveQuantities(0, 0)), initial);
    checkWaterProperties(waterProperties(model.intensiveQuantities(0, 1)), initial);

    changePressure(model, 1.1);
    BOOST_REQUIRE(hostCache.cachedIntensiveQuantities(0, 0) == nullptr);
    model.prepareHostIntensiveQuantities(0);
    model.prepareHostIntensiveQuantities(0);
    for (unsigned cell = 0; cell < model.numGridDof(); ++cell) {
        BOOST_REQUIRE(hostCache.cachedIntensiveQuantities(cell, 0) != nullptr);
    }
    checkWaterProperties(waterProperties(model.intensiveQuantities(0, 0)), changed);

    // Advance with a cold host slot to verify that device history can still
    // be read after a different solution replaces the current slot.
    model.invalidateAndUpdateIntensiveQuantities(0);
    BOOST_REQUIRE(hostCache.cachedIntensiveQuantities(0, 0) == nullptr);
    model.advanceTimeLevel();
    changePressure(model, 1.0 / 1.1);
    BOOST_REQUIRE(hostCache.cachedIntensiveQuantities(0, 1) == nullptr);
    BOOST_REQUIRE(hostCache.cachedIntensiveQuantities(0, 0) == nullptr);
    // Unprepared readers can request either cold slot concurrently.
    const auto readSlot = [&](unsigned timeIdx) {
        return waterProperties(model.intensiveQuantities(0, timeIdx));
    };
    auto previous = std::async(std::launch::async, readSlot, 1);
    auto current = std::async(std::launch::async, readSlot, 0);
    checkWaterProperties(readSlot(0), initial);
    checkWaterProperties(current.get(), initial);
    checkWaterProperties(previous.get(), changed);
}

BOOST_AUTO_TEST_CASE(TestProductionGpuDispatcherRejectsEndscale)
{
    // The GPU material-law manager does not implement endpoint scaling, so a
    // deck with ENDSCALE must be refused. ENDSCALE alone is enough: it is not
    // reported by Manager::enableEndPointScaling(), which only covers ENKRVD.
    std::string deck{deckString1};
    const std::string metric = "METRIC\n";
    const auto pos = deck.find(metric);
    BOOST_REQUIRE(pos != std::string::npos);
    deck.insert(pos + metric.size(), "ENDSCALE\n/\n");

    const TemporaryFile tempFile("test_blackoil_dispatcher_endscale.DATA");
    {
        std::ofstream f(tempFile.path);
        f << deck;
    }
    runProductionDispatcherRejectionTest(tempFile.path.string(),
                                         "does not support endpoint scaling");
}

BOOST_AUTO_TEST_CASE(TestInstantiateGpuFlowProblem)
{
    // Persist the in-source two-phase WATER+GAS+CO2STORE deck to a file so
    // the standard Vanguard read path can ingest it.
    const TemporaryFile tempFile("test_blackoilintensivequantities_gpu.DATA");
    {
        std::ofstream f(tempFile.path);
        f << deckString1;
    }
    runIntensiveQuantitiesTestForDeck(tempFile.path.string(),
                                      /*expectedNumCells=*/27u,
                                      /*sampleStride=*/1u,
                                      /*measureTiming=*/false);
}

BOOST_AUTO_TEST_CASE(TestPerformanceGpuVsCpuLargeGrid)
{
    // 64^3 = 262'144 cells. Build a CO2STORE WATER+GAS deck with a uniform
    // unit-cube grid and EQUIL initialization, then time the per-cell IQ
    // update on both GPU and CPU. Correctness is checked at every 256th cell
    // (~1024 sample points) so the test stays reasonably fast.
    constexpr int dim = 64;
    constexpr std::size_t expectedNumCells =
        static_cast<std::size_t>(dim) * dim * dim;
    const TemporaryFile tempFile("test_blackoilintensivequantities_gpu_1M.DATA");
    {
        std::ofstream f(tempFile.path);
        f << makeDeckString(dim, dim, dim);
    }
    runIntensiveQuantitiesTestForDeck(tempFile.path.string(),
                                      expectedNumCells,
                                      /*sampleStride=*/256u,
                                      /*measureTiming=*/true);
}

BOOST_AUTO_TEST_CASE(TestGpuVsCpuIntensiveQuantitiesEvaluationDerivatives)
{
    // Re-runs the small (3x3x3) WATER+GAS+CO2STORE deck used by
    // TestInstantiateGpuFlowProblem, but in addition to the value of every
    // intensive-quantity field this test also compares every partial
    // derivative of the underlying DenseAd::Evaluation between CPU and GPU.
    // This guarantees that the GPU material-law / fluid-system evaluation
    // chain is differentiated identically to the CPU one.
    const TemporaryFile tempFile("test_blackoilintensivequantities_gpu_deriv.DATA");
    {
        std::ofstream f(tempFile.path);
        f << deckString1;
    }
    runIntensiveQuantitiesTestForDeck(tempFile.path.string(),
                                      /*expectedNumCells=*/27u,
                                      /*sampleStride=*/1u,
                                      /*measureTiming=*/false,
                                      /*checkDerivatives=*/true);
}
