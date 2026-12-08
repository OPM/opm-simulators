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

#include "config.h"

#define BOOST_TEST_MODULE TrueImpesWeightScaling

#include "SimulatorFixture.hpp"

#include <opm/grid/utility/ElementChunks.hpp>
#include <opm/models/blackoil/blackoilsolventmodules.hh>
#include <opm/simulators/flow/FlowProblemBlackoil.hpp>
#include <opm/simulators/linalg/FlowLinearSolverParameters.hpp>
#include <opm/simulators/linalg/PropertyTree.hpp>
#include <opm/simulators/linalg/TrueImpesWeightsOptions.hpp>
#include <opm/simulators/linalg/getQuasiImpesWeights.hpp>
#include <opm/simulators/linalg/setupPropertyTree.hpp>
#include <opm/simulators/wells/BlackoilWellModel.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace Opm::Properties {
namespace TTag {
struct TestSolventTypeTag
{
    using InheritsFrom = std::tuple<TestTypeTag>;
};
} // namespace TTag

template <class TypeTag>
struct EnableSolvent<TypeTag, TTag::TestSolventTypeTag>
{
    static constexpr bool value = true;
};
} // namespace Opm::Properties

namespace
{

using TypeTag = Opm::Properties::TTag::TestTypeTag;
using SolventTypeTag = Opm::Properties::TTag::TestSolventTypeTag;
using Options = Opm::Amg::TrueImpesWeightsOptions;

template <class TT> using SimulatorT = Opm::GetPropType<TT, Opm::Properties::Simulator>;
template <class TT> using ElementContextT = Opm::GetPropType<TT, Opm::Properties::ElementContext>;
template <class TT> using GridViewT = Opm::GetPropType<TT, Opm::Properties::GridView>;
template <class TT> using IndicesT = Opm::GetPropType<TT, Opm::Properties::Indices>;
template <class TT> using VectorT = Opm::GetPropType<TT, Opm::Properties::GlobalEqVector>;

using Indices = IndicesT<TypeTag>;
using Vector = VectorT<TypeTag>;

// Pore volume scaling applies to black-oil models only.  Make sure the test
// models qualify, so that they do not silently fall back to max-abs scaling.
static_assert(Opm::Details::isBlackOilTrueImpesModel<
              Opm::GetPropType<TypeTag, Opm::Properties::Model>, ElementContextT<TypeTag>>);
static_assert(Opm::Details::isBlackOilTrueImpesModel<
              Opm::GetPropType<SolventTypeTag, Opm::Properties::Model>, ElementContextT<SolventTypeTag>>);

template <class TT>
std::unique_ptr<SimulatorT<TT>> initialisedSimulator(const char* deck)
{
    auto simulator = Opm::initSimulator<TT>(deck, "test_trueimpes_weight_scaling");
    simulator->model().applyInitialSolution();
    simulator->setTimeStepSize(86400.0);
    BOOST_REQUIRE_GT(simulator->model().numGridDof(), 0u);
    return simulator;
}

template <class TT>
VectorT<TT> trueImpesWeights(const SimulatorT<TT>& simulator, const Options& options)
{
    VectorT<TT> weights(simulator.model().numGridDof());
    const ElementContextT<TT> elemCtx(simulator);
    const Opm::ElementChunks<GridViewT<TT>, Dune::Partitions::All>
        chunks(simulator.gridView(), Dune::Partitions::all, /*num_chunks=*/1);
    Opm::Amg::getTrueImpesWeights(IndicesT<TT>::pressureSwitchIdx, weights, elemCtx,
                                  simulator.model(), chunks,
                                  /*enable_thread_parallel=*/false, options);
    return weights;
}

Vector analyticWeights(const SimulatorT<TypeTag>& simulator)
{
    Vector weights(simulator.model().numGridDof());
    const ElementContextT<TypeTag> elemCtx(simulator);
    const Opm::ElementChunks<GridViewT<TypeTag>, Dune::Partitions::All>
        chunks(simulator.gridView(), Dune::Partitions::all, /*num_chunks=*/1);
    Opm::Amg::getTrueImpesWeightsAnalytic(Indices::pressureSwitchIdx, weights, elemCtx,
                                          simulator.model(), chunks,
                                          /*enable_thread_parallel=*/false);
    return weights;
}

template <class Block>
Block maxAbsNormalised(Block block)
{
    double maxAbs = 0.0;
    for (const double w : block) {
        maxAbs = std::max(maxAbs, std::abs(w));
    }
    block /= maxAbs;
    return block;
}

struct CellStorage
{
    double phases = 0.0;   // weighted storage of the phase component equations
    double solvent = 0.0;  // weighted storage of the solvent equation
    double porosity = 0.0;
    double solventSaturation = 0.0;
};

template <class TT>
std::vector<CellStorage> weightedStorage(const SimulatorT<TT>& simulator,
                                         const VectorT<TT>& weights)
{
    using Idx = IndicesT<TT>;
    std::vector<CellStorage> result(simulator.model().numGridDof());
    ElementContextT<TT> elemCtx(simulator);
    using Evaluation = Opm::GetPropType<TT, Opm::Properties::Evaluation>;
    Dune::FieldVector<Evaluation, Idx::numEq> storage;
    for (const auto& elem : elements(simulator.gridView())) {
        elemCtx.updatePrimaryStencil(elem);
        elemCtx.updatePrimaryIntensiveQuantities(/*timeIdx=*/0);
        const auto cell = elemCtx.globalSpaceIndex(/*spaceIdx=*/0, /*timeIdx=*/0);
        simulator.model().localLinearizer(0).localResidual()
            .computeStorage(storage, elemCtx, /*spaceIdx=*/0, /*timeIdx=*/0);
        auto& r = result[cell];
        for (int eq = Idx::conti0EqIdx; eq < Idx::conti0EqIdx + Idx::numPhases; ++eq) {
            r.phases += weights[cell][eq] * storage[eq].value();
        }
        const auto& intQuants = elemCtx.intensiveQuantities(/*spaceIdx=*/0, /*timeIdx=*/0);
        if constexpr (Idx::enableSolvent) {
            r.solvent = weights[cell][Idx::contiSolventEqIdx]
                * storage[Idx::contiSolventEqIdx].value();
            r.solventSaturation = Opm::getValue(intQuants.solventSaturation());
        }
        r.porosity = Opm::getValue(intQuants.porosity());
    }
    return result;
}

bool isRvCell(const SimulatorT<TypeTag>& simulator, const std::size_t cell)
{
    using PrimaryVariables = Opm::GetPropType<TypeTag, Opm::Properties::PrimaryVariables>;
    return simulator.model().solution(/*timeIdx=*/0)[cell].primaryVarsMeaningGas()
        == PrimaryVariables::GasMeaning::Rv;
}

// Gas cap PVTG tables of trueimpes_weight_scaling.DATA, by PVT region.
enum class GasCapPvtg { Steep, Regular, Moderate };

GasCapPvtg gasCapPvtg(const SimulatorT<TypeTag>& simulator, const std::size_t cell)
{
    switch (simulator.problem().pvtRegionIndex(cell)) {
    case 0: return GasCapPvtg::Steep;
    case 1: return GasCapPvtg::Regular;
    default: return GasCapPvtg::Moderate;
    }
}

} // namespace

using SimulatorFixture = Opm::SimulatorFixture;
BOOST_GLOBAL_FIXTURE(SimulatorFixture);

BOOST_AUTO_TEST_CASE(PoreVolumeScalingGivesReservoirVolumeUnits)
{
    const auto simulator = initialisedSimulator<TypeTag>("trueimpes_weight_scaling.DATA");
    const auto numDof = simulator->model().numGridDof();

    const auto poreVolume =
        trueImpesWeights<TypeTag>(*simulator, Options{Options::Scaling::PoreVolume});
    const auto maxAbs = trueImpesWeights<TypeTag>(
        *simulator, Options{Options::Scaling::MaxAbs, /*partial_volume_limit=*/0.0});
    const auto analytic = analyticWeights(*simulator);
    const auto storage = weightedStorage<TypeTag>(*simulator, poreVolume);
    const auto analyticStorage = weightedStorage<TypeTag>(*simulator, analytic);

    for (std::size_t cell = 0; cell < numDof; ++cell) {
        BOOST_TEST_CONTEXT("cell " << cell)
        {
            // Reservoir volume units: the weighted storage is the porosity, as
            // it is for the analytic weights.
            BOOST_CHECK_CLOSE(storage[cell].phases, storage[cell].porosity, 1.0e-10);
            BOOST_CHECK_CLOSE(analyticStorage[cell].phases, analyticStorage[cell].porosity, 1.0e-8);

            // Only the scale differs from the max-abs scaled weights.
            const auto normalised = maxAbsNormalised(poreVolume[cell]);
            for (int eq = 0; eq < Indices::numEq; ++eq) {
                BOOST_CHECK_CLOSE(normalised[eq], maxAbs[cell][eq], 1.0e-10);
            }
        }
    }
}

// The solvent occupies pore volume with its own saturation, so its
// conservation equation must be part of the pore volume scaling.  Leaving it
// out would scale the rows by 1/(1 - S_solvent), i.e. differently on either
// side of a solvent front.
BOOST_AUTO_TEST_CASE(PoreVolumeScalingIncludesSolvent)
{
    using SolventIndices = IndicesT<SolventTypeTag>;
    static_assert(SolventIndices::enableSolvent);

    const auto simulator =
        initialisedSimulator<SolventTypeTag>("trueimpes_weight_scaling_solvent.DATA");
    const auto numDof = simulator->model().numGridDof();

    const auto poreVolume =
        trueImpesWeights<SolventTypeTag>(*simulator, Options{Options::Scaling::PoreVolume});
    const auto maxAbs =
        trueImpesWeights<SolventTypeTag>(*simulator, Options{Options::Scaling::MaxAbs, /*partial_volume_limit=*/0.0});
    const auto storage = weightedStorage<SolventTypeTag>(*simulator, poreVolume);

    int numSolventCells = 0;
    for (std::size_t cell = 0; cell < numDof; ++cell) {
        const auto& s = storage[cell];
        BOOST_TEST_CONTEXT("cell " << cell << ", solvent saturation " << s.solventSaturation)
        {
            // All fluids, solvent included, fill the pore volume.
            BOOST_CHECK_CLOSE(s.phases + s.solvent, s.porosity, 1.0e-10);

            // The phases alone fill the remaining pore volume, so the solvent
            // weight is its reservoir volume per surface volume.
            BOOST_CHECK_CLOSE(s.phases, s.porosity * (1.0 - s.solventSaturation), 1.0e-8);

            // Only the scale differs from the max-abs scaled weights.
            const auto normalised = maxAbsNormalised(poreVolume[cell]);
            for (int eq = 0; eq < SolventIndices::numEq; ++eq) {
                BOOST_CHECK_CLOSE(normalised[eq], maxAbs[cell][eq], 1.0e-10);
            }
            numSolventCells += s.solventSaturation > 0.01 ? 1 : 0;
        }
    }

    // The deck has solvent in several cells, otherwise the test is vacuous.
    BOOST_CHECK_GE(numSolventCells, 4);
}

// With max-abs scaling, cells whose largest partial volume is unphysically
// large get pore volume scaling instead.  In the steep PVTG column the
// elimination of Rv gives the vaporised oil a partial volume of order 1e4, which
// would make the max-abs scaled rows of the gas cap about 1e4 times weaker than
// their neighbours.  In the moderate PVTG column it is about 7, which is still
// enough to make the cprw linear solver fail in a field model with such a gas
// cap.  All other cells keep exactly the max-abs weights.
BOOST_AUTO_TEST_CASE(PartialVolumeLimitSwitchesDegenerateCellsToPoreVolumeScaling)
{
    const auto simulator = initialisedSimulator<TypeTag>("trueimpes_weight_scaling.DATA");
    const auto numDof = simulator->model().numGridDof();

    const Options defaults{};
    BOOST_REQUIRE(defaults.scaling == Options::Scaling::MaxAbs);
    BOOST_REQUIRE_GT(defaults.partial_volume_limit, 0.0);

    const auto guarded = trueImpesWeights<TypeTag>(*simulator, defaults);
    const auto maxAbs =
        trueImpesWeights<TypeTag>(*simulator, Options{Options::Scaling::MaxAbs, /*partial_volume_limit=*/0.0});
    const auto poreVolume =
        trueImpesWeights<TypeTag>(*simulator, Options{Options::Scaling::PoreVolume});

    int numSteepCells = 0;
    int numModerateCells = 0;
    int numRegularRvCells = 0;
    for (std::size_t cell = 0; cell < numDof; ++cell) {
        const bool rvCell = isRvCell(*simulator, cell);
        const auto pvtg = gasCapPvtg(*simulator, cell);
        BOOST_TEST_CONTEXT("cell " << cell << ", Rv cell " << rvCell
                           << ", PVT region " << simulator->problem().pvtRegionIndex(cell))
        {
            // Largest partial volume, i.e. the largest weight in reservoir
            // volume units.
            double largestPartialVolume = 0.0;
            for (const double w : poreVolume[cell]) {
                largestPartialVolume = std::max(largestPartialVolume, std::abs(w));
            }
            if (rvCell && pvtg != GasCapPvtg::Regular) {
                if (pvtg == GasCapPvtg::Steep) {
                    ++numSteepCells;
                    BOOST_CHECK_GT(largestPartialVolume, 1.0e3);
                }
                else {
                    ++numModerateCells;
                    BOOST_CHECK_GT(largestPartialVolume, defaults.partial_volume_limit);
                    BOOST_CHECK_LT(largestPartialVolume, 10.0);
                }
                for (int eq = 0; eq < Indices::numEq; ++eq) {
                    BOOST_CHECK_EQUAL(guarded[cell][eq], poreVolume[cell][eq]);
                }
            }
            else {
                numRegularRvCells += rvCell ? 1 : 0;
                BOOST_CHECK_LT(largestPartialVolume, 2.0);
                for (int eq = 0; eq < Indices::numEq; ++eq) {
                    BOOST_CHECK_EQUAL(guarded[cell][eq], maxAbs[cell][eq]);
                }
            }
        }
    }

    // All three gas caps must be represented with Rv as primary variable,
    // otherwise the test is vacuous.
    BOOST_CHECK_GT(numSteepCells, 0);
    BOOST_CHECK_GT(numModerateCells, 0);
    BOOST_CHECK_GT(numRegularRvCells, 0);
}

BOOST_AUTO_TEST_CASE(OptionsFromPropertyTree)
{
    const auto defaults = Options::fromPropertyTree(Opm::PropertyTree{});
    BOOST_CHECK(defaults.scaling == Options::Scaling::MaxAbs);
    BOOST_CHECK_EQUAL(defaults.partial_volume_limit, 5.0);

    Opm::PropertyTree prm;
    prm.put("weight_scaling", std::string{"pore_volume"});
    prm.put("partial_volume_limit", 0.0);
    const auto options = Options::fromPropertyTree(prm);
    BOOST_CHECK(options.scaling == Options::Scaling::PoreVolume);
    BOOST_CHECK_EQUAL(options.partial_volume_limit, 0.0);

    // Round trip through put().
    Opm::PropertyTree stored;
    options.put(stored, "preconditioner.");
    const auto restored = Options::fromPropertyTree(stored.get_child("preconditioner"));
    BOOST_CHECK(restored.scaling == options.scaling);
    BOOST_CHECK_EQUAL(restored.partial_volume_limit, options.partial_volume_limit);

    Opm::PropertyTree bad;
    bad.put("weight_scaling", std::string{"unknown"});
    BOOST_CHECK_THROW(Options::fromPropertyTree(bad), std::invalid_argument);

    // The generated true-IMPES configurations state the defaults explicitly.
    Opm::FlowLinearSolverParameters parameters;
    for (const auto& tree : {Opm::setupCPRW("cprw", parameters),
                             Opm::setupCPR("cpr_trueimpes", parameters)}) {
        BOOST_CHECK_EQUAL(tree.get<std::string>("preconditioner.weight_scaling"), "max_abs");
        BOOST_CHECK_EQUAL(tree.get<double>("preconditioner.partial_volume_limit"), 5.0);
    }
    const auto system = Opm::setupSystemCPR("system_cprw", parameters);
    BOOST_CHECK_EQUAL(system.get<std::string>(
                          "preconditioner.reservoir_solver.preconditioner.weight_scaling"),
                      "max_abs");
}
