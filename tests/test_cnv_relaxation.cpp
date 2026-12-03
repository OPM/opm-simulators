/*
  Copyright 2026 Equinor ASA.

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
#define BOOST_TEST_MODULE CnvRelaxationTest
#include <boost/test/unit_test.hpp>

#include <opm/simulators/flow/CnvRelaxation.hpp>

#include <vector>

namespace {

using Opm::NewtonIterationContext;
using RS = Opm::ConvergenceReport::CnvRelaxSource;
namespace CR = Opm::CnvRelaxation;

using History = std::vector<std::vector<double>>;

// Default strict/relaxed CNV tolerances.
constexpr double tolCnv = 1.0e-2;
constexpr double tolCnvRelaxed = 1.0;

const CR::StrictCnvTolerances<double> massTol {tolCnv, 1.0e-2 * 41.82, -1};

NewtonIterationContext atIteration(const int iter)
{
    NewtonIterationContext ctx;
    for (int i = 0; i < iter; ++i) {
        ctx.advanceIteration();
    }
    return ctx;
}

// Relaxation source at the given iteration when the CNV violation is
// restricted to a small pore-volume fraction and all other relaxation
// conditions are disabled.
RS pvFractionOnlySource(const NewtonIterationContext& ctx,
                        const History& history,
                        const std::vector<double>& cnv,
                        const CR::StrictCnvTolerances<double>& tol = massTol)
{
    return CR::relaxationSource({
        .pvFractionSmall = true,
        .firstUpdateIncreasedCnv = CR::firstUpdateIncreasedCnv(ctx, history, cnv, tol),
    });
}

} // Anonymous namespace

BOOST_AUTO_TEST_CASE(FirstUpdateIncreasingCnvBlocksPvFractionRelaxation)
{
    // CNV at iteration 1 violates the strict tolerance but satisfies
    // the relaxed one, and is larger than at iteration 0.
    const History history {{1.0e-3, 5.0e-3, 1.0e-4}};
    const std::vector<double> cnv {1.0e-3, 5.0e-2, 1.0e-4};
    BOOST_REQUIRE(cnv[1] > tolCnv && cnv[1] <= tolCnvRelaxed);

    const auto source = pvFractionOnlySource(atIteration(1), history, cnv);

    // The strict tolerance applies, so iteration 1 cannot be accepted
    // through the pore-volume fraction relaxation.
    BOOST_CHECK(source == RS::None);
}

BOOST_AUTO_TEST_CASE(FirstUpdateNotIncreasingCnvAllowsPvFractionRelaxation)
{
    const History history {{1.0e-3, 5.0e-2, 1.0e-4}};

    const std::vector<double> equal {1.0e-3, 5.0e-2, 1.0e-4};
    BOOST_CHECK(pvFractionOnlySource(atIteration(1), history, equal) == RS::PvFraction);

    const std::vector<double> decreased {2.0e-3, 2.0e-2, 1.0e-4};
    BOOST_CHECK(pvFractionOnlySource(atIteration(1), history, decreased) == RS::PvFraction);
}

BOOST_AUTO_TEST_CASE(OnlyFirstGlobalUpdateIsChecked)
{
    const std::vector<double> small {1.0e-3, 5.0e-3, 1.0e-4};
    const std::vector<double> large {1.0e-3, 5.0e-2, 1.0e-4};

    // Iteration 2, CNV increased since the previous iteration.
    BOOST_CHECK(pvFractionOnlySource(atIteration(2), History{small, small}, large)
                == RS::PvFraction);

    // Iteration 0 has no previous update.
    BOOST_CHECK(pvFractionOnlySource(atIteration(0), History{}, large) == RS::PvFraction);

    // Iteration 1 of a domain-local (NLDD) solve.
    auto local = atIteration(0).forLocalSolve();
    local.advanceIteration();
    BOOST_REQUIRE(local.iteration() == 1);
    BOOST_CHECK(pvFractionOnlySource(local, History{small}, large) == RS::PvFraction);

    // History does not match the current iteration.
    BOOST_CHECK(pvFractionOnlySource(atIteration(1), History{}, large) == RS::PvFraction);
    BOOST_CHECK(pvFractionOnlySource(atIteration(1), History{{1.0e-3, 5.0e-3}}, large)
                == RS::PvFraction);
}

BOOST_AUTO_TEST_CASE(EnergyCnvScaledByEnergyTolerance)
{
    const double tolEnergy = 1.0e-2 * 41.82;
    const CR::StrictCnvTolerances<double> tol {tolCnv, tolEnergy, 3};
    const History history {{1.0e-3, 5.0e-3, 1.0e-4, 0.0}};

    // Energy CNV is larger than the mass CNVs in absolute terms, but
    // smaller than the iteration 0 maximum relative to its tolerance.
    const std::vector<double> energyBelow {1.0e-3, 1.0e-3, 1.0e-4, 0.1};
    BOOST_REQUIRE(0.1 / tolEnergy < 5.0e-3 / tolCnv);
    BOOST_CHECK(pvFractionOnlySource(atIteration(1), history, energyBelow, tol)
                == RS::PvFraction);

    // Energy CNV exceeds the iteration 0 maximum relative to its tolerance.
    const std::vector<double> energyAbove {1.0e-3, 1.0e-3, 1.0e-4, 1.0};
    BOOST_CHECK(pvFractionOnlySource(atIteration(1), history, energyAbove, tol)
                == RS::None);

    BOOST_CHECK_CLOSE(CR::maxScaledCnv(energyAbove, tol), 1.0 / tolEnergy, 1.0e-12);
}

BOOST_AUTO_TEST_CASE(OtherRelaxationRulesArePreserved)
{
    const auto blocked = [](CR::Conditions c)
    {
        c.pvFractionSmall = true;
        c.firstUpdateIncreasedCnv = true;
        return CR::relaxationSource(c);
    };

    BOOST_CHECK(blocked({}) == RS::None);
    BOOST_CHECK(blocked({.finalIteration = true}) == RS::FinalIter);
    BOOST_CHECK(blocked({.iterationCount = true}) == RS::IterCount);
    BOOST_CHECK(blocked({.solutionChange = true}) == RS::SolChange);

    // Precedence when several conditions hold.
    BOOST_CHECK(CR::relaxationSource({.finalIteration = true,
                                      .iterationCount = true,
                                      .pvFractionSmall = true,
                                      .solutionChange = true}) == RS::SolChange);
    BOOST_CHECK(CR::relaxationSource({.finalIteration = true,
                                      .iterationCount = true,
                                      .pvFractionSmall = true}) == RS::PvFraction);
    BOOST_CHECK(CR::relaxationSource({.finalIteration = true,
                                      .iterationCount = true}) == RS::FinalIter);

    // An increased CNV alone does not grant or prevent anything.
    BOOST_CHECK(CR::relaxationSource({.firstUpdateIncreasedCnv = true}) == RS::None);
}
