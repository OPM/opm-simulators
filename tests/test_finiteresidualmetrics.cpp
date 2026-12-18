// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*
  Copyright 2026 NORCE Research AS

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
*/
#include <config.h>

#define BOOST_TEST_MODULE FiniteResidualMetrics
#include <boost/test/unit_test.hpp>

#include <opm/models/common/finiteresidualmetrics.hh>

#include <cmath>
#include <limits>
#include <vector>

using Opm::accumulateResidualMetric;
using Opm::applyNonFiniteFlag;

BOOST_AUTO_TEST_CASE(FiniteResidualsGiveTheMaximum)
{
    double metric = 0.0, flag = 0.0;
    for (const double r : {1e-9, -3e-8, 2e-9}) {
        accumulateResidualMetric(metric, flag, r);
    }
    BOOST_CHECK_EQUAL(metric, 3e-8);
    BOOST_CHECK_EQUAL(flag, 0.0);

    std::vector<double> metrics{metric, 1.0, flag};
    applyNonFiniteFlag(metrics);
    BOOST_REQUIRE_EQUAL(metrics.size(), 2u);
    BOOST_CHECK_EQUAL(metrics[0], 3e-8);
}

// one NaN residual and otherwise zero residuals: the plain maximum would give 0 and pass the convergence check
BOOST_AUTO_TEST_CASE(OneNaNResidualIsNotHidden)
{
    double metric = 0.0, flag = 0.0;
    for (const double r : {0.0, std::numeric_limits<double>::quiet_NaN(), 0.0}) {
        accumulateResidualMetric(metric, flag, r);
    }
    BOOST_CHECK_EQUAL(metric, 0.0);
    BOOST_CHECK_EQUAL(flag, 1.0);

    std::vector<double> metrics{metric, 0.0, flag};
    applyNonFiniteFlag(metrics);
    BOOST_REQUIRE_EQUAL(metrics.size(), 2u);
    for (const double m : metrics) {
        BOOST_CHECK(std::isnan(m));
    }
}

BOOST_AUTO_TEST_CASE(InfiniteResidualIsNotFinite)
{
    double metric = 0.0, flag = 0.0;
    accumulateResidualMetric(metric, flag, std::numeric_limits<double>::infinity());
    BOOST_CHECK_EQUAL(flag, 1.0);
}
