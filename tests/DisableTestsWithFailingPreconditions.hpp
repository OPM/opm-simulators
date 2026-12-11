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

#ifndef OPM_TESTS_DISABLE_TESTS_WITH_FAILING_PRECONDITIONS_HPP
#define OPM_TESTS_DISABLE_TESTS_WITH_FAILING_PRECONDITIONS_HPP

#include <boost/test/unit_test.hpp>
#include <boost/test/tree/decorator.hpp>
#include <boost/test/tree/traverse.hpp>
#include <boost/test/tree/visitor.hpp>

#include <algorithm>

namespace Opm::Tests {

/// Disable the test units whose preconditions do not hold, e.g. the test
/// suites for another number of MPI processes, so that they are not run.
///
/// Boost.Test skips such test units when it comes to them, but some Boost
/// versions, e.g. 1.66, report a test module with skipped test cases as
/// failed. Call this from the initialisation function of the test module,
/// after MPI has been initialised.
inline void disableTestsWithFailingPreconditions()
{
    namespace utf = boost::unit_test;

    struct Visitor : public utf::test_tree_visitor
    {
        void visit(const utf::test_case& tc) override
        {
            disableIfPreconditionFails(tc);
        }

        bool test_suite_start(const utf::test_suite& ts) override
        {
            // the test units of a disabled suite are not run
            return !disableIfPreconditionFails(ts);
        }

        static bool disableIfPreconditionFails(const utf::test_unit& tu)
        {
            auto& unit = utf::framework::get(tu.p_id, utf::TUT_ANY);
            // Decorators are only applied when the setup is finalised, after this function.
            // Applying a precondition twice only adds the same check twice.
            for (const auto& decorator : unit.p_decorators.get()) {
                if (dynamic_cast<const utf::decorator::precondition*>(decorator.get()) != nullptr) {
                    decorator->apply(unit);
                }
            }
            const auto& preconditions = unit.p_preconditions.get();
            const bool fails = std::any_of(preconditions.begin(), preconditions.end(),
                                           [&unit](const auto& precondition)
                                           { return !precondition(unit.p_id); });
            if (fails) {
                unit.p_default_status.value = utf::test_unit::RS_DISABLED;
            }
            return fails;
        }
    };

    Visitor visitor;
    utf::traverse_test_tree(utf::framework::master_test_suite(), visitor, true);
}

} // namespace Opm::Tests

#endif // OPM_TESTS_DISABLE_TESTS_WITH_FAILING_PRECONDITIONS_HPP
