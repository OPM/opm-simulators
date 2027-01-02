/*
  Copyright 2021 Equinor.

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

#if HAVE_CONFIG_H
#include "config.h"
#endif // HAVE_CONFIG_H

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

#include <opm/simulators/flow/KeywordValidation.hpp>
#include <opm/simulators/flow/ValidationFunctions.hpp>
#include <opm/simulators/utils/FullySupportedFlowKeywords.hpp>
#include <opm/simulators/utils/PartiallySupportedFlowKeywords.hpp>
#include <opm/simulators/utils/UnsupportedFlowKeywords.hpp>

#include <opm/input/eclipse/Deck/Deck.hpp>
#include <opm/input/eclipse/Parser/Parser.hpp>

#define BOOST_TEST_MODULE KeywordValidatorTest

#include <boost/test/unit_test.hpp>

using namespace Opm;
using namespace Opm::KeywordValidation;

const UnsupportedKeywords test_unsupported_keywords = {
    {"ECHO", {false, "This is not a critical error"}},
    {"NOECHO", {true, std::nullopt}},
};


const SupportedKeywordItems<std::string> test_string_items = {
    {
        "PINCH",
        {
            {2, {false, allow_values<std::string> {"GAP", "BAR"}, std::nullopt}}, // GAP
            {4, {true, allow_values<std::string> {"TOPBOT"}, "This is a critical error"}}, // PINCHOUT_OPTION
        },
    },
    {
        "EQLOPTS",
        {
            {1, {false, allow_values<std::string> {}, std::nullopt}},
            {3, {false, allow_values<std::string> {"THPRESS"}, std::nullopt}},
        },
    },
};


const SupportedKeywordItems<int> test_int_items = {
    {
        "ENDSCALE",
        {
            {3, {false, allow_values<int> {1}, std::nullopt}}, // NTENDP
            {4, {true, allow_values<int> {20, 30, 40}, std::nullopt}}, // NSENDP
        },
    },
    {
        "COMPDAT",
        {
            {2, {false, allow_values<int> {1}, std::nullopt}}, // I
            {3, {false, allow_values<int> {1}, std::nullopt}}, // J
        },
    },
    {
        "EQUIL",
        {
            // No values allowed: any explicit user value should fail, but a defaulted item must not trigger an error even though the default
            // value would not satisfy the validator.
            {10,{false,allow_values<int> {},"EQUIL(COMP_INIT_TYPE): compositional option not used, should be defaulted"}},
        },
    },
};


const SupportedKeywordItems<double> test_double_items = {
    {
        "EHYSTR",
        {
            {1, {false, [](double x) { return x > 0; }, std::nullopt}},
            {3, {false, allow_values<double> {1.0, 2.0}, std::nullopt}},
        },
    },
};

const SupportedKeywords partiallySupported { test_string_items, test_int_items, test_double_items };
const SupportedKeywords fullySupported { {}, {}, {} };

BOOST_AUTO_TEST_CASE(non_critical_keyword)
{
    const auto keywords_string = std::string {R"(
ECHO
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["ECHO"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK(!errors[0].critical);
    BOOST_CHECK(!errors[0].item_number);
    BOOST_CHECK(!errors[0].item_value);
    BOOST_CHECK(*(errors[0].user_message) == "This is not a critical error");
}


BOOST_AUTO_TEST_CASE(critical_keyword)
{
    const auto keywords_string = std::string {R"(
NOECHO
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["NOECHO"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK(errors[0].critical);
    BOOST_CHECK(!errors[0].item_number);
    BOOST_CHECK(!errors[0].item_value);
    BOOST_CHECK(!errors[0].user_message);
}


BOOST_AUTO_TEST_CASE(non_critical_keyword_item_string)
{
    const auto keywords_string = std::string {R"(
PINCH
   0.41   FOO   1*   1* /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["PINCH"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK(!errors[0].critical);
    BOOST_CHECK(errors[0].item_number == 2);
    BOOST_CHECK(errors[0].item_value == "FOO");
    BOOST_CHECK(!errors[0].user_message);
}


BOOST_AUTO_TEST_CASE(critical_keyword_item_string)
{
    const auto keywords_string = std::string {R"(
PINCH
   0.41   GAP   1*   FOO /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["PINCH"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK(errors[0].critical);
    BOOST_CHECK(errors[0].item_number == 4);
    BOOST_CHECK(errors[0].item_value == "FOO");
    BOOST_CHECK(*(errors[0].user_message) == "This is a critical error");
}


BOOST_AUTO_TEST_CASE(non_critical_keyword_item_int)
{
    const auto keywords_string = std::string {R"(
ENDSCALE
   NODIR   REVERS  0 20 /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["ENDSCALE"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK(!errors[0].critical);
    BOOST_CHECK(errors[0].item_number == 3);
    BOOST_CHECK(errors[0].item_value == "0");
    BOOST_CHECK(!errors[0].user_message);
}


BOOST_AUTO_TEST_CASE(critical_keyword_item_int)
{
    const auto keywords_string = std::string {R"(
ENDSCALE
   NODIR   REVERS  1 0 /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["ENDSCALE"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK(errors[0].critical);
    BOOST_CHECK(errors[0].item_number == 4);
    BOOST_CHECK(errors[0].item_value == "0");
    BOOST_CHECK(!errors[0].user_message);
}

BOOST_AUTO_TEST_CASE(non_critical_keyword_item_double_ok)
{
    const auto keywords_string = std::string {R"(
EHYSTR
   1.0 0 1.0/
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["EHYSTR"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK(errors.size() == 0);
}

BOOST_AUTO_TEST_CASE(non_critical_keyword_item_double)
{
    const auto keywords_string = std::string {R"(
EHYSTR
   1.0 0 10.0 /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["EHYSTR"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK(!errors[0].critical);
    BOOST_CHECK(errors[0].item_number == 3);
    BOOST_CHECK(errors[0].item_value == "10.000000");
    BOOST_CHECK(!errors[0].user_message);
}

BOOST_AUTO_TEST_CASE(non_critical_keyword_item_double_lambda)
{
    const auto keywords_string = std::string {R"(
EHYSTR
   -1.0 0 1.0 /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["EHYSTR"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK(!errors[0].critical);
    BOOST_CHECK(errors[0].item_number == 1);
    BOOST_CHECK(errors[0].item_value == "-1.000000");
    BOOST_CHECK(!errors[0].user_message);
}

BOOST_AUTO_TEST_CASE(two_keyword_errors)
{
    const auto keywords_string = std::string {R"(
PINCH
   0.41   GAP   1*   FOO /
ENDSCALE
   NODIR   REVERS  1 0 /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword1 = deck["PINCH"].back();
    const auto& test_keyword2 = deck["ENDSCALE"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword1, errors);
    validator.validateDeckKeyword(test_keyword2, errors);
    BOOST_CHECK(errors[0].critical);
    BOOST_CHECK(errors[0].item_number == 4);
    BOOST_CHECK(errors[0].item_value == "FOO");
    BOOST_CHECK(*(errors[0].user_message) == "This is a critical error");
    BOOST_CHECK(errors[1].critical);
    BOOST_CHECK(errors[1].item_number == 4);
    BOOST_CHECK(errors[1].item_value == "0");
    BOOST_CHECK(!errors[1].user_message);
}


BOOST_AUTO_TEST_CASE(report_not_critical)
{
    const auto keywords_string = std::string {R"(
ECHO
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["ECHO"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    const auto report = get_error_report(errors, true, false);
    BOOST_CHECK(report
                == "Unsupported keywords or keyword items:\n\n"
                   "  ECHO: keyword not supported\n"
                   "  In file: <memory string>, line 2\n"
                   "  This is not a critical error");
}


BOOST_AUTO_TEST_CASE(report_critical_missing)
{
    const auto keywords_string = std::string {R"(
ECHO
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["ECHO"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    const auto report = get_error_report(errors, false, true);
    BOOST_CHECK(report.empty());
}


BOOST_AUTO_TEST_CASE(report_critical)
{
    const auto keywords_string = std::string {R"(
NOECHO
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["NOECHO"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    const auto report = get_error_report(errors, false, true);
    BOOST_CHECK(report
                == "Unsupported keywords or keyword items:\n\n"
                   "  NOECHO: keyword not supported\n"
                   "  In file: <memory string>, line 2");
}


BOOST_AUTO_TEST_CASE(report_not_critical_missing)
{
    const auto keywords_string = std::string {R"(
NOECHO
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["NOECHO"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    const auto report = get_error_report(errors, true, false);
    BOOST_CHECK(report.empty());
}


BOOST_AUTO_TEST_CASE(error_report_non_critical_keyword_item_string)
{
    const auto keywords_string = std::string {R"(
PINCH
   0.41   FOO   1*   1* /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["PINCH"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    const auto report = get_error_report(errors, true, false);
    BOOST_CHECK(report
                == "Unsupported keywords or keyword items:\n\n"
                   "  PINCH: invalid value 'FOO' for item 2\n"
                   "  In file: <memory string>, line 2");
}


BOOST_AUTO_TEST_CASE(error_report_non_critical_keyword_item_string_two_records)
{
    const auto keywords_string = std::string {R"(
PINCH
   0.41   GAP   1*   1* /
COMPDAT
   C-4H   0   1   1    1    OPEN     1*    4.088536E+1   0.21600   1*   0.00000   1*   'Z' /
   C-4H   1   0   2    2    OPEN     1*    7.072475E+1   0.21600   1*   0.00000   1*   'Z' /
/
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["COMPDAT"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    const auto report = get_error_report(errors, true, false);
    BOOST_CHECK(report
                == "Unsupported keywords or keyword items:\n\n"
                   "  COMPDAT: invalid value '0' in record 1 for item 2\n"
                   "  In file: <memory string>, line 4\n\n"
                   "  COMPDAT: invalid value '0' in record 2 for item 3\n"
                   "  In file: <memory string>, line 4");
}


BOOST_AUTO_TEST_CASE(error_report_non_critical_keyword_item_string_missing)
{
    const auto keywords_string = std::string {R"(
PINCH
   0.41   FOO   1*   1* /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["PINCH"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    const auto report = get_error_report(errors, false, true);
    BOOST_CHECK(report.empty());
}


BOOST_AUTO_TEST_CASE(error_report_non_critical_keyword_item_int)
{
    const auto keywords_string = std::string {R"(
ENDSCALE
   NODIR   REVERS  0 20 /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["ENDSCALE"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    const auto report = get_error_report(errors, true, false);
    BOOST_CHECK(report
                == "Unsupported keywords or keyword items:\n\n"
                   "  ENDSCALE: invalid value '0' for item 3\n"
                   "  In file: <memory string>, line 2");
}


BOOST_AUTO_TEST_CASE(error_report_non_critical_keyword_item_int_missing)
{
    const auto keywords_string = std::string {R"(
ENDSCALE
   NODIR   REVERS  0 20 /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["ENDSCALE"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    const auto report = get_error_report(errors, false, true);
    BOOST_CHECK(report.empty());
}


BOOST_AUTO_TEST_CASE(error_report_critical_keyword_item_int)
{
    const auto keywords_string = std::string {R"(
ENDSCALE
   NODIR   REVERS  1 0 /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["ENDSCALE"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    const auto report = get_error_report(errors, false, true);
    BOOST_CHECK(report
                == "Unsupported keywords or keyword items:\n\n"
                   "  ENDSCALE: invalid value '0' for item 4\n"
                   "  In file: <memory string>, line 2");
}


BOOST_AUTO_TEST_CASE(error_report_critical_keyword_item_int_missing)
{
    const auto keywords_string = std::string {R"(
ENDSCALE
   NODIR   REVERS  1 0 /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["ENDSCALE"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    const auto report = get_error_report(errors, true, false);
    BOOST_CHECK(report.empty());
}


BOOST_AUTO_TEST_CASE(error_report_all_not_critical)
{
    const auto keywords_string = std::string {R"(
ECHO
NOECHO
PINCH
   0.41   GAP   1*   FOO /
ENDSCALE
   NODIR   REVERS  0 20 /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword1 = deck["ECHO"].back();
    const auto& test_keyword2 = deck["NOECHO"].back();
    const auto& test_keyword3 = deck["PINCH"].back();
    const auto& test_keyword4 = deck["ENDSCALE"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword1, errors);
    validator.validateDeckKeyword(test_keyword2, errors);
    validator.validateDeckKeyword(test_keyword3, errors);
    validator.validateDeckKeyword(test_keyword4, errors);
    const auto report = get_error_report(errors, true, false);
    BOOST_CHECK(report
                == "Unsupported keywords or keyword items:\n\n"
                   "  ECHO: keyword not supported\n"
                   "  In file: <memory string>, line 2\n"
                   "  This is not a critical error\n\n"
                   "  ENDSCALE: invalid value '0' for item 3\n"
                   "  In file: <memory string>, line 6");
}

BOOST_AUTO_TEST_CASE(error_report_not_critical)
{
    const auto keywords_string = std::string {R"(
ECHO
NOECHO
PINCH
   0.41   GAP   1*   FOO /
ENDSCALE
   NODIR   REVERS  0 20 /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword1 = deck["ECHO"].back();
    const auto& test_keyword2 = deck["NOECHO"].back();
    const auto& test_keyword3 = deck["PINCH"].back();
    const auto& test_keyword4 = deck["ENDSCALE"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword1, errors);
    validator.validateDeckKeyword(test_keyword2, errors);
    validator.validateDeckKeyword(test_keyword3, errors);
    validator.validateDeckKeyword(test_keyword4, errors);
    const auto report = get_error_report(errors, false, true);
    BOOST_CHECK(report
                == "Unsupported keywords or keyword items:\n\n"
                   "  NOECHO: keyword not supported\n"
                   "  In file: <memory string>, line 3\n\n"
                   "  PINCH: invalid value 'FOO' for item 4\n"
                   "  In file: <memory string>, line 4\n"
                   "  This is a critical error");
}


BOOST_AUTO_TEST_CASE(keyword_without_default)
{
    const auto keywords_string = std::string {R"(
EQLOPTS
   1* /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["EQLOPTS"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK(errors.size() == 0);
}



BOOST_AUTO_TEST_CASE(keyword_without_default_with_wrong_value)
{
    const auto keywords_string = std::string {R"(
EQLOPTS
   FOO /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["EQLOPTS"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK(errors.size() == 1);
    BOOST_CHECK(errors[0].item_number == 1);
    BOOST_CHECK(errors[0].item_value == "FOO");
    BOOST_CHECK(!errors[0].user_message);
}



BOOST_AUTO_TEST_CASE(keyword_without_default_with_correct_value)
{
    const auto keywords_string = std::string {R"(
EQLOPTS
   1* 1* THPRESS /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["EQLOPTS"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK(errors.size() == 0);
}




// When an item is defaulted by the deck, its value comes
// from the keyword's default and should not be reported as an unsupported
// value, even when no explicit values are permitted by the validator.
BOOST_AUTO_TEST_CASE(defaulted_item_does_not_trigger_validation_error)
{
    // EQUIL item 10 (COMP_INIT_TYPE) has a default value of 1. Here it is
    // explicitly defaulted (using 1*), so no validation error should be
    // produced even though the test config disallows all explicit values.
    const auto keywords_string = std::string {R"(
RUNSPEC
EQLDIMS
/
SOLUTION
EQUIL
 2000.0 200.0 2200.0 0.0 1500.0 0.0 1 0 1* /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["EQUIL"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK_EQUAL(errors.size(), 0);
}


BOOST_AUTO_TEST_CASE(explicit_value_for_defaulted_item_still_validated)
{
    // Sanity check: when the user explicitly supplies a value for the same
    // item, validation still applies and an error should be reported.
    const auto keywords_string = std::string {R"(
RUNSPEC
EQLDIMS
/
SOLUTION
EQUIL
 2000.0 200.0 2200.0 0.0 1500.0 0.0 1 0 1 1 /
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto& test_keyword = deck["EQUIL"].back();
    KeywordValidator validator(test_unsupported_keywords, partiallySupported, fullySupported, {});
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(test_keyword, errors);
    BOOST_CHECK_EQUAL(errors.size(), 1);
    BOOST_CHECK(errors[0].item_number == 10);
    BOOST_CHECK(errors[0].item_value == "1");
}


namespace
{

// The validator built exactly as readDeckFile() builds it, so that the tests
// below exercise the production tables rather than the synthetic ones above.
KeywordValidator
flowKeywordValidator()
{
    return KeywordValidator {
        FlowKeywordValidation::unsupportedKeywords(),
        SupportedKeywords {FlowKeywordValidation::partiallySupported<std::string>(),
                           FlowKeywordValidation::partiallySupported<int>(),
                           FlowKeywordValidation::partiallySupported<double>()},
        SupportedKeywords {FlowKeywordValidation::fullySupported<std::string>(),
                           FlowKeywordValidation::fullySupported<int>(),
                           FlowKeywordValidation::fullySupported<double>()},
        specialValidation()};
}

} // namespace


BOOST_AUTO_TEST_CASE(compositional_keywords_are_not_flagged_as_unsupported)
{
    // These are consumed by the compositional simulator: COMPS and NCOMPS set
    // the component count, and WELLSTRE/WINJGAS/GINJGAS supply the injection
    // stream composition. The production tables must not report them.
    const auto keywords_string = std::string {R"(
RUNSPEC
COMPS
  3 /
PROPS
NCOMPS
  3 /
SCHEDULE
WELLSTRE
  ISTR 1.0 0.0 0.0 /
/
WINJGAS
  INJ STREAM ISTR /
/
GINJGAS
  G1 STREAM ISTR /
/
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto validator = flowKeywordValidator();
    std::vector<ValidationError> errors;
    for (const auto* name : {"COMPS", "NCOMPS", "WELLSTRE", "WINJGAS", "GINJGAS"}) {
        validator.validateDeckKeyword(deck[name].back(), errors);
    }
    BOOST_CHECK(get_error_report(errors, true, true).empty());
}

BOOST_AUTO_TEST_CASE(compositional_equil_item_11_validation)
{
    const auto validator = flowKeywordValidator();
    const auto validateItem11 = [&validator](const std::string& item11) {
        const auto keywords = std::string {R"(
RUNSPEC
COMPS
  3 /
EQLDIMS
  1 /
SOLUTION
EQUIL
  2000.0 200.0 2200.0 0.0 1500.0 0.0 3* 3 )"}
            + item11 + " /\n";
        const auto deck = Parser {}.parseString(keywords);
        std::vector<ValidationError> errors;
        validator.validateDeckKeyword(deck["EQUIL"].back(), errors);
        return errors;
    };

    BOOST_CHECK(validateItem11("").empty());
    BOOST_CHECK(validateItem11("1*").empty());
    BOOST_CHECK(validateItem11("0").empty());
    BOOST_CHECK(validateItem11("1").empty());

    const auto errors = validateItem11("2");
    BOOST_REQUIRE_EQUAL(errors.size(), 1);
    BOOST_CHECK(errors.front().item_number == 11);
    BOOST_REQUIRE(errors.front().user_message);
    BOOST_CHECK_EQUAL(*errors.front().user_message,
                      "EQUIL(COMP_NOT_SET_SAT_PRESSURE): must be defaulted/omitted or set to "
                      "0 (reset when needed) or 1 (keep datum pressure)");
}

BOOST_AUTO_TEST_CASE(compositional_solution_method_keywords)
{
    const auto validator = flowKeywordValidator();

    for (const auto* method : {"AIM", "IMPES"}) {
        const auto deck = Parser {}.parseString(std::string{"RUNSPEC\n"} + method + "\n");
        std::vector<ValidationError> errors;
        validator.validateDeckKeyword(deck[method].back(), errors);

        BOOST_REQUIRE_EQUAL(errors.size(), 1);
        BOOST_CHECK(!errors.front().critical);
        BOOST_CHECK_EQUAL(*errors.front().user_message,
                          "Flow only supports the fully implicit method and will use it instead");
    }

    const auto deck = Parser {}.parseString("RUNSPEC\nFULLIMP\n");
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(deck["FULLIMP"].back(), errors);
    BOOST_CHECK(errors.empty());
}

BOOST_AUTO_TEST_CASE(licenses_is_warned_about_but_not_critical)
{
    // Flow has no licence management, so LICENSES is ignored: every record
    // shape must parse, and must be reported as a warning rather than stopping
    // the run. Note that a bare terminator yields no records at all -- a
    // slash-terminated keyword cannot hold an empty record.
    const auto cases = std::vector<std::pair<std::string, std::vector<std::size_t>>> {
        {"LICENSES\n/\n", {}},
        {"LICENSES\n 'A' /\n/\n", {1}},
        {"LICENSES\n 'A' /\n 'B' 'C' /\n 'D' 'E' 'F' /\n 'G' /\n/\n", {1, 2, 3, 1}},
    };

    const auto validator = flowKeywordValidator();
    for (const auto& [keyword_string, feature_counts] : cases) {
        BOOST_TEST_CONTEXT(keyword_string)
        {
            const auto deck = Parser {}.parseString("RUNSPEC\n" + keyword_string);
            const auto& keyword = deck["LICENSES"].back();

            BOOST_REQUIRE_EQUAL(keyword.size(), feature_counts.size());
            for (std::size_t record = 0; record < feature_counts.size(); ++record) {
                BOOST_CHECK_EQUAL(keyword.getRecord(record).getItem("FEATURES").data_size(),
                                  feature_counts[record]);
            }

            std::vector<ValidationError> errors;
            validator.validateDeckKeyword(keyword, errors);

            BOOST_REQUIRE_EQUAL(errors.size(), 1);
            BOOST_CHECK(!errors.front().critical);
            BOOST_CHECK_EQUAL(*errors.front().user_message,
                              "Flow does not check out licences, LICENSES is ignored");
        }
    }
}

BOOST_AUTO_TEST_CASE(cvcrit_is_warned_about_but_not_critical)
{
    const auto deck = Parser {}.parseString(R"(
SCHEDULE
CVCRIT
  0.5 6 0.000001 20 /
)");
    std::vector<ValidationError> errors;
    flowKeywordValidator().validateDeckKeyword(deck["CVCRIT"].back(), errors);

    BOOST_REQUIRE_EQUAL(errors.size(), 1);
    BOOST_CHECK(!errors.front().critical);
}

BOOST_AUTO_TEST_CASE(winjgas_makeup_gas_and_stage_items_are_flagged)
{
    // The WINJGAS handler ignores MAKEUPGAS and STAGE, so supplying them
    // explicitly must still be reported.
    const auto keywords_string = std::string {R"(
SCHEDULE
WINJGAS
  INJ STREAM ISTR GASA 2 /
/
)"};
    const auto deck = Parser {}.parseString(keywords_string);
    const auto validator = flowKeywordValidator();
    std::vector<ValidationError> errors;
    validator.validateDeckKeyword(deck["WINJGAS"].back(), errors);
    BOOST_CHECK_EQUAL(errors.size(), 2);
}

BOOST_AUTO_TEST_CASE(ginjgas_makeup_gas_and_stage_items_are_flagged)
{
    // As for WINJGAS, MAKEUPGAS and STAGE are ignored and must be reported.
    const auto deck = Parser {}.parseString(R"(
SCHEDULE
GINJGAS
  'GI*' STREAM ISTR GASA 2 /
/
)");
    std::vector<ValidationError> errors;
    flowKeywordValidator().validateDeckKeyword(deck["GINJGAS"].back(), errors);
    BOOST_CHECK_EQUAL(errors.size(), 2);
}

BOOST_AUTO_TEST_CASE(gliftlim_accepts_only_zero_for_max_number_of_wells)
{
    // Item 2 is supported.  Item 3, a limit on the number of wells on
    // artificial lift, is not, so only a defaulted item or 0 is accepted.
    const auto validate = [](const std::string& item3)
    {
        const auto deck = Parser {}.parseString(R"(
SCHEDULE
GLIFTLIM
  'FIELD' 50E4 )" + item3 + R"( /
/
)");
        std::vector<ValidationError> errors;
        flowKeywordValidator().validateDeckKeyword(deck["GLIFTLIM"].back(), errors);
        return errors;
    };

    BOOST_CHECK(validate("").empty());
    BOOST_CHECK(validate("1*").empty());
    BOOST_CHECK(validate("0").empty());

    for (const auto* invalid : {"2", "-1"}) {
        const auto errors = validate(invalid);
        BOOST_REQUIRE_EQUAL(errors.size(), 1);
        BOOST_CHECK(errors.front().critical);
        BOOST_CHECK(errors.front().item_number == std::optional<std::size_t>{3});
        BOOST_CHECK(errors.front().item_value == std::optional<std::string>{invalid});
    }
}


// PARACHOR is sized by TABDIMS, so a deck carrying it needs TABDIMS too.
Deck compositionalPropsDeck(const std::string& props)
{
    return Parser {}.parseString(std::string {R"(
RUNSPEC
TABDIMS
/
PROPS
)"} + props);
}

BOOST_AUTO_TEST_CASE(parachor_severity_follows_miscible)
{
    const auto validateParachor = [](const Deck& deck) {
        std::vector<ValidationError> errors;
        specialValidation().at("PARACHOR")(deck, deck["PARACHOR"].back(), errors);
        return errors;
    };

    const auto body = std::string {"PARACHOR\n  74.92 192.74 390.4 /\n"};

    // Without MISCIBLE the keyword is reported as a warning.
    {
        const auto errors = validateParachor(compositionalPropsDeck(body));
        BOOST_REQUIRE_EQUAL(errors.size(), 1);
        BOOST_CHECK(!errors[0].critical);
        BOOST_REQUIRE(errors[0].user_message.has_value());
        BOOST_CHECK(errors[0].user_message->find("not specified") != std::string::npos);
    }

    // A deck that also specifies MISCIBLE is the more likely to lean on the
    // parachors, so there it is a critical error.
    {
        const auto deck = Parser {}.parseString(std::string {R"(
RUNSPEC
MISCIBLE
/
TABDIMS
/
PROPS
)"} + body);
        const auto errors = validateParachor(deck);
        BOOST_REQUIRE_EQUAL(errors.size(), 1);
        BOOST_CHECK(errors[0].critical);
        BOOST_REQUIRE(errors[0].user_message.has_value());
        BOOST_CHECK(errors[0].user_message->find("not supported") != std::string::npos);
    }
}

BOOST_AUTO_TEST_CASE(gaswat_is_supported_in_compositional_and_storage_runs)
{
    const auto validateGasWat = [](const std::string& runspec) {
        const auto deck = Parser {}.parseString("RUNSPEC\nGASWAT\n" + runspec);
        std::vector<ValidationError> errors;
        specialValidation().at("GASWAT")(deck, deck["GASWAT"].back(), errors);
        return errors;
    };

    // Compositional runs and the CO2 and H2 storage options support GASWAT.
    for (const auto* runspec : {"COMPS\n3 /\n", "CO2STORE\n", "CO2STOR\n", "H2STORE\n"}) {
        BOOST_TEST_CONTEXT(runspec)
        {
            BOOST_CHECK(validateGasWat(runspec).empty());
        }
    }

    // A black-oil run without them is warned about.
    const auto errors = validateGasWat("");
    BOOST_REQUIRE_EQUAL(errors.size(), 1);
    BOOST_CHECK(!errors[0].critical);
    BOOST_REQUIRE(errors[0].user_message.has_value());
    BOOST_CHECK(errors[0].user_message->find("only supported in compositional runs")
                != std::string::npos);
}

BOOST_AUTO_TEST_CASE(only_the_neutral_factli_multiplier_is_accepted)
{
    const auto validateFactli = [](const Deck& deck) {
        std::vector<ValidationError> errors;
        specialValidation().at("FACTLI")(deck, deck["FACTLI"].back(), errors);
        return errors;
    };

    // The neutral multiplier is what flow already does, however it is spelled,
    // and over however many equilibration regions.
    for (const auto* body : {"FACTLI\n  1.0 /\n",
                             "FACTLI\n  1*1.0 /\n",
                             "FACTLI\n  1* /\n",
                             "FACTLI\n  15*1.0 /\n",
                             "FACTLI\n  15* /\n",
                             "FACTLI\n  3*1.0 2* 4*1.0 /\n"}) {
        BOOST_TEST_CONTEXT(body)
        {
            BOOST_CHECK(validateFactli(compositionalPropsDeck(body)).empty());
        }
    }

    // Any other multiplier moves the oil/gas label of single phase cells, so it
    // is a critical error rather than a warning - in whichever region it sits.
    for (const auto* body : {"FACTLI\n  0.8 /\n",
                             "FACTLI\n  0.8 14*1.0 /\n",
                             "FACTLI\n  14*1.0 0.8 /\n",
                             "FACTLI\n  7*1.0 1.3 7*1.0 /\n"}) {
        BOOST_TEST_CONTEXT(body)
        {
            const auto errors = validateFactli(compositionalPropsDeck(body));
            BOOST_REQUIRE_EQUAL(errors.size(), 1);
            BOOST_CHECK(errors[0].critical);
        }
    }

    // Each offending region is reported with its own value and region number,
    // so a multiplier buried in a long list can still be found.
    {
        const auto errors = validateFactli(compositionalPropsDeck("FACTLI\n  7*1.0 1.3 6*1.0 0.8 /\n"));
        BOOST_REQUIRE_EQUAL(errors.size(), 2);
        BOOST_REQUIRE(errors[0].user_message.has_value());
        BOOST_CHECK(errors[0].user_message->find("region 8") != std::string::npos);
        BOOST_REQUIRE(errors[1].user_message.has_value());
        BOOST_CHECK(errors[1].user_message->find("region 15") != std::string::npos);
        BOOST_CHECK(errors[0].item_value.has_value());
    }
}

BOOST_AUTO_TEST_CASE(reservoir_coupling_keywords)
{
    // SLAVES, GRUPMAST, GRUPSLAV and RCMASTS are supported. A quoted '*' as
    // the host name (SLAVES item 3) is read as text, not as a default, so it
    // must be accepted explicitly.
    const auto supported = Parser {}.parseString(R"(
SCHEDULE
SLAVES
  'RES-1'  'RES1'  '*'  '../res1'  1 /
  'RES-2'  'RES2'  1*   '../res2'  2 /
/
GRUPMAST
  'M1'  'RES-1'  'S1'  1* /
/
GRUPSLAV
  'S1'  'M1' /
/
RCMASTS
  0.5 /
)");
    const auto validator = flowKeywordValidator();
    std::vector<ValidationError> errors;
    for (const auto* name : {"SLAVES", "GRUPMAST", "GRUPSLAV", "RCMASTS"}) {
        validator.validateDeckKeyword(supported[name].back(), errors);
    }
    BOOST_CHECK(errors.empty());

    // Another host name is ignored, so it gives a warning
    {
        const auto deck = Parser {}.parseString(R"(
SCHEDULE
SLAVES
  'RES-1'  'RES1'  'node1'  '../res1'  1 /
/
)");
        std::vector<ValidationError> host_errors;
        validator.validateDeckKeyword(deck["SLAVES"].back(), host_errors);
        BOOST_REQUIRE_EQUAL(host_errors.size(), 1);
        BOOST_CHECK(!host_errors[0].critical);
        BOOST_CHECK(host_errors[0].item_number == 3);
    }

    // A slave needs at least one process
    {
        const auto deck = Parser {}.parseString(R"(
SCHEDULE
SLAVES
  'RES-1'  'RES1'  '*'  '../res1'  0 /
/
)");
        std::vector<ValidationError> numpe_errors;
        validator.validateDeckKeyword(deck["SLAVES"].back(), numpe_errors);
        BOOST_REQUIRE_EQUAL(numpe_errors.size(), 1);
        BOOST_CHECK(numpe_errors[0].critical);
        BOOST_CHECK(numpe_errors[0].item_number == 5);
    }

    // Writing and reading a coupling file are not supported yet
    {
        const auto deck = Parser {}.parseString(R"(
SCHEDULE
DUMPCUPL
  'F' /
USECUPL
  'BASE' 'F' /
)");
        std::vector<ValidationError> file_errors;
        validator.validateDeckKeyword(deck["DUMPCUPL"].back(), file_errors);
        validator.validateDeckKeyword(deck["USECUPL"].back(), file_errors);
        BOOST_REQUIRE_EQUAL(file_errors.size(), 2);
        BOOST_CHECK(file_errors[0].critical);
        BOOST_CHECK(file_errors[1].critical);
    }
}
