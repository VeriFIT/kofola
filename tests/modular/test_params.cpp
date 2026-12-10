// Tests for the handling of --params values

#include <catch2/catch_test_macros.hpp>
#include <stdexcept>

#include "util/helpers.hpp"

TEST_CASE("nac-alg accepts only the supported values", "[params][regression]") {
    // #49: unknown values used to fall back to Safra silently
    kofola::string_to_string_dict params;
    CHECK_NOTHROW(kofola::check_nac_alg(params));

    params["nac-alg"] = "subs_tup";
    CHECK_NOTHROW(kofola::check_nac_alg(params));
    params["nac-alg"] = "safra";
    CHECK_NOTHROW(kofola::check_nac_alg(params));

    params["nac-alg"] = "rank";
    CHECK_THROWS_AS(kofola::check_nac_alg(params), std::runtime_error);
    params["nac-alg"] = "subs_tuple";
    CHECK_THROWS_AS(kofola::check_nac_alg(params), std::runtime_error);
}
