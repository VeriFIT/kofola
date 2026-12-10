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

TEST_CASE("--params parsing", "[params][regression]") {
    // #50: bare flags were ignored; empty segments and duplicates aborted
    SECTION("a bare key is a yes/no flag") {
        auto p = kofola::parse_params("raw");
        CHECK(p.at("raw") == "yes");
    }
    SECTION("key=value pairs, whitespace and empty segments") {
        auto p = kofola::parse_params(" merge_iwa = no ;; raw;  ");
        CHECK(p.size() == 2);
        CHECK(p.at("merge_iwa") == "no");
        CHECK(p.at("raw") == "yes");
    }
    SECTION("repeated and empty keys are errors") {
        CHECK_THROWS_AS(kofola::parse_params("merge_iwa=no;merge_iwa=yes"), std::runtime_error);
        CHECK_THROWS_AS(kofola::parse_params("=yes"), std::runtime_error);
    }
    SECTION("every documented parameter is known") {
        for (const char* key : {"merge_iwa", "merge_det", "preproc_incl_A", "preproc_incl_B",
                                "nac-alg", "postponed", "dir_sim", "sim-ms-prune", "early_sim",
                                "early_plus_sim", "gfee", "tela", "sh-break", "tela_det_alg",
                                "sd_ind_sh_break", "sd_ind_or_opt"}) {
            CHECK(kofola::KNOWN_PARAMS.count(key) == 1);
        }
    }
}
