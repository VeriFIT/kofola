// Tests for the handling of --params values

#include <catch2/catch_test_macros.hpp>
#include <cstdlib>
#include <initializer_list>
#include <stdexcept>
#include <vector>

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

TEST_CASE("errors exit 2 under --inclusion, 1 otherwise", "[params][regression]") {
    // with --inclusion, exit code 1 means "Inclusion does not hold!"
    auto code = [](std::initializer_list<const char*> args) {
        std::vector<const char*> argv{"kofola"};
        argv.insert(argv.end(), args);
        return kofola::error_exit_code(static_cast<int>(argv.size()), argv.data());
    };

    CHECK(code({"A.hoa", "B.hoa", "--inclusion"}) == 2);
    CHECK(code({"--inclusion", "--params=nac-alg=rank", "A.hoa", "B.hoa"}) == 2);
    CHECK(code({"A.hoa", "B.hoa", "--inclusion", "--bogus"}) == 2);
    CHECK(code({"--inclusion", "--complement"}) == 2);

    CHECK(code({}) == EXIT_FAILURE);
    CHECK(code({"A.hoa", "--complement", "--params=nac-alg=rank"}) == EXIT_FAILURE);
    CHECK(code({"A.hoa", "--det"}) == EXIT_FAILURE);
    // the value of --params and positionals after "--" are not options
    CHECK(code({"A.hoa", "--params", "--inclusion"}) == EXIT_FAILURE);
    CHECK(code({"--", "--inclusion"}) == EXIT_FAILURE);
    CHECK(code({"--inclusion-typo", "A.hoa"}) == EXIT_FAILURE);
}
