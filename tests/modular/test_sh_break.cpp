// Regression tests for the shared breakpoint (sh-break=yes): #29, #30, #31

#include <catch2/catch_test_macros.hpp>
#include <functional>
#include <string>
#include <vector>

#include "../utils/test_utils.hpp"

namespace {
// runs `body` with the parameters kofola's main() sets by default plus `params`,
// and restores the global options afterwards (also on exceptions)
void with_params(const std::vector<std::pair<std::string, std::string>>& params,
                 const std::function<void()>& body) {
    struct options_guard {
        kofola::options saved = kofola::OPTIONS;
        ~options_guard() { kofola::OPTIONS = saved; }
    } guard;

    kofola::OPTIONS.operation = "complement";
    kofola::OPTIONS.output_type = "tela";
    kofola::OPTIONS.params["merge_iwa"] = "yes";
    kofola::OPTIONS.params["merge_det"] = "yes";
    kofola::OPTIONS.params["sim-ms-prune"] = "yes";
    for (const auto& kv : params) {
        kofola::OPTIONS.params[kv.first] = kv.second;
    }
    body();
}
}

TEST_CASE("sh-break=yes complements are language-equivalent to Spot's", "[sh_break][regression]") {
    const std::string dir = "tests/test_data/sh_break_regress/";
    using params_t = std::vector<std::pair<std::string, std::string>>;
    const std::vector<std::pair<std::string, params_t>> test_cases = {
        // #29: breakpoint of a successor shared by several product tuples
        {"universal_buchi.hoa", {{"sh-break", "yes"}}},
        {"tela_fin_inf.hoa", {{"sh-break", "yes"}, {"tela", "yes"}}},
        // #30: stored source macrostate left with the shared breakpoint set
        {"tela_crash.hoa", {{"sh-break", "yes"}, {"tela", "yes"}}},
        {"tela_min46.hoa", {{"sh-break", "yes"}, {"tela", "yes"}}},
        {"tela_dup.hoa", {{"sh-break", "yes"}, {"tela", "yes"}}},
        // #31: subset-tuple partitions must keep their own colour
        {"subs_tup.hoa", {{"sh-break", "yes"}, {"nac-alg", "subs_tup"}}},
    };

    for (const auto& [file, params] : test_cases) {
        SECTION(file) {
            auto aut = test_utils::load_automaton_from_file(dir + file);
            REQUIRE(aut != nullptr);
            with_params(params, [&]() {
                CHECK(test_utils::test_complement_equivalence(aut, false));
            });
        }
    }
}
