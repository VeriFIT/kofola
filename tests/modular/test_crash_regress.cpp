// Regression tests for crashes and memory errors: #32, #33, #39, #40, #45

#include <catch2/catch_test_macros.hpp>
#include <functional>
#include <string>
#include <vector>

#include "../utils/test_utils.hpp"

namespace {
using params_t = std::vector<std::pair<std::string, std::string>>;

// runs `body` with the parameters kofola's main() sets by default plus `params`,
// and restores the global options afterwards (also on exceptions)
void with_params(const std::string& operation, const params_t& params,
                 const std::function<void()>& body) {
    struct options_guard {
        kofola::options saved = kofola::OPTIONS;
        ~options_guard() { kofola::OPTIONS = saved; }
    } guard;

    kofola::OPTIONS.operation = operation;
    kofola::OPTIONS.output_type = "tela";
    kofola::OPTIONS.params["merge_iwa"] = "yes";
    kofola::OPTIONS.params["merge_det"] = (operation == "determinize") ? "no" : "yes";
    kofola::OPTIONS.params["sim-ms-prune"] = "yes";
    for (const auto& kv : params) {
        kofola::OPTIONS.params[kv.first] = kv.second;
    }
    body();
}

const std::string dir = "tests/test_data/crash_regress/";
}

TEST_CASE("complementation regressions for crashes and memory errors", "[crash][regression]") {
    const std::vector<std::pair<std::string, params_t>> test_cases = {
        // #32: use-after-free in NCSB-delay
        {"ncsb_delay.hoa", {{"ncsb-delay", "yes"}}},
        {"ncsb_delay.hoa", {{"ncsb-delay", "yes"}, {"merge_det", "no"}}},
        {"ncsb_delay2.hoa", {{"ncsb-delay", "yes"}}},
        // #33: postponed construction on non-Büchi inputs
        {"postponed_t0.hoa", {{"postponed", "yes"}}},
        {"postponed_c2.hoa", {{"postponed", "yes"}}},
        {"postponed_post1.hoa", {{"postponed", "yes"}}},
        {"postponed_crash25.hoa", {{"postponed", "yes"}}},
        {"postponed_mb2.hoa", {{"postponed", "yes"}}},
        // #45: used to hang in Spot's simulation-based transition pruning
        {"postponed_subs_tup.hoa", {{"postponed", "yes"}, {"nac-alg", "subs_tup"}}},
        // #39: out-of-bounds write in the IADAC run mapping (default params)
        {"iadac_overflow.hoa", {}},
        // #40: a trivial SCC visited at several times feeds an IADAC more
        // runs than its own size (used to abort with "runs bound exceeded")
        {"iadac_runs_bound_trivial.hoa", {}},
        {"iadac_runs_bound_trivial.hoa", {{"det_based_on_iadac", "yes"}}},
    };

    for (const auto& [file, params] : test_cases) {
        std::string label = file;
        for (const auto& kv : params) { label += " " + kv.first + "=" + kv.second; }
        SECTION(label) {
            auto aut = test_utils::load_automaton_from_file(dir + file);
            REQUIRE(aut != nullptr);
            with_params("complement", params, [&]() {
                CHECK(test_utils::test_complement_equivalence(aut, false));
            });
        }
    }
}

TEST_CASE("IADACs determinization with runs jumping from a multi-run SCC", "[crash][regression][determinize]") {
    // #40: max_runs_in_partition ignored how many runs the source SCC holds
    auto aut = test_utils::load_automaton_from_file(dir + "iadac_runs_bound.hoa");
    REQUIRE(aut != nullptr);
    with_params("determinize", {{"det_based_on_iadac", "yes"}}, [&]() {
        CHECK(test_utils::test_determinize_equivalence(aut) ==
              test_utils::determinize_check::passed);
    });
}

TEST_CASE("IADACs determinization with runs entering through a trivial SCC at several times", "[crash][regression][determinize]") {
    // #40: the bound capped the runs of a trivial SCC at 1 before multiplying
    // them into its successors, although the SCC is visited at several times
    auto aut = test_utils::load_automaton_from_file(dir + "iadac_runs_bound_trivial.hoa");
    REQUIRE(aut != nullptr);
    with_params("determinize", {{"det_based_on_iadac", "yes"}}, [&]() {
        CHECK(test_utils::test_determinize_equivalence(aut) ==
              test_utils::determinize_check::passed);
    });
}
