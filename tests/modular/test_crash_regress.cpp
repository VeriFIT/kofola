// Regression tests for crashes and memory errors: #32, #33, #39, #40, #45

#include <catch2/catch_test_macros.hpp>
#include <functional>
#include <string>
#include <vector>

#include "../utils/test_utils.hpp"
#include "complement/complement_sync.hpp"
#include "complement/complement_tela.hpp"
#include <spot/twa/twagraph.hh>
#include <spot/twaalgos/sccinfo.hh>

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

TEST_CASE("the High postprocessing of --tba/--tgba does not hang on the #45 input", "[crash][regression]") {
    // #45 again: the output portfolio ran Spot's High level with the
    // simulation-based transition pruning, which took minutes here
    auto aut = test_utils::load_automaton_from_file(dir + "postponed_subs_tup.hoa");
    REQUIRE(aut != nullptr);
    const std::vector<std::pair<std::string, params_t>> test_cases = {
        {"buchi", {{"nac-alg", "subs_tup"}}},
        {"tgba", {{"nac-alg", "subs_tup"}}},
        {"tela", {{"nac-alg", "subs_tup"}, {"post_level", "high"}}},
    };
    for (const auto& [output_type, params] : test_cases) {
        SECTION(output_type + (params.size() > 1 ? " post_level=high" : "")) {
            with_params("complement", params, [&]() {
                kofola::OPTIONS.output_type = output_type;
                auto res = kofola::complement_tela(spot::make_twa_graph(aut, spot::twa::prop_set::all()));
                if ("buchi" == output_type) { CHECK(res->acc().is_buchi()); }
                if ("tgba" == output_type) { CHECK(res->acc().is_generalized_buchi()); }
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

TEST_CASE("create_scc_to_pred_sccs_map indexes the reachability by state", "[regression]") {
    // #54: reach_vec was indexed by the SCC index instead of the state
    auto aut = spot::make_twa_graph(spot::make_bdd_dict());
    aut->set_buchi();
    aut->new_states(3);   // 0 -> 1 -> 2, each with a self-loop
    aut->set_init_state(0);
    for (unsigned s = 0; s < 3; ++s) {
        aut->new_edge(s, s, bddtrue, {0});
        if (s < 2) { aut->new_edge(s, s + 1, bddtrue); }
    }
    spot::scc_info si(aut, spot::scc_info_options::ALL);
    kofola::ReachableVector reach = {{0, 1, 2}, {1, 2}, {2}};

    auto pred = helpers::tnba_complement::create_scc_to_pred_sccs_map(si, reach);
    const unsigned c0 = si.scc_of(0), c1 = si.scc_of(1), c2 = si.scc_of(2);
    CHECK(pred.at(c0) == std::set<unsigned>{c0});
    CHECK(pred.at(c1) == std::set<unsigned>{c0, c1});
    CHECK(pred.at(c2) == std::set<unsigned>{c0, c1, c2});
}

#include <queue>
#include "complement/decomposer.hpp"

TEST_CASE("the decomposer orders SCCs by a strict weak ordering", "[regression]") {
    // #57: the comparator was <=, which is reflexive (undefined behaviour)
    helpers::scc_size_order cmp;
    using p = std::pair<unsigned, unsigned>;   // (SCC index, size)
    CHECK_FALSE(cmp(p{1, 2}, p{1, 2}));
    CHECK(cmp(p{0, 1}, p{5, 2}));
    CHECK_FALSE(cmp(p{5, 2}, p{0, 1}));

    std::priority_queue<p, std::vector<p>, helpers::scc_size_order> q;
    for (p x : {p{0, 2}, p{1, 3}, p{2, 2}, p{3, 1}, p{4, 2}}) { q.push(x); }
    std::vector<unsigned> order;
    while (!q.empty()) { order.push_back(q.top().first); q.pop(); }
    CHECK(order == std::vector<unsigned>{1, 4, 2, 0, 3});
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
