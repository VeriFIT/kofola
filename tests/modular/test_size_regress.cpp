// Regression tests for redundant parts of macrostates: #46, #47, #48

#include <catch2/catch_test_macros.hpp>
#include <functional>
#include <string>

#include "complement/complement_tela.hpp"
#include "../utils/test_utils.hpp"

namespace {
// complements 'aut' without the final reduction (raw=yes), with the
// parameters kofola's main() sets by default plus 'extra'
spot::twa_graph_ptr complement_raw(const spot::twa_graph_ptr& aut,
                                   const kofola::string_to_string_dict& extra = {}) {
    struct options_guard {
        kofola::options saved = kofola::OPTIONS;
        ~options_guard() { kofola::OPTIONS = saved; }
    } guard;
    kofola::OPTIONS.operation = "complement";
    kofola::OPTIONS.output_type = "tela";
    kofola::OPTIONS.params["merge_iwa"] = "yes";
    kofola::OPTIONS.params["merge_det"] = "yes";
    kofola::OPTIONS.params["sim-ms-prune"] = "yes";
    kofola::OPTIONS.params["raw"] = "yes";
    for (const auto& [k, v] : extra) { kofola::OPTIONS.params[k] = v; }
    auto res = kofola::complement_tela(aut);
    CHECK(test_utils::test_complement_equivalence(aut, false));
    return res;
}

const std::string dir = "tests/test_data/size_regress/";
}

TEST_CASE("Safra trees track only the states of their partition", "[size][regression]") {
    // #46: a non-accepting trivial SCC entered the NAC's Safra tree as a new
    // brace (6 states, 4 colours)
    auto aut = test_utils::load_automaton_from_file(dir + "safra_foreign_states.hoa");
    REQUIRE(aut != nullptr);
    auto res = complement_raw(aut);
    CHECK(res->num_states() == 5);
    CHECK(res->num_sets() == 3);
}

TEST_CASE("Safra braces created in a step emit no red events", "[size][regression]") {
    // #47: an abandoned new brace emitted a red event, which added two unused
    // colours (5 instead of 3)
    auto aut = test_utils::load_automaton_from_file(dir + "safra_abandoned_brace.hoa");
    REQUIRE(aut != nullptr);
    auto res = complement_raw(aut);
    CHECK(res->num_states() == 3);
    CHECK(res->num_sets() == 3);
}
