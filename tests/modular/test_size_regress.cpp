// Regression tests for redundant parts of macrostates: #46, #47, #48

#include <catch2/catch_test_macros.hpp>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>

#include "complement/complement_tela.hpp"
#include "complement/elevatorization.hpp"
#include "determinization/determinize_tela.hpp"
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
    kofola::OPTIONS.params.clear();   // do not inherit parameters of earlier tests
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

#include <regex>
#include <set>
#include <vector>

TEST_CASE("subs_tup puts every state into at most one component", "[size][regression]") {
    // #48: an accepting edge followed by a non-accepting one to the same
    // successor put it into two components of one tuple
    auto aut = test_utils::load_automaton_from_file(dir + "subs_tup_acc_first.hoa");
    REQUIRE(aut != nullptr);
    auto res = complement_raw(aut, {{"nac-alg", "subs_tup"}, {"show-macrostate-labels", "yes"}});
    auto names = res->get_named_prop<std::vector<std::string>>("state-names");
    REQUIRE(names != nullptr);

    const std::regex tuple_re("greedy_tuple = \\((.*)\\), B=");
    const std::regex comp_re("\\(\\{([0-9,]*)\\},-?[0-9]+\\)");
    unsigned tuples = 0;
    for (const auto& name : *names) {
        std::smatch m;
        if (!std::regex_search(name, m, tuple_re)) { continue; }
        ++tuples;
        const std::string tuple = m[1].str();
        std::set<std::string> seen;
        for (auto it = std::sregex_iterator(tuple.begin(), tuple.end(), comp_re);
             it != std::sregex_iterator(); ++it) {
            const std::string comp = (*it)[1].str();
            size_t pos = 0;
            while (pos < comp.size()) {
                size_t end = comp.find(',', pos);
                if (end == std::string::npos) { end = comp.size(); }
                if (end > pos) {
                    const std::string st = comp.substr(pos, end - pos);
                    CHECK(seen.insert(st).second);   // no state in two components
                }
                pos = end + 1;
            }
        }
    }
    CHECK(tuples > 0);
}

namespace {
// complements 'aut' with the default reduction and the given parameters
spot::twa_graph_ptr complement_with(const spot::twa_graph_ptr& aut,
                                    const kofola::string_to_string_dict& extra = {},
                                    const std::string& output_type = "tela") {
    struct options_guard {
        kofola::options saved = kofola::OPTIONS;
        ~options_guard() { kofola::OPTIONS = saved; }
    } guard;
    kofola::OPTIONS.params.clear();   // do not inherit parameters of earlier tests
    kofola::OPTIONS.operation = "complement";
    kofola::OPTIONS.output_type = output_type;
    kofola::OPTIONS.params["merge_iwa"] = "yes";
    kofola::OPTIONS.params["merge_det"] = "yes";
    kofola::OPTIONS.params["sim-ms-prune"] = "yes";
    for (const auto& [k, v] : extra) { kofola::OPTIONS.params[k] = v; }
    auto res = kofola::complement_tela(aut);
    CHECK(test_utils::test_complement_equivalence(aut, false));
    return res;
}
}

TEST_CASE("the complement postprocessing keeps the smallest candidate", "[size]") {
    auto aut = test_utils::load_automaton_from_file(dir + "post_portfolio.hoa");
    REQUIRE(aut != nullptr);
    auto legacy = complement_with(aut, {{"post", "gba"}});
    auto portfolio = complement_with(aut);
    CHECK(legacy->num_states() == 7);
    CHECK(portfolio->num_states() == 4);

    // --tba/--tgba still produce the requested type
    CHECK(complement_with(aut, {}, "buchi")->acc().is_buchi());
    CHECK(complement_with(aut, {}, "tgba")->acc().is_generalized_buchi());
}

TEST_CASE("the postprocessing portfolio also runs on large automata reduced below the threshold", "[size]") {
    // state-of-buchi binary-encoding r-1.60-f-0.10--80: the raw complement
    // has more than 2000 states, the cheap pass brings it to 1474 states
    auto aut = test_utils::load_automaton_from_file(dir + "post_cliff.hoa");
    REQUIRE(aut != nullptr);
    CHECK(complement_with(aut)->num_states() == 789);
}

TEST_CASE("MH refills an empty breakpoint eagerly and splits very weak SCCs", "[size]") {
    // seminator2 random_nd_red/138: very weak, three accepting SCCs that are
    // single states with a self-loop
    auto aut = test_utils::load_automaton_from_file(dir + "mh_weak.hoa");
    REQUIRE(aut != nullptr);
    CHECK(complement_with(aut)->num_states() == 2);
    CHECK(complement_with(aut, {{"mh_eager", "no"}})->num_states() == 4);
    CHECK(complement_with(aut, {{"mh_vw_split", "no"}})->num_states() == 5);
}

#include <spot/twaalgos/isdet.hh>
#include "determinization/determinize_tela.hpp"

namespace {
spot::twa_graph_ptr determinize_with(const spot::twa_graph_ptr& aut,
                                     const kofola::string_to_string_dict& extra = {}) {
    struct options_guard {
        kofola::options saved = kofola::OPTIONS;
        ~options_guard() { kofola::OPTIONS = saved; }
    } guard;
    kofola::OPTIONS.operation = "determinize";
    kofola::OPTIONS.output_type = "tela";
    kofola::OPTIONS.params["merge_iwa"] = "yes";
    kofola::OPTIONS.params["merge_det"] = "no";
    kofola::OPTIONS.params["sim-ms-prune"] = "yes";
    for (const auto& [k, v] : extra) { kofola::OPTIONS.params[k] = v; }
    auto res = kofola::determinize_tela(aut);
    CHECK(spot::is_deterministic(res));
    CHECK(test_utils::test_determinize_equivalence(aut) ==
          test_utils::determinize_check::passed);
    return res;
}
}

TEST_CASE("the determinization postprocessing keeps the smallest candidate", "[size][determinize]") {
    auto aut = test_utils::load_automaton_from_file(dir + "det_portfolio.hoa");
    REQUIRE(aut != nullptr);
    auto low_only = determinize_with(aut, {{"det_portfolio", "no"}});
    auto portfolio = determinize_with(aut);
    CHECK(low_only->num_states() == 10);
    CHECK(portfolio->num_states() == 6);
}

TEST_CASE("Safra prunes tree labels simulated by an older label", "[size]") {
    // seminator2 literature_nd_red/19: the NAC is complemented by Safra
    auto aut = test_utils::load_automaton_from_file(dir + "safra_sim.hoa");
    REQUIRE(aut != nullptr);
    auto plain = complement_with(aut, {{"safra-sim", "no"}, {"nac_sat", "no"}});
    auto pruned = complement_with(aut, {{"nac_sat", "no"}});
    CHECK(plain->num_states() == 9);
    CHECK(pruned->num_states() == 8);
}

TEST_CASE("the complement without Safra's pruning is kept when it is smaller", "[size]") {
    // state-of-buchi binary-encoding r-1.40-f-0.10--30: the pruning makes the
    // raw complement smaller (709 -> 678), but the reduced one larger
    auto aut = test_utils::load_automaton_from_file(dir + "safra_sim_portfolio.hoa");
    REQUIRE(aut != nullptr);
    CHECK(complement_with(aut, {{"safra_sim_portfolio_max", "0"}})->num_states() == 348);
    CHECK(complement_with(aut)->num_states() == 88);
    // the re-run is skipped if the first complementation was too expensive
    CHECK(complement_with(aut, {{"rerun_max_work", "1"}})->num_states() == 348);
    CHECK(complement_with(aut, {{"rerun_max_work", "0"}})->num_states() == 88);
}

TEST_CASE("det_fallback keeps Spot's determinization when it is smaller", "[size][determinize]") {
    // tela/rand-17 has a nondeterministic accepting SCC
    auto aut = test_utils::load_automaton_from_file(dir + "post_portfolio.hoa");
    REQUIRE(aut != nullptr);
    CHECK(determinize_with(aut)->num_states() == 5);
    CHECK(determinize_with(aut, {{"det_fallback", "nac"}})->num_states() == 3);
    CHECK(determinize_with(aut, {{"det_fallback", "all"}})->num_states() == 3);
    CHECK_THROWS(determinize_with(aut, {{"det_fallback", "maybe"}}));
}

TEST_CASE("compl_via_det keeps the dual of the determinization when it is smaller", "[size]") {
    // seminator2 random_nd_red/154
    auto aut = test_utils::load_automaton_from_file(dir + "compl_via_det.hoa");
    REQUIRE(aut != nullptr);
    CHECK(complement_with(aut)->num_states() == 5);
    CHECK(complement_with(aut, {{"compl_via_det", "yes"}})->num_states() == 3);
    // not used for --tba
    CHECK(complement_with(aut, {{"compl_via_det", "yes"}}, "buchi")->acc().is_buchi());
    CHECK_THROWS(complement_with(aut, {{"compl_via_det", "yes"}, {"compl_via_det_cap", "x"}}));
}

TEST_CASE("compl_via_det stays within its budget", "[size][regression]") {
    // 23 states, 11 DACs: the modular determinization stays within the budget
    // but needs 33 colours, more than Spot supports, so it falls back to Spot's
    // determinization; in compl_via_det mode that fallback is bounded by the
    // budget too, and quiet
    auto aut = test_utils::load_automaton_from_file(dir + "compl_via_det_colours.hoa");
    REQUIRE(aut != nullptr);
    // the sizes below are those of the command line: start from no
    // parameters (other tests leave some behind)
    struct options_guard {
        kofola::options saved = kofola::OPTIONS;
        ~options_guard() { kofola::OPTIONS = saved; }
    } options_guard;
    kofola::OPTIONS.params.clear();

    std::ostringstream err;
    std::streambuf* old_cerr = std::cerr.rdbuf(err.rdbuf());
    struct cerr_guard {
        std::streambuf* buf;
        ~cerr_guard() { std::cerr.rdbuf(buf); }
    } guard{old_cerr};

    CHECK(complement_with(aut)->num_states() == 5);
    CHECK(complement_with(aut, {{"compl_via_det", "yes"}})->num_states() == 2);
    // Spot's determinization exceeds a tiny budget: the normal complement
    CHECK(complement_with(aut, {{"compl_via_det", "yes"}, {"compl_via_det_cap", "2"}})->num_states() == 5);
    // cap=0 skips the attempt (it used to mean "no limit")
    CHECK(complement_with(aut, {{"compl_via_det", "yes"}, {"compl_via_det_cap", "0"}})->num_states() == 5);
    CHECK(err.str().empty());
}

TEST_CASE("a bounded elevatorization gives up after its budget", "[size][regression]") {
    // tela/rand-17 has a nondeterministic accepting SCC, which is
    // limit-determinized
    auto aut = test_utils::load_automaton_from_file(dir + "post_portfolio.hoa");
    REQUIRE(aut != nullptr);
    auto unbounded = spot::make_twa_graph(aut, spot::twa::prop_set::all());
    kofola::Elevatorization elev(unbounded);
    REQUIRE(elev.elevatorize()->num_states() > aut->num_states());

    auto bounded = spot::make_twa_graph(aut, spot::twa::prop_set::all());
    kofola::Elevatorization elev_bounded(bounded);
    elev_bounded.set_max_states(aut->num_states());
    CHECK_THROWS_AS(elev_bounded.elevatorize(), kofola::det_budget_exceeded);
}

TEST_CASE("generalized co-Büchi NACs get a round-robin Miyano-Hayashi partition", "[size]") {
    // a nondeterministic SCC with the condition Fin(0) | Fin(1): it used to be
    // semi-determinized like any other non-Büchi NAC
    auto aut = test_utils::load_automaton_from_file(dir + "gcb_partition.hoa");
    REQUIRE(aut != nullptr);
    CHECK(complement_with(aut, {{"tela", "yes"}, {"gcb", "no"}, {"nac_tba", "no"}})->num_states() == 17);
    CHECK(complement_with(aut, {{"tela", "yes"}})->num_states() == 10);
    CHECK(complement_with(aut, {{"tela", "yes"}, {"gcb_mode", "gen"}})->num_states() == 8);

    // the elevatorized complement is tried as well when the result is small
    auto small = test_utils::load_automaton_from_file(dir + "gcb_portfolio.hoa");
    REQUIRE(small != nullptr);
    CHECK(complement_with(small, {{"tela", "yes"}, {"gcb_portfolio_max", "0"}})->num_states() == 12);
    CHECK(complement_with(small, {{"tela", "yes"}})->num_states() == 5);
}

TEST_CASE("a NAC with a Büchi condition in a multi-colour automaton is not semi-determinized", "[size]") {
    // acceptance Inf(0) | (Fin(1) & Inf(2)); the NAC carries only colour 0, so
    // its condition is Inf(0), but acc_cond::is_buchi() on the restricted
    // condition (3 sets) said no and the NAC was semi-determinized
    auto aut = test_utils::load_automaton_from_file(dir + "buchi_partition.hoa");
    REQUIRE(aut != nullptr);
    CHECK(complement_with(aut, {{"tela", "yes"}, {"nac_tba", "no"}, {"nac_sat", "no"}})->num_states() == 23);
}

TEST_CASE("with tela=yes, inputs with a non-Büchi NAC are complemented as a TBA", "[size]") {
    auto aut = test_utils::load_automaton_from_file(dir + "nac_tba.hoa");
    REQUIRE(aut != nullptr);
    CHECK(complement_with(aut, {{"tela", "yes"}, {"nac_tba", "no"}})->num_states() == 20);
    CHECK(complement_with(aut, {{"tela", "yes"}})->num_states() == 9);
    CHECK(complement_with(aut, {{"tela", "yes"}, {"nac_tba", "both"}})->num_states() == 9);
    CHECK_THROWS(complement_with(aut, {{"tela", "yes"}, {"nac_tba", "maybe"}}));
}

TEST_CASE("acceptance saturation inside Büchi NACs", "[size]") {
    auto aut = test_utils::load_automaton_from_file(dir + "nac_sat.hoa");
    REQUIRE(aut != nullptr);
    CHECK(complement_with(aut, {{"nac_sat", "no"}})->num_states() == 6);
    CHECK(complement_with(aut, {})->num_states() == 4);
    CHECK(complement_with(aut, {{"nac_sat_max", "0"}})->num_states() == 6);
}
