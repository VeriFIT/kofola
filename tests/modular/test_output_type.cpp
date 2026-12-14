// Regression tests for the output type (--tba/--tgba) and the colour limit of
// the determinization: #41, #42, #43, #44

#include <catch2/catch_test_macros.hpp>
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <spot/twaalgos/contains.hh>
#include <spot/twaalgos/isdet.hh>

#include "complement/complement_tela.hpp"
#include "determinization/determinize_tela.hpp"
#include "../utils/test_utils.hpp"

namespace {
// runs `body` with the parameters kofola's main() sets by default and the
// given output type, and restores the global options afterwards
void with_output_type(const std::string& operation, const std::string& output_type,
                      const std::function<void()>& body) {
    struct options_guard {
        kofola::options saved = kofola::OPTIONS;
        ~options_guard() { kofola::OPTIONS = saved; }
    } guard;

    kofola::OPTIONS.operation = operation;
    kofola::OPTIONS.output_type = output_type;
    kofola::OPTIONS.params["merge_iwa"] = "yes";
    kofola::OPTIONS.params["merge_det"] = (operation == "determinize") ? "no" : "yes";
    kofola::OPTIONS.params["sim-ms-prune"] = "yes";
    body();
}

bool has_type(const spot::twa_graph_ptr& aut, const std::string& output_type) {
    if (output_type == "buchi") { return aut->acc().is_buchi(); }
    if (output_type == "tgba") { return aut->acc().is_generalized_buchi(); }
    return true;
}

const std::string dir = "tests/test_data/output_type_regress/";
}

TEST_CASE("complementation honours --tba/--tgba", "[output_type][regression]") {
    // #42: the type used to be overridden by GeneralizedBuchi
    for (const std::string file : {"compl_gba.hoa", "compl_det.hoa", "compl_unused_set.hoa"}) {
        for (const std::string type : {"buchi", "tgba"}) {
            SECTION(file + " as " + type) {
                auto aut = test_utils::load_automaton_from_file(dir + file);
                REQUIRE(aut != nullptr);
                with_output_type("complement", type, [&]() {
                    auto res = kofola::complement_tela(aut);
                    CHECK(has_type(res, type));
                    CHECK(test_utils::test_complement_equivalence(aut, false));
                });
            }
        }
    }
}

TEST_CASE("determinization honours --tba/--tgba", "[output_type][regression][determinize]") {
    // #43: deterministic inputs used to be returned unchanged;
    // #44: the requested type used to be ignored silently
    for (const std::string file : {"det_gba_input.hoa", "det_reducible.hoa", "gfab_parity.hoa"}) {
        for (const std::string type : {"buchi", "tgba"}) {
            SECTION(file + " as " + type) {
                auto aut = test_utils::load_automaton_from_file(dir + file);
                REQUIRE(aut != nullptr);
                with_output_type("determinize", type, [&]() {
                    auto res = kofola::determinize_tela(aut);
                    CHECK(spot::is_deterministic(res));
                    CHECK(has_type(res, type));
                    CHECK(test_utils::test_determinize_equivalence(aut) ==
                          test_utils::determinize_check::passed);
                });
            }
        }
    }

    SECTION("FG a has no deterministic Buchi automaton") {
        auto aut = test_utils::load_automaton_from_file(dir + "fga.hoa");
        REQUIRE(aut != nullptr);
        with_output_type("determinize", "buchi", [&]() {
            CHECK_THROWS_AS(kofola::determinize_tela(aut), std::runtime_error);
        });
    }
}

TEST_CASE("determinization honours --tba/--tgba with raw=yes", "[output_type][regression][determinize]") {
    // with raw=yes (or more than 10 APs) the simulations are off, and the
    // conversion of this deterministic Emerson-Lei automaton to (generalized)
    // Buchi acceptance alone is nondeterministic; the language does have a DBA
    // (6 states with the default reduction), so it must not be rejected
    for (const std::string type : {"buchi", "tgba"}) {
        SECTION("det_tba_raw.hoa as " + type) {
            auto aut = test_utils::load_automaton_from_file(dir + "det_tba_raw.hoa");
            REQUIRE(aut != nullptr);
            with_output_type("determinize", type, [&]() {
                kofola::OPTIONS.params["raw"] = "yes";
                spot::twa_graph_ptr res;
                REQUIRE_NOTHROW(res = kofola::determinize_tela(aut));
                CHECK(spot::is_deterministic(res));
                CHECK(has_type(res, type));
                CHECK(spot::are_equivalent(aut, res));
            });
        }
    }
}

TEST_CASE("determinization falls back to Spot beyond the colour limit", "[output_type][regression][determinize]") {
    // #41: used to fail with "Too many acceptance sets used"
    auto aut = test_utils::load_automaton_from_file(dir + "det_colour_limit.hoa");
    REQUIRE(aut != nullptr);
    with_output_type("determinize", "tela", [&]() {
        CHECK(test_utils::test_determinize_equivalence(aut) ==
              test_utils::determinize_check::passed);
    });
}

namespace {
// true iff every state of 'aut' has a non-empty name
bool all_states_named(const spot::twa_graph_ptr& aut) {
    auto names = aut->get_named_prop<std::vector<std::string>>("state-names");
    if (!names || names->size() < aut->num_states()) { return false; }
    for (unsigned s = 0; s < aut->num_states(); ++s) {
        if ((*names)[s].empty()) { return false; }
    }
    return true;
}
}

TEST_CASE("show-macrostate-labels keeps the labels", "[output_type][regression]") {
    // #51: the labels were dropped by the postprocessing unless raw=yes
    for (const std::string type : {"tela", "buchi", "tgba"}) {
        for (const std::string file : {"labels_fga_or_fgb.hoa", "labels_degen.hoa"}) {
            SECTION("complement " + file + " as " + type) {
                auto aut = test_utils::load_automaton_from_file(dir + file);
                REQUIRE(aut != nullptr);
                with_output_type("complement", type, [&]() {
                    kofola::OPTIONS.params["show-macrostate-labels"] = "yes";
                    auto res = kofola::complement_tela(aut);
                    CHECK(all_states_named(res));
                    CHECK(has_type(res, type));
                    CHECK(test_utils::test_complement_equivalence(aut, false));
                });
            }
        }
        SECTION("determinize as " + type) {
            auto aut = test_utils::load_automaton_from_file(dir + "labels_nondet_dba.hoa");
            REQUIRE(aut != nullptr);
            with_output_type("determinize", type, [&]() {
                kofola::OPTIONS.params["show-macrostate-labels"] = "yes";
                auto res = kofola::determinize_tela(aut);
                CHECK(all_states_named(res));
                CHECK(has_type(res, type));
                CHECK(spot::is_deterministic(res));
                CHECK(test_utils::test_determinize_equivalence(aut) ==
                      test_utils::determinize_check::passed);
            });
        }
    }
}

namespace {
// true iff the state names of 'res' are correct labels w.r.t. 'ref', the
// labelled automaton before the conversion: the initial states have the same
// name and every edge of 'res' is covered by the edges of 'ref' between the
// states with the names of its endpoints (several states of 'res' may share
// a name, e.g. after a degeneralization)
bool labels_consistent(const spot::twa_graph_ptr& ref, const spot::twa_graph_ptr& res) {
    auto ref_names = ref->get_named_prop<std::vector<std::string>>("state-names");
    auto res_names = res->get_named_prop<std::vector<std::string>>("state-names");
    if (!ref_names || !res_names || res_names->size() < res->num_states()) { return false; }

    std::map<std::string, unsigned> by_name;
    for (unsigned s = 0; s < ref->num_states() && s < ref_names->size(); ++s) {
        if (!by_name.emplace((*ref_names)[s], s).second) { return false; }   // ambiguous
    }
    auto state_of = [&](unsigned s) {
        auto it = by_name.find((*res_names)[s]);
        return (it == by_name.end()) ? -1U : it->second;
    };

    if (state_of(res->get_init_state_number()) != ref->get_init_state_number()) { return false; }
    for (const auto& e : res->edges()) {
        unsigned src = state_of(e.src), dst = state_of(e.dst);
        if (src == -1U || dst == -1U) { return false; }
        bdd cover = bddfalse;
        for (const auto& f : ref->out(src)) {
            if (f.dst == dst) { cover |= f.cond; }
        }
        if (!bdd_implies(e.cond, cover)) { return false; }
    }
    return true;
}

// runs 'body' and returns what it printed to std::cerr
std::string capture_cerr(const std::function<void()>& body) {
    std::ostringstream captured;
    auto* old = std::cerr.rdbuf(captured.rdbuf());
    try {
        body();
    } catch (...) {
        std::cerr.rdbuf(old);
        throw;
    }
    std::cerr.rdbuf(old);
    return captured.str();
}

const std::string labels_dropped = "macrostate labels are dropped";
}

TEST_CASE("show-macrostate-labels gives correct labels after --tba/--tgba", "[output_type][regression]") {
    // the postprocessor removes useless states (and renumbers the others)
    // before the degeneralization; its "original-states" used to be read as
    // referring to the unfiltered automaton, which mislabelled 4 of the 19
    // states without any warning
    auto aut = test_utils::load_automaton_from_file(dir + "labels_scc_filter.hoa");
    REQUIRE(aut != nullptr);

    // mh_vw_split partitions the automaton differently for the Büchi output,
    // so it is switched off to give the reference the same macrostates
    spot::twa_graph_ptr ref;
    with_output_type("complement", "tela", [&]() {
        kofola::OPTIONS.params["show-macrostate-labels"] = "yes";
        kofola::OPTIONS.params["mh_vw_split"] = "no";
        ref = kofola::complement_tela(aut);
    });
    REQUIRE(all_states_named(ref));

    for (const std::string type : {"buchi", "tgba"}) {
        SECTION("labels_scc_filter.hoa as " + type) {
            with_output_type("complement", type, [&]() {
                kofola::OPTIONS.params["show-macrostate-labels"] = "yes";
                kofola::OPTIONS.params["mh_vw_split"] = "no";
                spot::twa_graph_ptr res;
                std::string err = capture_cerr([&]() { res = kofola::complement_tela(aut); });
                CHECK(has_type(res, type));
                CHECK(spot::are_equivalent(res, ref));
                // the labels are kept for this input, and they have to be right
                CHECK(err.find(labels_dropped) == std::string::npos);
                CHECK(all_states_named(res));
                CHECK(labels_consistent(ref, res));
            });
        }
    }
}

TEST_CASE("state names of the input do not cause a labels warning", "[output_type][regression][determinize]") {
    // the warning was printed whenever the automaton had state names, also for
    // names parsed from the input when no labels were requested
    auto aut = test_utils::load_automaton_from_file(dir + "named_det.hoa");
    REQUIRE(aut != nullptr);
    for (const std::string type : {"tela", "buchi", "tgba"}) {
        SECTION("determinize named_det.hoa as " + type) {
            with_output_type("determinize", type, [&]() {
                spot::twa_graph_ptr res;
                std::string err = capture_cerr([&]() { res = kofola::determinize_tela(aut); });
                CHECK(err.find(labels_dropped) == std::string::npos);
                CHECK(spot::is_deterministic(res));
                CHECK(has_type(res, type));
                CHECK(spot::are_equivalent(aut, res));
            });
        }
        SECTION("complement named_det.hoa as " + type) {
            with_output_type("complement", type, [&]() {
                spot::twa_graph_ptr res;
                std::string err = capture_cerr([&]() { res = kofola::complement_tela(aut); });
                CHECK(err.find(labels_dropped) == std::string::npos);
                CHECK(has_type(res, type));
            });
        }
    }
}

TEST_CASE("no labels warning about a discarded conversion", "[output_type][regression][determinize]") {
    // FG a has no DBA: the conversion that keeps the states is discarded and
    // the error is reported, without a warning about the discarded automaton
    for (const std::string file : {"labels_degen.hoa", "labels_fga_or_fgb.hoa", "fga.hoa",
                                    "compl_unused_set.hoa"}) {
        SECTION(file) {
            auto aut = test_utils::load_automaton_from_file(dir + file);
            REQUIRE(aut != nullptr);
            with_output_type("determinize", "buchi", [&]() {
                kofola::OPTIONS.params["show-macrostate-labels"] = "yes";
                std::string err = capture_cerr([&]() {
                    CHECK_THROWS_AS(kofola::determinize_tela(aut), std::runtime_error);
                });
                CHECK(err.find(labels_dropped) == std::string::npos);
            });
        }
    }
}
