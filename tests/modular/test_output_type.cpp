// Regression tests for the output type (--tba/--tgba) and the colour limit of
// the determinization: #41, #42, #43, #44

#include <catch2/catch_test_macros.hpp>
#include <functional>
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
