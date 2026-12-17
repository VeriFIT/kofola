// The subset-like constructions iterate over classes of letters, not over all
// assignments of the atomic propositions (exponentially many in their number)

#include <catch2/catch_test_macros.hpp>
#include <string>
#include <vector>

#include "../utils/test_utils.hpp"
#include "util/helpers.hpp"
#include <spot/twa/twagraph.hh>

namespace {
// runs `body` with the parameters kofola's main() sets by default plus
// raw=yes, and restores the global options afterwards
template <class F>
void with_raw_params(const std::string& operation, F body) {
    struct options_guard {
        kofola::options saved = kofola::OPTIONS;
        ~options_guard() { kofola::OPTIONS = saved; }
    } guard;
    kofola::OPTIONS.operation = operation;
    kofola::OPTIONS.output_type = "tela";
    kofola::OPTIONS.params["merge_iwa"] = "yes";
    kofola::OPTIONS.params["merge_det"] = (operation == "determinize") ? "no" : "yes";
    kofola::OPTIONS.params["sim-ms-prune"] = "yes";
    kofola::OPTIONS.params["raw"] = "yes";
    body();
}

const std::string dir = "tests/test_data/many_aps/";
}

TEST_CASE("letter_classes partitions the labels into the coarsest classes", "[letter_classes]") {
    auto dict = spot::make_bdd_dict();
    auto aut = spot::make_twa_graph(dict);
    bdd a = bdd_ithvar(aut->register_ap("a"));
    bdd b = bdd_ithvar(aut->register_ap("b"));
    bdd c = bdd_ithvar(aut->register_ap("c"));
    for (unsigned i = 0; i < 6; ++i) { aut->register_ap("x" + std::to_string(i)); }

    const std::vector<bdd> labels = {a, a & b, !c, a};
    auto classes = kofola::letter_classes(labels);

    // a&b&c, a&b&!c, a&!b&c, a&!b&!c, !a&!c
    CHECK(classes.size() == 5);
    bdd all = bddfalse;
    for (size_t i = 0; i < classes.size(); ++i) {
        CHECK(classes[i] != bddfalse);
        for (size_t j = i + 1; j < classes.size(); ++j) {
            CHECK((classes[i] & classes[j]) == bddfalse);
        }
        for (const bdd& l : labels) {   // inside or disjoint
            CHECK(((classes[i] & l) == bddfalse || bdd_implies(classes[i], l)));
        }
        all |= classes[i];
    }
    CHECK(all == (a | !c));

    // ordered by their least assignment (a, b, c; false before true), the
    // order in which the full assignments used to be enumerated
    const std::vector<bdd> ordered = {!a & !c, a & !b & !c, a & !b & c, a & b & !c, a & b & c};
    CHECK(classes == ordered);

    CHECK(kofola::letter_classes(std::vector<bdd>{}).empty());
    CHECK(kofola::letter_classes(std::vector<bdd>{bddfalse}).empty());
    CHECK(kofola::letter_classes(std::vector<bdd>{bddtrue, a}).size() == 2);

    // states >= bound are skipped
    aut->new_states(2);
    aut->new_edge(0, 1, a);
    aut->new_edge(0, 0, b);
    aut->new_edge(1, 0, c);
    CHECK(kofola::letter_classes(aut, std::set<unsigned>{0, 1}).size() == 7);
    CHECK(kofola::letter_classes(aut, std::set<unsigned>{0, 1}, 1).size() == 3);
}

TEST_CASE("complementation with many APs uses classes of letters", "[letter_classes][regression]") {
    // 14 APs: enumerating all assignments made 1.6M edges (and took seconds)
    auto aut = test_utils::load_automaton_from_file(dir + "many_aps.hoa");
    REQUIRE(aut != nullptr);
    with_raw_params("complement", [&]() {
        auto res = kofola::complement_tela(aut);
        CHECK(res->num_states() == 120);
        CHECK(res->num_edges() < 100000);
        CHECK(test_utils::test_complement_equivalence(aut, false));
    });
}

TEST_CASE("determinization with many APs uses classes of letters", "[letter_classes][regression][determinize]") {
    // 14 APs: enumerating all assignments made 197k edges
    auto aut = test_utils::load_automaton_from_file(dir + "many_aps_det.hoa");
    REQUIRE(aut != nullptr);
    with_raw_params("determinize", [&]() {
        auto res = kofola::determinize_tela(aut);
        CHECK(res->num_states() == 14);
        CHECK(res->num_edges() < 1000);
        CHECK(test_utils::test_determinize_equivalence(aut) ==
              test_utils::determinize_check::passed);
    });
}
