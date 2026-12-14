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

#include <spot/twa/twagraph.hh>
#include "complement/complement_tela.hpp"
#include "../utils/test_utils.hpp"

namespace {
// two cycles of length n with a single accepting edge each; 2n+1 states and
// 6 atomic propositions (so that the preprocessing keeps all states)
spot::twa_graph_ptr two_long_cycles(unsigned n) {
    auto aut = spot::make_twa_graph(spot::make_bdd_dict());
    std::vector<bdd> ap;
    for (const char* p : {"a", "b", "c", "d", "e", "f"}) {
        ap.push_back(bdd_ithvar(aut->register_ap(p)));
    }
    aut->set_buchi();
    aut->new_states(2 * n + 1);
    aut->set_init_state(0);
    aut->new_edge(0, 1, ap[0]);
    aut->new_edge(0, n + 1, ap[0]);
    for (unsigned c = 0; c < 2; ++c) {
        unsigned base = 1 + c * n;
        for (unsigned i = 0; i < n; ++i) {
            unsigned nxt = base + (i + 1) % n;
            if (i == n - 1) {
                aut->new_edge(base + i, nxt, ap[c], {0});
                aut->new_edge(base + i, nxt, !ap[c]);
            } else {
                aut->new_edge(base + i, nxt, bddtrue);
            }
        }
    }
    return aut;
}
}

TEST_CASE("a large automaton does not turn off sim-ms-prune for later ones", "[params][regression]") {
    // #53: complementing an automaton with >= 8000 states set sim-ms-prune=no
    // in the global options for the rest of the run
    struct options_guard {
        kofola::options saved = kofola::OPTIONS;
        ~options_guard() { kofola::OPTIONS = saved; }
    } guard;
    kofola::OPTIONS.operation = "complement";
    kofola::OPTIONS.output_type = "tela";
    kofola::OPTIONS.params["merge_iwa"] = "yes";
    kofola::OPTIONS.params["merge_det"] = "yes";
    kofola::OPTIONS.params["sim-ms-prune"] = "yes";

    auto small = test_utils::load_automaton_from_file(
        "tests/test_data/output_type_regress/sim_prune_small.hoa");
    REQUIRE(small != nullptr);
    const unsigned before = kofola::complement_tela(small)->num_states();

    auto big = two_long_cycles(4000);
    REQUIRE(big->num_states() >= 8000);
    kofola::complement_tela(big);

    CHECK(kofola::has_value("sim-ms-prune", "yes", kofola::OPTIONS.params));
    CHECK(kofola::complement_tela(small)->num_states() == before);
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
