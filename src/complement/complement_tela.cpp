// Copyright (C) 2022  The Kofola Authors
//
// Kofola is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// Kofola is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

// kofola
#include <algorithm>
#include <stdexcept>
#include <vector>
#include <utility>
#include <string>
#include <iostream>
#include <map>
#include <spot/twaalgos/cleanacc.hh>
#include <spot/twaalgos/sccfilter.hh>
#include "complement_tela.hpp"
#include "../algorithms/complement_alg_gcb.hpp"
#include "../algorithms/complement_alg_gba.hpp"
#include "../algorithms/complement_alg_safra.hpp"
#include "../util/util.hpp"
#include "decomposer.hpp"
#include "elevatorization.hpp"
#include "../determinization/determinize_tela.hpp"

// Spot
#include <spot/twaalgos/postproc.hh>
#include <spot/twaalgos/product.hh>
#include <spot/twaalgos/complete.hh>
#include <spot/twaalgos/isdet.hh>
#include <spot/twaalgos/complement.hh>

// standard library
#include <algorithm>
#include <cstdlib>
#include <queue>

namespace
{ // {{{

/// reads an unsigned numeric parameter (or returns the default)
/// the value of the parameter 'key', or 'def' if it is not given
std::string get_param_or(const std::string& key, const std::string& def)
{
	auto it = kofola::OPTIONS.params.find(key);
	return (kofola::OPTIONS.params.end() == it) ? def : it->second;
}

unsigned get_uint_param(const std::string& key, unsigned def)
{
	auto it = kofola::OPTIONS.params.find(key);
	if (kofola::OPTIONS.params.end() == it) { return def; }
	const std::string& val = it->second;
	if (val.empty() || val.find_first_not_of("0123456789") != std::string::npos) {
		throw std::runtime_error("invalid value of " + key + ": " + val +
			" (expected a number)");
	}
	return static_cast<unsigned>(std::stoul(val));
}

/// Complement portfolio: complement @p aut by determinizing it with kofola's
/// own determinization and dualizing the (complete) deterministic result.
/// The dual of a complete deterministic automaton accepts exactly the
/// complement, so this is always sound.  Returns nullptr if no result was
/// obtained (budget exceeded, too many colours, ...).
spot::twa_graph_ptr complement_via_det(const spot::twa_graph_ptr& aut,
                                       unsigned budget)
{ // {{{
	// the determinization (and the partitioning it uses) reads the global
	// options; make it run exactly as `kofola --det` would, and restore them
	// afterwards
	struct options_guard {
		kofola::options saved = kofola::OPTIONS;
		~options_guard() { kofola::OPTIONS = saved; }
	} guard;
	const bool low = kofola::has_value("compl_via_det_level", "low", kofola::OPTIONS.params);
	kofola::OPTIONS.operation = "determinize";
	kofola::OPTIONS.params["merge_det"] = "no";
	spot::twa_graph_ptr res = nullptr;
	try {
		spot::twa_graph_ptr det = kofola::determinize_tela(aut, budget);
		if (spot::is_deterministic(det)) {
			spot::twa_graph_ptr dual = spot::complete(det);
			dual->set_acceptance(dual->get_acceptance().complement());
			spot::postprocessor p;
			p.set_type(spot::postprocessor::Generic);
			p.set_pref(spot::postprocessor::Small);
			p.set_level(low ? spot::postprocessor::Low : spot::postprocessor::High);
			res = p.run(dual);
		}
	} catch (const std::exception&) {
		res = nullptr;
	}
	return res;
} // complement_via_det() }}}

/// is @p lhs a strictly better complement than @p rhs (states, then colours)?
bool smaller_aut(const spot::twa_graph_ptr& lhs, const spot::twa_graph_ptr& rhs)
{
	if (lhs->num_states() != rhs->num_states()) {
		return lhs->num_states() < rhs->num_states();
	}
	return lhs->num_sets() < rhs->num_sets();
}

/// default bound on the result size for the nac_sat and safra-sim portfolios
constexpr unsigned PORTFOLIO_MAX = 20000;

/// information exchanged with complement_tela_main()
struct tela_run
{
	/// in: with tela=yes, give up (return nullptr) instead of semi-determinizing
	/// a nondeterministic accepting component with a non-Büchi condition
	bool stop_on_semidet = false;
	/// out: a generalized co-Büchi partition was used
	bool used_gcb = false;
	/// out: a generalized Büchi partition was used
	bool used_gba = false;
	/// out: a non-Büchi nondeterministic accepting component was semi-determinized
	bool semidet_nac = false;
	/// out: saturate_buchi_nacs() changed the automaton
	bool saturated = false;
	/// out: Safra's simulation-based pruning removed a label
	bool safra_pruned = false;
};

/// the complementation procedure itself (without the portfolio)
spot::twa_graph_ptr complement_tela_main(const spot::twa_graph_ptr& aut,
                                         tela_run* run = nullptr);

/// Acceptance saturation inside nondeterministic accepting components with a
/// Büchi condition (in the sense of cmpl_info::is_buchi_like()): an edge of
/// such a component C that lies on no cycle of non-accepting edges of C is
/// made accepting.  The language is preserved: a run that takes such an edge
/// infinitely often in C cannot stay on non-accepting edges from some point
/// on, so it also takes original accepting edges infinitely often.  It
/// generalizes kofola::saturate() (state-based, postponed=yes only).
///
/// It is done only for components whose rejecting core (the states on a cycle
/// of non-accepting edges) has at most 'max_core' states: with larger cores,
/// the complement got larger on average.  Returns 'aut' if nothing changed.
spot::twa_graph_ptr saturate_buchi_nacs(const spot::twa_graph_ptr& aut, unsigned max_core)
{ // {{{
	spot::scc_info si(aut, spot::scc_info_options::ALL);
	si.determine_unknown_acceptance();
	const std::string scc_types = helpers::get_scc_types(si);
	const unsigned n = aut->num_states();

	// graph of the non-accepting edges inside SCCs, with a fresh state n that
	// reaches every state, so that one scc_info covers the whole graph
	spot::twa_graph_ptr nonacc = spot::make_twa_graph(aut->get_dict());
	nonacc->new_states(n + 1);
	nonacc->set_init_state(n);
	for (unsigned st = 0; st < n; ++st) { nonacc->new_edge(n, st, bddtrue); }
	for (const auto& e : aut->edges()) {
		if (!e.acc && si.scc_of(e.src) == si.scc_of(e.dst)) {
			nonacc->new_edge(e.src, e.dst, bddtrue);
		}
	}
	spot::scc_info nsi(nonacc, spot::scc_info_options::TRACK_STATES);

	// states on a cycle of non-accepting edges
	std::vector<bool> in_core(n, false);
	for (unsigned st = 0; st < n; ++st) {
		const unsigned c = nsi.scc_of(st);
		if (nsi.states_of(c).size() > 1) {
			in_core[st] = true;
		} else {
			for (const auto& e : nonacc->out(st)) {
				if (e.dst == st) { in_core[st] = true; }
			}
		}
	}

	spot::twa_graph_ptr res = nullptr;
	for (unsigned scc = 0; scc < si.scc_count(); ++scc) {
		if (!helpers::is_accepting_nondetscc(scc_types, scc)) { continue; }
		const spot::acc_cond::mark_t used = si.acc_sets_of(scc);
		if (!kofola::cmpl_info::is_buchi_like(aut->acc().restrict_to(used), used)) { continue; }
		unsigned core = 0;
		for (unsigned st : si.states_of(scc)) { core += in_core[st]; }
		if (core > max_core) { continue; }

		const spot::acc_cond::mark_t colour({used.min_set() - 1});
		for (unsigned st : si.states_of(scc)) {
			for (const auto& e : aut->out(st)) {
				if (e.acc || si.scc_of(e.dst) != scc) { continue; }
				if (nsi.scc_of(e.src) == nsi.scc_of(e.dst) && in_core[e.src]) { continue; }
				if (!res) { res = spot::make_twa_graph(aut, spot::twa::prop_set::all()); }
				res->edge_storage(aut->edge_number(e)).acc = colour;
			}
		}
	}
	if (!res) { return aut; }
	res->prop_state_acc(spot::trival::maybe());
	res->prop_weak(spot::trival::maybe());
	res->prop_very_weak(spot::trival::maybe());
	res->prop_terminal(spot::trival::maybe());
	return res;
} // saturate_buchi_nacs() }}}

/// does complement_sync() create a generalized co-Büchi partition for 'aut'?
bool has_gcb_partition(const spot::twa_graph_ptr& aut)
{ // {{{
	if (kofola::has_value("gcb", "no", kofola::OPTIONS.params)) { return false; }
	spot::scc_info si(aut, spot::scc_info_options::ALL);
	si.determine_unknown_acceptance();
	const std::string scc_types = helpers::get_scc_types(si);
	for (unsigned i = 0; i < si.scc_count(); ++i) {
		if (helpers::is_accepting_nondetscc(scc_types, i) &&
			!kofola::complement_gcb::get_fin_colours(si, i).empty()) {
			return true;
		}
	}
	return false;
} // has_gcb_partition() }}}

/// whether the complementation of 'aut' (after the elevatorization) uses a
/// generalized Büchi partition
bool has_gba_partition(const spot::twa_graph_ptr& aut)
{ // {{{
	// the same condition as for the partition type in create_partitions()
	if (kofola::OPTIONS.operation != "complement" ||
		kofola::has_value("gba", "no", kofola::OPTIONS.params)) { return false; }
	spot::scc_info si(aut, spot::scc_info_options::ALL);
	si.determine_unknown_acceptance();
	const std::string scc_types = helpers::get_scc_types(si);
	for (unsigned i = 0; i < si.scc_count(); ++i) {
		if (helpers::is_accepting_nondetscc(scc_types, i) &&
			kofola::complement_gcb::get_fin_colours(si, i).empty() &&
			!kofola::complement_gba::get_inf_colours(si, i).empty()) {
			return true;
		}
	}
	return false;
} // has_gba_partition() }}}

} // anonymous namespace }}}

spot::twa_graph_ptr kofola::complement_deterministic(const spot::twa_graph_ptr& aut)
{
	// Make the automaton complete
	auto complete_aut = spot::complete(aut);
	complete_aut->set_acceptance(complete_aut->get_acceptance().complement());

	// Apply postprocessing using the shared function
	return apply_postprocessing(complete_aut, aut);
}

namespace {
const std::vector<std::string>* state_names(const spot::const_twa_graph_ptr& aut)
{
	return aut->get_named_prop<std::vector<std::string>>("state-names");
}

/// for every state 's' of 'aut', the label of the edges to each successor
/// (parallel edges merged, colours ignored)
std::map<unsigned, bdd> succ_labels(const spot::const_twa_graph_ptr& aut, unsigned s)
{
	std::map<unsigned, bdd> res;
	for (const auto& t : aut->out(s)) {
		auto it = res.emplace(t.dst, bddfalse).first;
		it->second |= t.cond;
	}
	return res;
}

/// true iff 'orig' maps every state of 'to' to a state of 'from' such that
/// the initial states correspond and every edge of 'to' (colours ignored) is
/// covered by the edges of 'from' between the images of its endpoints, i.e.,
/// the name of the image is a correct label of the state of 'to'
bool is_projection(const spot::const_twa_graph_ptr& from,
                   const spot::const_twa_graph_ptr& to,
                   const std::vector<unsigned>& orig)
{
	if (orig.size() < to->num_states()) { return false; }
	for (unsigned s = 0; s < to->num_states(); ++s) {
		if (orig[s] >= from->num_states()) { return false; }
	}
	if (orig[to->get_init_state_number()] != from->get_init_state_number()) { return false; }

	for (unsigned s = 0; s < to->num_states(); ++s) {
		auto labels = succ_labels(from, orig[s]);
		for (const auto& t : to->out(s)) {
			auto it = labels.find(orig[t.dst]);
			if (it == labels.end() || !bdd_implies(t.cond, it->second)) { return false; }
		}
	}
	return true;
}
}

bool kofola::labels_requested()
{
	return kofola::skip_reduction(kofola::OPTIONS.params);
}

/// copies the state names (show-macrostate-labels) of 'from' to 'to', a
/// transformed version of 'from': either via the original-states property of
/// 'to' (if it is a valid mapping to the states of 'from', see
/// is_projection()), or directly when 'to' has the same states and edges
/// (ignoring colours) as 'from', possibly renumbered
bool kofola::keep_state_names(const spot::const_twa_graph_ptr& from,
                              const spot::twa_graph_ptr& to)
{
	auto names = state_names(from);
	if (!names || from == to) { return true; }

	// the name of a state of 'from' ('names' may be shorter than the number of
	// states, the missing names are empty)
	auto name = [&](unsigned s) { return s < names->size() ? (*names)[s] : std::string(); };
	auto set_names = [&](const std::vector<unsigned>& orig) {
		auto* new_names = new std::vector<std::string>(to->num_states());
		for (unsigned s = 0; s < to->num_states(); ++s) { (*new_names)[s] = name(orig[s]); }
		to->set_named_prop("state-names", new_names);
		return true;
	};

	auto orig = to->get_named_prop<std::vector<unsigned>>("original-states");
	if (orig && is_projection(from, to, *orig)) { return set_names(*orig); }

	const unsigned n = from->num_states();
	if (n != to->num_states()) { return false; }

	// 1) the states were kept as they are (e.g. only the acceptance changed)
	bool same = from->get_init_state_number() == to->get_init_state_number();
	for (unsigned s = 0; same && s < n; ++s) {
		same = (succ_labels(from, s) == succ_labels(to, s));
	}
	if (same) {
		to->set_named_prop("state-names", new std::vector<std::string>(*names));
		return true;
	}

	// 2) the states were renumbered: match them by walking both automata from
	// the initial state along edges with the same label; this needs the labels
	// of different successors of a state to differ (e.g. deterministic
	// automata) and succeeds only for a bijection that preserves all edges
	const unsigned none = -1U;
	std::vector<unsigned> map_to(n, none), map_from(n, none);
	std::vector<unsigned> todo;
	same = true;
	auto match = [&](unsigned s, unsigned t) {
		if (map_to[s] == none && map_from[t] == none) {
			map_to[s] = t; map_from[t] = s; todo.push_back(s);
		} else if (map_to[s] != t) {
			same = false;
		}
	};
	match(from->get_init_state_number(), to->get_init_state_number());
	while (same && !todo.empty()) {
		unsigned s = todo.back();
		todo.pop_back();
		auto l_from = succ_labels(from, s);
		auto l_to = succ_labels(to, map_to[s]);
		if (l_from.size() != l_to.size()) { same = false; break; }
		for (const auto& [d, cond] : l_from) {
			unsigned found = none;
			for (const auto& [d2, cond2] : l_to) {
				if (cond2 == cond) {
					if (found != none) { same = false; }   // ambiguous
					found = d2;
				}
			}
			if (found == none) { same = false; }
			if (!same) { break; }
			match(d, found);
		}
	}
	// every state of 'to' has to be matched (unreachable ones are not)
	for (unsigned t = 0; same && t < n; ++t) { same = (map_from[t] != none); }
	if (!same) { return false; }
	return set_names(map_from);
}

spot::twa_graph_ptr kofola::run_keeping_names(spot::postprocessor& p,
                                              const spot::twa_graph_ptr& aut)
{
	auto names = state_names(aut);
	if (!labels_requested() || !names) { return p.run(aut); }

	auto identity = [](unsigned n) {
		auto* res = new std::vector<unsigned>(n);
		for (unsigned s = 0; s < n; ++s) { (*res)[s] = s; }
		return res;
	};

	// The result's "original-states" maps its states to those of the automaton
	// that the degeneralization starts from.  Spot's scc_filter() and
	// degeneralize() compose an existing property with their own mapping, but
	// other steps of the postprocessor drop it, so the mapping may refer to an
	// intermediate automaton.  The postprocessor removes the useless states
	// first, which renumbers the states; this is done here, so the steps that
	// follow typically keep the states of 'in' and the mapping refers to 'in'
	// (keep_state_names() checks that it does).
	auto cpy = spot::make_twa_graph(aut, spot::twa::prop_set::all());
	cpy->set_named_prop("original-states", identity(aut->num_states()));
	spot::twa_graph_ptr in = spot::scc_filter(cpy, true);
	auto filtered = in->get_named_prop<std::vector<unsigned>>("original-states");
	if (filtered && is_projection(aut, in, *filtered)) {
		auto* in_names = new std::vector<std::string>(in->num_states());
		for (unsigned s = 0; s < in->num_states(); ++s) {
			unsigned o = (*filtered)[s];
			(*in_names)[s] = (o < names->size()) ? (*names)[o] : std::string();
		}
		in->set_named_prop("state-names", in_names);
		in->set_named_prop("original-states", identity(in->num_states()));
	} else {   // not expected: Spot's scc_filter() did not keep the mapping
		in = aut;
	}

	spot::twa_graph_ptr res = p.run(in);
	// names that Spot may have carried over unchecked are dropped as well
	if (!keep_state_names(in, res)) {
		res->set_named_prop("state-names", nullptr);
	}
	if (res != aut) { res->set_named_prop("original-states", nullptr); }
	return res;
}

void kofola::warn_if_labels_dropped(const spot::const_twa_graph_ptr& aut,
                                    const spot::const_twa_graph_ptr& res)
{
	if (labels_requested() && state_names(aut) && !state_names(res)) {
		std::cerr << "kofola: warning: the conversion to the requested output type "
			"created new states, the macrostate labels are dropped\n";
	}
}

/// converts 'aut' to the output type requested by --tba/--tgba (if any)
/// without trying to reduce it
spot::twa_graph_ptr kofola::convert_to_output_type(const spot::twa_graph_ptr& aut, bool warn)
{
	const bool want_buchi = ("buchi" == kofola::OPTIONS.output_type);
	const bool want_tgba = ("tgba" == kofola::OPTIONS.output_type);
	if ((!want_buchi && !want_tgba) ||
		(want_buchi && aut->acc().is_buchi()) ||
		(want_tgba && aut->acc().is_generalized_buchi())) {
		return aut;
	}

	// often only unused or redundant colours are in the way: removing them
	// keeps the states (and their names)
	auto cleaned = spot::make_twa_graph(aut, spot::twa::prop_set::all());
	spot::cleanup_acceptance_here(cleaned);
	if ((want_buchi && cleaned->acc().is_buchi()) ||
		(want_tgba && cleaned->acc().is_generalized_buchi())) {
		if (labels_requested()) { keep_state_names(aut, cleaned); }
		if (warn) { warn_if_labels_dropped(aut, cleaned); }
		return cleaned;
	}

	spot::option_map opts;   // only convert the acceptance, do not reduce
	opts.set("simul", 0);
	opts.set("ba-simul", 0);
	spot::postprocessor p(&opts);
	p.set_type(want_buchi ? spot::postprocessor::Buchi : spot::postprocessor::GeneralizedBuchi);
	p.set_level(spot::postprocessor::Low);
	spot::twa_graph_ptr result = run_keeping_names(p, aut);

	if (warn) { warn_if_labels_dropped(aut, result); }
	return result;
}

namespace {
/// runs Spot's postprocessor of the given type and level on a copy of 'aut'
/// (the postprocessor may modify its argument)
spot::twa_graph_ptr run_post_copy(const spot::twa_graph_ptr& aut,
                                  spot::postprocessor::output_type type,
                                  spot::postprocessor::optimization_level level)
{
	spot::postprocessor p;
	p.set_type(type);
	p.set_pref(spot::postprocessor::Small);
	p.set_level(level);
	return p.run(spot::make_twa_graph(aut, spot::twa::prop_set::all()));
}

/// the smaller of two automata by (states, acceptance sets); 'a' on ties
const spot::twa_graph_ptr& smaller(const spot::twa_graph_ptr& a, const spot::twa_graph_ptr& b)
{
	return (std::make_pair(b->num_states(), b->num_sets()) <
	        std::make_pair(a->num_states(), a->num_sets())) ? b : a;
}
}

spot::twa_graph_ptr kofola::apply_postprocessing(const spot::twa_graph_ptr& aut, const spot::twa_graph_ptr& original_aut)
{
	// no reduction with raw=yes / show-macrostate-labels=yes, and for
	// automata with many APs (the reduction times out); --tba/--tgba are
	// still honoured
	if (kofola::skip_reduction(kofola::OPTIONS.params) ||
		!is_post_reduction_suitable(original_aut)) {
		return convert_to_output_type(aut);
	}

	const std::string& out_type = kofola::OPTIONS.output_type;
	using pp = spot::postprocessor;

	// --tba/--tgba: Low, and on small automata also High (which is not always
	// smaller), keeping the smaller one
	if ("buchi" == out_type || "tgba" == out_type) {
		auto type = ("buchi" == out_type) ? pp::Buchi : pp::GeneralizedBuchi;
		auto best = run_post_copy(aut, type, pp::Low);
		if (aut->num_states() < 500) {
			best = smaller(best, run_post_copy(aut, type, pp::High));
		}
		return convert_to_output_type(best);
	}

	// legacy behaviour (post=gba): GBA below 2000 states, Generic above
	if (kofola::has_value("post", "gba", kofola::OPTIONS.params)) {
		return run_post_copy(aut, (aut->num_states() < 2000) ? pp::GeneralizedBuchi : pp::Generic,
		                     pp::Low);
	}

	// large automata: a cheap pass first; if it brings the automaton below
	// the threshold, the portfolio below is run on its result (otherwise an
	// input just above the threshold may end up much larger than one just
	// below it)
	spot::twa_graph_ptr input = aut;
	spot::twa_graph_ptr best = nullptr;
	if (aut->num_states() >= 2000) {
		best = run_post_copy(aut, pp::Generic, pp::Low);
		if (best->num_states() >= 2000) { return best; }
		input = best;
	}

	// the default (Emerson-Lei) output: a portfolio of Spot's postprocessings,
	// keeping the smallest result by (states, acceptance sets), GBA on ties
	std::vector<pp::optimization_level> levels = {pp::Low};
	if (kofola::has_value("post_level", "high", kofola::OPTIONS.params) && input->num_states() < 500) {
		levels.push_back(pp::High);
	}
	for (auto level : levels) {
		auto gba = run_post_copy(input, pp::GeneralizedBuchi, level);
		best = best ? smaller(best, gba) : gba;
		best = smaller(best, run_post_copy(input, pp::Generic, level));
		if (input->acc().uses_fin_acceptance() && input->num_states() <= 4096 &&
			!kofola::has_value("post_parity", "no", kofola::OPTIONS.params)) {
			try {
				best = smaller(best, run_post_copy(input, pp::Parity, level));
			} catch (const std::runtime_error&) { /* skip the candidate */ }
		}
	}
	return best;
}

spot::twa_graph_ptr kofola::complement_tela(const spot::twa_graph_ptr& aut)
{
	// Portfolio: also try kofola's determinization + dualization and keep the
	// smaller result.  Only if asked for, for generic output (the dual may need
	// a complex acceptance condition), and on small inputs (the determinization
	// may blow up; it is additionally bounded by a state budget).
	bool via_det = kofola::has_value("compl_via_det", "yes", kofola::OPTIONS.params) &&
		(kofola::OPTIONS.output_type.empty() || "tela" == kofola::OPTIONS.output_type) &&
		!kofola::skip_reduction(kofola::OPTIONS.params) &&
		!spot::is_deterministic(aut) &&
		aut->num_states() <= get_uint_param("compl_via_det_max_states", 30) &&
		aut->ap().size() <= get_uint_param("compl_via_det_max_aps", 6);

	// Portfolio for generalized co-Büchi partitions: they are much smaller
	// than the elevatorization on large components, but often larger on small
	// ones.  If the result is small (at most gcb_portfolio_max states), the
	// complement with the gcB components elevatorized is cheap and also
	// tried; the smaller one is kept.
	const unsigned gcb_max = get_uint_param("gcb_portfolio_max", 200);
	const bool gcb_portfolio = (gcb_max > 0) &&
		kofola::has_value("tela", "yes", kofola::OPTIONS.params) &&
		!kofola::has_value("gcb", "no", kofola::OPTIONS.params) &&
		!kofola::skip_reduction(kofola::OPTIONS.params);

	// Portfolio for generalized Büchi partitions: they are much smaller than
	// the complement of the degeneralized automaton (the TBA route) when the
	// result is large, but often larger when it is small.  If the result has
	// at most gba_portfolio_max states, the TBA route is also tried and the
	// smaller one is kept.
	const unsigned gba_max = get_uint_param("gba_portfolio_max", PORTFOLIO_MAX);
	const bool gba_portfolio = (gba_max > 0) &&
		!kofola::has_value("gba", "no", kofola::OPTIONS.params) &&
		!kofola::skip_reduction(kofola::OPTIONS.params);

	// Semi-determinizing a nondeterministic accepting component with a
	// non-Büchi condition (elevatorization) often blows up; complementing the
	// automaton degeneralized to a TBA (as with tela=no) is usually much
	// smaller.  nac_tba=yes: use the TBA route for such inputs, both: compute
	// both complements and keep the smaller one, no: always elevatorize.
	const std::string nac_tba = get_param_or("nac_tba", "yes");
	if (nac_tba != "yes" && nac_tba != "both" && nac_tba != "no") {
		throw std::runtime_error("nac_tba must be one of yes, both, no");
	}
	const bool tba_route = kofola::has_value("tela", "yes", kofola::OPTIONS.params) &&
		nac_tba != "no";

	// Portfolios for the saturation of Büchi NACs and for Safra's
	// simulation-based pruning: both make the raw complement smaller on
	// average, but the reduced complement is sometimes (much) larger; if the
	// result has at most *_portfolio_max states, the complement without
	// the respective step is also computed
	const unsigned sat_max = get_uint_param("nac_sat_portfolio_max", PORTFOLIO_MAX);
	const bool sat_portfolio = (sat_max > 0) &&
		!kofola::has_value("nac_sat", "no", kofola::OPTIONS.params) &&
		!kofola::skip_reduction(kofola::OPTIONS.params);
	const unsigned sim_max = get_uint_param("safra_sim_portfolio_max", PORTFOLIO_MAX);
	const bool sim_portfolio = (sim_max > 0) &&
		!kofola::has_value("safra-sim", "no", kofola::OPTIONS.params) &&
		!kofola::skip_reduction(kofola::OPTIONS.params);

	spot::twa_graph_ptr copy = nullptr;
	if (via_det || gcb_portfolio || gba_portfolio || tba_route || sat_portfolio || sim_portfolio) { // the complementation below may modify its input
		copy = spot::make_twa_graph(aut, spot::twa::prop_set::all());
	}

	// complement (a copy of) the input with some parameters changed; with
	// run == nullptr, non-Büchi NACs are always elevatorized
	auto attempt = [&](const std::map<std::string, std::string>& changes, tela_run* r) {
		struct options_guard {
			kofola::options saved = kofola::OPTIONS;
			~options_guard() { kofola::OPTIONS = saved; }
		} guard;
		for (const auto& [key, val] : changes) { kofola::OPTIONS.params[key] = val; }
		return complement_tela_main(spot::make_twa_graph(copy, spot::twa::prop_set::all()), r);
	};
	const std::map<std::string, std::string> as_tba = {{"tela", "no"}};

	tela_run run;
	run.stop_on_semidet = tba_route && nac_tba == "yes";
	spot::twa_graph_ptr res = complement_tela_main(aut, &run);
	std::map<std::string, std::string> route;   // the parameters that give 'res'
	if (!res) { // nac_tba=yes and a non-Büchi NAC
		run = tela_run{};
		res = attempt(as_tba, &run);
		route = as_tba;
	} else if (tba_route && run.semidet_nac) { // nac_tba=both
		tela_run run_tba;
		spot::twa_graph_ptr alt = attempt(as_tba, &run_tba);
		if (smaller_aut(alt, res)) {
			res = alt;
			run = run_tba;
			route = as_tba;
		}
	}

	// before the re-runs below, which then apply to the route that is kept
	if (gba_portfolio && run.used_gba && res->num_states() <= gba_max) {
		// the degeneralized route may blow up: its construction gets a budget
		// relative to what we already have (gba_portfolio_factor, at least 2000)
		const unsigned factor = get_uint_param("gba_portfolio_factor", 10);
		const unsigned budget = std::max(2000u, factor * res->num_states());
		const std::map<std::string, std::string> degen = {{"tela", "no"}, {"gba", "no"}};
		std::map<std::string, std::string> degen_budget = degen;
		degen_budget["compl_max_states"] = std::to_string(budget);
		tela_run run_tba;
		spot::twa_graph_ptr alt = nullptr;
		try {
			alt = attempt(degen_budget, &run_tba);
		} catch (const kofola::compl_budget_exceeded&) { }
		if (alt && smaller_aut(alt, res)) {
			res = alt;
			run = run_tba;
			route = degen;
		}
	}

	if (sat_portfolio && run.saturated && res->num_states() <= sat_max) {
		auto changes = route;
		changes["nac_sat"] = "no";
		spot::twa_graph_ptr alt = attempt(changes, nullptr);
		if (smaller_aut(alt, res)) {
			res = alt;
			route = changes;
		}
	}

	if (sim_portfolio && run.safra_pruned && res->num_states() <= sim_max) {
		auto changes = route;
		changes["safra-sim"] = "no";
		spot::twa_graph_ptr alt = attempt(changes, nullptr);
		if (smaller_aut(alt, res)) {
			res = alt;
			route = changes;
		}
	}

	if (gcb_portfolio && run.used_gcb && res->num_states() <= gcb_max) {
		spot::twa_graph_ptr alt = attempt({{"gcb", "no"}}, nullptr);
		if (smaller_aut(alt, res)) { res = alt; }
	}

	if (via_det) {
		// budget on the raw determinization, relative to what we already have
		unsigned factor = get_uint_param("compl_via_det_factor", 10);
		unsigned cap = get_uint_param("compl_via_det_cap", 2000);
		unsigned budget = std::min(cap, std::max(200u, factor * res->num_states()));
		spot::twa_graph_ptr alt = complement_via_det(copy, budget);
		if (alt && smaller_aut(alt, res)) {
			res = alt;
		}
	}

	return res;
}

namespace
{
spot::twa_graph_ptr complement_tela_main(const spot::twa_graph_ptr& aut, tela_run* run)
{
	using namespace kofola;
	spot::twa_graph_ptr aut_reduced;
	std::vector<bdd> implications;
	aut_reduced = aut;

	// Special case: if the automaton is deterministic, complement by
	// making it complete and complementing the acceptance condition
	if (spot::is_deterministic(aut_reduced)) {
		return complement_deterministic(aut_reduced);
	}

	spot::scc_info scc(aut_reduced, spot::scc_info_options::ALL);

	if (kofola::has_value("postponed", "yes", kofola::OPTIONS.params)) { // postponed procedure
		// The decomposer copies the marks of the input and interprets them as
		// Büchi (set_buchi()), so the input has to be a TBA (see #33).
		if (!aut_reduced->acc().is_buchi()) {
			spot::postprocessor p_tba;
			p_tba.set_type(spot::postprocessor::Buchi);
			p_tba.set_level(spot::postprocessor::Low);
			aut_reduced = p_tba.run(aut_reduced);
			spot::scc_info scc_tba(aut_reduced, spot::scc_info_options::ALL);
			scc = scc_tba;
		}

		// saturation
		if (kofola::has_value("saturate", "yes", kofola::OPTIONS.params)) {
			aut_reduced = kofola::saturate(aut_reduced, scc);
			spot::scc_info scc_sat(aut_reduced, spot::scc_info_options::ALL);
			scc = scc_sat;
		}

		// decompose source automaton - TODO: this should be done properly
		helpers::decomposer decomp(aut_reduced);
		auto decomposed = decomp.run(
			true,
			kofola::has_value("merge_iwa", "yes", kofola::OPTIONS.params),
			kofola::has_value("merge_det", "yes", kofola::OPTIONS.params));

		if (decomposed.size() > 0) {
			std::vector<spot::twa_graph_ptr> part_res;

			spot::postprocessor p_pre;
			p_pre.set_type(spot::postprocessor::Buchi);
			p_pre.set_level(spot::postprocessor::High);

			// Spot's simulation-based transition pruning can take extremely long
			// on the intermediate complements and products (see #45), so it is
			// disabled for the reductions between the steps
			spot::option_map post_opts;
			post_opts.set("simul-trans-pruning", 0);
			spot::postprocessor p_post(&post_opts);
			// The automaton that is returned gets transition pruning back, but
			// with a lower limit on the number of simulation classes than
			// Spot's default (512): the final product of the #45 input
			// (197 states) has ~103 classes, and pruning it does not finish in
			// minutes, while with the limit at <= 100 it takes a fraction of a
			// second.  The limit is a heuristic: pruning only makes the result
			// smaller, so skipping it never affects correctness.
			spot::option_map final_opts;
			final_opts.set("simul-trans-pruning", 64);
			spot::postprocessor p_final(&final_opts);
			for (spot::postprocessor* p : {&p_post, &p_final}) {
				p->set_type(spot::postprocessor::Generic);
				if (kofola::has_value("low_red_interm", "yes", kofola::OPTIONS.params)) {
					p->set_level(spot::postprocessor::Low);
				} else {
					p->set_level(spot::postprocessor::High);
				}
			}

			// comparison for priority queue - smallest automata should be at top
			auto aut_cmp = [](const auto& lhs, const auto& rhs){ return lhs->num_states() > rhs->num_states();};
			std::priority_queue<spot::twa_graph_ptr,
				std::vector<spot::twa_graph_ptr>, decltype(aut_cmp)> aut_queue(aut_cmp);
			for (auto aut : decomposed)
			{
				// if (decomp_options.scc_compl_high)
				//   p.set_level(spot::postprocessor::High);
				// else
				//   p.set_level(spot::postprocessor::Low);
				// complement each automaton
				auto aut_preprocessed = p_pre.run(aut);
				spot::scc_info part_scc(aut_preprocessed, spot::scc_info_options::ALL);

				auto res = kofola::complement_sync(aut_preprocessed);
				// postprocessing for each automaton (the only one is the result)
				// part_res.push_back(p_post.run(dec_aut));
				aut_queue.push(decomposed.size() == 1 ? p_final.run(res) : p_post.run(res));
			}

			assert(!aut_queue.empty());
			while (aut_queue.size() > 1) { // until single aut remains
				auto first_aut = aut_queue.top();
				aut_queue.pop();
				DEBUG_PRINT_LN("first_aut size = " + std::to_string(first_aut->num_states()));
				auto second_aut = aut_queue.top();
				aut_queue.pop();
				DEBUG_PRINT_LN("second_aut size = " + std::to_string(second_aut->num_states()));
				auto result = spot::product(first_aut, second_aut);
				// the last product is the result
				result = aut_queue.empty() ? p_final.run(result) : p_post.run(result);
				aut_queue.push(result);
			}

			return convert_to_output_type(aut_queue.top());
		} else {
			assert(false);
		}
	}
	// if tela=yes, we use Generic preprocessor, 
	// otherwise we use Buchi preprocessor (the input is a TBA)
	spot::postprocessor p;
	if (kofola::has_value("tela", "yes", kofola::OPTIONS.params)) {
		p.set_type(spot::postprocessor::Generic);
	} else {
		p.set_type(spot::postprocessor::Buchi);
	}
	if (is_reduction_suitable(aut_reduced)) {
		p.set_level(spot::postprocessor::High);
	} else {
		p.set_level(spot::postprocessor::Low);
	}
	spot::twa_graph_ptr aut_to_compl;
	aut_to_compl = nullptr;

	// tela=no on a generalized Büchi input: keep the generalized Büchi
	// condition (instead of degeneralizing the automaton) if a nondeterministic
	// accepting SCC then gets a generalized Büchi partition (param gba=no, or
	// gba_tela_no=no, turns it off)
	if (!kofola::has_value("tela", "yes", kofola::OPTIONS.params) &&
		!kofola::has_value("gba", "no", kofola::OPTIONS.params) &&
		!kofola::has_value("gba_tela_no", "no", kofola::OPTIONS.params) &&
		aut_reduced->acc().is_generalized_buchi() && aut_reduced->num_sets() >= 2) {
		spot::postprocessor p_gba;
		p_gba.set_type(spot::postprocessor::GeneralizedBuchi);
		p_gba.set_level(is_reduction_suitable(aut_reduced) ? spot::postprocessor::High
		                                                    : spot::postprocessor::Low);
		spot::twa_graph_ptr cand = p_gba.run(spot::make_twa_graph(aut_reduced, spot::twa::prop_set::all()));
		if (cand->acc().is_generalized_buchi() && has_gba_partition(cand)) {
			aut_to_compl = cand;
			if (run) { run->used_gba = true; }
		}
	}
	if (!aut_to_compl) { aut_to_compl = p.run(aut_reduced); }

	// When tela=yes, apply elevatorization as a preprocessing step.
	// This matches the behaviour of main.cpp (which elevatorizes before calling
	// complement_tela) and is required for the inductive/sd_ind_or_opt algorithm
	// to produce correct results on arbitrary TELA automata.
	// spot::twa_graph_ptr aut_tmp = nullptr;
	if (kofola::has_value("tela", "yes", kofola::OPTIONS.params)) {
		kofola::Elevatorization elev(aut_to_compl);
		if (run && elev.needs_elevatorization(true)) {
			if (run->stop_on_semidet) { return nullptr; }
			run->semidet_nac = true;
		}
		aut_to_compl = p.run(elev.elevatorize(true));
		if (run) {
			run->used_gcb = has_gcb_partition(aut_to_compl);
			run->used_gba = has_gba_partition(aut_to_compl);
		}
	}

	if (!kofola::has_value("nac_sat", "no", kofola::OPTIONS.params)) {
		spot::twa_graph_ptr sat = saturate_buchi_nacs(aut_to_compl, get_uint_param("nac_sat_max", 8));
		if (run && sat != aut_to_compl) { run->saturated = true; }
		aut_to_compl = sat;
	}

	kofola::complement_safra::pruned_any = false;
	auto res = kofola::complement_sync(aut_to_compl);
	DEBUG_PRINT_LN("finished call to run_new()");
	if (run) { run->safra_pruned = kofola::complement_safra::pruned_any; }

	return apply_postprocessing(res, aut_reduced);
}
} // anonymous namespace

bool kofola::is_reduction_suitable(const spot::twa_graph_ptr& aut) {
	// The automaton is not suitable if:
	// 1. The number of APs is bigger than 10
	// 2. The automaton is deterministic
	
	// Get the number of atomic propositions from the dictionary
	unsigned num_aps = aut->get_dict()->var_map.size();
	
	// Check if number of APs is too large
	if (num_aps > 5) {
		return false;
	}
	
	// Check if the automaton is deterministic
	if (spot::is_deterministic(aut)) {
		return false;
	}
	
	return true;
}

bool kofola::is_post_reduction_suitable(const spot::twa_graph_ptr& aut) {
	// Get the number of atomic propositions from the dictionary
	unsigned num_aps = aut->get_dict()->var_map.size();
	
	// Check if number of APs is too large
	if (num_aps > 10) {
		return false;
	}
	return true;
}
