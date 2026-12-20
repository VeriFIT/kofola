// complementation of generalized Büchi SCCs with the level-based slice
// construction of SimCo (LPAR 2026), adapted to partitions

#include "complement_alg_gba.hpp"

#include <algorithm>
#include <sstream>
#include <stdexcept>

using namespace kofola;
using mstate_set = abstract_complement_alg::mstate_set;
using mstate_col_set = abstract_complement_alg::mstate_col_set;
using tuple = complement_gba::tuple;


namespace { // {{{

/// partial macrostate for the given component
class mstate_gba : public abstract_complement_alg::mstate
{ // {{{
private: // DATA MEMBERS

  tuple tuple_;
  bool up_;
  bool active_;
  std::set<unsigned> empty_breakpoint_ {};

public: // METHODS

  mstate_gba(const tuple& tup, bool up, bool active)
    : tuple_(tup), up_(up), active_(active)
  { }

  virtual std::string to_string() const override;
  virtual bool is_active() const override { return this->active_; }
  virtual bool eq(const mstate& rhs) const override;
  virtual bool lt(const mstate& rhs) const override;
  virtual ~mstate_gba() override { }

  virtual const std::set<unsigned>& get_breakpoint() const override { return this->empty_breakpoint_; }
  virtual void set_breakpoint(const std::set<unsigned>&) override { }

  friend class kofola::complement_gba;
}; // mstate_gba }}}


std::string mstate_gba::to_string() const
{
  std::ostringstream os;
  os << "[GBA(" << (this->active_ ? "A" : "T") << (this->up_ ? ",up" : ",down") << "): ";
  for (const auto& [states, level] : this->tuple_) {
    os << std::to_string(states) << ":" << level << " ";
  }
  os << "]";
  return os.str();
}

bool mstate_gba::eq(const mstate& rhs) const
{
  const mstate_gba* r = dynamic_cast<const mstate_gba*>(&rhs);
  assert(r);
  return this->active_ == r->active_ && this->up_ == r->up_ && this->tuple_ == r->tuple_;
}

bool mstate_gba::lt(const mstate& rhs) const
{
  const mstate_gba* r = dynamic_cast<const mstate_gba*>(&rhs);
  assert(r);
  if (this->active_ != r->active_) { return this->active_ < r->active_; }
  if (this->up_ != r->up_) { return this->up_ < r->up_; }
  return this->tuple_ < r->tuple_;
}

void erase_all(std::set<unsigned>& from, const std::set<unsigned>& what)
{
  for (unsigned s : what) { from.erase(s); }
}

} // anonymous namespace }}}


std::vector<unsigned> complement_gba::get_inf_colours(const spot::scc_info& si, unsigned scc)
{ // {{{
  // the same simplification as complement_gcb::get_fin_colours(): restrict
  // the condition to the colours of the SCC, and treat the colours present on
  // every transition of the SCC as always seen (Inf true)
  spot::acc_cond::mark_t sets = si.acc_sets_of(scc);
  spot::acc_cond acc = si.get_aut()->acc().restrict_to(sets);
  acc = acc.remove(si.common_sets_of(scc), false);
  const spot::acc_cond::mark_t used = acc.get_acceptance().used_sets();
  spot::acc_cond stripped = acc.strip(acc.all_sets() - used, false);
  if (used.count() < 2 || !stripped.is_generalized_buchi()) { return {}; }

  std::vector<unsigned> res;
  for (unsigned c : used.sets()) { res.push_back(c); }
  return res;
} // get_inf_colours() }}}


complement_gba::complement_gba(const cmpl_info& info, unsigned part_index)
  : abstract_complement_alg(info, part_index)
{ // {{{
  // the partition is a single SCC
  int scc = -1;
  for (const auto& [st, part] : this->info_.st_to_part_map_) {
    if (part == static_cast<int>(part_index)) {
      scc = static_cast<int>(this->info_.scc_info_.scc_of(st));
      break;
    }
  }
  if (scc >= 0) {
    this->infs_ = get_inf_colours(this->info_.scc_info_, static_cast<unsigned>(scc));
  }
  if (this->infs_.empty()) {
    throw std::logic_error("complement_gba: partition " + std::to_string(part_index) +
      " is not a generalized Büchi SCC");
  }
  for (unsigned i = 0; i < this->infs_.size(); ++i) {
    this->level_of_[this->infs_[i]] = static_cast<int>(i);
  }
  this->jump_ = !kofola::has_value("gba_jump", "no", kofola::OPTIONS.params);
  this->merge_ = !kofola::has_value("gba_merge", "no", kofola::OPTIONS.params);
} // complement_gba() }}}


tuple complement_gba::succ_tuple(
  const tuple&               src,
  const std::set<unsigned>&  glob_reached,
  const bdd&                 symbol,
  bool                       up,
  bool&                      mark) const
{ // {{{
  const int k = static_cast<int>(this->infs_.size());
  const auto& aut = this->info_.aut_;
  const auto& si = this->info_.scc_info_;

  int terminal_count = 0;
  bool has_terminal = false;
  for (const auto& c : src) {
    if (c.second == -2) { ++terminal_count; has_terminal = true; }
  }

  constexpr int PENDING = -3;   // tainted; terminal or not is resolved below
  std::set<unsigned> claimed;   // states already in a component (greediness)
  tuple rev;                    // the successor, from the right

  // components from the right (highest priority) to the left
  for (auto it = src.rbegin(); it != src.rend(); ++it) {
    const auto& [states, L] = *it;
    const bool tainted = (L < 0);
    std::set<unsigned> t;                                   // tainted successors
    std::vector<std::set<unsigned>> l(static_cast<size_t>(k)); // leveled-up, by new level
    std::set<unsigned> s;                                   // stagnant

    for (unsigned q : states) {
      for (const auto& e : aut->out(q)) {
        if (si.scc_of(q) != si.scc_of(e.dst) || !bdd_implies(symbol, e.cond)) { continue; }
        if (tainted) { t.insert(e.dst); continue; }

        std::set<int> levels;   // the levels of the colours of the edge
        for (unsigned c : e.acc.sets()) {
          auto lv = this->level_of_.find(c);
          if (lv != this->level_of_.end()) { levels.insert(lv->second); }
        }
        if (!levels.count(L)) { s.insert(e.dst); continue; }

        int succ = (L + 1) % k;
        if (this->jump_) {
          while (succ != L && levels.count(succ)) { succ = (succ + 1) % k; }
        }
        l[static_cast<size_t>(succ)].insert(e.dst);
      }
    }

    // greediness: tainted, then the levels from L (a whole round) downwards,
    // then the stagnant runs
    erase_all(t, claimed);
    claimed.insert(t.begin(), t.end());
    if (!tainted) {
      for (int i = 0; i < k; ++i) {
        auto& li = l[static_cast<size_t>(((L - i) % k + k) % k)];
        erase_all(li, claimed);
        claimed.insert(li.begin(), li.end());
      }
    }
    erase_all(s, claimed);
    claimed.insert(s.begin(), s.end());

    if (up) {
      for (int lv = k - 1; lv >= 0; --lv) { rev.emplace_back(l[static_cast<size_t>(lv)], lv); }
      rev.emplace_back(s, L);
      continue;
    }

    // lower part
    const bool terminal = (L == -2) || !has_terminal || terminal_count == 0;
    if (L == -2 && t.empty()) { --terminal_count; }   // a terminal component died
    if (tainted && !t.empty()) { rev.emplace_back(t, terminal ? -2 : PENDING); }
    for (int lv = k - 1; lv >= 0; --lv) {
      // a run completing a round (back to a level <= L) gets tainted
      const bool keep = (lv > L);
      rev.emplace_back(l[static_cast<size_t>(lv)], keep ? lv : (terminal ? -2 : PENDING));
    }
    rev.emplace_back(s, L);
  }

  mark = false;
  if (!up) {
    for (auto& c : rev) {
      if (c.second == PENDING) { c.second = (terminal_count == 0) ? -2 : -1; }
    }
    mark = (terminal_count == 0);
  }

  // the runs entering the partition start a new leftmost component
  std::set<unsigned> new_runs;
  for (unsigned st : glob_reached) {
    if (this->info_.st_to_part_map_.at(st) == static_cast<int>(this->part_index_) &&
        !claimed.count(st)) {
      new_runs.insert(st);
    }
  }
  rev.emplace_back(new_runs, 0);

  // drop empty components, order from the left, merge tainted neighbours
  tuple res;
  for (auto it = rev.rbegin(); it != rev.rend(); ++it) {
    if (it->first.empty()) { continue; }
    if (this->merge_ && !res.empty() && (it->second == -1 || it->second == -2) &&
        res.back().second == it->second) {
      res.back().first.insert(it->first.begin(), it->first.end());
      continue;
    }
    res.push_back(*it);
  }
  return res;
} // succ_tuple() }}}


mstate_set complement_gba::get_init()
{ // {{{
  tuple init;
  unsigned orig_init = this->info_.aut_->get_init_state_number();
  if (this->info_.st_to_part_map_.at(orig_init) == static_cast<int>(this->part_index_)) {
    init.emplace_back(std::set<unsigned>{orig_init}, 0);
  }
  std::shared_ptr<mstate> ms(new mstate_gba(init, true, true));
  return {ms};
} // get_init() }}}


mstate_col_set complement_gba::get_succ_track(
  const std::set<unsigned>&  glob_reached,
  const mstate*              src,
  const bdd&                 symbol)
{ // {{{
  const mstate_gba* src_gba = dynamic_cast<const mstate_gba*>(src);
  assert(src_gba);
  bool mark = false;
  tuple succ = this->succ_tuple(src_gba->tuple_, glob_reached, symbol, src_gba->up_, mark);
  std::shared_ptr<mstate> ms(new mstate_gba(succ, src_gba->up_, false));
  return {{ms, {}}};
} // get_succ_track() }}}


mstate_set complement_gba::lift_track_to_active(const mstate* src)
{ // {{{
  const mstate_gba* src_gba = dynamic_cast<const mstate_gba*>(src);
  assert(src_gba);
  std::shared_ptr<mstate> ms(new mstate_gba(src_gba->tuple_, src_gba->up_, true));
  return {ms};
} // lift_track_to_active() }}}


mstate_col_set complement_gba::get_succ_active(
  const std::set<unsigned>&  glob_reached,
  const mstate*              src,
  const bdd&                 symbol,
  bool                       /* resample */)
{ // {{{
  const mstate_gba* src_gba = dynamic_cast<const mstate_gba*>(src);
  assert(src_gba);
  assert(src_gba->active_);

  mstate_col_set result;
  bool mark = false;
  if (src_gba->up_) {
    // stay in the upper part, or guess the move to the lower part
    tuple up = this->succ_tuple(src_gba->tuple_, glob_reached, symbol, true, mark);
    result.push_back({std::shared_ptr<mstate>(new mstate_gba(up, true, true)), {}});
    tuple down = this->succ_tuple(src_gba->tuple_, glob_reached, symbol, false, mark);
    result.push_back({std::shared_ptr<mstate>(new mstate_gba(down, false, true)), {}});
    return result;
  }

  tuple down = this->succ_tuple(src_gba->tuple_, glob_reached, symbol, false, mark);
  std::set<unsigned> cols;
  if (mark) { cols.insert(0); }
  result.push_back({std::shared_ptr<mstate>(new mstate_gba(down, false, true)), cols});
  return result;
} // get_succ_active() }}}
