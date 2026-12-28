// implementation of the Miyano & Hayashi complementation algorithm with
// round robin for generalized co-Büchi SCCs

#include "complement_alg_gcb.hpp"

#include <stdexcept>

using namespace kofola;
using mstate_set = abstract_complement_alg::mstate_set;
using mstate_col_set = abstract_complement_alg::mstate_col_set;


namespace { // {{{

/// partial macrostate for the given component
class mstate_gcb : public abstract_complement_alg::mstate
{ // {{{
private: // DATA MEMBERS

  std::set<unsigned> states_;
  std::set<unsigned> breakpoint_;
  unsigned colour_;   // index into complement_gcb::fins_
  bool active_;
  /// the breakpoints B_1, ..., B_{k-1} of gcb_mode=gen (B_0 is breakpoint_)
  std::vector<std::set<unsigned>> other_breakpoints_;

public: // METHODS

  mstate_gcb(
    const std::set<unsigned>&  states,
    const std::set<unsigned>&  breakpoint,
    unsigned                   colour,
    bool                       active
  ) : states_(states),
    breakpoint_(breakpoint),
    colour_(colour),
    active_(active)
  { }

  virtual std::string to_string() const override;
  virtual bool is_active() const override { return this->active_; }
  virtual bool eq(const mstate& rhs) const override;
  virtual bool lt(const mstate& rhs) const override;
  virtual ~mstate_gcb() override { }

  virtual const std::set<unsigned>& get_breakpoint() const override { return this->breakpoint_; }
  virtual void set_breakpoint(const std::set<unsigned>& breakpoint) override
  { this->breakpoint_ = get_set_intersection(breakpoint, this->states_); }

  friend class kofola::complement_gcb;
}; // mstate_gcb }}}


std::string mstate_gcb::to_string() const
{
  std::string res = std::string("[GCB(") + ((this->active_)? "A" : "T") + "): ";
  res += "C=" + std::to_string(this->states_);
  if (this->active_) {
    res += ", B=" + std::to_string(this->breakpoint_);
    if (this->other_breakpoints_.empty()) {
      res += ", z=" + std::to_string(this->colour_);
    }
    for (const auto& b : this->other_breakpoints_) {
      res += ", B=" + std::to_string(b);
    }
  }
  res += "]";
  return res;
}

bool mstate_gcb::eq(const mstate& rhs) const
{
  const mstate_gcb* rhs_gcb = dynamic_cast<const mstate_gcb*>(&rhs);
  assert(rhs_gcb);
  return (this->active_ == rhs_gcb->active_) &&
    (this->states_ == rhs_gcb->states_) &&
    (this->breakpoint_ == rhs_gcb->breakpoint_) &&
    (this->colour_ == rhs_gcb->colour_) &&
    (this->other_breakpoints_ == rhs_gcb->other_breakpoints_);
}

bool mstate_gcb::lt(const mstate& rhs) const
{
  const mstate_gcb* rhs_gcb = dynamic_cast<const mstate_gcb*>(&rhs);
  assert(rhs_gcb);

  if (this->active_ != rhs_gcb->active_) { return this->active_ < rhs_gcb->active_; }
  if (this->states_ != rhs_gcb->states_) { return this->states_ < rhs_gcb->states_; }
  if (this->breakpoint_ != rhs_gcb->breakpoint_) { return this->breakpoint_ < rhs_gcb->breakpoint_; }
  if (this->colour_ != rhs_gcb->colour_) { return this->colour_ < rhs_gcb->colour_; }
  return this->other_breakpoints_ < rhs_gcb->other_breakpoints_;
}

} // anonymous namespace }}}


std::vector<unsigned> complement_gcb::get_fin_colours(const spot::scc_info& si, unsigned scc)
{ // {{{
  // the same simplification as is_generalized_co_buchi_scc(): restrict the
  // condition to the colours of the SCC, and treat the colours present on
  // every transition of the SCC as always seen (Fin false, Inf true)
  spot::acc_cond::mark_t sets = si.acc_sets_of(scc);
  spot::acc_cond acc = si.get_aut()->acc().restrict_to(sets);
  acc = acc.remove(si.common_sets_of(scc), false);
  const spot::acc_cond::mark_t used = acc.get_acceptance().used_sets();
  spot::acc_cond stripped = acc.strip(acc.all_sets() - used, false);
  if (!stripped.is_generalized_co_buchi() || !used) { return {}; }

  std::vector<unsigned> res;
  for (unsigned c : used.sets()) { res.push_back(c); }
  return res;
} // get_fin_colours() }}}


complement_gcb::complement_gcb(const cmpl_info& info, unsigned part_index)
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
    this->fins_ = get_fin_colours(this->info_.scc_info_, static_cast<unsigned>(scc));
  }
  if (this->fins_.empty()) {
    throw std::logic_error("complement_gcb: partition " + std::to_string(part_index) +
      " is not a generalized co-Büchi SCC");
  }
  this->generalized_ = (this->fins_.size() > 1) &&
    kofola::has_value("gcb_mode", "gen", kofola::OPTIONS.params);
} // complement_gcb() }}}


spot::acc_cond complement_gcb::get_acc_cond()
{ // {{{
  if (!this->generalized_) { return spot::acc_cond(1, spot::acc_cond::inf({0})); }
  const unsigned k = static_cast<unsigned>(this->fins_.size());
  spot::acc_cond::acc_code code = spot::acc_cond::acc_code::t();
  for (unsigned i = 0; i < k; ++i) { code &= spot::acc_cond::acc_code::inf({i}); }
  return spot::acc_cond(k, code);
} // get_acc_cond() }}}


mstate_set complement_gcb::get_init()
{ // {{{
  std::set<unsigned> init_state;
  unsigned orig_init = this->info_.aut_->get_init_state_number();
  if (this->info_.st_to_part_map_.at(orig_init) == static_cast<int>(this->part_index_)) {
    init_state.insert(orig_init);
  }

  std::shared_ptr<mstate> ms(new mstate_gcb(init_state, {}, 0, false));
  return {ms};
} // get_init() }}}


mstate_col_set complement_gcb::get_succ_track(
  const std::set<unsigned>&  glob_reached,
  const mstate*              /* src */,
  const bdd&                 /* symbol */)
{ // {{{
  std::set<unsigned> states;
  for (unsigned st : glob_reached) {
    if (this->info_.st_to_part_map_.at(st) == static_cast<int>(this->part_index_)) {
      states.insert(st);
    }
  }

  std::shared_ptr<mstate> ms(new mstate_gcb(states, {}, 0, false));
  return {{ms, {}}};
} // get_succ_track() }}}


mstate_set complement_gcb::lift_track_to_active(const mstate* src)
{ // {{{
  const mstate_gcb* src_gcb = dynamic_cast<const mstate_gcb*>(src);
  assert(src_gcb);
  assert(!src_gcb->active_);

  auto* res = new mstate_gcb(src_gcb->states_, src_gcb->states_, 0, true);
  if (this->generalized_) {
    res->other_breakpoints_.assign(this->fins_.size() - 1, src_gcb->states_);
  }
  std::shared_ptr<mstate> ms(res);
  return {ms};
} // lift_track_to_active() }}}


mstate_col_set complement_gcb::get_succ_active(
  const std::set<unsigned>&  glob_reached,
  const mstate*              src,
  const bdd&                 symbol,
  bool                       resample)
{ // {{{
  const mstate_gcb* src_gcb = dynamic_cast<const mstate_gcb*>(src);
  assert(src_gcb);
  assert(src_gcb->active_);

  std::set<unsigned> succ_states;
  for (unsigned st : glob_reached) {
    if (this->info_.st_to_part_map_.at(st) == static_cast<int>(this->part_index_)) {
      succ_states.insert(st);
    }
  }

  // the runs of a breakpoint that do not see the colour 'fin' (and stay in
  // the SCC), restricted to what is really reachable (simulation pruning)
  const auto& aut = this->info_.aut_;
  const auto& si = this->info_.scc_info_;
  auto break_succ = [&](const std::set<unsigned>& brk, unsigned fin) {
    std::set<unsigned> res;
    for (unsigned s : brk) {
      for (const auto& t : aut->out(s)) {
        if (si.scc_of(s) == si.scc_of(t.dst) && !t.acc.has(fin) &&
            bdd_implies(symbol, t.cond)) {
          res.insert(t.dst);
        }
      }
    }
    return kofola::get_set_intersection(res, succ_states);
  };

  if (this->generalized_) {   // one breakpoint per colour
    std::vector<std::set<unsigned>> brks;
    brks.push_back(src_gcb->breakpoint_);
    brks.insert(brks.end(), src_gcb->other_breakpoints_.begin(),
                src_gcb->other_breakpoints_.end());
    std::set<unsigned> cols;
    for (unsigned i = 0; i < brks.size(); ++i) {
      brks[i] = break_succ(brks[i], this->fins_[i]);
      if (brks[i].empty() && resample) {
        cols.insert(i);
        brks[i] = succ_states;
      }
    }
    auto* res = new mstate_gcb(succ_states, brks[0], 0, true);
    res->other_breakpoints_.assign(brks.begin() + 1, brks.end());
    std::shared_ptr<mstate> ms(res);
    return {{ms, cols}};
  }

  std::set<unsigned> succ_break = break_succ(src_gcb->breakpoint_, this->fins_[src_gcb->colour_]);

  if (succ_break.empty() && resample) { // all runs saw the colour: next one
    const unsigned next = (src_gcb->colour_ + 1) % this->fins_.size();
    std::shared_ptr<mstate> ms(new mstate_gcb(succ_states, succ_states, next, true));
    return {{ms, {0}}};
  }

  std::shared_ptr<mstate> ms(new mstate_gcb(succ_states, succ_break, src_gcb->colour_, true));
  return {{ms, {}}};
} // get_succ_active() }}}
