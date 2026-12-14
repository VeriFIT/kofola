// implementation of the Miyano & Hayashi complementation algorithm for
// inherently weak SCCs

#include "complement_alg_mh.hpp"

using namespace kofola;
using mstate_set = abstract_complement_alg::mstate_set;
using mstate_col_set = abstract_complement_alg::mstate_col_set;


namespace { // {{{

/// partial macrostate for the given component
class mstate_mh : public abstract_complement_alg::mstate
{ // {{{
private: // DATA MEMBERS

  std::set<unsigned> states_;
  std::set<unsigned> breakpoint_;
  bool active_;

public: // METHODS

  /// constructor
  mstate_mh(
    const std::set<unsigned>&  states,
    const std::set<unsigned>&  breakpoint,
    bool                       active
  ) : states_(states),
    breakpoint_(breakpoint),
    active_(active)
  { }

  virtual std::string to_string() const override;
  virtual bool is_active() const override { return this->active_; }
  virtual bool eq(const mstate& rhs) const override;
  virtual bool lt(const mstate& rhs) const override;
  virtual ~mstate_mh() override { }

  virtual const std::set<unsigned>& get_breakpoint() const override { return this->breakpoint_; }
  virtual void set_breakpoint(const std::set<unsigned>& breakpoint) override { this->breakpoint_ = get_set_intersection(breakpoint, this->states_); }

  virtual bool subsum_less_early(const mstate& rhs) override {
      auto rhs_mh = dynamic_cast<const mstate_mh*>(&rhs);

      auto S_subs = std::includes(states_.begin(), states_.end(), rhs_mh->states_.begin(), rhs_mh->states_.end());
      if(!S_subs) {
        return false;
      }

      auto B_subs = std::includes(breakpoint_.begin(), breakpoint_.end(), rhs_mh->breakpoint_.begin(), rhs_mh->breakpoint_.end());
      return B_subs;
  };

  virtual bool subsum_less_early_plus(const mstate& rhs) override {
      auto rhs_mh = dynamic_cast<const mstate_mh*>(&rhs);

      auto S_subs = std::includes(states_.begin(), states_.end(), rhs_mh->states_.begin(), rhs_mh->states_.end());

      return (S_subs);
  };

  friend class kofola::complement_mh;
}; // mstate_mh }}}


std::string mstate_mh::to_string() const
{
  std::string res = std::string("[MH(") + ((this->active_)? "A" : "T") + "): ";
  res += "C=" + std::to_string(this->states_);
  if (this->active_) {
    res += ", B=" + std::to_string(this->breakpoint_);
  }
  res += "]";
  return res;
}

bool mstate_mh::eq(const mstate& rhs) const
{
  const mstate_mh* rhs_mh = dynamic_cast<const mstate_mh*>(&rhs);
  assert(rhs_mh);
  return (this->states_ == rhs_mh->states_) &&
    (this->breakpoint_ == rhs_mh->breakpoint_);
}

bool mstate_mh::lt(const mstate& rhs) const
{
  const mstate_mh* rhs_mh = dynamic_cast<const mstate_mh*>(&rhs);
  assert(rhs_mh);

  if (this->states_ != rhs_mh->states_) { return this->states_ < rhs_mh->states_; }
  if (this->breakpoint_ != rhs_mh->breakpoint_) { return this->breakpoint_ < rhs_mh->breakpoint_; }

  return false;   // if all are equal
}

} // anonymous namespace }}}

complement_mh::complement_mh(const cmpl_info& info, unsigned part_index)
  : abstract_complement_alg(info, part_index)
{ }

mstate_set complement_mh::get_init()
{ // {{{
  std::set<unsigned> init_state;

  unsigned orig_init = this->info_.aut_->get_init_state_number();

  if (this->info_.st_to_part_map_.at(orig_init) == static_cast<int>(this->part_index_)) {
    init_state.insert(orig_init);
  }

  mstate_set result;
  std::shared_ptr<mstate> ms(new mstate_mh(init_state, {}, false));
  result.push_back(ms);

  return result;
} // get_init() }}}

mstate_col_set complement_mh::get_succ_track(
  const std::set<unsigned>&  glob_reached,
  const mstate*              src,
  const bdd&                 symbol)
{ // {{{
  DEBUG_PRINT_LN("Miyano-Hayashi successor");
  DEBUG_PRINT_LN("glob_reached = " + std::to_string(glob_reached));
  DEBUG_PRINT_LN("src = " + std::to_string(*src));
  DEBUG_PRINT_LN("symbol = " + std::to_string(symbol));

  std::set<unsigned> states;
  for (unsigned st : glob_reached) {
    if (this->info_.st_to_part_map_.at(st) == static_cast<int>(this->part_index_)) {
      states.insert(st);
    }
  }

  std::shared_ptr<mstate> ms(new mstate_mh(states, {}, false));
  return {{ms, {}}};
} // get_succ_track() }}}

mstate_set complement_mh::lift_track_to_active(const mstate* src)
{ // {{{
  const mstate_mh* src_mh = dynamic_cast<const mstate_mh*>(src);
  assert(src_mh);
  assert(!src_mh->active_);

  std::shared_ptr<mstate> ms(new mstate_mh(src_mh->states_, src_mh->states_, true));
  return {ms};
} // lift_track_to_active() }}}

mstate_col_set complement_mh::get_succ_active(
  const std::set<unsigned>&  glob_reached,
  const mstate*              src,
  const bdd&                 symbol,
  bool resample)
{
  const mstate_mh* src_mh = dynamic_cast<const mstate_mh*>(src);
  assert(src_mh);
  assert(src_mh->active_);

  DEBUG_PRINT_LN("tracking successor of: " + std::to_string(*src_mh));
  mstate_mh tmp(src_mh->states_, {}, false);
  mstate_col_set track_succ = this->get_succ_track(glob_reached, &tmp, symbol);

  if (track_succ.size() == 0) { return {};}
  assert(track_succ.size() == 1);

  const mstate_mh* track_ms = dynamic_cast<const mstate_mh*>(track_succ[0].first.get());
  assert(track_ms);

  DEBUG_PRINT_LN("obtained track ms: " + std::to_string(*track_ms));

  std::set<unsigned> succ_break = kofola::get_all_successors_in_scc(
    this->info_.aut_, this->info_.scc_info_, src_mh->breakpoint_, symbol);

  // intersect with what is really reachable (for simulation pruning)
  succ_break = kofola::get_set_intersection(succ_break, glob_reached);

  // eager refill (param mh_eager, default on): an empty source breakpoint
  // means the last refill found no state of the partition.  Instead of
  // emitting the colour unconditionally, refill now with the successor states
  // and emit the colour only if there is none.  The successor macrostate is
  // the same as without eager refill (B' = S' in both cases), only the colour
  // is emitted on fewer transitions; it makes the colours depend on the
  // letter, which allows the postprocessing to merge more states.
  // Soundness: every colour is still emitted only when a breakpoint (filled
  // with all states of the partition) has drained.  Completeness: if the
  // eager construction emits only finitely many colours, then from some
  // point on the breakpoint stays non-empty forever (it is non-empty right
  // after every eager refill and only colourless steps follow), which by
  // Koenig's lemma gives an accepting run staying in the partition.
  // Not used with shared breakpoint, where resampling is governed globally.
  if (src_mh->breakpoint_.empty() && !this->use_shared_breakpoint() && resample &&
      !kofola::has_value("mh_eager", "no", kofola::OPTIONS.params)) {
    succ_break = track_ms->states_;
  }

  mstate_col_set result;
  if (succ_break.empty() && resample) { // hit breakpoint
    if (this->use_round_robin()) {
      std::shared_ptr<mstate> ms(new mstate_mh(track_ms->states_, {}, false));
      result.push_back({ms, {0}});
    } else { // no round robin
      std::shared_ptr<mstate> ms(new mstate_mh(track_ms->states_, track_ms->states_, true));
      result.push_back({ms, {0}});
    }
  }
  else { // no breakpoint
    std::shared_ptr<mstate> ms(new mstate_mh(track_ms->states_, succ_break, true));
    result.push_back({ms, {}});
  }

  return result;
}

complement_mh::~complement_mh()
{ }
