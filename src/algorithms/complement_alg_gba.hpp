// complementation of generalized Büchi SCCs with the level-based slice
// construction of SimCo (Dokoupil, Strejček: Simple Complementation of
// Generalized Büchi Automata. LPAR 2026), adapted to partitions

#pragma once

#include "abstract_complement_alg.hpp"

#include <map>
#include <vector>

namespace kofola { // {{{

/// Complementation of a partition consisting of one nondeterministic accepting
/// SCC whose (simplified) local acceptance condition is generalized Büchi with
/// at least two colours, Inf(c_0) & ... & Inf(c_{k-1}), without degeneralizing
/// it.  The macrostate is an ordered sequence of disjoint sets of states
/// (components), the rightmost one with the highest priority.  A component's
/// level is the index of the next colour its runs wait for; an edge with that
/// colour moves the run to the next level (and further over consecutive
/// colours of the edge, params: gba_jump=no turns that off).  The construction
/// is guessing: in the upper part, components only keep their levels; in the
/// lower part, a component that completes a round of all colours becomes
/// tainted, tainted components stay tainted, and the terminal ones (level -2)
/// form a breakpoint: the colour 0 is emitted whenever there is no terminal
/// component left.  Runs entering the partition from outside start a new
/// leftmost component of level 0.
class complement_gba : public abstract_complement_alg
{ // {{{
public: // TYPES

  /// a component: a set of states and its level (>= 0; in the lower part also
  /// -1: tainted, -2: terminal)
  using component = std::pair<std::set<unsigned>, int>;
  using tuple = std::vector<component>;

private: // DATA MEMBERS

  /// the colours c_0, ..., c_{k-1} and their levels
  std::vector<unsigned> infs_;
  std::map<unsigned, int> level_of_;

  /// options: level jumping and merging of tainted components
  bool jump_ = true;
  bool merge_ = true;

  /// the successor tuple of 'src' (upper part if 'up', lower part otherwise);
  /// 'mark' is set to whether the lower-part breakpoint was emptied
  tuple succ_tuple(const tuple& src, const std::set<unsigned>& glob_reached,
                   const bdd& symbol, bool up, bool& mark) const;

public: // METHODS

  /// constructor; throws std::logic_error if the partition's condition is not
  /// generalized Büchi with at least two colours
  complement_gba(const cmpl_info& info, unsigned part_index);

  /// the colours of the generalized Büchi condition of the SCC 'scc', or an
  /// empty vector if its (simplified) condition is not generalized Büchi with
  /// at least two colours
  static std::vector<unsigned> get_inf_colours(const spot::scc_info& si, unsigned scc);

  virtual mstate_set get_init() override;

  virtual mstate_col_set get_succ_track(
    const std::set<unsigned>&  glob_reached,
    const mstate*              src,
    const bdd&                 symbol) override;

  virtual mstate_set lift_track_to_active(const mstate* src) override;

  virtual mstate_col_set get_succ_active(
    const std::set<unsigned>&  glob_reached,
    const mstate*              src,
    const bdd&                 symbol,
    bool resample = true) override;

  virtual bool use_round_robin() const override { return false; }

  virtual bool use_shared_breakpoint() const override { return false; }

  virtual spot::acc_cond get_acc_cond() override
  { return spot::acc_cond(1, spot::acc_cond::inf({0})); }

  virtual unsigned get_min_colour() const override { return 0; }

  virtual ~complement_gba() override { }
}; // complement_gba }}}
} // namespace kofola }}}
