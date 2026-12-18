// implementation of determinization-based complementation algorithm for
// nondeterministic accepting SCCs based on Safra's trees and producing parity
// condition in the similar way as in
// Yong Li, Andrea Turrini, Weizhi Feng,
// Moshe Y. Vardi, Lijun Zhang: Divide-and-Conquer Determinization of Büchi
// Automata Based on SCC Decomposition. CAV (2) 2022: 152-173

#pragma once

#include "abstract_complement_alg.hpp"

namespace kofola { // {{{

/// implementation of determinization-based complementation algorithm for
/// nondeterministic accepting SCCs based on Safra's trees and producing parity
/// condition
class complement_safra : public abstract_complement_alg
{ // {{{
private:// DATA MEMBERS

  // to keep track of minimum/maximum colours (mutable to be usable in const
  // methods)
  mutable int min_colour_ = INT_MAX;
  mutable int max_colour_ = -1;

  /// whether within-partition direct-simulation pruning of Safra-tree labels
  /// is enabled (default; params: safra-sim=no turns it off)
  bool sim_prune_ = false;

  /// sim_matrix_[i][j] == true iff j directly simulates i and both are in
  /// this partition (only filled when sim_prune_ is enabled)
  std::vector<std::vector<bool>> sim_matrix_;

  /// removes from the tree labels of states of this partition that are
  /// simulated by another state of this partition with an older brace
  void simulation_reduce(std::vector<std::pair<unsigned, int>>& labels,
                         const std::vector<int>& braces) const;

public: // DATA MEMBERS

  /// set when the simulation-based pruning removed a label (reset by the
  /// caller; used to decide whether a complement without the pruning is
  /// worth trying)
  static inline bool pruned_any = false;

public: // METHODS

  /// constructor
  complement_safra(const cmpl_info& info, unsigned part_index);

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

  /// note: should be called only after the construction is finished (otherwise
  /// some colours might be missing)
  virtual spot::acc_cond get_acc_cond() override;

  virtual unsigned get_min_colour() const override;

  virtual ~complement_safra() override;
}; // complement_safra }}}
} // namespace kofola }}}
