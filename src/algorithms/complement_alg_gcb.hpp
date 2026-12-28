// implementation of the Miyano & Hayashi complementation algorithm with
// round robin for generalized co-Büchi SCCs (see Section 6 of
// Alexaj, Havlena, Lengál, Li, Mazzocchi: Complementing Emerson-Lei Elevator
// Automata. CONCUR 2026)

#pragma once

#include "abstract_complement_alg.hpp"

#include <vector>

namespace kofola { // {{{

/// Complementation of a partition consisting of one accepting SCC whose
/// (simplified) local acceptance condition is generalized co-Büchi, i.e.,
/// Fin(c_0) | ... | Fin(c_{k-1}).  A run staying in the SCC is accepting iff
/// it eventually avoids one of the colours, so the complement needs every run
/// to see every colour infinitely often.  The macrostate is (S, B, z): S are
/// the states of all runs in the SCC, B those runs of S (sampled at the last
/// refill) that have not seen c_z since then.  When B gets empty, z moves on
/// to the next colour, B is refilled with S, and the colour 0 is emitted.
/// At most k * 3^n macrostates.  With gcb_mode=gen, the macrostate is
/// (S, B_0, ..., B_{k-1}) instead, B_i is refilled whenever it gets empty and
/// the colour i is emitted then; the condition is Inf(0) & ... & Inf(k-1).
class complement_gcb : public abstract_complement_alg
{ // {{{
private: // DATA MEMBERS

  /// the colours c_0, ..., c_{k-1} of the generalized co-Büchi condition
  std::vector<unsigned> fins_;

  /// one breakpoint per colour and a generalized Büchi condition with one
  /// colour per breakpoint (params: gcb_mode=gen) instead of the round robin
  bool generalized_ = false;

public: // METHODS

  /// constructor; throws std::logic_error if the partition's condition is not
  /// generalized co-Büchi
  complement_gcb(const cmpl_info& info, unsigned part_index);

  /// the colours of the generalized co-Büchi condition of the SCC 'scc', or an
  /// empty vector if its (simplified) condition is not generalized co-Büchi
  static std::vector<unsigned> get_fin_colours(const spot::scc_info& si, unsigned scc);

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

  virtual spot::acc_cond get_acc_cond() override;

  virtual unsigned get_min_colour() const override { return 0; }

  virtual ~complement_gcb() override { }
}; // complement_gcb }}}
} // namespace kofola }}}
