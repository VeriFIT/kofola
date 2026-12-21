# Kofola: Modular Complementation and Inclusion Checking for Omega Automata

![build workflow](https://github.com/VeriFIT/kofola/actions/workflows/build.yml/badge.svg)

Kofola is an open source tool for an efficient complementation and inclusion checking 
of automata over infinite words (omega automata). Kofola has been built on top of [SPOT](https://spot.lrde.epita.fr/) and
inspired by [Seminator](https://github.com/mklokocka/seminator) and
[COLA](https://github.com/liyong31/COLA). 


## Requirements and dependencies

For a successful build of Kofola, `cmake` of version 3.16 (or higher) together with a C++ compiler with a support of C++-17 standard is required. Additional requirements 
include:

* [Spot](https://spot.lrde.epita.fr/)

For Debian-like systems, Spot can be installed using the package `libspot-dev`. 
For building Spot from sources, download the recent version and run:  
```
./configure
```
One can set the maximal number of colors for an automaton when configuring Spot with `--enable-max-accsets=INT`.
```
make
sudo make install
```

## Building Kofola
Please run the following steps to compile Kofola after cloning this repo:
```
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make
```

Then you will get an executable in `build/src/kofola`. Alternatively you can 
run `make release` in the root directory.

## Basic usage
Kofola assumes input omega automata in HOA format. The following command 
translates general (nondeterministic) omega-automaton stored in file `A.hoa` into a complementary 
omega automaton and prints it to the standard output:

```
./kofola A.hoa --complement
```

Note that Kofola produces automata with a general accepting condition (different output type might be specified 
by `--tba` for transition-based Büchi automata or `--tgba` for transition-based 
generalized Büchi automata). 

The following command then checks if the language specified by the omega automaton `A.hoa`
is included in the language specified by `B.hoa` and prints the result to the standard output:

```
./kofola A.hoa B.hoa --inclusion
```

A and B can also be given one after the other in a single file or on the standard input
(`cat A.hoa B.hoa | ./kofola --inclusion`). The exit code is `0` if the inclusion holds,
`1` if it does not, and `2` on an error (e.g. a missing, malformed or aborted (`--ABORT--`)
automaton, an unknown option, or invalid `--params`). The other operations exit with `1` on an error.

The following command determinizes the omega automaton `A.hoa` and prints the
resulting deterministic automaton to the standard output:

```
./kofola A.hoa --det
```

The determinization uses a modular construction analogous to the complementation
one: the accepting SCCs are split into partitions, a partial determinization
algorithm is run on each of them, and the results are combined synchronously.
Inherently weak partitions are determinized by a Miyano-Hayashi breakpoint
construction and deterministic ones by a run-labelling construction (an
Emerson-Lei generalization of the DAC part of the divide-and-conquer Büchi
determinization of Li, Turrini, Feng, Vardi and Zhang, CAV'22). Together they
cover every **elevator** automaton, i.e. every automaton whose accepting SCCs are
inherently weak or deterministic. For a nondeterministic accepting SCC Kofola
reports that the corresponding algorithm is not implemented yet.

Additional parameters might be passed using `--params`, e.g., `--params='merge_iwa=yes'`. 
In order to get a program help, run

```
./kofola --help
```

## Parameters

The complementation and the inclusion checking might be adjusted by the following key-value parameters passed as `--params='key1=val1;key2=val2'`. A bare key (e.g. `--params='raw'`) means `key=yes`, empty segments are ignored, a repeated or empty key is an error, and an unknown key produces a warning:

| Key         | Value           | Description     |
| :---        | :---            | :---            |
| `merge_iwa` | `yes`,`no`  | Merge inherently weak components for the synchronous construction |
| `merge_det` | `yes`,`no`  | Merge deterministic components for the synchronous construction (default `yes`, but `no` for `--det`: the determinization needs one block of colours per state of a partition, so merging wastes Spot's colour budget) |
| `preproc_incl_A` | `low`,`medium`,`high`  | Level of preprocessing applied on the first automaton (`--inclusion` only) |
| `preproc_incl_B` | `low`,`medium`,`high`  | Level of preprocessing applied on the second automaton (`--inclusion` only) |
| `nac-alg` | `subs_tup`, `safra`  | Algorithm applied on nondeterministic accepting components. `subs_tup` = subset tuple construction (default for `--inclusion`, and the only value `--inclusion` accepts), `safra` = determinization-based construction (default for `--complement`). Other values are rejected. |
| `postponed` | `yes`,`no`  | Use postponed construction instead the synchronous one (`--complement` only) |
| `dir_sim` | `yes`,`no`  | Use direct simulation for macrostate pruning |
| `sim-ms-prune` | `yes`,`no`  | Use simulation-based pruning of macrostates during complementation (default: `yes`; may auto-disable for very large automata) |
| `early_sim` | `yes`,`no`  | Use early simulation for macrostate pruning (`--inclusion` only) |
| `early_plus_sim` | `yes`,`no`  | Use early+1 simulation for macrostate pruning (`--inclusion` only) |
| `gfee` | `yes`,`no`  | Use a good for emptiness relation for early termination (`--inclusion` only) |
| `tela` | `yes`,`no`  | If `yes`, use TELA-specific algorithms for complementation (if `no`, the input is converted to TBA) |
| `sh-break` | `yes`,`no`  | Enable shared breakpoint across partial algorithms; when `yes` partial algorithms that support shared breakpoints propagate a common breakpoint across partitions |
| `tela_det_alg` | `inductive`, `dnf-tela` | Algorithm selection for complementing deterministic TELA components (default `dnf-tela`) | 
| `sd_ind_sh_break` | `root`, `inf_tree` | Shared breakpoint mode for inductive TELA procedure (assumes `tela_det_alg=inductive`) |
| `sd_ind_or_opt` | `yes`,`no`  | Enable Fin-reorganization optimization in the inductive TELA procedure (assumes `tela_det_alg=inductive`) |
| `raw` | `yes`,`no`  | Skip the final reduction of the result by Spot (the conversion to the type requested by `--tba`/`--tgba` is still done) |
| `show-macrostate-labels` | `yes`,`no`  | Name the states of the result by their macrostates (`--complement`, `--det`). Implies `raw=yes`. The labels are kept through a `--tba`/`--tgba` conversion when every resulting state can be mapped back to its macrostate (the conversion keeps, renumbers or removes useless states, or degeneralizes); otherwise kofola warns that they are dropped. Deterministic inputs have no macrostates and are not labelled. |
| `post` | `multi`,`gba`  | Final reduction of a complement with the default (TELA) output: `multi` (default) runs Spot's postprocessor for generalized Büchi, generic and parity outputs and keeps the smallest (states, then acceptance sets); `gba` is the old behaviour (generalized Büchi only). With `--tba`/`--tgba`, Spot's `Low` and (below 500 states) `High` levels are tried |
| `post_level` | `low`,`high`  | Also try Spot's `High` level in the `post=multi` portfolio (on results with fewer than 500 states) |
| `post_parity` | `yes`,`no`  | Include the parity candidate in the `post=multi` portfolio (default `yes`) |
| `det_portfolio` | `yes`,`no` | `--det` postprocessing: keep the smallest deterministic result of Spot's `Low` and `High` levels and (for the default output) ACD-to-parity + simulation (default `yes`); `no` runs only the `Low` pass |
| `det_fallback` | `no`,`nac`,`all` | `--det`: also run Spot's determinization and keep the smaller result, for inputs with a nondeterministic accepting SCC (`nac`) or for all nondeterministic inputs (`all`); Spot's result is also used when the modular construction fails (default `no`) |
| `det_fallback_max` | number | State limit of Spot's determinization for `det_fallback` (default `20000`) |
| `mh_eager` | `yes`,`no` | MH (inherently weak partitions): when the breakpoint is empty, refill it right away and emit the colour only if the refill is empty too (default `yes`) |
| `mh_vw_split` | `yes`,`no` | With `merge_iwa=yes`, `--complement` and non-Büchi output: put each accepting single-state IW SCC with a self-loop in its own partition, at most 8 (default `yes`) |
| `safra-sim` | `yes`,`no` | Safra (`nac-alg=safra`): drop a state from the tree if another state of the same partition directly simulates it and has an older brace; (generalized) Büchi inputs only (default `yes`) |
| `compl_via_det` | `yes`,`no`  | Complementation portfolio (default `no`; generic output only): also determinize the input with `--det` and dualize; keep the smaller result. May produce Emerson-Lei acceptance with more colours |
| `compl_via_det_max_states` / `compl_via_det_max_aps` | number | Only try `compl_via_det` on inputs with at most this many states (default 30) / APs (default 6) |
| `compl_via_det_factor` / `compl_via_det_cap` | number | Give up the determinization after `min(cap, max(200, factor * n))` states, where `n` is the size of the normal complement (defaults 10 / 2000) |
| `compl_via_det_level` | `high`,`low` | Spot postprocessing level of the dual (default `high`) |
| `gcb` | `yes`,`no` | `--complement` with `tela=yes`: a nondeterministic accepting SCC whose condition is generalized co-Büchi gets its own partition, complemented by Miyano-Hayashi with a round robin over the colours (at most `k * 3^n` states), instead of being semi-determinized (default `yes`) |
| `gcb_mode` | `rr`,`gen` | Procedure for those partitions: `rr` (default) has one breakpoint and a round robin over the colours; `gen` has one breakpoint per colour and emits one Büchi colour for each (generalized Büchi) |
| `gcb_portfolio_max` | number | If the complement with a generalized co-Büchi partition has at most this many states, the complement with that SCC semi-determinized is also computed and the smaller one is kept (default `200`; `0` turns it off) |
| `gba` | `yes`,`no` | `--complement`: a nondeterministic accepting SCC whose condition is generalized Büchi with at least two colours gets its own partition, complemented by the level-based slice construction of SimCo (Dokoupil, Strejček, LPAR 2026) without degeneralization, instead of complementing the degeneralized automaton (default `yes`). With `tela=no`, a generalized Büchi input is then not degeneralized if it has such an SCC |
| `gba_tela_no` | `yes`,`no` | `no`: with `tela=no`, always degeneralize generalized Büchi inputs (default `yes`) |
| `gba_jump`, `gba_merge` | `yes`,`no` | Optimizations of that construction: level jumping over consecutive colours of a transition, and merging of neighbouring tainted components (default `yes`) |
| `gba_portfolio_max` | number | If the complement with a generalized Büchi partition has at most this many states, the complement of the degeneralized automaton is also computed and the smaller one is kept (default `20000`; `0` turns it off) |
| `gba_portfolio_factor` | number | The construction of the degeneralized complement for `gba_portfolio_max` is abandoned if it gets more than this many times the states of the complement with the partition (at least 2000; default `10`) |
| `compl_max_states` | number | Abort the construction of a complement with more states (with an error; default: no limit) |
| `nac_tba` | `yes`,`no`,`both` | `--complement` with `tela=yes`, for inputs with a nondeterministic accepting SCC whose condition is not Büchi (which would be semi-determinized): `yes` (default) complements the input degeneralized to a TBA instead (as with `tela=no`), `both` computes both complements and keeps the smaller one, `no` always semi-determinizes |
| `nac_sat` | `yes`,`no` | `--complement`: in nondeterministic accepting SCCs with a Büchi condition, make every edge that lies on no cycle of non-accepting edges accepting (default `yes`) |
| `nac_sat_max` | number | Saturate only SCCs with at most this many states on cycles of non-accepting edges (default `8`) |
| `nac_sat_portfolio_max` | number | If saturation changed the input and the complement has at most this many states, the complement without saturation is also computed and the smaller one is kept (default `20000`; `0` turns it off) |
| `safra_sim_portfolio_max` | number | If the simulation-based pruning of Safra trees (`safra-sim`) removed a state and the complement has at most this many states, the complement without the pruning is also computed and the smaller one is kept (default `20000`; `0` turns it off) |

## Testing

Kofola includes a comprehensive test suite using the Catch2 framework to ensure the correctness of its components.

### Running Tests

To build and run the tests:

```bash
cd build
cmake .. -DBUILD_TESTS=ON
make kofola_tests
./tests/kofola_tests
```

Alternatively, use the convenience script:

```bash
./tests/run_tests.sh
```

For more details, see the [tests README](tests/README.md).

## Publications

- O. Alexaj, V. Havlena, O. Lengál, Y. Li and N. Mazzocchi. [Complementing Emerson-Lei Elevator Automata](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.CONCUR.2026.8). In *Proc. of CONCUR'26*, volume 391 of LIPIcs, pages 8:1-8:22, 2026. Schloss Dagstuhl – Leibniz-Zentrum für Informatik.
- O. Alexaj, V. Havlena, L. Holík, O. Lengál, Y. Li and N. Mazzocchi. [Kofola 1.0: A Modular Approach to ω-Regular Complementation and Inclusion Checking](https://link.springer.com/chapter/10.1007/978-3-032-32519-8_10). In *Proc. of CAV'26*, volume 16682 of LNCS, pages 181-197, 2026. Springer.
- V. Havlena, O. Lengál, Y. Li, B. Šmahlíková and A. Turrini. [Modular Mix-and-Match Complementation of Büchi Automata](https://link.springer.com/chapter/10.1007/978-3-031-30823-9_13). In *Proc. of TACAS'23*, volume 13993 of LNCS, pages 249-270, 2023. Springer.