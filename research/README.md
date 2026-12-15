# Research Code, Verification & Reproducibility Map

Every empirical table, bound check, tree trace, and mathematical claim across both papers maps directly to reproducible code here (`g++ -O3 -std=c++17 -pthread` or `make research`).

## C++17 Verification Harnesses (`cpp/`)

- **`kirkwood_ibp.hpp`** — Shared single-source implementations of *Light*, *Pairs $+$ Kirkwood*, *Exact $2^M$*, $D_4/D_2$ symmetry canonicalisation, $\mathrm{Step}_d$ interval box propagation, Fast 1-Box Filter, $2^R$ Subset-DP, and Pair-Split bounds.
- **`verify_paper01_correlation.cpp`** — Reproduces **Paper 01** (`dispenser_correlation_kirkwood.pdf`):
  - Table 1 (`K=1..5` central $5\times 5$ dispenser + $4\mathrm{M}$-trial Monte Carlo game simulator)
  - Section 4 $4\times 4$ exhaustive $2^{16}$ state-space check against Exact $2^M$ set recursion ($< 10^{-14}$ error)
  - Section 5 multi-dispenser table (7 layouts up to $9\times 9$ + $2\mathrm{M}$-trial Monte Carlo + $2\times 2$ bone meal comparison)
  - Sections 7–8 Worked Examples A and B (per-cycle traces + totals + $4\mathrm{M}$-trial Monte Carlo)
  - Pass `--quick` for $200\mathrm{k}$ MC trials (`make verify` default).
- **`recalc_kirkwood_all.cpp`** — Reproduces **Paper 02** Table 1 ($\Delta_{\mathrm{global}}$, passing $F_{\mathrm{lex}}+\Delta_{\mathrm{global}}$, oracle-gap counts, $10\%$ band count, clump `A--F`, global optimum `1--6`) across all canonical $5\times 5$ layouts ($M=2\dots 6, K=5$; `--quick` checks $M=2\dots 4$).
- **`verify_bounds_soundness.cpp`** — Reproduces **Paper 02** Figure 1(a) clump 1-Box bound ($U=2.0800$), Table 2 & Figure 5 worked-example convergence ($h=0\dots 5$), and exhaustively checks **Theorem 1 / Proposition 3** soundness (`0` violations across all $8{,}848$ canonical sets and $859{,}676$ permutations for $M=2\dots 5, K=5$; `--quick` checks $M=2\dots 4$).
- **`bench_m6_complete.cpp`** — Reproduces **Paper 02** Table 3 and Figure 6 Branch-and-Bound benchmarks (`M=3\dots 6`, `K=4,5`, visited nodes, BnB leaves, surviving leaves, seed evals, runtime). Supports optional CLI `M K threads` (e.g. `./bin/bench_m6_complete 5 5 1` for single-core $M=5$).
- **`verify_remaining_paper.cpp` & `check_optima_agreement.cpp`** — Reproduce **Paper 02 Appendix B** comparing *Light* vs *Pairs $+$ Kirkwood* vs *Exact $2^M$* across $4\times 3$ (including the $M=3, K=4$ counterexample), $4\times 4$, and $5\times 5$.
- **`export_4x3_m3_k1.cpp`** — Exports the live Branch-and-Bound search tree trace [`python/data/m3_4x3_k1_trace.json`](python/data/m3_4x3_k1_trace.json).
- **`verify_cleared_blocked_model.cpp`** — Reproduces the **Paper 01** cleared-dispenser and blocked-block extension tables:
  - Test (a): Exact $2^M$ set recursion vs. full $2^{|\mathcal{A}|}$ state-space Markov chain DP across 12 blocked/cleared configs (`< 5e-14` error) + conservation identity check.
  - Test (b): Pairs $+$ Kirkwood and Light exactness regimes under clearing (`M=1`, `dist>=3`, `M=2` with $t_1 \in C_{\mathrm{clr}}$, `PRE_FIRE` all).
  - Test (c): Large-$K$ Kirkwood drift stress test ($K \in \{1,2,3,5,10,20\}$ up to $9\times 9$ 10-dispenser MC).
  - Test (d): $5\times 4$ cleared-dispenser worked benchmark (`this benefits from a cleared dispenser.yaml`) with Exact $2^M$, MC, Kirkwood, Light, and Level 2a $B_{\mathrm{prod}}$ / $B_{\mathrm{net}}$ (Variants A & B).
  - Test (e): Exhaustive optimum-ranking agreement on $4\times 3$ ($M=3, K \in \{3,4\}$) across all placements, cleared masks, and firing orders.
  - Pass `--quick` for fast CI/verification (`make verify` default, `< 5s`).
- **`verify_cleared_blocked_bnb.cpp`** — Reproduces the **Paper 02** cleared-dispenser and blocked-block BnB soundness & benchmark suite:
  - Part 1: Dedicated regression suite verifying Bugs C1 (`eval_g` tiny-$Q$ point-box), C2 (`pe_step_bounds` `1e-15` straddle guard), and A4 (`denom_lb` guard in $K \in [15, 22]$ real trajectories) with `0` violations.
  - Part 2: Exhaustive componentwise box-enclosure and objective soundness across 44 blocked/cleared `(grid, B, M, K)` configs (5.87M checks across Stages 1–3, fixed-mask & `union_clear`, $F_{\mathrm{stand}}$ & Level 2a $F_{\mathrm{real}}$).
  - Part 3: End-to-end BnB (`u1box`, `ufull`, `no-union`) vs. Brute Force verification and pruning benchmarks.
  - Pass `--quick` for fast CI/verification (`make verify` default, `< 5s`).

## Figures & Animations (`python/` & LaTeX TikZ)

- **`python/make_4x3_m3_k1_tree.py`** — Renders [`shared/figures/bnb_full_tree_4x3_M3_K1.png`](../shared/figures/bnb_full_tree_4x3_M3_K1.png) from `python/data/m3_4x3_k1_trace.json` via `libcairo.so.2`.
- **`python/manim_bnb_4x3_M3_K1.py`** — Renders the `1080p60` Branch-and-Bound tree animation [`shared/figures/bnb_animation_4x3_M3_K1.mp4`](../shared/figures/bnb_animation_4x3_M3_K1.mp4) using Manim Community v0.22+ (`BnBSearchTreeScene`).
- **`python/render_minimal_bnb_video.py`** — Standalone Cairo/FFmpeg script that generated the earlier backup animation [`shared/figures/bnb_animation_4x3_M3_K1_cairo_backup.mp4`](../shared/figures/bnb_animation_4x3_M3_K1_cairo_backup.mp4).
- **LaTeX TikZ / pgfplots Figures** — Figures in [`optimal_placement_pruning.tex`](../papers/02_optimal_placement_pruning/optimal_placement_pruning.tex) and [`fig_pair_coupling_standalone.tex`](../shared/figures/fig_pair_coupling_standalone.tex) are compiled directly inside LaTeX from the verified outputs above.
- **Paper 01 Code Excerpt** — [`papers/01_dispenser_correlation_kirkwood/`](../papers/01_dispenser_correlation_kirkwood/) includes `stemlight_crimson_excerpt.py`, `gen_code_tex.py`, and `lightclean.py` alongside pre-existing static PDFs `fig_single.pdf`, `fig_sets.pdf`, `fig_exA.pdf`, `fig_exB.pdf`.
