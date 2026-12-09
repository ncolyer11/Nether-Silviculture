# Deferred Stemlight Handoff Notes (NOT IMPLEMENTED — Awaiting Cooldown)

> **Status & Warning (2026-12-08):** Stemlight (`/home/nc/dev/Stemlight`) is under active development. **Zero changes were made to Stemlight.** Everything below was observed against commit `3724334` (+ uncommitted GPU research files on 2026-12-08) and **must be re-checked and re-analysed against current `HEAD` once Stemlight development cools down** before implementing.

---

## 1. Proven Theory Ready to Port from `nether-silviculture` (NOT YET in Stemlight)

Once Stemlight is ready to un-gate **blocked blocks** and **cleared dispensers** for Crimson Pairs + Kirkwood and Exact $2^M$ BnB:

1. **Blocked blocks & three-state pinned dispensers in BnB (`Exact_BnB_Optimiser.py`) — Paper 02 §7 & App. C:**
   - Compact `_KirkwoodGridEngine` and `_LightGridEngine` to active cells $\mathcal{A}=\mathcal{G}\setminus\mathcal{B}$ ($N_{\mathrm{cell}}=LW-|\mathcal{B}|$), using `_blocked_symmetry_maps` ($G_{\mathcal{B}}$, extended to $G_{\mathcal{B},\mathrm{pin}}$ for three-state pinned dispensers $T_{\mathrm{pin}}=T_{\mathrm{pin}}^{\mathrm{unclr}}\sqcup T_{\mathrm{pin}}^{\mathrm{clr}}\sqcup T_{\mathrm{pin}}^{\mathrm{pos}}$ with variable-type set $T_{\mathrm{var}}=T_{\mathrm{pin}}^{\mathrm{pos}}\sqcup T_{\mathrm{free}}$ per Cor. 7.1).
   - Update `_most_spread_first` and `_warm_start_subsets` to accept `blocked_blocks` and `pinned`.
2. **Basic between-cycle clearing & tightened `union_clear` (`Exact_BnB_Optimiser.py`) — Paper 02 §8 & App. C:**
   - Fixed-mask `apply_cycle_clear_box` and `union_clear` are formally proved sound (once Bug S1 below is fixed).
   - **Tightening (Theorem 8.1):** Lines `866–867` in `union_clear` (`p_lb` clamping against `q_lb`) can be dropped for a strictly tighter hull (now directly verified with 0 violations in `research/cpp/verify_cleared_blocked_bnb.cpp`); with three-state pinned dispensers, apply partial `union_clear` over $T_{\mathrm{var}}=T_{\mathrm{pin}}^{\mathrm{pos}}\sqcup T_{\mathrm{free}}$.
   - **Free `pe_step_bounds` speedup (Paper 02 Prop. A.2):** Because $\min(\mathrm{hi}(q_{xe}), \rho q_{xe}) = \min(\min(1,\rho) q_{xe}, h_0)$ has derivative in $[0,1]$ for every $\rho\ge 0$, $g'(q_{xe}) = 1 - \alpha\kappa'(q_{xe}) \in [1-\alpha, 1] \ge 0$ everywhere! Thus `pe_step_bounds` in `Exact_BnB_Optimiser.py` does not need to compute or test the 4 interior kink candidates — evaluating directly at `qxe_l` (for `lo_b`) and `qxe_u` (for `hi_b`) is exact and strictly faster (the 4-kink code remains 100% sound if kept).
   - **Performance option (Paper 02 Table 5):** Stage-1-only `run_1box_ub` for the `union_clear` outer filter captured 93–99% of placement pruning on $5\times 4$/$5\times 5$ $\Fstand$ (**94–99% capture and 1.24–3.4× faster** across all $5\times 5$ benchmarks) in C++ — re-benchmark in Python/NumPy before adopting.
3. **Bone-meal self-sustainability & $M$-range pruning — Paper 02 §9 & App. C:**
   - Leaf-only BM filtering (Theorem 9.1(1)), optional $O(1)$ $\Braw^L$ BM pruner (Theorem 9.1(2)), and shared-incumbent range search across $M\in[M_{\min},M_{\max}]$ (Corollary 9.1).
4. **Exact $2^M$ BnB tightening — Paper 02 §8.1 & App. C:**
   - The $O(MK N_{\mathrm{cell}})$ **Target-Decay Exact Bound** ($U_{\mathrm{dec}}$, Proposition 8.2) cuts slack by $\sim 2.7\times$ vs. `_independent_upper_bound()` ($U_{\mathrm{ind}}$) on $5\times 5$ with 0 violations.
5. **Realistic clearing (compost, edge growth & permanent stem jamming) — Paper 01 §12.1–12.2 (incl. Remark on stem jamming), Paper 02 §10:**
   - **Interior cleared dispensers** (not 4-connected to outer edge): **pure production** ($\gamma=\gamma_{\mathrm{fin}}=0$, 0% jam, 100% foliage composted; DPE 2-inward is a net loss).
   - **Exterior 4-connected cleared dispensers**: side growth dispenser at $p_g=0.4$ every cycle, with **permanent stem jamming** when a fungus grows on cycle $c < K-1$ (`piston -> stem -> nylium -> dispenser` immovable; $\lambda_d = 0.4/9$, $Q'(t_d)=a'_d=(1-\lambda_d)a_d+\lambda_d Q(t_d)$). Beats pure production (`1.727645` vs `1.649602` fungi, `B_raw = 6.764934` vs `6.852332`, `B_prod = 5.556645` vs `5.627167`, i.e. `3.216` vs `3.411` BM/fungus on the $5\times 4, K=3$ benchmark; Pairs + Kirkwood gives `1.728830` / `6.764902` / `5.555848`). **Exact BnB with permanent stem jamming is now formally proved (Paper 02 Prop. 10.2 + App. C) and exhaustively verified (`1,271,568` checks, `0` violations) in `verify_cleared_blocked_bnb.cpp` (`ObjMode::L2A_JAM`)** using exact monotone simultaneous pair clearing, survival intervals $[a_d^L, a_d^U]$, and telescoped closed-form upper bounds on both $\Freal^{\mathrm{jam}}$ and $C_{\mathrm{comp}}^{\mathrm{jam}}$ (`73.0%` Stage-1 `u1box` pruning and `8` leaves on $5\times 5$ ctr1 $M=4, K=4$, `16.4×` faster than brute force!).
   - Exact per-cycle composting $C_{\mathrm{comp}}^{(1)} = G_{\mathrm{tot}} - F_{\mathrm{real}}$ (scaled by `get_foliage_collection_effic()`, default `0.825`) and Wald's identity $B_{\mathrm{grow}} = 2.5 F_{\mathrm{real}}$ (Paper 01 Prop. 10).
6. **Future realism & performance (NOT yet ready to port — v1.1.0–v1.3.0+):**
   - **Native C++17 CPU BnB backend (`ctypes` `.so`/`.dll`, target `v1.1.0`–`v1.3.0`):** Wrap our verified C++17 engine (`kirkwood_ibp.hpp` / `BlockedClearedGridEngine`) into a tiny pre-compiled shared library (~150 KB, zero JIT warmup, zero LLVM/PyInstaller bloat vs. Numba's ~150–250 MB) for an estimated **20×–100× CPU BnB speedup** on small grids (`N <= 25`) with guaranteed 1-to-1 parity with the verified C++ proofs.
   - 3D wart-block replacement (`PBLOCK` + coupled 2D+3D MC validation; Paper 01 §12.3, Paper 02 §10).
   - Two-stage core timing ($\gamma_c(x)$ for $4\,\mathrm{gt}\times K$ growth vs. $4\text{–}30\,\mathrm{gt}+$ piston reset; Paper 01 §12.4, Paper 02 §10).
   - Warped nylium (planned for Stemlight v1.2.0).

---

## 2. Potential Stemlight Bugs Observed at `3724334` (Re-Verify Before Fixing)

| # | File & Line (as of `3724334`) | Issue | Suggested Fix (re-verify against current HEAD) |
|---|---|---|---|
| **S1** | `src/Exact_BnB_Optimiser.py:1099–1100` | **Real soundness bug at $K \in [15, 20]$:** `fast_1box_tail_tight` gates $\rho_{\mathrm{safe}}$ contraction on `denom_ub > 1e-15` instead of end-of-tail `denom_lb > 1e-15` (explicit $2.28\times 10^{-8}$ $P_e^U$ violation reproduced). | Gate on end-of-tail `st.q_lb` factors & product `> 1e-15` (matching `research/cpp/kirkwood_ibp.hpp`), and add the `pe_step_bounds` two-branch straddle guard across `1e-15`. |
| **S2** | `src/Exact_BnB_Optimiser.py:1055–1079` | Accidental tail-order dependence (`1.14e-5` spread) from mutating `q_sub[sd]*=f0` and `qu[sd]*=f0` mid-loop (still sound). | Move `q_sub[sd]*=f0` *after* and `qu[sd]*=f0` *before* the loop (proved order-independent & strictly tighter). |
| **S3** | `src/Exact_BnB_Optimiser.py:1540,1562,1588,1622,1640,1648,1683` | When `collect_cands=True`, BnB prunes at `best_fungi - 1e-12` instead of `0.999 * best_fungi - 1e-12` (Paper 02 Thm. 7.3), risking dropping true $0.1\%$-near-optimal layouts. | Prune against `(1 - delta) * best_fungi - 1e-12` when collecting near-optima. |
| **S4** | `src/backend/symmetry.py:20–64` | `generate_transformations()` ignores `blocked_blocks` (unlike `_symmetric_views()`), can rotate dispensers onto $\mathcal{B}$, mutates while iterating, and expands all $M!$ perms. | Restrict to $G_{\mathcal{B}}$ (matching `_symmetric_views()`). |
| **S5** | `src/Fast_Dispenser_Distribution.py` (L68, L266–280, L441) | Direct API call with a dispenser on $t_d \in \mathcal{B}$ fires unconditionally with prob 1 (contradicts Java Edition `NyliumBlock.isValidBonemealTarget`). | Forbid $t_d \in \mathcal{B}$ or treat as non-firing (note `tests/test_fitness.py:24,64` currently exercises this path). |
| **S6** | `src/backend/foliage.py:182–184` | `bm_total = out.bm_for_prod + bm_for_grow` uses raw `out.bm_for_prod` rather than compost-netted `bm_for_prod`, omitting compost refund from `Net Bone Meal` in `results.py:90`. | Verify intended UI definition before changing. |
| **S7** | `src/Fast_Dispenser_Distribution.py:88–140` (Warped, v1.2.0) | Warped `twisting_chance` ignores `blocked_blocks` and applies uniformly across $\mathcal{G}$ instead of $7\times 7$ radius. | Revisit during Stemlight v1.2.0 Warped work. |
| **S8** | `src/backend/heatmaps.py:46–54` (`compute_custom_heatmap_grids`) | Updating `occ += gen_chance` *inside* `for b in range(n_blocks)` causes a single fungus's own stem to occlude its mutually-exclusive shroomlights/wart blocks (`-1.27%` wart undercount on a single isolated fungus: `62.2230` vs exact `63.0252`). | Save `free = 1.0 - occ.copy()` once before `for b in range(n_blocks)` so all 3 mutually-exclusive block types of the same fungus use the pre-fungus `free` mask (row-major `fix1` matches true random-permutation mean to `0.02%` wart / `0.14%` stem on `5×5`). |

---

## 3. Canonical Reference Implementations in `nether-silviculture`
- [`foundations/notation_and_axioms.tex`](../foundations/notation_and_axioms.tex) & [`shared/tex/notation_macros.tex`](../shared/tex/notation_macros.tex)
- [`papers/01_dispenser_correlation_error/dispenser_correlation_error.pdf`](../papers/01_dispenser_correlation_error/dispenser_correlation_error.pdf) (§§10–12)
- [`papers/02_firing_order_pruning/firing_order_pruning.pdf`](../papers/02_firing_order_pruning/firing_order_pruning.pdf) (§§7–10 & Appendix C)
- [`research/cpp/kirkwood_ibp.hpp`](../research/cpp/kirkwood_ibp.hpp), [`research/cpp/verify_cleared_blocked_model.cpp`](../research/cpp/verify_cleared_blocked_model.cpp), [`research/cpp/verify_cleared_blocked_bnb.cpp`](../research/cpp/verify_cleared_blocked_bnb.cpp)
