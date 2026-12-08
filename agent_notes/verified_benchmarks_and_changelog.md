# Verified Benchmarks, C++ Bug Fixes & Verification Changelog

**Last updated:** 2026-12-08  
**Environment:** Linux, `g++ -O3 -std=c++17 -pthread`, **6 CPU cores** (`nproc = 6`).  
**Status:** All fixes, promoted harnesses, and updated tables/figures below are **fully applied and verified** in `research/cpp/`, `Makefile`, `research/README.md`, Paper 01 (§§10–11), and Paper 02 (§6 Table 3 / Fig. 6, §§7–9, Appendix C). Reproduce anytime via `make all && make verify` (or full runs of `./research/cpp/bin/bench_m6_complete`, `verify_cleared_blocked_model`, `verify_cleared_blocked_bnb`).

---

## 1. Summary of C++ Bug Fixes & Repo Audit

| File | Bug / Issue | Root Cause & Exact Fix Applied | Verification |
|---|---|---|---|
| [kirkwood_ibp.hpp](file:///home/nc/dev/nether-silviculture/research/cpp/kirkwood_ibp.hpp) | **Bug C1** (`eval_g` L304–308) | `eval_g` returned `kap = min(qxe, qxd, qed)` (`hi`) when `qx/qte/qtd <= 1e-15`, disagreeing with `eval_kirkwood` (`kap_raw = 0.0 -> kap = lo`). Fixed `eval_g` to dispatch to `eval_g_zero` (`qxe - alpha * lo`) when any marginal `<= 1e-15`. | Point-box at $Q(x)=5\times 10^{-16}$: `true = 2.000000e-16`, `box = [2.000000e-16, 2.000000e-16]` (**0 violations**). |
| [kirkwood_ibp.hpp](file:///home/nc/dev/nether-silviculture/research/cpp/kirkwood_ibp.hpp) | **Bug C2** (`pe_step_bounds` L314–344) | Missing straddle guard when `[Q_lb, Q_ub]` straddles `1e-15` broke **both** `hi_b` (missed upward jump to `kap_raw = 0` at `<= 1e-15`) and `lo_b` (missed downward drop to `kap_raw = ratio` at `> 1e-15`). Partitioned box into $D_0$ (`has_zero`) and $D_+$ (`has_ratio`, lower-clamping marginals at `max(q_l, 1e-15)` in `eval_g_ratio`) and took `max`/`min` across active branches. Fast path (`!has_zero`) adds zero overhead in normal regimes. | 50,000 random straddling boxes ($\sim 10^6$ valid points) in standalone test + 20,000 in Harness 2 Part 1: **0 violations**. |
| [kirkwood_ibp.hpp](file:///home/nc/dev/nether-silviculture/research/cpp/kirkwood_ibp.hpp) | **Bug A4** (`fast_1box_tail_tight` L500) | Gated $\rho_{\mathrm{safe}}$ contraction on `denom_ub = B.Q_ub[x]*B.Q_ub[te]*B.Q_ub[td] > 1e-15` instead of lower bound. Fixed to gate on end-of-tail lower bounds `st.Q_lb[x] > 1e-15 && st.Q_lb[te] > 1e-15 && st.Q_lb[td] > 1e-15 && (st.Q_lb[x]*st.Q_lb[te]*st.Q_lb[td] > 1e-15)` (using already-computed `st.Q_lb`, since within-cycle monotonicity guarantees $Q^{\mathrm{bef}\;d}(y) \ge Q_{\mathrm{end}}(y) \ge \mathrm{st}.Q^L(y)$, which is strictly sounder than pre-tail `B.Q_lb`). | Synthetic Bug A4 counterexample + real $3\times 3$ cleared trajectory $K \in \{15,16,18,20,22\}$ (`min(Q[3]*Q[1]*Q[4]) = 4.822e-39`, `min(Q) = 6.093e-21`, 960 checks): **0 violations**. |
| [kirkwood_ibp.hpp](file:///home/nc/dev/nether-silviculture/research/cpp/kirkwood_ibp.hpp) | General-kernel hardenings (L466, L585, L620) | Replaced `prod_all / (1.0 - s)` (which hits `0/0 = NaN` if any $s = 1$) with $O(R)$ stack prefix/suffix products `pref[i] * suff[i]`; replaced `S_CELL[S[u]][S[v]]` with `std::max(S_CELL[S[u]][S[v]], S_CELL[S[v]][S[u]])` in both Pair-Split functions. | Verified identical Table 2 / Fig. 5 bounds & `0` violations across `verify_bounds_soundness` ($M=2\dots 5, K=5$). |
| [bench_m6_complete.cpp](file:///home/nc/dev/nether-silviculture/research/cpp/bench_m6_complete.cpp) | **Critical DFS Row-Swap Bug** (L106–108) | Swapping `arr[k]` and `arr[j]` at depth $k \ge 1$ without swapping `nxt.P_lb[k] <-> nxt.P_lb[j]` and `nxt.P_ub[k] <-> nxt.P_ub[j]` corrupted `BoxState` pair rows before `exact_step_box`, silently over-pruning valid leaves (including optimal leaves!). Added the `j != k` row swap on `nxt.P_lb` and `nxt.P_ub`. | Re-ran all Paper 02 Table 3 rows below; all optimal leaves now survive (e.g., $M=6$: `3 -> 12` surviving leaves). |
| [export_4x3_m3_k1.cpp](file:///home/nc/dev/nether-silviculture/research/cpp/export_4x3_m3_k1.cpp) | Latent DFS row-swap & `pe_step_bounds` straddle guard | Had the same missing `P_lb`/`P_ub` row swap at L235 and lacked the `pe_step_bounds` straddle guard at L84–108. Fixed both. **JSON Trace Impact: NONE** (`diff -u` and `git diff` confirm [m3_4x3_k1_trace.json](file:///home/nc/dev/nether-silviculture/research/python/data/m3_4x3_k1_trace.json) is **byte-for-byte identical**: `total_nodes=245, d0_open=43, d0_pruned=17, d1_open=28, d1_pruned=101, leaves=56, opt_cnt=1, best=0.864391`). Why unchanged? Because for $M=3$, `init_st` at $k=0$ is uniform `1.0`, and at $k=1$, `k+1 >= M-1` evaluates `eval_kirkwood(arr)` directly without using `nxt`. **`make_4x3_m3_k1_tree.py` does NOT need re-running.** | `diff -u` returned 0 bytes diff. |
| Other `research/cpp/*.cpp` | Full audit (`recalc_kirkwood_all`, `verify_bounds_soundness`, `verify_paper01_correlation`, `verify_remaining_paper`, `check_optima_agreement`) | Audited all 5 remaining files: none perform DFS permutation swapping on `BoxState`; no latent row-swap bugs present. | `make verify` passes cleanly. |

---

## 2. Updated Paper 02 Table 3 & Figure 6 Benchmarks (`bench_m6_complete`)

Executed sequentially on 6 cores (`nproc = 6`) with zero CPU contention.

### Table 3 Exact Before vs. After Comparison ($5\times 5$ Crimson, Uncleared)

| Row ($M, K$, cores) | Version | Canon. Sets | Entered ($h=0$) | Visited Nodes | BnB Leaves (Surv.) | Seed Evals (Lex + 2-opt) | Total Full Evals (vs. BF) | Optimal $F^*$ | Time |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **$M=3, K=5$ (1c)** | Before (paper) | 319 | 1 (0.31%) | 328 | 6 (6) | 820 (319 + 501) | 826 (vs. 1,914) | `1.818457` | 0.029s |
| **$M=3, K=5$ (1c)** | **After (fixed)** | 319 | 1 (0.31%) | **328** | **6 (6)** | 820 (319 + 501) | **826** (vs. 1,914) | `1.818457` | **0.021s** |
| **$M=4, K=5$ (1c)** | Before (paper) | 1,666 | 51 (3.06%) | 1,906 | 24 (24) | 2,776 (1,666 + 1,110) | 2,800 (vs. 39,984) | `2.032972` | 1.22s |
| **$M=4, K=5$ (1c)** | **After (fixed)** | 1,666 | 51 (3.06%) | **1,906** | **24 (24)** | 2,776 (1,666 + 1,110) | **2,800** (vs. 39,984) | `2.032972` | **0.727s** |
| **$M=5, K=5$ (1c)** | Before (caption) | 6,814 | 3,200 (46.96%) | 30,389 | 118 (18) | 8,894 (6,814 + 2,080) | 9,012 (vs. 817,680) | `2.145969` | 37.60s |
| **$M=5, K=5$ (1c)** | **After (fixed)** | 6,814 | 3,200 (46.96%) | **30,566** | **262 (20)** | 8,894 (6,814 + 2,080) | **9,156** (vs. 817,680) | `2.145969` | **28.04s** |
| **$M=5, K=5$ (6c)** | Before (paper) | 6,814 | 3,200 (46.96%) | 30,389 | 118 (18) | 8,894 (6,814 + 2,080) | 9,012 (vs. 817,680) | `2.145969` | 11.09s |
| **$M=5, K=5$ (6c)** | **After (fixed)** | 6,814 | 3,200 (46.96%) | **30,566** | **262 (20)** | 8,894 (6,814 + 2,080) | **9,156** (vs. 817,680) | `2.145969` | **6.60s** (`4.25x`) |
| **$M=6, K=5$ (6c)** | Before (paper) | 22,475 | 18,524 (82.42%) | 405,900 | 654 (3) | 25,835 (22,475 + 3,360) | 26,489 (vs. 16,182,000) | `2.243726` | 221.8s |
| **$M=6, K=5$ (6c)** | **After (fixed)** | 22,475 | 18,524 (82.42%) | **422,675** | **1,736 (12)** | 25,835 (22,475 + 3,360) | **27,571** (vs. 16,182,000) | `2.243726` | **159.1s** |
| **$M=6, K=4$ (6c)** | Before (paper) | 22,475 | 18,568 (82.62%) | 408,538 | 670 (3) | 25,820 (22,475 + 3,345) | 26,490 (vs. 16,182,000) | `2.237965` | 179.2s |
| **$M=6, K=4$ (6c)** | **After (fixed)** | 22,475 | 18,568 (82.62%) | **425,612** | **1,784 (12)** | 25,820 (22,475 + 3,345) | **27,604** (vs. 16,182,000) | `2.237965` | **112.0s** |

### Updated Prose / Reduction Ratios for Paper 02 Section 5 (L379) & Table 3 Caption (L394)
- **$M=6, K=5$:**
  - Visited nodes: `405,900 -> 422,675` (`+4.13%`)
  - BnB leaf evals: `654 -> 1,736` (`2.65x`), surviving leaves: `3 -> 12` (all 12 tied optimal schedules now survive!)
  - Total full evals: `26,489 -> 27,571` (`25,835` warm-start seed + `1,736` BnB leaves)
  - Inside-tree leaf reduction vs. $16{,}182{,}000$ brute force: **`9.32 × 10^3×`** (was `2.47 × 10^4×`)
  - Overall simulation reduction vs. brute force: **`587×`** (was `611×`)
  - Surviving-leaves range across $M=3\dots 6$: **`6–24`** (specifically `6, 24, 20, 12, 12`; was `3–18` / `3–24`)
- **$M=5, K=5$ single-core vs. 6-core caption:** `28.04s` (1c) vs. `6.60s` (6c) = **`4.25×` speedup** (was `37.60s` / `11.09s` = `3.4×`).

### Updated Figure 6 (`fig:bnb_scale`) Exact Coordinates

| Bar Series | `M=3 (K=5)` | `M=4 (K=5)` | `M=5 (K=5)` | `M=6 (K=4)` | `M=6 (K=5)` |
|---|---:|---:|---:|---:|---:|
| **Brute-force** | `1914` `[1,914]` | `39984` `[40.0k]` | `817680` `[818k]` | `16182000` `[16.2M]` | `16182000` `[16.2M]` |
| **BnB nodes** | `328` `[328]` | `1906` `[1,906]` | `30566` `[30.6k]` | `425612` `[426k]` | `422675` `[423k]` |
| **Seed+BnB evals** | `826` `[826]` | `2800` `[2,800]` | `9156` `[9,156]` | `27604` `[27.6k]` | `27571` `[27.6k]` |
| **BnB leaf evals** | `6` `[6]` | `24` `[24]` | `262` `[262]` | `1784` `[1,784]` | `1736` `[1,736]` |

### Optimal Orders Confirmed Unchanged
- `M=3, K=5`: `(0,1)(2,4)(3,1)`, $F^* = 1.818457$
- `M=4, K=5`: `(0,0)(0,3)(3,1)(3,4)`, $F^* = 2.032972$
- `M=5, K=5`: `(0,0)(3,1)(3,4)(0,3)(4,2)`, $F^* = 2.145969$
- `M=6, K=4`: `(0,0)(3,3)(3,0)(4,2)(0,3)(2,4)`, $F^* = 2.237965$
- `M=6, K=5`: `(0,0)(3,3)(3,0)(4,2)(0,3)(2,4)`, $F^* = 2.243726$

---

## 3. Paper 02 Table 2, Figure 1(a), Figure 5 & Exhaustive Soundness (`verify_bounds_soundness`)

All values remain **100% unchanged** after fixing Bugs A4, C1, C2 and the prefix/suffix product:
- **Figure 1(a) Clump A--F 1-Box IBP:** `U = 2.080038`
- **Table 2 / Figure 5 (`M=6` opt, $F^* = 2.243726$):**
  - `h=0`: 1-Box `2.661856`, Subset-DP `2.525554`, 1-Pair Split `2.468901`
  - `h=1`: 1-Box `2.630914`, Subset-DP `2.510290`, 1-Pair Split `2.455953`
  - `h=2`: 1-Box `2.535645`, Subset-DP `2.293961`, 1-Pair Split `2.272398`
  - `h=3`: 1-Box `2.439233`, Subset-DP `2.269101`, 1-Pair Split `2.247646`
  - `h=4`: 1-Box `2.379428`, Subset-DP `2.260125`, 1-Pair Split `2.243726`
  - `h=5`: Exact `2.243726`
- **Exhaustive Soundness ($M=2\dots 5, K=5$):** **8,848 canonical sets, 859,676 permutations, 0 violations** (`21.25s` total on 6 cores).

---

## 4. Paper 01 Worked Example Table (d) — Exact Verified Variant A & B Numbers

Promoted [verify_cleared_blocked_model.cpp](file:///home/nc/dev/nether-silviculture/research/cpp/verify_cleared_blocked_model.cpp) (`40.15s` full, `0.97s` `--quick`) fixes Table (d)'s `B_prod` vs. `B_net` labels and exact Variant A compost ($C_{\mathrm{comp}}^{(1)} = G_{\mathrm{tot}} - F_{\mathrm{real}} = 9 F_{\mathrm{gen}} - F_{\mathrm{real}}$, including both inter-cycle and final-cycle ungrown cleared fungi on `(3,3)`):

**Setup:** $5\times 4$ Crimson, $M=4$, $K=3$, unblocked, order `(3,3) -> (0,3) -> (4,0) -> (1,1)` (`(3,3)` is an edge cell with $\gamma((3,3)) = \gamma_{\mathrm{fin}}((3,3)) = 0.4$; compost $\eta_{\mathrm{col}} = 0.825$, `FOLIAGE_PER_BM = 133/13`; $B_{\mathrm{grow}} = 2.5 F_{\mathrm{real}}$; $B_{\mathrm{net}}^{(\theta)} = B_{\mathrm{prod}}^{(\theta)} + 2.5 F_{\mathrm{real}}$).

| Config | Model | $F_{\mathrm{stand}}$ (rel err) | $\Phi_{\mathrm{clr}}$ | $F_{\mathrm{gen}}$ | $F_{\mathrm{real}}$ | $B_{\mathrm{raw}}$ | $B_{\mathrm{prod}}^{\mathrm{std}}$ | $B_{\mathrm{prod}}^{(0)}$ (Var B) | $B_{\mathrm{prod}}^{(1)}$ (Var A) | $B_{\mathrm{net}}^{(0)}$ (Var B) | $B_{\mathrm{net}}^{(1)}$ (Var A) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`(3,3)` UNCLEARED** | **Exact $2^M$** | **1.607962** (`+0.000%`) | 0.000000 | 1.607962 | 1.607962 | 5.311665 | 4.274348 | 4.274348 | 4.274348 | 8.294253 | 8.294253 |
| | MC (2M) | 1.608318 (`+0.022%`) | 0.000000 | 1.608318 | 1.608318 | 5.312288 | 4.274741 | 4.274741 | 4.274741 | 8.295537 | 8.295537 |
| | **Kirkwood** | **1.607573** (`-0.024%`) | 0.000000 | 1.607573 | 1.607573 | 5.311676 | 4.274610 | 4.274610 | 4.274610 | 8.293543 | 8.293543 |
| | Light | 1.639316 (`+1.950%`) | 0.000000 | 1.639316 | 1.639316 | 5.303931 | 4.246387 | 4.246387 | 4.246387 | 8.344677 | 8.344677 |
| **`(3,3)` CLEARED** | **Exact $2^M$** | **1.722477** (`+0.000%`) | **1.340495** | **1.871421** | **1.738329** | **6.852332** | 5.741140 | **5.645054** | **5.634322** | **9.990877** | **9.980145** |
| | MC (2M) | 1.722488 (`+0.001%`) | 1.340394 | 1.871421 | 1.738319 | 6.853198 | 5.741999 | 5.645920 | 5.635187 | 9.991718 | 9.980985 |
| | **Kirkwood** | **1.722254** (`-0.013%`) | **1.340495** | **1.871198** | **1.738106** | **6.852332** | 5.741284 | **5.645198** | **5.634466** | **9.990463** | **9.979731** |
| | Light | 1.742230 (`+1.147%`) | 1.340910 | 1.891220 | 1.758101 | 6.846683 | 5.722748 | 5.626633 | 5.615898 | 10.021885 | 10.011150 |

- All Test (a) exactness checks pass (`max |Exact 2^M - Full DP| = 4.796e-14`, `max conservation = 3.464e-14`), all 18 Test (b) exactness regimes pass (`< 1e-13`), and all 20/20 Test (e) optimum-ranking slots agree between Pairs + Kirkwood and Exact $2^M$.

---

## 5. Promoted Cleared/Blocked BnB Harness (`verify_cleared_blocked_bnb`) & `make verify`

Promoted [verify_cleared_blocked_bnb.cpp](file:///home/nc/dev/nether-silviculture/research/cpp/verify_cleared_blocked_bnb.cpp) (`152.23s` full, `2.95s` `--quick`) with Bugs C1, C2, and A4 fixed plus dedicated Part 1 regressions:
- **Part 1 (Regression Suite — Bugs C1, C2, A4 & $K \in [15, 22]$):**
  - `Reg 1a` (Bug C1 point-box $Q = 5\times 10^{-16}$): `true = 2.000000e-16`, `box = [2.000000e-16, 2.000000e-16]` — **PASS**
  - `Reg 1b` (Bug C2 straddle guard): `20,000` random straddling boxes across `1e-15` — **0 violations, PASS**
  - `Reg 1c` (Bug A4 synthetic + real $3\times 3$ trajectory $S=\{0,1,4\}, K \in \{15,16,18,20,22\}$, all masks, fixed & `union_clear`, Stages 1–2): `960` trajectory checks, reaching `min(Q[3]*Q[1]*Q[4]) = 4.822e-39` and `min(Q) = 6.093e-21` — **0 violations, PASS**
- **Part 2 (Exhaustive Componentwise Enclosure):** All 44 `(grid, B, M, K)` configurations — **5,874,368 box checks, 0 violations**.
- **Part 3 (End-to-End BnB vs. Brute Force):** All 13 benchmarks (`u1box`, `ufull`, `no-union` vs. BF) — **0 mismatches** (`|BnB - BF| <= 4.44e-16`).
- **`make verify`:** Compiles all 9 C++17 binaries cleanly and runs all verification suites including `verify_cleared_blocked_model --quick` (`0.97s`) and `verify_cleared_blocked_bnb --quick` (updated to directly test tightened $\widetilde{\mathrm{Clear}}_{\cup}^{\mathrm{box}}$ without redundant $P^L$ clamps; `0` violations) — **exits 0**.
- **Three-way Peer Review & Visual PDF Audit (2026-12-08, all resolved):** Full math/mechanics audit of Foundations + Paper 01, BnB proof + C++ + cross-paper audit of Paper 02, and 47-page 130-DPI visual PDF layout audit all completed and resolved. Notable corrections: fixed Paper 01 §11.1 third-order Kirkwood sign `(1 + 2p_xp_1p_2)^9 > 1`, exact 6-d.p. stem-jamming numbers (`1.727645 / 6.764934 / 5.556645`), and `MC-170858` wart-replacement drop caveat; proved global monotonicity $g'(q_{xe})\in[1-\alpha,1]\ge 0$ in Paper 02 Prop. A.2 and redrew Figure 7; added Appendix C proof of partial `union_clear` under pinned dispensers; clarified 3-way Fréchet consistency in Prop. A.1; fixed Figure 4 label collisions, Figure 5 legend overlap, Table 5 spacing, Foundations Table 1 badness, and all Page-1/margin overflows. All three PDFs (`4 + 19 + 24 = 47` pages) now compile with **0 LaTeX warnings, 0 undefined references, and 0 overfull/underfull `\hbox`es**.
