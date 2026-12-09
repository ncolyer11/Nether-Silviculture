# Changelog — Nether Silviculture

Chronological record of mathematical formulations, theorems, algorithmic optimisations, soundness bug fixes, and paper revisions across `foundations/`, `papers/01_dispenser_correlation_error/`, `papers/02_firing_order_pruning/`, and `research/cpp/`.

---

## 2026-12-08 / 2026-12-09 — Blocked Blocks, Clearing Pistons, Realism, Stem Jamming & BnB Speedups

### Unified Foundations & Shared Macros
- Created single-source-of-truth LaTeX macros in `shared/tex/notation_macros.tex` (`\Grid, \Blocked, \Active, \Ncell, \Gsym, \Gblk, \Tcan, \Cclr, \Fstand, \Fgen, \Freal, \Phiclr, \Braw, \Bcomp, \Bprod, \Bgrow, \Bnet, \etacol, \betaBM, \UClr`) wired through `Makefile` (`TEXINPUTS`).
- Synced `foundations/notation_and_axioms.tex` (4 pp.) and `foundations/research_roadmap.md` with all new symbols (`T_pin`, `G_{B,pin}`, `C_comp^{(theta)}`, `phi_comp`, `a_d`, `beta_BM`) and updated Paper 01/02 cross-references.

### Paper 01 — Dispenser Correlation Error (`dispenser_correlation_error.tex`, 19 pp.)
- **Subtitle & Scope Polish:** Added subtitle (*Exact set-emptiness recursion, blocked blocks, clearing pistons, and realistic foliage accounting*), standardised legacy uncorrelated model naming to `Light`, and clarified crimson fungi probability (`11/99 = 1/9`).
- **§10 Static Blocked Blocks:** Formalised static blocked cells $\mathcal{B}\subset\mathcal{G}$ under Java Edition lost-draw semantics ($p_d(b)=0$, no reroll or occlusion, $T\subseteq\mathcal{A}=\mathcal{G}\setminus\mathcal{B}$), proving complete decoupling from $\mathcal{A}$ and preservation of Exact $2^M$ and Pairs $+$ Kirkwood exactness regimes (Prop. 7).
- **§11 Basic Between-Cycle Clearing:** Formalised deterministic between-cycle target clearing $C_{\mathrm{clr}}\subseteq T$ ($c=0,\dots,K-2$) with exact set-recursion mapping $Q'(S)=Q(S\setminus C_{\mathrm{clr}})$ and zero-closure-error Pairs $+$ Kirkwood reset (Prop. 8, exact in 6 regimes; $\le 0.011\%$ max error at $K=20$). Proved exact total-foliage conservation $G_{\mathrm{tot}}(x)=f_{\mathrm{stand}}(x)+G_{\mathrm{clr}}(x)$ (Prop. 9), added Worked Example C ($5\times 4, M=4, K=3$), and verified 20/20 (100%) Pairs $+$ Kirkwood vs. Exact $2^M$ optimum-ranking agreement (vs. 5/20 errors for `Light`).
- **§12 Advanced Realism:**
  - **§12.1 Composting:** Exact Java Edition composter rates (`133/13` foliage per BM, `137/17` wart blocks per BM), collection efficiency $\eta_{\mathrm{col}}$ (82.5% default), and $\theta\in\{0,1\}$ foliage-partition composting ($C_{\mathrm{comp}}^{(\theta)}$, $\phi_{\mathrm{comp}}(x)$).
  - **§12.2 Edge Growth, Wald's Identity & Permanent Stem Jamming:** Formulated position-dependent growth weights $\gamma(x),\gamma_{\mathrm{fin}}(x)$ (0.4 on 4-connected exterior edges, 0 interior), proved Wald's identity $B_{\mathrm{grow}}=2.5 F_{\mathrm{real}}$ (Prop. 10) with Java Edition sequential tile-tick caveat for $n_g\ge 2$, and analysed **permanent stem jamming** on exterior cleared dispensers (`piston -> stem -> nylium -> dispenser` immovable; $\lambda_d=0.4/9$, unjammed survival recursion $a'_d=(1-\lambda_d)a_d+\lambda_d Q(t_d)$) vs. **pure-production interior cleared dispensers** (showing DPE 2-inward and interior blocked-cell sacrifice are net losses).
  - **§12.3 3D Wart-Block Replacement:** Formulated stochastic dynamic blocking $\mathcal{B}^{(c+1)}$, exact crimson/warped vegetation weights (`87/11/1` crimson, `85/13/1/1` warped), root-only replacement protection for both fungus species, nearby wart-block jamming of cleared dispensers (including interior pure-production ones when holding air/roots and not `block 36`), `MC-170858` drop caveat, base-layer VRM exclusion (nylium at $y_{\mathrm{plat}}$), and mean-field `PBLOCK` bridge referencing precomputed analytical $y_{\mathrm{plat}}+1$ heatmaps (`Nether-Tree-Index-and-Heatmaps`, $\sum_y\pi_u(y)\approx 0.660$, $\max_y\pi_u(y)\approx 0.0413$, to be formalised in Paper 03).
  - **§12.4 Two-Stage Core Timing:** Formulated Stage 1 ($4\,\mathrm{gt}\times K$ growth) vs. Stage 2 ($4\text{–}30\,\mathrm{gt}+$ piston reset) timing via cycle-indexed $\gamma_c(x)$.
- **Peer-Review Corrections:** Fixed §11.1 third-order Kirkwood defect sign to $(1+2p_x p_1 p_2)^9 > 1$, corrected 6th-decimal exact stem-jamming values in Remark 1 (`1.727645 / 6.764934 / 5.556645`), qualified `0.16%` Kirkwood ceiling ($\le 0.22\%$ on exhaustive $4\times 3$), and resolved all LaTeX formatting issues (0 warnings/overfulls).

### Paper 02 — Guaranteed Optimal Dispenser Placement & Firing-Order Pruning (`firing_order_pruning.tex`, 26 pp.)
- **Bound & Speedup Breakthroughs Discovered:**
  - **Global monotonicity of $P_e'(x)$ in $q_{xe}$ (Prop. A.2 & Fig. 7):** Proved $\min(\mathrm{hi}(q_{xe}),\rho q_{xe})=\min(\min(1,\rho)q_{xe},h_0)$ has slope in $[0,1]$ for every $\rho\ge 0$, implying $\kappa'(q_{xe})\in[0,1]$ and $g'(q_{xe})\in[1-\alpha,1]\ge 0$ everywhere. Eliminates the 4 interior kink evaluations in `pe_step_bounds` (exact extrema always sit at endpoints $P_e^L, P_e^U$).
  - **Tightened probability-manifold `union_clear` ($\widetilde{\mathrm{Clear}}_{\cup}^{\mathrm{box}}$, Thm. 8.1):** Proved monotonicity of clearing on $\mathcal{V}$ makes the uncoupled $P^L$-clamps redundant, yielding a strictly tighter sound hull over all $2^M$ cleared masks; extended to **partial `union_clear` under pinned dispensers**.
  - **Stage-1-only `union_clear` (`u1box`, Table 5):** Captures 93–99% of full `ufull` placement pruning on $5\times 4$/$5\times 5$ $F_{\mathrm{stand}}$ (94–99% and **1.24–3.4× faster** on $5\times 5$).
  - **Target-Decay Exact Bound ($U_{\mathrm{dec}}$, Prop. 8.2):** $O(MK N_{\mathrm{cell}})$ bound for Exact $2^M$ BnB tracking $(1-s_0)^c$ target decay, cutting bound slack by **~2.7×** vs. independent bound $U_{\mathrm{ind}}$ (also extending directly to permanent stem jamming via Prop. 10.2 for both Exact $2^M$ and Light); plus Exact Fréchet-Box IBP.
  - **Telescoped Permanent Stem-Jamming BnB Bounds (Prop. 10.2 & App. C):** Proved exact monotone simultaneous pair clearing $\mathrm{Clear}_{\Cclr}^{\mathrm{jam}}$ (algebraically identical to sequential single-target clearing on reachable states where $P_e(t_d)\le\min(a_d Q(t_e),a_e Q(t_d))$), survival intervals $[a_d^L, a_d^U]$, full + pinned partial `union_clear`, and exact telescoped closed-form upper bounds on both $F_{\mathrm{real}}^{\mathrm{jam}}$ and $C_{\mathrm{comp}}^{\mathrm{jam}}$ (zero $a_d$-wrapping and zero uncleared+cleared double-counting—lifting Stage-1 `u1box` pruning to **73.0%** and cutting $5\times 5$ centre-blocked $M=4,K=4$ BnB to **8 leaves**, **16.4× faster** than brute force).
- **New Sections & Proofs:**
  - **§7 Static Blocked Blocks & Three-State Pinned Dispensers:** Restricted symmetry $G_{\mathcal{B}}$, Burnside transversal, canonical masks & stabilisers (Thm. 7.1), compacted active-cell engine + 4 floating-point guards (Prop. 7.1), and three-state pinned-dispenser symmetry $G_{\mathcal{B},\mathrm{pin}}$ (Cor. 7.1: fully locked uncleared $T_{\mathrm{pin}}^{\mathrm{unclr}}$, fully locked cleared $T_{\mathrm{pin}}^{\mathrm{clr}}$, and position-locked/type-free $T_{\mathrm{pin}}^{\mathrm{pos}}$ with variable-type set $T_{\mathrm{var}}:=T_{\mathrm{pin}}^{\mathrm{pos}}\sqcup T_{\mathrm{free}}$).
  - **§8 Basic Between-Cycle Clearing:** Within-cycle vs. cross-cycle monotonicity dichotomy, exact fixed-mask box clear (Prop. 8.1), tightened/partial `union_clear` (Thm. 8.1), global optimality over $(T,C_{\mathrm{clr}},\pi)$ with relative margin $\delta$ (Thm. 8.2), Exact $2^M$ bounds (Prop. 8.2), and 13 end-to-end BnB vs. brute force benchmarks (Table 5).
  - **§9 Bone-Meal Self-Sustainability & Dispenser-Count Range:** Leaf-only BM filtering + optional $O(1)$ $B_{\mathrm{raw}}^L$ pruner (Thm. 9.1) and shared-incumbent range search across $M\in[M_{\min},M_{\max}]$ (Cor. 9.1).
  - **§10 Advanced Realism Bounds:** Cumulative no-jam harvest/compost `BoxState` (Prop. 10.1), permanent stem-jamming box bounds (Prop. 10.2), and 3D wart/two-stage timing outlook.
  - **Appendix C:** Complete self-contained proofs of all §§7–10 results.
- **Updated §6 Benchmarks (Table 4 & Fig. 6):** Re-ran after fixing the C++ DFS pair-row swap bug ($M=6, K=5$: `422,675` nodes, `1,736` BnB leaves [`12` surviving], `27,571` total evals, `159.1s` on 6c; `9.32×10^3×` leaf / `587×` total reduction).
- **Peer-Review & Visual Layout Polish:** Fixed Prop. A.1 3-way Fréchet consistency note, redrew Figure 7 monotonically, fixed Figure 4 edge-label collisions/occlusion, moved Figure 5 legend above axes, fixed Page-1 margin overflow, cleaned Table 5 spacing, removed orphaned blank page before Appendix C (0 warnings/overfulls across all 26 pp.).

### C++17 Verification Suite (`research/cpp/`)
- **Soundness Fixes in `kirkwood_ibp.hpp`, `bench_m6_complete.cpp`, `export_4x3_m3_k1.cpp`:**
  - Fixed Bug C1 (`eval_g` zero-floor at $\le 10^{-15}$), Bug C2 (`pe_step_bounds` two-branch straddle guard across $10^{-15}$), Bug A4 (`fast_1box_tail_tight` end-of-tail `denom_lb > 1e-15` guard), division-free prefix/suffix products, symmetric Pair-Split score $\max(s_{uv},s_{vu})$, endpoint-only `pe_step_bounds`, and depth-$k\ge 1$ DFS `P_lb`/`P_ub` row swaps.
- **Promoted Verification Harnesses (wired into `Makefile` `verify` & `research/README.md`):**
  - `verify_cleared_blocked_model.cpp`: 2D Markov DP exactness (`< 5e-14`), 18 exactness regimes, $K\in[1,20]$ clearing sweeps, Worked Example C Variant A/B verification, and 20/20 ranking agreement.
  - `verify_cleared_blocked_bnb.cpp`: Part 1 regression suite (Bugs C1, C2, A4 & $K\in[15,22]$ down to $Q_{\mathrm{prod}}=4.82\times 10^{-39}$), Part 2 exhaustive enclosure (`5,874,368` box checks, `0` violations), Part 3 13 end-to-end BnB vs. brute force benchmarks (`|BnB - BF| <= 4.44e-16`), and Part 4 permanent stem-jamming & pinned partial `union_clear` exhaustive verification (`1,271,568` box checks + end-to-end BnB vs. BF, `0` violations).
- **Research & Handoff Notes:** Added `agent_notes/` (`README.md`, `verified_benchmarks_and_changelog.md`, `stemlight_deferred_handoff.md`), including future Paper 03 3D scope (`Nether-Tree-Index-and-Heatmaps`, $\mathrm{Geom}(0.4)$ random growth order, canopy overlap) and native C++17 `ctypes` BnB backend notes for Stemlight v1.1.0–v1.3.0.

---

## 2026-12-05 — Initial Papers, Foundations, Reference Code & BnB Animations

- Initial repository setup (`44e1f90`): `foundations/`, Paper 01 (`dispenser_correlation_error`), Paper 02 (`firing_order_pruning`), `thesis/` skeleton, and verification scripts.
- Renamed Paper 01 to `dispenser_correlation_error` and added full paper C++ verification scripts (`7159712`).
- Rewrote Foundations §3 for crimson fungi and added standalone Python reference `foundations/crimson_fungi_reference.py` (`86eae4b`).
- Built Manim 0.22 Branch-and-Bound search tree animation (`b83212f`, `6b493dd`).
