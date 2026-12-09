# Nether Silviculture — Research Status & Pickup Guide

> **Last updated:** 2026-12-08  
> **Purpose:** Single source of truth for what is **completed and verified** in `nether-silviculture`, what is **not yet implemented**, and what is **deferred for `Stemlight`** once its active development cools down. All earlier pre-extension drafts, pre-referee proofs, and unfixed prototype harnesses were removed to prevent stale contradictions.

## Files in This Folder (3 Total)

1. **[`README.md`](README.md)** *(this file)* — Master status matrix (Done vs. Not Yet Done), unified notation pointer, and un-papered mid-cycle clearing reference.
2. **[`verified_benchmarks_and_changelog.md`](verified_benchmarks_and_changelog.md)** — Complete record of the `research/cpp/` bug fixes (Bugs A4, C1, C2, DFS row-swap), before/after Paper 02 Table 3 & Figure 6 numbers, exact Paper 01 Worked Example C Variant A/B values, and `5,874,368`-check + $K\in[15,22]$ verification logs.
3. **[`stemlight_deferred_handoff.md`](stemlight_deferred_handoff.md)** — Dated (2026-12-08, commit `3724334`) list of ready-to-port theory and potential Stemlight bugs/optimisations intentionally set aside until Stemlight development cools down.

---

## 1. Completed & Verified in `nether-silviculture`

| Area | Status | Canonical Location |
|---|---|---|
| **Unified notation & axioms** | **DONE** (compiled, synced across papers) | [`shared/tex/notation_macros.tex`](../shared/tex/notation_macros.tex), [`foundations/notation_and_axioms.tex`](../foundations/notation_and_axioms.tex) ([PDF](../foundations/notation_and_axioms.pdf)) |
| **Paper 01 — Static blocked blocks (§10) & basic between-cycle clearing (§11)** | **DONE** (standalone crisp §§10–11, proved, peer-reviewed & verified) | [`papers/01_dispenser_correlation_error/dispenser_correlation_error.tex`](../papers/01_dispenser_correlation_error/dispenser_correlation_error.tex) §§10–11 ([PDF](../papers/01_dispenser_correlation_error/dispenser_correlation_error.pdf), 19 pp.) |
| **Paper 01 — Advanced realism (composting, edge growth, Wald's identity, stem jamming, 3D wart-block replacement & two-stage timing)** | **DONE** (§12.1–§12.4, incl. Remark on permanent stem jamming & interior pure-production rule) | [`dispenser_correlation_error.tex`](../papers/01_dispenser_correlation_error/dispenser_correlation_error.tex) §12 |
| **Paper 02 — Bug-fixed Table 4 & Figure 6 benchmarks** | **DONE** (re-run on fixed C++, peer-reviewed, 0 stale numbers, 0 LaTeX warnings) | [`papers/02_firing_order_pruning/firing_order_pruning.tex`](../papers/02_firing_order_pruning/firing_order_pruning.tex) §6 ([PDF](../papers/02_firing_order_pruning/firing_order_pruning.pdf), 26 pp.) |
| **Paper 02 — Static blocked blocks & pinned dispensers (§7) + basic between-cycle clearing (§8)** | **DONE** (§§7–8 + Appendix C proofs, incl. $G_{\mathcal{B},\mathrm{pin}}$ & partial `union_clear`) | [`firing_order_pruning.tex`](../papers/02_firing_order_pruning/firing_order_pruning.tex) §§7–8 & App. C |
| **Paper 02 — Bone-meal self-sustainability constraints & dispenser-count range (§9)** | **DONE** (§9 + §9.1 shared-incumbent $M\in[M_{\min},M_{\max}]$ + Appendix C proofs) | [`firing_order_pruning.tex`](../papers/02_firing_order_pruning/firing_order_pruning.tex) §9 & App. C |
| **Paper 02 — Advanced realism bounds (cumulative harvest/compost `BoxState` + 3D/timing outlook)** | **DONE** (§10 + Appendix C proof) | [`firing_order_pruning.tex`](../papers/02_firing_order_pruning/firing_order_pruning.tex) §10 & App. C |
| **C++ bug fixes (`kirkwood_ibp.hpp`, `bench_m6_complete.cpp`, `export_4x3_m3_k1.cpp`)** | **DONE** (Bugs A4, C1, C2, DFS row-swap, prefix/suffix, Pair-Split symmetry) | [`research/cpp/`](../research/cpp/) |
| **Cleared + blocked C++17 verification harnesses** | **DONE** (promoted, wired into `Makefile` & `research/README.md`; `make verify` passes in 19 s) | [`research/cpp/verify_cleared_blocked_model.cpp`](../research/cpp/verify_cleared_blocked_model.cpp), [`research/cpp/verify_cleared_blocked_bnb.cpp`](../research/cpp/verify_cleared_blocked_bnb.cpp) |

---

## 2. NOT Yet Implemented / Open Research Items

### A. In `nether-silviculture` (Theory, Simulation & Thesis)
1. **Paper 03 — Analytical 3D Huge-Fungus Generation, Multi-Fungus Overlap & Coupled 2D+3D MC (`PBLOCK`):** Formulated in Paper 01 §12.3 (`eq:dyn_block` + `PBLOCK` using the $G_{\mathrm{tot}}$ accumulator) and Paper 02 §10, **not yet formalised or simulated**. Starting point: audit and formalise the pre-AI analytical single-tree heatmaps from `github.com/ncolyer11/Nether-Tree-Index-and-Heatmaps` (which match 26.3 `HugeFungusFeature.java` to 4 d.p. at $y_{\mathrm{plat}}+1$: $\sum_y\pi_u(y)=0.6600$, $\max_y\pi_u(y)=0.04125$), then run full Java Edition `HugeFungusFeature` 3D MC with $\mathrm{Geom}(0.4)$ random growth order (plus observer-chain tie-breaking) to capture: (i) **26.3 root-pop & free clearing at $y_{\mathrm{plat}}+1$:** with exact probability $27.5\%$ (`hatStartY == 0`), `placeHat` calls `level.destroyBlock(pos, true)` (`planted=true`, `below=nylium`) on every replaceable root across the entire $5\times 5$ footprint (popping roots into compost & freeing air even when no wart block is placed; fungi untouched), with **0% wart-block chance at Chebyshev distance 1** (`inside == true`, pure bonus root-clearing) and **`4.125%` wart-block chance at Chebyshev distance 2** (`16` outer cells, $0.275\times 0.15$)—which can jam nearby cleared dispensers including interior pure-production ones when holding air/roots (not `block 36`); (ii) **overhead core obstruction (`blocked_3d`):** solid overhead growth dispensers at `dy=1` (`1.00` stem + `1.50` wart) and hoppers/observers at `dy=2` (`1.00` stem + `2.39` wart) skip obstructed voxels without aborting growth, costing up to `2.00` stems (`-21.7%`) and `3.90` wart blocks (`-6.2%`) per fully roofed interior fungus; (iii) **multi-fungus upper-canopy overlap & upper-layer VRM:** base-layer VRM does **not** apply at $y_{\mathrm{plat}}+1$ (nylium below), whereas at $y\ge y_{\mathrm{plat}}+2$ earlier wart blocks directly below a later tree's `isHatBottom` rim trigger `15% -> 100%` VRM while non-replaceable earlier blocks create sub-additive canopy overlap—benchmarking full 3D MC against Stemlight's `compute_custom_heatmap_grids` (after fixing Bug #1 intra-fungus self-occlusion).
2. **Two-stage playerless core timing ($\gamma_c(x)$):** Documented in Paper 01 §12.4 and Paper 02 §10 (Stage 1 $4\,\mathrm{gt}\times K$ continuous growth vs. Stage 2 $4\text{–}30\,\mathrm{gt}+$ piston sweep of ungrown fungi), **not yet modeled numerically** (needs cycle-indexed $\gamma_c(x)$ attached to firing increments $\Delta_{\mathrm{gen}}^{(j)}(x)$).
3. **Warped nylium theory (sprouts & twisting vines):** Explicitly deferred from Papers 01 & 02; planned alongside Stemlight v1.2.0.
4. **Analytic Kirkwood error bound:** Error is exhaustively measured ($\le 0.16\%$ uncleared; $\le 0.011\%$ cleared at $K=20$) and exactness is proved in 6 regimes (Paper 01 Prop. 8), but a closed-form analytic upper bound for general overlapping layouts remains open.
5. **Mid-cycle clearing (optional future generalization):** Papers 01 & 02 keep clearing strictly between cycles ($c=0,\dots,K-2$). If mid-cycle clearing is ever needed later, see Section 4 below for the referee-verified formulas.
6. **Overarching thesis ([`thesis/the_paper.tex`](../thesis/the_paper.tex)):** Still a narrative skeleton with placeholder sections; formal synthesis of Papers 01 & 02 into the thesis has not started yet.
7. **Python reference ([`foundations/crimson_fungi_reference.py`](../foundations/crimson_fungi_reference.py)):** Still models uncleared crimson only (kept minimal so line numbers in `notation_and_axioms.tex` stay intact).
8. **Corner 2-growth-dispenser practical caveat (Paper 01 §12.2):** Explicitly note that while a corner cell can *theoretically* host $n_g=2$ side growth dispensers ($\gamma=0.64$), in practice it is rarely used because of wiring, bone-meal hopper, observer, and clearing-piston clearance constraints, so default core models assume $n_g\le 1$.
9. **Empirical benchmarks for Paper 02 Thm. 9.1(2) BM pruner & Prop. 8.2 Exact $2^M$ bound ($U_{\mathrm{dec}}$):** Both are proved and soundness-checked, but still need a systematic timing/pruning benchmark table (like Table 5) across tight BM caps, $M$-ranges, and Exact $2^M$ grids.
10. **Paper 01 & 02 readability / notation-decluttering pass:** Done for §§7–10 / §§10–12 (5 new TikZ diagrams, plain-English intuition lead-ins, structured proof steps in Appendices A & C); further symbol trimming can happen during thesis synthesis.
11. **Hybrid SA + BnB (future Paper 02 / Thesis / Stemlight v1.2.0+):** Confirmed Stemlight `Stochastic_Optimisation.py` does not currently call BnB bounds. Two promising future hybrids: (a) placement-level rejection inside SA using $O(MK N_{\mathrm{cell}})$ `U_dec` / `B_raw^L` to discard dead placements across all $M!$ orders and $2^M$ cleared masks at once, and (b) running a 1–2 s parallel SA warm-start pass before Exact BnB on large $M \ge 7$ to lift $F_{\mathrm{inc}}$ closer to $F^*$ from node 1.

### B. In `Stemlight` (`/home/nc/dev/Stemlight`)
- **NOTHING implemented yet** (intentionally untouched while active development is underway). See [`stemlight_deferred_handoff.md`](stemlight_deferred_handoff.md) to re-verify and port once Stemlight cools down.

---

## 3. Unified Notation Quick-Reference

Canonical macros live in [`shared/tex/notation_macros.tex`](../shared/tex/notation_macros.tex) and [`foundations/notation_and_axioms.tex`](../foundations/notation_and_axioms.tex):
- **Grid & symmetry:** $\mathcal{G}$, blocked $\mathcal{B}\subset\mathcal{G}$, active $\mathcal{A}:=\mathcal{G}\setminus\mathcal{B}$, $N_{\mathrm{cell}}:=|\mathcal{A}|$, full group $G_0$ ($D_4/D_2$), blocked-preserving subgroup $G_{\mathcal{B}}=\{\tau\in G_0:\tau(\mathcal{B})=\mathcal{B}\}$.
- **Schedule:** 1-based targets $T=\{t_1,\dots,t_M\}\subseteq\mathcal{A}$, cyclic firing order $\pi=(\pi_1,\dots,\pi_M)\in\mathrm{Perm}(T)$, between-cycle cleared targets $C_{\mathrm{clr}}\subseteq T$.
- **Foliage & fungi:** $G_{\mathrm{tot}}(x)=f_{\mathrm{stand}}(x)+G_{\mathrm{clr}}(x)$, inter-cycle cleared sum $\Phi_{\mathrm{clr}}:=\sum_{x\in C_{\mathrm{clr}}} G_{\mathrm{clr}}^{\mathrm{inter}}(x)$, $F_{\mathrm{stand}}$, $F_{\mathrm{gen}}=\frac19 G_{\mathrm{tot}}$, $F_{\mathrm{real}}$ (with $\gamma(x),\gamma_{\mathrm{fin}}(x)\in[0,1]$).
- **Bone meal:** $B_{\mathrm{raw}}$, $B_{\mathrm{comp}}^{(\theta)}=\frac{13}{133}\eta_{\mathrm{col}}C_{\mathrm{comp}}^{(\theta)}$ ($\eta_{\mathrm{col}}=82.5\%$ default; $C_{\mathrm{comp}}^{(1)}=G_{\mathrm{tot}}-F_{\mathrm{real}}$), $B_{\mathrm{prod}}^{(\theta)}=B_{\mathrm{raw}}-B_{\mathrm{comp}}^{(\theta)}$, $B_{\mathrm{grow}}=2.5 F_{\mathrm{real}}$, $B_{\mathrm{net}}^{(\theta)}=B_{\mathrm{prod}}^{(\theta)}+B_{\mathrm{grow}}$, sustainability threshold $\beta_{\mathrm{BM}}=\mathrm{wb\_per\_fungus}/(137/17)-2.5$, compost fraction $\phi_{\mathrm{comp}}(x)$.

---

## 4. Un-Papered Future Note: Mid-Cycle Clearing in BnB (Referee-Verified)

Papers 01 & 02 restrict clearing to between cycles ($c=0,\dots,K-2$). If mid-cycle clearing (clearing $t_d$ immediately *before* or *after* dispenser $d$ fires inside the unfixed tail $\mathcal{R}$) is ever needed:
- **Fused pre-clear firing step ($\mathrm{Step}_d^{\mathrm{pre\text{-}clr}}$):** Because $Q(t_d)=1$ immediately before $d$ fires forces $P_d(x)=Q(x)$, $P_e(t_d)=Q(t_e)$, and $\kappa=P_e(x)$ identically, $\mathrm{Step}_d\circ\mathrm{Clear}_{t_d}$ collapses to an exact linear scaling with zero interval wrapping:
  $$Q'^{[L,U]}(x)=(1-s_d(x))Q^{[L,U]}(x),\quad P_d'^{[L,U]}(x)=m_d(\{x,t_d\})Q^{[L,U]}(x),\quad P_e'^{[L,U]}(t_d)=m_d(\{t_d,t_e\})Q^{[L,U]}(t_e),\quad P_e'^{[L,U]}(x)=m_d(\{x,t_e\})P_e^{[L,U]}(x).$$
- **Envelope-inflated Stage 1 1-Box filter:** Within-cycle monotonicity breaks on cells $C(\mathcal{R})$ cleared inside $\mathcal{R}$, so Stage 1 must inflate intermediate upper bounds $\widetilde{Q}^U(x)=1$ on $C(\mathcal{R})$ (and $\widetilde{P}_e^U(x)$ to $1, B.Q^U(x), B.Q^U(t_e)$ as appropriate) while keeping $Q_{\mathrm{min,all}}^L(x)=B.Q^L(x)\prod_{d\in\mathcal{R}}(1-s_d(x))$ as the tail-wide lower bound.
- **Referee-verified post-clear guard:** Under *post-fire* clearing, Stage 1's `denom_lb > 1e-15` guard for $\rho_{\mathrm{safe}}$ contraction **must** check $Q_{\mathrm{min,all}}^L$ (the pre-clear minimum), **never** the post-clear reset $Q'^L(t_d)\approx 1$, otherwise Bug A4 re-enters when $Q(t_d)$ dips below $10^{-15}$ prior to clearing.
