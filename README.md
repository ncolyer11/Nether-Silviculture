# Nether Silviculture

**Exact Probabilistic Modelling and Guaranteed Optimal Combinatorial Search for Crimson Nylium Platforms.**

> Built alongside [Stemlight](https://github.com/ncolyer11/Stemlight), this repository contains the mathematical foundations, standalone working papers, reproducible C++17 / Python verification suites, and LaTeX figure sources.

---

## Problem

Bone-mealing crimson nylium with $M$ dispensers firing in a cyclic order $\pi = (\pi_1,\dots,\pi_M)$ over $K$ cycles forms a coupled Markov chain on an $L\times W$ grid: each dispenser makes 9 independent spatial draws in a $5\times 5$ kernel **only if its own target cell $t_d$ is still empty**. Naive independent-marginal approximations ignore spatial and temporal correlation between cells and firing targets, biasing yield estimates by up to $\sim 3.65\%$ and selecting suboptimal layouts. At the same time, optimising dispenser placement and firing order jointly scales combinatorially ($\binom{LW}{M} M!/|\mathrm{Sym}|$, reaching $16{,}182{,}000$ schedules at $M=6$ on $5\times 5$).

## Papers (Direct PDF Links)

| Document | Focus | PDF |
| :--- | :--- | :--- |
| **Foundations** | Shared platform axioms, Java Edition mechanics, symbol registry, and reference models | [notation_and_axioms.pdf](foundations/notation_and_axioms.pdf) |
| **Symbol Glossary** | Intuitively ordered, KaTeX-safe glossary of every symbol and how they connect | [symbol_glossary.md](foundations/symbol_glossary.md) |
| **Paper 01** | *Correcting Mean-Field Factorisation Bias in Coupled Lattice Deposition via Fréchet-Bounded Kirkwood Closure* | [dispenser_correlation_kirkwood.pdf](papers/01_dispenser_correlation_kirkwood/dispenser_correlation_kirkwood.pdf) |
| **Paper 02** | *Exact Branch-and-Bound Search for Non-Submodular Sequential Actuator Placement on Grids* | [optimal_placement_pruning.pdf](papers/02_optimal_placement_pruning/optimal_placement_pruning.pdf) |
| **Tight $y{+}1$ & POR Note** | $\rho$-box, telescoping $y{+}1$ conservation ($W_c^{\mathrm{mid},U}$), Abel `post_growth`, mask-aware Cycle-1 $2^{\|S(x)\|}$ DP, and Mazurkiewicz POR | [tight_y1_bounds_and_por.pdf](notes/tight_y1_bounds_and_por/tight_y1_bounds_and_por.pdf) |
| **Research Note** | Optimal pre-placed wart-block coordinates for 3D VRM foliage thinning | [optimal_vrm_placements.pdf](notes/optimal_vrm_placements/optimal_vrm_placements.pdf) |

## Main Results

- **Exact State-Space Collapse & Moment Closure (Paper 01):**
  - Proves exact collapse from $2^{\Ncell}$ grid states to $2^M$ target-emptiness probabilities (**Exact $2^M$**), matching $2^{16}$ full Markov DP to machine precision ($<10^{-14}$).
  - Derives a quadratic-state **Pairs $+$ Kirkwood** surrogate ($O(M\Ncell)$ state) using Fréchet-clipped triple closure, proved exact in six structural regimes and verified within $\le 0.22\%$ on exhaustive $4\times 3$ sweeps and $\le 0.24\%$ on $5\times 5$ ($K=5, M=3$), matching Exact $2^M$ on $20/20$ global optima (vs.\ $5/20$ misses by the independent `Light` model).
  - Extends the model to static blocked blocks, between-cycle piston clearing (suppressing Kirkwood bias $9\times\text{ to }>100\times$ at $K=20$), Java Edition composter accounting ($133/13$ foliage, $137/17$ wart blocks), edge growth, permanent exterior stem jamming ($\lambda_d = 0.4/9$), and coupled 2D+3D Monte Carlo validation of `PBLOCK` wart occlusion, root popping, and cycle-indexed $\gamma_c(x)$ timing, plus a closed-form *a priori* Kirkwood error bound (`prop:kirk_apriori`).
- **Exact Branch-and-Bound Placement & Order Optimisation (Paper 02 & Tight $y{+}1$ Note):**
  - Combines symmetry canonicalisation ($D_4/D_2$ and blocked-preserving subgroup $\Gblk$) with three nested interval-box upper bounds (**1-Box**, **$2^R$ Subset-DP**, and **Pair-Split**), closed-form endpoint extrema for $\mathrm{Step}_d$, and certified 3D `PBLOCK` + root-popping bounds (`prop:pblock_pop_box`).
  - On $5\times 5$ with $M=6, K=5$, cuts full-schedule evaluations from $16{,}182{,}000$ to $27{,}571$ ($1{,}736$ in-tree leaves, $9{,}320\times$ fewer), and yields exact optimality proofs for Pairs $+$ Kirkwood (conditional on 3-way Fréchet consistency $\mathrm{lo}\le\mathrm{hi}$ along trajectories, verified to $\le 2.22\times 10^{-16}$) and unconditional proofs for Exact $2^M$ ($U_{\mathrm{dec}}$, Fréchet-Box IBP) and Light, backed by $5.87\mathrm{M}+1.27\mathrm{M}$ exhaustive C++ checks with $0$ violations, plus BM-pruner, Exact $2^M$, and hybrid SA+BnB benchmarks.
  - [tight_y1_bounds_and_por.pdf](notes/tight_y1_bounds_and_por/tight_y1_bounds_and_por.pdf) tightens 3D $y{+}1$ BnB via the $\rho$-box, telescoping conservation ($W_c^{\mathrm{mid},U}$), Abel `post_growth`, mask-aware per-cell $2^{|S(x)|}$ Light DP (cutting $5\times 5, M=5, K=3$ Light $y{+}1$ root ratio from $1.2248\times$ / $14.88\%$ pruned to $1.0997\times$ / $62.77\%$ pruned), Post-Boundary Exact-$P$ pruning, and Mazurkiewicz trace POR.

## Limitations & Scope

- **Crimson nylium only:** All closed-form results and BnB proofs apply to crimson nylium (single-wave generation, $1/9$ fungus weight). Warped nylium multi-wave generation (`85/13/1/1` + sprouts + $7\times 7$ twisting vines) remains out of scope for future work.
- **Surrogate vs.\ Exact $2^M$ & Kirkwood-vs-Light certification:** Paper 02's primary BnB optimises the Pairs $+$ Kirkwood objective; recovering the Exact $2^M$ optimum via $\delta$-band re-scoring assumes surrogate error stays below $\delta/2$ (observed $\le 0.24\%$, while `prop:kirk_apriori` gives a looser closed-form bound). Likewise, $F_{\mathrm{Kirkwood}} \le 1.01\,F_{\mathrm{Light}}$ does not hold universally (reaching $1.0164\times$ with cleared dispensers and $1.0082\times$ without), and small dense boards ($4\times 4, M=5$) have an intrinsically flat landscape ($63\%$ of sets within $1.05\times$ of $F^*$).
- **Multi-layer 3D canopy dynamics:** Single-layer $y_{\mathrm{plat}}+1$ wart occlusion and root popping are modelled and validated in Paper 01 §11 and Paper 02; full multi-layer ($y \ge y_{\mathrm{plat}}+2$) overlapping hat dynamics and Stage-2 throughput optimisation are left to Paper 03.

---

## Repository Structure

```text
nether-silviculture/
├── foundations/                           # Frozen notation, game-mechanic axioms & master roadmap
├── papers/
│   ├── 01_dispenser_correlation_kirkwood/ # Paper 01: Correlation error & Kirkwood closure
│   └── 02_optimal_placement_pruning/      # Paper 02: Optimal placement & firing-order pruning
├── notes/
│   ├── optimal_vrm_placements/          # Side note: Optimal pre-placed wart-block VRM layout
│   └── tight_y1_bounds_and_por/         # Technical note: Tight y+1 bounds & Mazurkiewicz trace POR
├── thesis/                                # Overarching synthesis thesis (the_paper.tex)
├── research/
│   ├── cpp/                               # C++17 verification, enumeration & BnB harnesses
│   └── python/                            # Tree figure & animation renderers (+ JSON trace data)
└── shared/
    ├── tex/                               # Base LaTeX style package (silviculture_base.sty) & macros
    └── figures/                           # Shared cross-paper schematics, trees & animations
```

## Building Papers & Verification

Requires `pdflatex` (`texlive-latex-base`, `texlive-latex-extra`, `pgfplots`), `g++` (C++17 with `-pthread`), `python3`, and optionally `manim` + `ffmpeg`.

```bash
# Build foundations, all papers, thesis, and notes PDFs
make all

# Build Paper 01 or Paper 02 individually
make paper01
make paper02

# Compile and run fast verification suite (Paper 01 + Paper 02 checks + trace JSON)
make verify

# Compile all C++ verification binaries for full sweeps / benchmarks
make research
./research/cpp/bin/verify_paper01_correlation
./research/cpp/bin/recalc_kirkwood_all
./research/cpp/bin/verify_bounds_soundness
./research/cpp/bin/bench_m6_complete
./research/cpp/bin/check_optima_agreement

# Remove auxiliary LaTeX files and compiled C++ binaries
make clean
```

See [`research/README.md`](research/README.md) for the mapping from every table, figure, and mathematical claim in both papers to its verification script.
