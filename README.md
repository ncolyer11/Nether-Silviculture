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
| **Paper 01** | *Dispenser Correlation Error, Marginal Factorisation Bias, and Kirkwood Moment Closure for Crimson Nylium Platforms* | [dispenser_correlation_kirkwood.pdf](papers/01_dispenser_correlation_kirkwood/dispenser_correlation_kirkwood.pdf) |
| **Paper 02** | *Guaranteed Optimal Dispenser Placement and Firing-Order Pruning for Crimson Fungi on Nylium Platforms* | [optimal_placement_pruning.pdf](papers/02_optimal_placement_pruning/optimal_placement_pruning.pdf) |
| **Research Note** | Optimal pre-placed wart-block coordinates for 3D VRM foliage thinning | [optimal_vrm_placements.pdf](notes/optimal_vrm_placements/optimal_vrm_placements.pdf) |

## Main Results

- **Exact State-Space Collapse & Moment Closure (Paper 01):**
  - Proves exact collapse from $2^{\Ncell}$ grid states to $2^M$ target-emptiness probabilities (**Exact $2^M$**), matching $2^{16}$ full Markov DP to machine precision ($<10^{-14}$).
  - Derives a quadratic-state **Pairs $+$ Kirkwood** surrogate ($O(M\Ncell)$ state) using Fréchet-clipped triple closure, proved exact in six structural regimes and verified within $\le 0.22\%$ on exhaustive $4\times 3$ sweeps and $\le 0.24\%$ on $5\times 5$ ($K=5, M=3$), matching Exact $2^M$ on $20/20$ global optima (vs.\ $5/20$ misses by the independent `Light` model).
  - Extends the model to static blocked blocks, between-cycle piston clearing (suppressing Kirkwood bias $9\times\text{ to }>100\times$ at $K=20$), Java Edition composter accounting ($133/13$ foliage, $137/17$ wart blocks), edge growth, and permanent exterior stem jamming ($\lambda_d = 0.4/9$).
- **Exact Branch-and-Bound Placement & Order Optimisation (Paper 02):**
  - Combines symmetry canonicalisation ($D_4/D_2$ and blocked-preserving subgroup $\Gblk$) with three nested interval-box upper bounds (**1-Box**, **$2^R$ Subset-DP**, and **Pair-Split**) and closed-form endpoint extrema for $\mathrm{Step}_d$.
  - On $5\times 5$ with $M=6, K=5$, cuts full-schedule evaluations from $16{,}182{,}000$ to $27{,}571$ ($1{,}736$ in-tree leaves, $9{,}320\times$ fewer), and yields exact optimality proofs for Pairs $+$ Kirkwood (conditional on 3-way Fréchet consistency $\mathrm{lo}\le\mathrm{hi}$ along trajectories, verified to $\le 2.22\times 10^{-16}$) and unconditional proofs for Exact $2^M$ ($U_{\mathrm{dec}}$, Fréchet-Box IBP) and Light, backed by $5.87\mathrm{M}+1.27\mathrm{M}$ exhaustive C++ checks with $0$ violations.

## Limitations & Scope

- **Crimson nylium only:** All closed-form results and BnB proofs apply to crimson nylium (single-wave generation, $1/9$ fungus weight). Warped nylium multi-wave generation (`85/13/1/1`) remains out of scope for future work.
- **Surrogate vs.\ Exact $2^M$ certification:** Paper 02's primary BnB optimises the Pairs $+$ Kirkwood objective; recovering the Exact $2^M$ optimum via $\delta$-band re-scoring assumes surrogate error stays below $\delta/2$ (observed $\le 0.24\%$, not proved analytically).
- **2D platform boundary:** 3D dynamic wart-block replacement (huge-fungus roots popping nearby foliage/caps) and two-stage core reset timing are formulated in Paper 01 §11, with coupled 2D+3D Monte Carlo left to Paper 03.

---

## Repository Structure

```text
nether-silviculture/
├── foundations/                           # Frozen notation, game-mechanic axioms & master roadmap
├── papers/
│   ├── 01_dispenser_correlation_kirkwood/ # Paper 01: Correlation error & Kirkwood closure
│   └── 02_optimal_placement_pruning/      # Paper 02: Optimal placement & firing-order pruning
├── notes/optimal_vrm_placements/          # Side note: Optimal pre-placed wart-block VRM layout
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
