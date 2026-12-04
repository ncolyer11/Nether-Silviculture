# Nether Silviculture

**Foundational Mathematics, Probabilistic Models, Optimisation Theory, and Formal Proofs for Nether Fungi on Nylium Platforms.**

> *Stemlight* implements computational tools built on top of this theory; this repository houses the underlying mathematics, standalone research papers, experimental verification harnesses, shared figures, and the overarching thesis.

---

## Repository Structure

```text
nether-silviculture/
├── foundations/         # Frozen notation, game-mechanic axioms, and master roadmap
├── papers/
│   ├── 01_foliage_correlation/   # Correlated bone-meal firings & Pairs + Kirkwood closure
│   └── 02_firing_order_pruning/  # Exact Branch-and-Bound placement & firing-order pruning
├── thesis/              # Overarching synthesis thesis (the_paper.tex)
├── research/
│   ├── cpp/             # Exact enumeration, soundness verification & BnB C++ benchmarks
│   └── python/          # Diagram & animation generators (+ exported JSON traces)
└── shared/
    ├── tex/             # Base LaTeX style package (silviculture_base.sty) & shared macros
    └── figures/         # Reusable cross-paper figures, trees & animations
```

---

## Building Papers & Documentation

Requires `pdflatex` (`texlive-latex-base`, `texlive-latex-extra`, `pgfplots`), `g++` (C++17), `python3`, and `ffmpeg` (optional, for animations).

```bash
# Build foundations, all papers, and thesis
make all

# Build only Paper 02
make paper02

# Remove auxiliary build artifacts (*.aux, *.log, *.out, *.toc)
make clean
```

## Research Verification & Reproducibility

Every closed-form formula, bound propagation step, and pruning claim in this repository is checked against exact C++ enumeration or Monte Carlo simulation in [`research/cpp/`](research/cpp/):

- **`bench_m6_complete.cpp`** — Soundness-checked Branch-and-Bound solver (1-Box IBP + $2^R$ Subset-DP + Pair-Split) with seed warm-starts and visited-node / leaf-evaluation counters for $5\times 5$ crimson ($M=3\dots 6$).
- **`recalc_kirkwood_all.cpp`** — Exhaustive brute-force Kirkwood ground truth ($M=2\dots 6$, $K=5$ on $5\times 5$).
- **`verify_remaining_paper.cpp`** — Side-by-side comparison of *Light* vs.\ *Pairs $+$ Kirkwood* vs.\ *Exact $2^M$* (including the $4\times 3, M=3, K=4$ counterexample).
- **`export_4x3_m3_k1.cpp`** — Exports exact live Branch-and-Bound search traces (`research/python/data/m3_4x3_k1_trace.json`) used by [`make_4x3_m3_k1_tree.py`](research/python/make_4x3_m3_k1_tree.py) and [`render_minimal_bnb_video.py`](research/python/render_minimal_bnb_video.py).
