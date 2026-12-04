# Nether Silviculture

**Foundational Mathematics, Probabilistic Models, Optimisation Theory, and Formal Proofs for nether foliage (fungus, huge fungus, vines) generation, patterns, and farming.**

> *Stemlight* implements computational tools built on top of this theory. This repository houses the underlying mathematics, standalone research papers, reproducible verification suites, shared figures, and the overarching thesis.

---

## Repository Structure

```text
nether-silviculture/
├── foundations/                  # Frozen notation, game-mechanic axioms & master roadmap
├── papers/
│   ├── 01_dispenser_correlation_error/  # Dispenser correlation error & Kirkwood closure
│   └── 02_firing_order_pruning/         # Exact Branch-and-Bound placement & pruning
├── thesis/                       # Overarching synthesis thesis (the_paper.tex)
├── research/
│   ├── cpp/                      # C++17 verification, enumeration & BnB harnesses
│   └── python/                   # Tree figure & animation renderers (+ JSON trace data)
└── shared/
    ├── tex/                      # Base LaTeX style package (silviculture_base.sty) & macros
    └── figures/                  # Shared cross-paper schematics, trees & animations
```

---

## Building Papers & Verification

Requires `pdflatex` (`texlive-latex-base`, `texlive-latex-extra`, `pgfplots`), `g++` (C++17 with `-pthread`), `python3`, and `ffmpeg` (optional, for animations).

```bash
# Build foundations, all papers, and thesis PDFs
make all

# Build Paper 01 or Paper 02 individually
make paper01
make paper02

# Compile and run fast verification suite (Paper 01 + Paper 02 checks + trace JSON)
make verify

# Run exhaustive M=2..6 Table 1, M=2..5 soundness, full M=6 BnB, and 4M-trial MC checks
make research
./research/cpp/bin/verify_paper01_correlation
./research/cpp/bin/recalc_kirkwood_all
./research/cpp/bin/verify_bounds_soundness
./research/cpp/bin/bench_m6_complete
./research/cpp/bin/check_optima_agreement

# Remove auxiliary LaTeX files and compiled C++ binaries
make clean
```

See [`research/README.md`](research/README.md) for the exact mapping from every table, figure, and mathematical claim in both papers to the script or LaTeX source that reproduces it.
