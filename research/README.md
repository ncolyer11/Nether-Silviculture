# Experimental Research Scripts & Verification Harnesses

- **`cpp/`**: Standalone C++17 benchmarks and exact enumerators (`g++ -O3 -std=c++17 -pthread`).
  - `bench_m6_complete.cpp`: Soundness-fixed Branch-and-Bound (`1-Box` + `Subset-DP` + `Pair-Split`) on $5\times 5$ crimson ($M=3\dots 6$).
  - `recalc_kirkwood_all.cpp`: Exhaustive brute-force Kirkwood verifier for Table 1 ($M=2\dots 6$).
  - `verify_remaining_paper.cpp`: Side-by-side Light vs.\ Kirkwood vs.\ Exact solver verifier ($4\times 3$, $4\times 4$).
  - `export_4x3_m3_k1.cpp`: Generates live BnB search trace JSON (`../python/data/m3_4x3_k1_trace.json`).
- **`python/`**: Vector diagram & animation renderers (`libcairo.so.2` + `ffmpeg`).
  - `make_4x3_m3_k1_tree.py`: Builds high-res static panoramic tree graphic.
  - `render_minimal_bnb_video.py`: Renders dark-mode minimalist 1080p60 circular-node search animation.
