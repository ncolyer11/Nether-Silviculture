SHELL := /bin/bash
PDFLATEX := pdflatex -interaction=nonstopmode -halt-on-error
CXX := g++
CXXFLAGS := -O3 -std=c++17 -pthread
TEXSHARED := $(CURDIR)/shared/tex//:

CPP_DIR := research/cpp
BIN_DIR := $(CPP_DIR)/bin
CPP_SRCS := \
	$(CPP_DIR)/verify_paper01_correlation.cpp \
	$(CPP_DIR)/recalc_kirkwood_all.cpp \
	$(CPP_DIR)/verify_bounds_soundness.cpp \
	$(CPP_DIR)/bench_m6_complete.cpp \
	$(CPP_DIR)/verify_remaining_paper.cpp \
	$(CPP_DIR)/check_optima_agreement.cpp \
	$(CPP_DIR)/export_4x3_m3_k1.cpp \
	$(CPP_DIR)/verify_cleared_blocked_model.cpp \
	$(CPP_DIR)/verify_cleared_blocked_bnb.cpp \
	$(CPP_DIR)/verify_gamma_timing.cpp \
	$(CPP_DIR)/sim_2d3d_wart_mc.cpp \
	$(CPP_DIR)/verify_kirkwood_bound.cpp \
	$(CPP_DIR)/bench_bm_and_exact.cpp
CPP_BINS := $(patsubst $(CPP_DIR)/%.cpp,$(BIN_DIR)/%,$(CPP_SRCS))

.PHONY: all foundations paper01 paper02 thesis vrm-note research verify trace-4x3 clean

all: foundations paper01 paper02 thesis vrm-note

foundations:
	cd foundations && TEXINPUTS=$(TEXSHARED) $(PDFLATEX) notation_and_axioms.tex >/dev/null && TEXINPUTS=$(TEXSHARED) $(PDFLATEX) notation_and_axioms.tex >/dev/null

paper01:
	cd papers/01_dispenser_correlation_kirkwood && TEXINPUTS=$(TEXSHARED) $(PDFLATEX) dispenser_correlation_kirkwood.tex >/dev/null && TEXINPUTS=$(TEXSHARED) $(PDFLATEX) dispenser_correlation_kirkwood.tex >/dev/null

paper02:
	cd papers/02_optimal_placement_pruning && TEXINPUTS=$(TEXSHARED) $(PDFLATEX) optimal_placement_pruning.tex >/dev/null && TEXINPUTS=$(TEXSHARED) $(PDFLATEX) optimal_placement_pruning.tex >/dev/null

vrm-note:
	cd notes/optimal_vrm_placements && TEXINPUTS=$(TEXSHARED) $(PDFLATEX) optimal_vrm_placements.tex >/dev/null && TEXINPUTS=$(TEXSHARED) $(PDFLATEX) optimal_vrm_placements.tex >/dev/null

thesis:
	cd thesis && $(PDFLATEX) the_paper.tex >/dev/null && $(PDFLATEX) the_paper.tex >/dev/null

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(BIN_DIR)/%: $(CPP_DIR)/%.cpp $(CPP_DIR)/kirkwood_ibp.hpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $< -o $@

research: $(CPP_BINS)

trace-4x3: $(BIN_DIR)/export_4x3_m3_k1
	$(BIN_DIR)/export_4x3_m3_k1 research/python/data/m3_4x3_k1_trace.json

verify: research trace-4x3
	python3 foundations/crimson_fungi_reference.py
	$(BIN_DIR)/verify_paper01_correlation --quick
	$(BIN_DIR)/recalc_kirkwood_all --quick
	$(BIN_DIR)/verify_bounds_soundness --quick
	$(BIN_DIR)/verify_remaining_paper
	$(BIN_DIR)/verify_cleared_blocked_model --quick
	$(BIN_DIR)/verify_cleared_blocked_bnb --quick

clean:
	find . -type f \( -name '*.aux' -o -name '*.log' -o -name '*.out' -o -name '*.toc' -o -name '*.fls' -o -name '*.fdb_latexmk' -o -name '*.synctex.gz' \) -delete
	rm -rf $(BIN_DIR)
