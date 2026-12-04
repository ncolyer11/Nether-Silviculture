SHELL := /bin/bash
PDFLATEX := pdflatex -interaction=nonstopmode -halt-on-error
TEXSHARED := $(CURDIR)/shared/tex//:

.PHONY: all foundations paper01 paper02 thesis clean

all: foundations paper01 paper02 thesis

foundations:
	cd foundations && TEXINPUTS=$(TEXSHARED) $(PDFLATEX) notation_and_axioms.tex >/dev/null && TEXINPUTS=$(TEXSHARED) $(PDFLATEX) notation_and_axioms.tex >/dev/null

paper01:
	cd papers/01_foliage_correlation && $(PDFLATEX) foliage_correlation.tex >/dev/null && $(PDFLATEX) foliage_correlation.tex >/dev/null

paper02:
	cd papers/02_firing_order_pruning && TEXINPUTS=$(TEXSHARED) $(PDFLATEX) firing_order_pruning.tex >/dev/null && TEXINPUTS=$(TEXSHARED) $(PDFLATEX) firing_order_pruning.tex >/dev/null

thesis:
	cd thesis && $(PDFLATEX) the_paper.tex >/dev/null && $(PDFLATEX) the_paper.tex >/dev/null

clean:
	find . -type f \( -name '*.aux' -o -name '*.log' -o -name '*.out' -o -name '*.toc' -o -name '*.fls' -o -name '*.fdb_latexmk' -o -name '*.synctex.gz' \) -delete
