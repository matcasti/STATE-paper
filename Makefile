# ==============================================================================
# STATE paper -- rebuild everything that can be rebuilt.   Run `make help`.
#
#   data-raw/physionet/   <- R/data/download-physionet.R   public data of the empirical example (tracked; make data re-downloads)
#   results/              <- R/analysis/*.R   exact calculations, Monte Carlo, simulations, empirical example
#   manuscript/figures/   <- R/figures/*.R    Figures 1-6 and the graphical abstract (PNG for the text, PDF for upload)
#   submission/           <- make submission  cbm/ (everything to upload to Computers in Biology and Medicine) and biorxiv/ (preprint PDF)
#
# Edited by hand, not rebuilt: manuscript/Highlights.md and manuscript/Cover_letter.md.
# Quarto renders into manuscript/_build/ (scratch, not tracked); only submission/ is the output.
# Works with GNU Make 3.81 (the version macOS ships) and later.
# ==============================================================================

RSCRIPT ?= Rscript
QUARTO  ?= quarto

LIB  := $(wildcard R/lib/state-*.R) R/lib/robustness-numbers.R
ELIB := R/lib/empirical-lib.R R/lib/empirical-numbers.R R/empirical/empirical-spec.R R/recovery-descriptors.R
DATA := $(wildcard data-raw/physionet/PPG/*/IBI.csv) $(wildcard data-raw/physionet/PPG/*/tags.csv)
J   := submission/cbm
P   := submission/biorxiv

# stamp files record that a step ran (they live in .build/, which git ignores)
B := .build

.DEFAULT_GOAL := help
.PHONY: help all tools data results figures check submission clean

help:  ## list the targets
	@echo "STATE paper -- targets:"
	@echo "  make all       results, figures, checks and submission (skips steps that are up to date)"
	@echo "  make data      download the public PhysioNet data  -> data-raw/physionet/   (already in the repository)"
	@echo "  make results   exact calculations, simulations and empirical example -> results/   (~20 min)"
	@echo "  make figures   Figures 1-6 and graphical abstract  -> manuscript/figures/"
	@echo "  make check     consistency checks on manuscript/index.qmd"
	@echo "  make submission  journal files and preprint PDF    -> submission/"
	@echo "  make clean     remove build stamps and Quarto scratch files (make clean all: redo everything, ~25 min)"
	@echo "  make tools     check that R, Quarto and the R packages are installed"

all: tools results figures check submission  ## everything

tools:  ## R, Quarto and the R packages
	@command -v $(RSCRIPT) >/dev/null || { echo "Rscript not found (R >= 4.3 is required)"; exit 1; }
	@command -v $(QUARTO)  >/dev/null || { echo "quarto not found"; exit 1; }
	@$(RSCRIPT) -e 'miss <- setdiff(c("data.table","ggplot2","patchwork","ragg","knitr","systemfonts"), rownames(installed.packages())); if (length(miss)) { cat("Missing R packages:", miss, "\n"); quit(status = 1) }'

# ---- data ------------------------------------------------------------------------------------------
data:  ## (re)download the public data; files already present are skipped
	$(RSCRIPT) R/data/download-physionet.R

# ---- results ---------------------------------------------------------------------------------------
results: $(B)/analytic.stamp $(B)/validate.stamp $(B)/simulation.stamp $(B)/inference.stamp $(B)/comparators.stamp $(B)/empirical.stamp $(B)/sensitivity.stamp  ## exact calculations + simulations + empirical example

$(B)/analytic.stamp: R/analysis/state-analytic.R $(LIB)
	@mkdir -p $(B)
	$(RSCRIPT) R/analysis/state-analytic.R
	@touch $@

$(B)/validate.stamp: R/analysis/state-validate.R $(LIB) $(B)/analytic.stamp
	$(RSCRIPT) R/analysis/state-validate.R
	@touch $@

$(B)/simulation.stamp: R/analysis/state-sim.R $(LIB) $(B)/analytic.stamp
	$(RSCRIPT) R/analysis/state-sim.R
	@touch $@

$(B)/inference.stamp: R/analysis/state-inference.R R/lib/kalman-lib.R $(LIB) $(B)/analytic.stamp
	$(RSCRIPT) R/analysis/state-inference.R
	@touch $@

$(B)/comparators.stamp: R/analysis/state-comparators.R $(LIB) $(B)/analytic.stamp
	$(RSCRIPT) R/analysis/state-comparators.R
	@touch $@

$(B)/empirical.stamp: R/analysis/empirical-analysis.R $(ELIB) $(DATA)
	@mkdir -p $(B)
	$(RSCRIPT) R/analysis/empirical-analysis.R
	@touch $@

$(B)/sensitivity.stamp: R/analysis/empirical-sensitivity.R R/lib/kalman-lib.R $(ELIB) $(B)/empirical.stamp
	$(RSCRIPT) R/analysis/empirical-sensitivity.R
	@touch $@

# ---- figures ---------------------------------------------------------------------------------------
figures: $(B)/figures.stamp  ## Figures 1-6 and the graphical abstract

$(B)/figures.stamp: R/figures/fig-main.R R/figures/fig-state-sim.R R/figures/fig-empirical.R R/figures/fig-inference.R R/figures/fig-graphical-abstract.R $(LIB) $(ELIB) $(B)/analytic.stamp $(B)/validate.stamp $(B)/simulation.stamp $(B)/inference.stamp $(B)/comparators.stamp $(B)/empirical.stamp $(B)/sensitivity.stamp
	$(RSCRIPT) R/figures/fig-main.R
	$(RSCRIPT) R/figures/fig-state-sim.R
	$(RSCRIPT) R/figures/fig-empirical.R
	$(RSCRIPT) R/figures/fig-inference.R
	$(RSCRIPT) R/figures/fig-graphical-abstract.R
	@touch $@

# ---- checks and submissions ------------------------------------------------------------------------
check:  ## labels, N$ keys, hand-typed numbers, claims ledger; self-check of the recovery descriptors
	$(RSCRIPT) R/check-manuscript.R
	$(RSCRIPT) R/recovery-descriptors.R

# Always renders (about 1 min) from whatever is in results/ and manuscript/; submission/cbm and submission/biorxiv are rebuilt from scratch.
# The journal gets Appendices B-D as Supplementary_material.docx; the preprint keeps them in the PDF.
submission:  ## journal version and preprint, collected under their upload names
	$(QUARTO) render manuscript/index.qmd
	$(QUARTO) render manuscript/supplementary.qmd --to docx
	$(QUARTO) render manuscript/index.qmd --profile biorxiv --to typst
	@rm -rf $(J) $(P) && mkdir -p $(J) $(P)
	@cp manuscript/_build/journal/index.docx $(J)/Manuscript.docx
	@cp manuscript/_build/journal/supplementary.docx $(J)/Supplementary_material.docx
	@$(QUARTO) pandoc manuscript/Cover_letter.md --reference-doc manuscript/templates/ref.docx -o $(J)/Cover_letter.docx
	@$(QUARTO) pandoc manuscript/Highlights.md --reference-doc manuscript/templates/ref.docx -o $(J)/Highlights.docx
	@cp manuscript/figures/print/Figure_1.pdf manuscript/figures/print/Figure_2.pdf manuscript/figures/print/Figure_3.pdf manuscript/figures/print/Figure_4.pdf manuscript/figures/print/Figure_5.pdf manuscript/figures/print/Figure_6.pdf $(J)/
	@cp manuscript/figures/print/Graphical_abstract.pdf $(J)/
	@cp manuscript/figures/png/graphical-abstract.png $(J)/Graphical_abstract.png
	@cp manuscript/_build/biorxiv/index.pdf $(P)/Manuscript.pdf
	@echo "-> submission/"; cd submission && ls -1 cbm/ biorxiv/

# ---- housekeeping ----------------------------------------------------------------------------------
clean:  ## build stamps and Quarto scratch files (nothing tracked by git)
	rm -rf $(B) manuscript/_build manuscript/.quarto
