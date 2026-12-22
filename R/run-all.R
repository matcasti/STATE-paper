# ==============================================================================
# STATE -- regenerate every exact result, simulation, empirical result, table and figure of the manuscript.
#
# Requirements: R (>= 4.3), data.table, ggplot2, patchwork, ragg (pacman installs them).
# Runtime:      about 15 minutes on one core. Seeds are fixed inside each script.
# ==============================================================================

steps <- c(

  # 1. exact results, simulations and the empirical example -> results/
  #    (the public data are in data-raw/physionet/; R/data/download-physionet.R fetches them again)
  "R/analysis/state-analytic.R",
  "R/analysis/state-validate.R",
  "R/analysis/state-sim.R",
  "R/analysis/state-inference.R",        # identifiability map, estimation (about 5 min)
  "R/analysis/state-comparators.R",
  "R/analysis/empirical-analysis.R",
  "R/analysis/empirical-sensitivity.R",

  # 2. labels, N$ keys, hand-typed numbers, claims ledger
  "R/check-manuscript.R",

  # 3. figures and graphical abstract
  #    (PNG in manuscript/figures/png, vector PDF in manuscript/figures/print)
  "R/figures/fig-main.R",
  "R/figures/fig-state-sim.R",
  "R/figures/fig-empirical.R",
  "R/figures/fig-inference.R",
  "R/figures/fig-graphical-abstract.R"
)

for (f in steps) {
  cat("\n>>>", f, "\n")
  source(f, local = new.env())
}

# 4. render the manuscript and collect the upload files:  make submission
#    (numbers are read from results/ through R/lib/state-numbers.R each time it is rendered)
