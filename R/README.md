# R/ — code

Run everything from the **project root** (paths are relative to it): `make results figures` (or `Rscript R/run-all.R`, which also runs the manuscript checks).

| Path | What it does |
|---|---|
| `run-all.R` | Runs the analysis, the manuscript checks and the figure scripts in order (~2.5 min). |
| `recovery-descriptors.R` | `recovery_descriptors()`: rest mean and SD, tolerance, peak displacement, recovery time and censoring from your own RR (or other) series; base R only. `Rscript R/recovery-descriptors.R` runs its self-check. |
| `check-manuscript.R` | Checks `manuscript/index.qmd`: labels exist, `N$` keys exist, no hand-typed results, the qualitative claims still hold. |
| **`lib/`** | Code the other scripts load; it produces nothing by itself. |
| `lib/state-lib.R` | Model parameters, the simulation of the two systems, exact formulas and the resilience descriptors. |
| `lib/state-numbers.R` | Reads `results/` and exposes `N` (formatted strings for the text), `V` (values), `T2` (Table 2) and the claims ledger. The only source of numbers for `manuscript/index.qmd`. |
| `lib/empirical-lib.R` | Functions of the empirical example: reading, beat cleaning, 30-s windows, coverage, descriptors per episode (through `recovery_descriptors()`). |
| `lib/empirical-numbers.R` | Numbers of the empirical example for the text (keys `e_*`, merged into `N` by `state-numbers.R`) and their claims ledger. |
| `lib/state-theme.R` | Figure palette, theme, font choice and `save_fig()`. |
| **`analysis/`** | Scripts that compute; they write to `results/`. |
| `analysis/state-analytic.R` | Exact properties (equilibria, eigenvalues, stationary law, escape time, critical forcing, observability) → `results/exact/`. |
| `analysis/state-validate.R` | Monte Carlo check of the exact escape time → `results/exact/mfpt_validation.csv`. |
| `analysis/empirical-analysis.R` | Empirical example: beats → 30-s heart period → recovery descriptors per episode, over the specification grid → `results/empirical/`. |
| `analysis/state-sim.R` | Main ensemble, RR observation layer, noise sweep, dose–response, tolerance sensitivity, time-step convergence → `results/simulation/` and `results/sessionInfo.txt`. |
| **`figures/`** | Scripts that draw. |
| `figures/fig-main.R` | Figure 1 (schematic: two replicates of the bistable system under the same challenge, descriptors, couplings and observation). |
| `figures/fig-state-sim.R` | Figure 2 and Figure 4 (robustness) → PNG in `manuscript/figures/png/`, vector PDF in `manuscript/figures/print/`. |
| `figures/fig-empirical.R` | Figure 3 (the empirical example) → `fig-empirical.png` and `Figure_3.pdf`. |
| **`data/`** | Downloads the public data. |
| `data/download-physionet.R` | Inter-beat intervals, event markers and demographics of the PhysioNet dataset → `data-raw/physionet/`. |
| **`empirical/`** | The specification of the empirical example. |
| `empirical/empirical-spec.R` | Every analytic choice of the empirical example (reference, windows, artifact rule, inclusion, δ quantile, τ, H, figure selection rule), committed before the analysis; read by the scripts, never tuned afterwards. |
| `figures/fig-graphical-abstract.R` | Graphical abstract for the journal (same challenge, different fate; AUC of each descriptor) → `graphical-abstract.png` and `Graphical_abstract.pdf`. |

Order matters: `analysis/` first, then `figures/`, because figures read `results/`. The empirical example reads `data-raw/physionet/`, which is in the repository (`make data` downloads it again). Seeds are fixed inside each script, so results are reproducible.

## Recovery descriptors on your own recording

```r
source("R/recovery-descriptors.R")
rr <- read.csv("my-recording.csv")       # one row per beat, column rr_ms
t  <- cumsum(rr$rr_ms) / 1000            # beat times (s)
# 5 min rest, 3 min challenge, 5 min recovery
recovery_descriptors(t, rr$rr_ms, rest_end = 300, challenge_end = 480, horizon = 300)
```

It returns one row: resting mean and SD, the tolerance `delta`, `D_max`, whether recovery was sustained for `tau` seconds within the horizon (`returned`), `T_rec` (s after the end of the challenge; `NA` and `censored = TRUE` when there was no sustained return), and the horizon actually covered. Fix `delta` (or `q`), `tau` and `horizon` before looking at the data, and report them with the results.
