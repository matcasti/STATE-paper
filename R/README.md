# R/ — code

Run everything from the **project root** (paths are relative to it): `make results figures` (or `Rscript R/run-all.R`, which also runs the manuscript checks).

| Path | What it does |
|---|---|
| `run-all.R` | Runs the analysis, the manuscript checks and the figure scripts in order (about 20 min on 4 cores; `analysis/state-inference.R` alone takes about 8 min). |
| `recovery-descriptors.R` | `recovery_descriptors()`: rest mean and SD, tolerance, peak displacement, recovery time and censoring from your own RR (or other) series; `window_means()`: 30-s means from beat times; base R only. `Rscript R/recovery-descriptors.R` runs its self-check. |
| `check-manuscript.R` | Checks `manuscript/index.qmd`: labels exist, `N$` keys exist, no hand-typed results, the qualitative claims still hold. |
| **`lib/`** | Code the other scripts load; it produces nothing by itself. |
| `lib/state-lib.R` | Model parameters, the simulation of the two systems, exact formulas and the resilience descriptors. |
| `lib/state-numbers.R` | Reads `results/` and exposes `N` (formatted strings for the text), `V` (values), `T2` (Table 2) and the claims ledger. The only source of numbers for `manuscript/index.qmd`. |
| `lib/empirical-lib.R` | Functions of the empirical example: reading, beat cleaning, 30-s windows, coverage, descriptors per episode (through `recovery_descriptors()`). |
| `lib/empirical-numbers.R` | Numbers of the empirical example for the text (keys `e_*`, merged into `N` by `state-numbers.R`) and their claims ledger. |
| `lib/robustness-numbers.R` | Numbers of the robustness and post hoc analyses (keys `rb_*` and `es_*`, merged into `N` by `state-numbers.R`) and their claims ledger. |
| `lib/kalman-lib.R` | Kalman filter, smoother and maximum-likelihood fit of the linear two-coordinate model; Ornstein–Uhlenbeck level model with forward-filtering backward-sampling for the empirical example. |
| `lib/state-theme.R` | Figure palette, theme, font choice and `save_fig()`. |
| **`analysis/`** | Scripts that compute; they write to `results/`. |
| `analysis/state-analytic.R` | Exact properties (equilibria, eigenvalues, stationary law, escape time, critical forcing, observability) → `results/exact/`. |
| `analysis/state-validate.R` | Monte Carlo check of the exact escape time → `results/exact/mfpt_validation.csv`. |
| `analysis/empirical-analysis.R` | Empirical example: beats → 30-s heart period → recovery descriptors per episode, over the specification grid → `results/empirical/`. |
| `analysis/state-sim.R` | Main ensemble, RR observation layer, noise sweep, dose–response, tolerance sensitivity, time-step convergence → `results/simulation/` and `results/sessionInfo.txt`. |
| `analysis/state-inference.R` | Identifiability map, maximum-likelihood estimation from stationary records, and the descriptors with an estimated smoother (Appendix B.3) → `results/simulation/`. |
| `analysis/state-comparators.R` | Slow monostable System C, graded amplitudes and a heterogeneous population (Appendix B.4) → `results/simulation/`. |
| `analysis/empirical-sensitivity.R` | Post hoc analyses of the empirical example (Appendix D): displacement under no effect, predictive tolerance, later reference, gaps, conventional indices, latent level → `results/empirical/`. |
| **`figures/`** | Scripts that draw. |
| `figures/fig-main.R` | Figure 1 (schematic: two replicates of the bistable system under the same challenge, descriptors, couplings and observation). |
| `figures/fig-state-sim.R` | Figure 2 and Figure 3 (robustness) → PNG in `manuscript/figures/png/`, vector PDF in `manuscript/figures/print/`. |
| `figures/fig-empirical.R` | Figure 6 (the empirical example) → `fig-empirical.png` and `Figure_6.pdf`. |
| `figures/fig-inference.R` | Figures 4 (inference from an RR-like signal) and 5 (harder comparisons) → `fig-inference.png`, `fig-comparators.png`, `Figure_4.pdf`, `Figure_5.pdf`. |
| **`data/`** | Downloads the public data. |
| `data/download-physionet.R` | Inter-beat intervals, event markers and demographics of the PhysioNet dataset → `data-raw/physionet/`. |
| **`empirical/`** | The specification of the empirical example. |
| `empirical/empirical-spec.R` | Every analytic choice of the empirical example (reference, windows, artifact rule, inclusion, δ quantile, τ, H, figure selection rule), committed before the analysis; read by the scripts, never tuned afterwards. |
| `figures/fig-graphical-abstract.R` | Graphical abstract for the journal (same challenge, different fate; AUC of each descriptor and return rates) → `graphical-abstract.png` and `Graphical_abstract.pdf`. |

Order matters: `analysis/` first, then `figures/`, because figures read `results/`. The empirical example reads `data-raw/physionet/`, which is in the repository (`make data` downloads it again). Seeds are fixed inside each script, so results are reproducible.

## Recovery descriptors on your own recording

```r
source("R/recovery-descriptors.R")

rr <- read.csv("my-recording.csv")       # one row per beat: beat time t_s (s), interval rr_ms (ms)
                                         # cleaned of artefacts beforehand
# 30-s means stamped at the window centre; windows with too few beats are dropped
w  <- window_means(rr$t_s, rr$rr_ms, width = 30)

# 5 min rest, 3 min challenge, 5 min recovery
recovery_descriptors(w$t, w$x, rest_end = 300, challenge_end = 480, horizon = 300,
                     tau = 60, q = 0.99, rule = "predictive")
```

These are the settings of the paper's empirical example (`analysis/empirical-analysis.R`). Use the device's beat times when it records them; `cumsum(rr_ms) / 1000` drifts once beats have been removed. The input takes no `NA`: drop missing windows (as `window_means()` does) rather than fill them.

Defaults of `recovery_descriptors()` itself: `tau = 5` s, `q = 0.999`, `rule = "gaussian"`, `horizon` = everything after the challenge. They suit a dense, smooth signal such as a reconstructed latent distance. On a beat-by-beat series a 5-s dwell is met by chance; take `tau` of at least 20–30 s and at least two smoothing windows. With a short reference (fewer than about 30 samples, such as a few minutes of 30-s means) use `rule = "predictive"`, which widens the band for the uncertainty of the estimated mean and SD.

It returns one row:

| Column | Meaning |
|---|---|
| `rest_mean`, `rest_sd` | Mean and SD of `x` over the resting reference |
| `delta` | Tolerance, in the units of `x` (given, or set by `q` and `rule`) |
| `D_max` | Peak distance from the resting mean after the challenge starts |
| `displaced` | Whether `D_max` exceeded `delta` |
| `returned` | Whether `x` stayed inside the band for `tau` s within the horizon |
| `T_rec` | Seconds after the end of the challenge until that sustained stay began; `NA` when there was none |
| `horizon` | Follow-up actually covered (s) |
| `censored` | `TRUE` when there was no sustained return within the horizon |
| `category` | `"not displaced"`, `"returned"` or `"no return"` |

Summarise recovery over displaced episodes only. Across many episodes, a Kaplan–Meier curve keeps the censored ones:

```r
d   <- do.call(rbind, lapply(episodes, function(e) recovery_descriptors(e$t, e$x, e$rest_end, e$challenge_end, 300)))
d   <- d[d$displaced, ]
fit <- survival::survfit(survival::Surv(ifelse(d$returned, d$T_rec, d$horizon), d$returned) ~ 1)
```

Fix the input signal (window length), `delta` (or `q` and `rule`), `tau` and `horizon` before looking at the data, and report them with the results. Rank-based summaries across groups (such as an AUC of `T_rec`) need a common horizon.
