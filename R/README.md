# R/ — code

Run everything from the **project root** (paths are relative to it): `make results figures` (or `Rscript R/run-all.R`, which also runs the manuscript checks).

| Path | What it does |
|---|---|
| `run-all.R` | Runs the analysis, the manuscript checks and the figure scripts in order (about 20 min on 4 cores; `analysis/state-inference.R` alone takes about 8 min). |
| `recovery-descriptors.R` | `recovery_descriptors()`: rest mean and SD, tolerance, peak displacement, recovery time and censoring from your own RR (or other) series; `window_means()`: 30-s means from beat times; base R only. `Rscript R/recovery-descriptors.R` runs its self-check. |
| `check-manuscript.R` | Checks `manuscript/index.qmd`: labels exist, `N$` keys exist, no hand-typed results, the qualitative claims still hold. |
| **`lib/`** | Code the other scripts load; it produces nothing by itself. |
| `lib/state-lib.R` | Model parameters, the simulation of the two systems, exact formulas and the resilience descriptors. |
| `lib/state-numbers.R` | Reads `results/` and exposes `N` (formatted strings for the text), `V` (values), `T2` and `T3` (Tables 1 and 2) and the claims ledger. The only source of numbers for `manuscript/index.qmd`. |
| `lib/empirical-lib.R` | Functions of the empirical example: reading, beat cleaning, 30-s windows, coverage, descriptors per episode (through `recovery_descriptors()`). |
| `lib/empirical-numbers.R` | Numbers of the empirical example for the text (keys `e_*`, merged into `N` by `state-numbers.R`) and their claims ledger. |
| `lib/robustness-numbers.R` | Numbers of the robustness and post hoc analyses (keys `rb_*` and `es_*`, merged into `N` by `state-numbers.R`) and their claims ledger. |
| `lib/kalman-lib.R` | Kalman filter, smoother and maximum-likelihood fit of the linear two-coordinate model; Ornstein–Uhlenbeck level model with forward-filtering backward-sampling for the empirical example. |
| `lib/crossref-lib.R` | `xref()`: the main-text number of a figure, table, equation or section, for the cross-references of Appendices B–D (`manuscript/_supplementary-body.qmd`). |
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
| `figures/fig-graphical-abstract.R` | Graphical abstract for the journal (same challenge, different fate; AUC of each descriptor and return rates) → `graphical-abstract.png` and `Graphical_abstract.pdf`. |
| `figures/fig-inference.R` | Figures 4 (inference from an RR-like signal) and 5 (harder comparisons) → `fig-inference.png`, `fig-comparators.png`, `Figure_4.pdf`, `Figure_5.pdf`. |
| **`data/`** | Downloads the public data. |
| `data/download-physionet.R` | Inter-beat intervals, event markers and demographics of the PhysioNet dataset → `data-raw/physionet/`. |
| **`empirical/`** | The specification of the empirical example. |
| `empirical/empirical-spec.R` | Every analytic choice of the empirical example (reference, windows, artifact rule, inclusion, δ quantile, τ, H, figure selection rule), committed before the analysis; read by the scripts, never tuned afterwards. |

Order matters: `analysis/` first, then `figures/`, because figures read `results/`. The empirical example reads `data-raw/physionet/`, which is in the repository (`make data` downloads it again). Seeds are fixed inside each script, so results are reproducible.

## Recovery descriptors on your own recording

```r
source("R/recovery-descriptors.R")

rr <- read.csv("my-recording.csv")       # one row per beat, cleaned of artefacts beforehand:
                                         #   t_s    beat time, in seconds from the start of rest
                                         #   rr_ms  interval ending at that beat (ms)
# 30-s means stamped at the window centre, up to the end of the protocol (780 s);
# windows with too few beats are dropped
w  <- window_means(rr$t_s, rr$rr_ms, width = 30, to = 780)

# 5 min rest, 3 min challenge, 5 min recovery; all times on the clock of t_s
recovery_descriptors(w$t, w$x, rest_end = 300, challenge_end = 480, horizon = 300,
                     tau = 60, q = 0.99, rule = "predictive")
```

**Clock.** Time zero is the start of the resting period. If the device exports absolute (Unix) times, subtract the start or event-marker time from the beat times before `window_means()` (in the paper's Empatica E4 files, beat times count from the recording start, so `t_s = start + IBI time - marker`, as `read_participant()` in `lib/empirical-lib.R` does). Its `from =` only sets where the first window starts: the window times it returns stay on the clock of the beat times, and `rest_end` and `challenge_end` must be on that clock too. Give `to =` the end of the protocol; without it the windows stop at the first window edge at or after the last beat. Use the device's beat times when it records them: `cumsum(rr_ms) / 1000` drifts once beats have been removed.

**Settings.** The call above is the one we recommend for new studies: `rule = "predictive"` allows for the uncertainty of a reference of a few minutes of 30-s means (fewer than about 30 samples). The primary analysis of the paper's empirical example (`analysis/empirical-analysis.R` with `lib/empirical-lib.R`, Section 7) used the same windows on a 1800-s session (`to = 1800`), with the reference from 60 to 360 s after the marker (the first minute excluded) and two challenges, 360–720 s and 1080–1440 s, each followed for 360 s. Each episode is passed the reference windows and its own windows only:

```r
ref <- w$t > 60 & w$t < 360
ep1 <- w[ref | (w$t > 360  & w$t < 1080), ]
ep2 <- w[ref | (w$t > 1080 & w$t < 1800), ]

recovery_descriptors(ep1$t, ep1$x, rest_end = 360,  challenge_end = 720,  horizon = 360,
                     tau = 60, q = 0.99, rule = "gaussian")
recovery_descriptors(ep2$t, ep2$x, rest_end = 1080, challenge_end = 1440, horizon = 360,
                     tau = 60, q = 0.99, rule = "gaussian")
```

Beats were cleaned beforehand (first kept if within 300–2000 ms, then kept if within 20% of the median of the 11 remaining beats centred on them, `stats::runmed(rr_ms, 11, endrule = "median")`), and an episode was analysed only if at least 75% of the windows of its reference, challenge and recovery were valid (`lib/empirical-lib.R`). With `window_means()`, which drops invalid windows, count the windows kept against those expected:

```r
ok <- function(lo, hi, n) sum(w$t > lo & w$t < hi) >= 0.75 * n   # n: expected 30-s windows
ok(60, 360, 10) && ok(360,  720,  12) && ok(720,  1080, 12)     # episode 1
ok(60, 360, 10) && ok(1080, 1440, 12) && ok(1440, 1800, 12)     # episode 2
```

With 10 reference windows the Gaussian rule warns that the reference is short; that is expected here.

Drop the samples between the end of the reference and the start of the challenge, as `ep2` does: everything before `rest_end` is taken as reference (from `rest_start` on), and `D_max` is taken from `rest_end` to `challenge_end`. The predictive rule is the post hoc variant of this analysis in Appendix D, which classifies more episodes as not displaced.

**Missing windows.** The input takes no `NA`: drop missing windows (as `window_means()` does) rather than fill them. A dropped window that follows an in-band window counts as inside when a later window exists within the horizon, so with `tau` of two windows a single valid in-band window followed by a gap completes a return; dropped windows at the end of the follow-up are not counted (the last window is credited one window only, and `horizon` ends there). Check the returns whose dwell spans a gap and report them, as Appendix D does. For one returned episode `r` on 30-s windows:

```r
start <- challenge_end + r$T_rec                       # centre of the first window of the stay
need  <- seq(start, start + tau - 30, by = 30)         # window centres the dwell covers
any(!need[need <= max(w$t)] %in% w$t)                  # TRUE: the dwell spans a gap
```

**Input.** `x` is a signed signal: RR, heart period, or a reconstructed coordinate. The function measures distance as `|x - resting mean|` and sets the band from a Gaussian fit to `x` at rest, so it does not take a distance that is already non-negative (such as the 2-D distance of the simulation).

**Defaults** of `recovery_descriptors()` itself: `tau = 5` s, `q = 0.999`, `rule = "gaussian"`, `horizon` = everything after the challenge. They suit a dense, smooth signal. On a beat-by-beat series a 5-s dwell is met by chance; take `tau` of at least 20–30 s and at least two smoothing windows.

It returns one row:

| Column | Meaning |
|---|---|
| `rest_mean`, `rest_sd` | Mean and SD of `x` over the resting reference |
| `delta` | Tolerance, in the units of `x` (given, or set by `q` and `rule`) |
| `D_max` | Peak distance from the resting mean during the challenge (`rest_end` ≤ t ≤ `challenge_end`) |
| `displaced` | Whether `D_max` exceeded `delta` |
| `returned` | Whether `x` stayed inside the band for `tau` s within the horizon |
| `T_rec` | Seconds after the end of the challenge until that sustained stay began; `NA` when there was none. With centre-stamped windows the shortest value is half a window (15 s for 30-s windows), and `T_rec + tau` can exceed `horizon` by up to one window, because each window is credited up to its end |
| `horizon` | Follow-up actually covered (s): up to the last sample, so it can be shorter than requested (345 of 360 s with 30-s windows stamped at their centres) |
| `censored` | `TRUE` when there was no sustained return within the horizon |
| `category` | `"not displaced"`, `"returned"` or `"no return"` |

Summarise recovery over displaced episodes only. Across many episodes, a Kaplan–Meier curve keeps the censored ones. Here `episodes` is a list with one element per episode, each holding its window times `t` and means `x` (reference plus episode, as above) and its `rest_end` and `challenge_end`; `survival` ships with R as a recommended package:

```r
# the recommended specification of the first example
d   <- do.call(rbind, lapply(episodes, function(e)
         recovery_descriptors(e$t, e$x, e$rest_end, e$challenge_end, horizon = 300,
                              tau = 60, q = 0.99, rule = "predictive")))
d   <- d[d$displaced, ]
fit <- survival::survfit(survival::Surv(ifelse(d$returned, d$T_rec, d$horizon), d$returned) ~ 1)
```

Fix the input signal (window length), `delta` (or `q` and `rule`), `tau` and `horizon` before looking at the data, and report them with the results. Rank-based summaries across groups (such as an AUC of `T_rec`) need a common horizon.
