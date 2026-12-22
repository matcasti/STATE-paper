# results/ — outputs of the analysis

Written by `R/analysis/`, read by `R/lib/state-numbers.R` (and so by the manuscript). Do not edit by hand; regenerate with `Rscript R/run-all.R`.

`empirical/` is derived from the PhysioNet data in `data-raw/physionet/` and, like them, is shared under the Open Data Commons Open Database License v1.0.

| Path | Content |
|---|---|
| `exact/exact_constants.csv` | A priori tolerance δ, rate λ, barrier and critical forcing u_c. |
| `exact/exact_mfpt.csv` | Exact mean escape time and stationary variances by noise level σ. |
| `exact/mfpt_validation.csv` | Monte Carlo escape time against the exact value. |
| `exact/observability_rank.csv` | Rank of the observability matrix for the three dynamics of Proposition 1. |
| `simulation/ensemble.rds` | Representative trajectories and ensemble bands (Figure 2). |
| `simulation/ensemble_metrics.csv` | Per-replicate descriptors, systems A and B. |
| `simulation/table_ensemble.csv` | Table 2. |
| `simulation/auc_main.csv` | AUC of each descriptor, with bootstrap interval. |
| `simulation/noise_sweep.csv` | Robustness to noise level (Figure 4a, b). |
| `simulation/dose_response.csv` | Response to pulse amplitude (Figure 4c, d). |
| `simulation/delta_sensitivity.csv` | Sensitivity to the tolerance δ (Figure 4e). |
| `simulation/dt_convergence.csv` | Time-step convergence of the integrator. |
| `simulation/rr_observation.csv` | Descriptors and AUC from the latent truth, the RR-like signal and its reconstruction (Table 4). |
| `simulation/rr_identifiability.csv` | Correlation of true and reconstructed coordinates, coupled vs isotropic dynamics (Appendix B.3). |
| `simulation/timescale_sensitivity.csv` | Main contrast and observation layer with a fast parasympathetic coordinate (Appendix B.3). |
| `simulation/run_settings.csv` | Replicate counts used in each analysis. |
| `empirical/windows.csv` | Empirical example: mean heart period of every participant in 30-s windows (the analysed signal). |
| `empirical/coverage.csv` | Share of valid windows per participant, episode and segment; whether the episode was analysed. |
| `empirical/descriptors.csv` | Recovery descriptors and response category of every analysed episode, under every tolerance quantile and dwell time of the specification. |
| `empirical/km.csv` | Kaplan–Meier curves of time to sustained return (Figure 3d). |
| `empirical/secondary.csv` | Exploratory AUCs (NA when not estimable) and within-person consistency across episodes. |
| `empirical/examples.csv` | The two participants drawn in Figure 3b, and how the selection rule was applied. |
| `sessionInfo.txt` | R version and packages of the last run. |
| `claims_check.csv` | Qualitative claims of the text and whether they hold. Regenerated at every render and not tracked. |
