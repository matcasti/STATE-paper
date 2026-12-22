# ==============================================================================
# STATE -- numbers of the robustness analyses, for the manuscript
#
# Sourced by R/lib/state-numbers.R, which merges them into `V` (values) and `N`
# (formatted strings, used as `r N$key` in index.qmd). Every key starts with `rb_`
# (simulation) or `es_` (empirical example).
#
# Reads the result files written by
#   R/analysis/state-sim.R              conventional indices, delta calibration
#   R/analysis/state-validate.R         escape time at three noise levels
#   R/analysis/state-inference.R        identifiability map, estimation, estimated smoother
#   R/analysis/state-comparators.R      slow monostable System C, heterogeneous population
#   R/analysis/empirical-sensitivity.R  post hoc analyses of the empirical example
#
# Also defines robustness_claims(): the qualitative statements about these
# analyses, checked against the results by check_claims().
#
# fmt(), rng() and one() are defined in state-numbers.R, which sources this file.
# ==============================================================================


# ---- reading -----------------------------------------------------------------------------------

.rb <- function(f, dir = "simulation") {
  path <- file.path("results", dir, f)
  if (!file.exists(path)) {
    stop("Missing ", path, ". Run `Rscript R/run-all.R` first.", call. = FALSE)
  }
  data.table::fread(path)
}

rb_auc  <- .rb("auc_main.csv")
rb_cal  <- .rb("delta_calibration.csv")
rb_obs  <- .rb("rr_observation.csv")
rb_map  <- .rb("identifiability_map.csv")
rb_est  <- .rb("estimation.csv")
rb_esm  <- .rb("estimated_smoother.csv")
rb_draw <- .rb("estimated_rest_draws.csv")
rb_cmp  <- .rb("comparator_return.csv")
rb_cdo  <- .rb("comparator_dose.csv")
rb_cset <- .rb("comparator_settings.csv")
rb_pop  <- .rb("population.csv")
rb_val  <- .rb("mfpt_validation.csv", dir = "exact")
rb_dose <- .rb("dose_response.csv")
es_sen  <- .rb("sensitivity.csv", dir = "empirical")


# ---- small lookups -----------------------------------------------------------------------------

rb_a   <- function(d) one(rb_auc[descriptor == d])$AUC
rb_c   <- function(q) one(rb_cal[quantity == q])$value
rb_ret <- function(s, h) one(rb_cmp[system == s & H == h])
rb_pf  <- function(f) rb_pop[feature == f]
es     <- function(q) one(es_sen[quantity == q])$value

# the noise level at which the rule tolerance reaches the half-width of the resting basin
# (delta is proportional to sigma, so one point of the grid fixes the line)
rb_dl_per_sigma <- rb_c("delta_rule_sigma_0.100") / 0.10
rb_sig_cross    <- rb_c("basin_half_width") / rb_dl_per_sigma

# estimated smoother, by calibration source and system
rd_widen <- function(n, q = 0.999) {
  qt(1 - (1 - q) / 2, n - 1) * sqrt(1 + 1 / n) / qnorm(1 - (1 - q) / 2)
}

rb_es <- function(src, s) rb_esm[source == src & system == s & fit_usable == TRUE]

rb_auc_rank <- function(x, y) auc_rank(x, y)

# a range "lo--hi", or a single value when both ends round to the same figure
rng1 <- function(lo, hi, d) if (fmt(lo, d) == fmt(hi, d)) fmt(lo, d) else rng(lo, hi, d)

# estimation: unconstrained and constrained fits of one record length
rb_eu <- function(n) rb_est[n_s == n & constrained == FALSE]
rb_ec <- function(n) rb_est[n_s == n & constrained == TRUE]
rb_eq <- .rb("equivalent_sets.csv")


# ---- values ------------------------------------------------------------------------------------

# fits of the longest records that fall outside the axes of Figure 4c (lambda <= 0.62, -1.5 <= kappa <= 2.5)
rb_out <- function(d) sum(d$lambda > 0.62 | d$kappa < -1.5 | d$kappa > 2.5)

VR <- list(

  # Figure 4c: fits outside the plotted window, and the lower bound on the rates
  rb_out_c = fmt(rb_out(rb_ec(max(rb_est$n_s))), 0),
  rb_out_u = fmt(rb_out(rb_eu(max(rb_est$n_s))), 0),
  rb_n_fit = fmt(nrow(rb_ec(max(rb_est$n_s))), 0),
  rb_kmax  = fmt(max(rb_ec(max(rb_est$n_s))$kappa), 1),
  rb_lam_lb = "0.001",

  # escape time at three noise levels (Appendix A)
  rb_mc10 = one(rb_val[abs(sigma - 0.10) < 1e-9])$mc_mean_s,
  rb_se10 = one(rb_val[abs(sigma - 0.10) < 1e-9])$mc_se_s,
  rb_ex10 = one(rb_val[abs(sigma - 0.10) < 1e-9])$exact_s,
  rb_mc20_fine = one(rb_val[abs(sigma - 0.20) < 1e-9 & abs(dt - 0.005) < 1e-9])$mc_mean_s,
  rb_se20_fine = one(rb_val[abs(sigma - 0.20) < 1e-9 & abs(dt - 0.005) < 1e-9])$mc_se_s,
  rb_dt_fine   = 0.005,

  # conventional indices in the main ensemble
  rb_auc_resid30 = rb_a("resid30"),
  rb_auc_rec30   = rb_a("rec30"),
  rb_auc_T63     = rb_a("T63"),
  rb_auc_sd_y    = max(rb_obs$AUC_sd_y),
  rb_auc_sd_y_lo = min(rb_obs$AUC_sd_y),
  rb_auc_rmssd_hi = max(rb_obs$AUC_rmssd_y),
  rb_auc_rmssd_lo = min(rb_obs$AUC_rmssd_y),

  # tolerance calibration
  rb_dl_ownA   = rb_c("delta_own_A"),
  rb_dl_ownB   = rb_c("delta_own_B"),
  rb_sig_cross = rb_sig_cross,

  # no pulse at all
  rb_pt_u0     = one(rb_dose[abs(sigma - 0.10) < 1e-9 & u_S == 0])$P_transition_B,
  rb_pt_u0_hi  = one(rb_dose[abs(sigma - 0.20) < 1e-9 & u_S == 0])$P_transition_B,

  # identifiability map (measurement noise 10 a.u.)
  rb_map_r1  = one(rb_map[case == "rate ratio" & x == 1 & sd_eps == 10])$cor_S,
  rb_map_r2  = one(rb_map[case == "rate ratio" & x == 2 & sd_eps == 10])$cor_S,
  rb_map_r8  = one(rb_map[case == "rate ratio" & x == 8 & sd_eps == 10])$cor_S,
  rb_map_r8P = one(rb_map[case == "rate ratio" & x == 8 & sd_eps == 10])$cor_P,
  rb_map_k8P = one(rb_map[case == "coupling" & x == 0.8 & sd_eps == 10])$cor_P,

  # estimation from stationary records (Proposition 1 (iv); no start uses the true values)
  rb_est_R      = rb_est[n_s == 600 & constrained == TRUE, .N],
  rb_est_n1     = 600,
  rb_est_n2     = 3000,
  rb_est_starts = 8,

  # the four observationally equivalent sets, in the order of equivalent_sets.csv
  rb_eq_lam_sw  = rb_eq[set == "equivalent_1"]$lambda,
  rb_eq_k1      = rb_eq[set == "equivalent_1"]$kappa,
  rb_eq_k2      = rb_eq[set == "equivalent_2"]$kappa,
  rb_eq_k3      = rb_eq[set == "equivalent_3"]$kappa,
  rb_eq_cS0     = rb_eq[set == "truth"]$cor_S,
  rb_eq_cS1     = rb_eq[set == "equivalent_1"]$cor_S,
  rb_eq_cS2     = rb_eq[set == "equivalent_2"]$cor_S,
  rb_eq_cS3     = rb_eq[set == "equivalent_3"]$cor_S,

  # unconstrained fits
  rb_est_u_corS2 = median(rb_eu(3000)$cor_S),
  rb_est_u_low2  = 100 * mean(rb_eu(3000)$cor_S < 0.5),
  rb_est_u_neg2  = 100 * mean(rb_eu(3000)$cor_S < 0),

  # constrained fits
  rb_est_corS1  = median(rb_ec(600)$cor_S),
  rb_est_corS2  = median(rb_ec(3000)$cor_S),
  rb_est_corP2  = median(rb_ec(3000)$cor_P),
  rb_est_lam2   = median(rb_ec(3000)$lambda),
  rb_est_lamiqr2_lo = quantile(rb_ec(3000)$lambda, 0.25)[[1]],
  rb_est_lamiqr2_hi = quantile(rb_ec(3000)$lambda, 0.75)[[1]],
  rb_est_mu2    = median(rb_ec(3000)$mu),
  rb_est_muiqr2_lo  = quantile(rb_ec(3000)$mu, 0.25)[[1]],
  rb_est_muiqr2_hi  = quantile(rb_ec(3000)$mu, 0.75)[[1]],
  rb_est_kap2   = median(rb_ec(3000)$kappa),
  rb_est_kapiqr2_lo = quantile(rb_ec(3000)$kappa, 0.25)[[1]],
  rb_est_kapiqr2_hi = quantile(rb_ec(3000)$kappa, 0.75)[[1]],
  rb_est_bound1 = 100 * mean(rb_ec(600)$mu / rb_ec(600)$lambda < 1.01),
  rb_est_bound2 = 100 * mean(rb_ec(3000)$mu / rb_ec(3000)$lambda < 1.01),
  rb_est_better = 100 * mean(rb_est[constrained == TRUE]$neg_loglik <= rb_est[constrained == TRUE]$neg_loglik_truth + 1e-6),

  # descriptors with estimated parameters
  rb_esm_R       = nrow(rb_es("in_basin", "A")),
  rb_esm_drawnB  = one(rb_draw[system == "B"])$drawn,
  rb_esm_inB_pct = 100 * one(rb_draw[system == "B"])$kept / one(rb_draw[system == "B"])$drawn,
  rb_esm_retA    = 100 * mean(rb_es("in_basin", "A")$returned),
  rb_esm_retB    = 100 * mean(rb_es("in_basin", "B")$returned),
  rb_esm_aucT    = rb_auc_rank(rb_es("in_basin", "A")$Trec, rb_es("in_basin", "B")$Trec),
  rb_esm_aucbl   = rb_auc_rank(rb_es("in_basin", "A")$bl_sd, rb_es("in_basin", "B")$bl_sd),
  rb_esm_dlA     = median(rb_es("in_basin", "A")$delta),
  rb_esm_dlB     = median(rb_es("in_basin", "B")$delta),
  rb_esm_any_crossed = 100 * mean(rb_es("any", "B")$rest_crossed),
  rb_esm_any_retB    = 100 * mean(rb_es("any", "B")$returned),
  rb_esm_any_dlB     = median(rb_es("any", "B")$delta),
  rb_esm_any_lamB    = median(rb_es("any", "B")$lambda),
  rb_esm_any_aucT    = rb_auc_rank(rb_es("any", "A")$Trec, rb_es("any", "B")$Trec),

  # slow monostable System C
  rb_uC_ratio = one(rb_cset[quantity == "u_C_over_u_B"])$value,
  rb_s0       = one(rb_cset[quantity == "s0"])$value,
  rb_Hlong    = max(rb_cmp$H),
  rb_retB55   = rb_ret("B", 55)$P_return,  rb_retB600 = rb_ret("B", max(rb_cmp$H))$P_return,
  rb_retC55   = rb_ret("C", 55)$P_return,  rb_retC600 = rb_ret("C", max(rb_cmp$H))$P_return,
  rb_rec30B   = rb_ret("B", 55)$rec30,     rb_rec30C  = rb_ret("C", 55)$rec30,
  rb_trB      = rb_ret("B", 55)$Trec_q50,  rb_trC     = rb_ret("C", 55)$Trec_q50,
  rb_mult_lo  = min(rb_cdo$multiplier),    rb_mult_hi = max(rb_cdo$multiplier),
  rb_dB55_lo  = min(rb_cdo[system == "B"]$P_return_55),  rb_dB55_hi  = max(rb_cdo[system == "B"]$P_return_55),
  rb_dB600_lo = min(rb_cdo[system == "B"]$P_return_600), rb_dB600_hi = max(rb_cdo[system == "B"]$P_return_600),
  rb_dC55_hi  = max(rb_cdo[system == "C"]$P_return_55),  rb_dC55_lo  = min(rb_cdo[system == "C"]$P_return_55),
  rb_dC600_lo = min(rb_cdo[system == "C"]$P_return_600),

  # heterogeneous population
  rb_pop_R      = 1000,
  rb_pop_u      = sort(unique(rb_pop$u_S)),
  rb_pop_tr_lo  = min(rb_pf("Trec")$AUC),     rb_pop_tr_hi  = max(rb_pf("Trec")$AUC),
  rb_pop_bl_lo  = min(rb_pf("bl_sd")$AUC),    rb_pop_bl_hi  = max(rb_pf("bl_sd")$AUC),
  rb_pop_ac_lo  = min(rb_pf("bl_ac1")$AUC),   rb_pop_ac_hi  = max(rb_pf("bl_ac1")$AUC),
  rb_pop_dm_lo  = min(rb_pf("Dmax")$AUC),     rb_pop_dm_hi  = max(rb_pf("Dmax")$AUC),
  rb_pop_re_lo  = min(rb_pf("resid30")$AUC),
  rb_pop_t63_lo = min(rb_pf("T63")$AUC),
  rb_pop_dlB_lo = min(rb_pf("delta_median")$value_B), rb_pop_dlB_hi = max(rb_pf("delta_median")$value_B),
  rb_pop_retA   = min(rb_pf("P_return")$value_A),
  rb_pop_retB_lo = min(rb_pf("P_return")$value_B), rb_pop_retB_hi = max(rb_pf("P_return")$value_B),
  rb_pop_trB_lo  = min(rb_pf("P_transition")$value_B), rb_pop_trB_hi = max(rb_pf("P_transition")$value_B),
  rb_pop_trA_hi  = max(rb_pf("P_transition")$value_A),

  # widening of the predictive over the Gaussian tolerance, at the default quantile of recovery_descriptors()
  rd_w10        = rd_widen(10),
  rd_w30        = rd_widen(30),
  rd_w10_99     = rd_widen(10, 0.99),
  rd_w30_99     = rd_widen(30, 0.99),

  # empirical example, post hoc
  es_null_iid   = es("null_displaced_iid_pct"),
  es_null_ar1   = es("null_displaced_ar1_pct"),
  es_ac1        = es("ref_ac1_median"),
  es_obs_disp   = es("observed_displaced_pct"),
  es_pred_ratio = es("delta_pred_over_primary_median"),
  es_pred_nd    = es("pred_not_displaced"),
  es_pred_ret   = es("pred_returned"),
  es_pred_nr    = es("pred_no_return"),
  es_ep2_n      = es("ep2_n"),
  es_ref2_nd    = es("ep2_ref2_not_displaced"),
  es_ref2_ret   = es("ep2_ref2_returned"),
  es_ref2_nr    = es("ep2_ref2_no_return"),
  es_len2       = es("ep2_primary_lengthened"),
  es_len1       = es("ep1_primary_lengthened"),
  es_bridge     = es("returned_bridged_gap"),
  es_ret_total  = es("returned_total"),
  es_conv_in    = es("conv_recovered_mean_within_delta_displaced"),
  es_conv_disp  = es("conv_displaced"),
  es_conv_out   = es("conv_returned_but_mean_outside"),
  es_conv_rho   = es("conv_spearman_reactivity_recovery"),
  es_conv_react = es("conv_median_abs_reactivity"),
  es_conv_recov = es("conv_median_abs_recovery"),
  es_lat_n      = es("latent_n"),
  es_lat_conv   = es("latent_converged"),
  es_lat_relax  = es("latent_relax_median_s"),
  es_lat_relax_lo = es("latent_relax_q25_s"),
  es_lat_relax_hi = es("latent_relax_q75_s"),
  es_lat_noise  = es("latent_noise_share_median"),
  es_lat_nd     = es("latent_not_displaced"),
  es_lat_ret    = es("latent_returned"),
  es_lat_nr     = es("latent_no_return"),
  es_lat_agree  = es("latent_agreement_pct"),
  es_lat_kappa  = es("latent_kappa"),
  es_lat_unc    = es("latent_uncertain"),
  es_lat_pret   = es("latent_p_return_given_displaced_median")
)


# ---- formatted strings -------------------------------------------------------------------------

NR <- with(VR, list(

  rb_out_c = rb_out_c, rb_out_u = rb_out_u, rb_n_fit = rb_n_fit, rb_kmax = rb_kmax, rb_lam_lb = rb_lam_lb,

  rb_mc10 = fmt(rb_mc10, 1), rb_se10 = fmt(rb_se10, 1), rb_ex10 = fmt(rb_ex10, 1),
  rb_mc20_fine = fmt(rb_mc20_fine, 1), rb_se20_fine = fmt(rb_se20_fine, 1), rb_dt_fine = fmt(rb_dt_fine, 3),

  rb_auc_resid30 = fmt(rb_auc_resid30, 2), rb_auc_rec30 = fmt(rb_auc_rec30, 2), rb_auc_T63 = fmt(rb_auc_T63, 2),
  rb_auc_sd_y = rng1(rb_auc_sd_y_lo, rb_auc_sd_y, 2), rb_auc_rmssd = rng1(rb_auc_rmssd_lo, rb_auc_rmssd_hi, 2),

  rb_dl_ownA = fmt(rb_dl_ownA, 0), rb_dl_ownB = fmt(rb_dl_ownB, 0), rb_sig_cross = fmt(rb_sig_cross, 2),

  rb_pt_u0 = fmt(rb_pt_u0, 0), rb_pt_u0_hi = fmt(rb_pt_u0_hi, 0),

  rb_map_r1 = fmt(rb_map_r1, 2), rb_map_r2 = fmt(rb_map_r2, 2), rb_map_r8 = fmt(rb_map_r8, 2),
  rb_map_r8P = fmt(rb_map_r8P, 2), rb_map_k8P = fmt(rb_map_k8P, 2),

  rb_est_R = fmt(rb_est_R, 0), rb_est_n1 = fmt(rb_est_n1, 0), rb_est_n2 = fmt(rb_est_n2, 0),
  rb_est_n1_min = fmt(rb_est_n1 / 60, 0), rb_est_n2_min = fmt(rb_est_n2 / 60, 0), rb_est_starts = fmt(rb_est_starts, 0),
  rb_eq_lam_sw = fmt(rb_eq_lam_sw, 2),
  rb_eq_k1 = fmt(rb_eq_k1, 2), rb_eq_k2 = fmt(rb_eq_k2, 2), rb_eq_k3 = fmt(rb_eq_k3, 2),
  rb_eq_cS0 = fmt(rb_eq_cS0, 2), rb_eq_cS1 = fmt(rb_eq_cS1, 2), rb_eq_cS2 = fmt(rb_eq_cS2, 2), rb_eq_cS3 = fmt(rb_eq_cS3, 2),
  rb_est_u_corS2 = fmt(rb_est_u_corS2, 2), rb_est_u_low2 = fmt(rb_est_u_low2, 0), rb_est_u_neg2 = fmt(rb_est_u_neg2, 0),
  rb_est_corS1 = fmt(rb_est_corS1, 2), rb_est_corS2 = fmt(rb_est_corS2, 2), rb_est_corP2 = fmt(rb_est_corP2, 2),
  rb_est_lam2 = fmt(rb_est_lam2, 2), rb_est_lam_iqr = rng(rb_est_lamiqr2_lo, rb_est_lamiqr2_hi, 2),
  rb_est_mu2 = fmt(rb_est_mu2, 2), rb_est_mu_iqr = rng(rb_est_muiqr2_lo, rb_est_muiqr2_hi, 2),
  rb_est_kap2 = fmt(rb_est_kap2, 2), rb_est_kap_iqr = rng(rb_est_kapiqr2_lo, rb_est_kapiqr2_hi, 2),
  rb_est_bound1 = fmt(rb_est_bound1, 0), rb_est_bound2 = fmt(rb_est_bound2, 0),
  rb_est_better = fmt(rb_est_better, 0),

  rb_esm_R = fmt(rb_esm_R, 0), rb_esm_drawnB = fmt(rb_esm_drawnB, 0), rb_esm_inB_pct = fmt(rb_esm_inB_pct, 0),
  rb_esm_retA = fmt(rb_esm_retA, 1), rb_esm_retB = fmt(rb_esm_retB, 1),
  rb_esm_aucT = fmt(rb_esm_aucT, 2), rb_esm_aucbl = fmt(rb_esm_aucbl, 2),
  rb_esm_dlA = fmt(rb_esm_dlA, 0), rb_esm_dlB = fmt(rb_esm_dlB, 0),
  rb_esm_any_crossed = fmt(rb_esm_any_crossed, 0), rb_esm_any_retB = fmt(rb_esm_any_retB, 0),
  rb_esm_any_dlB = fmt(rb_esm_any_dlB, 0), rb_esm_any_lamB = fmt(rb_esm_any_lamB, 3),
  rb_esm_any_aucT = fmt(rb_esm_any_aucT, 2),

  rb_uC_ratio = fmt(rb_uC_ratio, 2), rb_s0 = fmt(rb_s0, 1), rb_Hlong = fmt(rb_Hlong, 0),
  rb_retB55 = fmt(rb_retB55, 1), rb_retB600 = fmt(rb_retB600, 0),
  rb_retC55 = fmt(rb_retC55, 1), rb_retC600 = fmt(rb_retC600, 1),
  rb_rec30B = fmt(rb_rec30B, 0), rb_rec30C = fmt(rb_rec30C, 0),
  rb_trB = fmt(rb_trB, 0), rb_trC = fmt(rb_trC, 0),
  rb_mult_lo = fmt(rb_mult_lo, 2), rb_mult_hi = fmt(rb_mult_hi, 1),
  rb_dB55 = rng(rb_dB55_lo, rb_dB55_hi, 0), rb_dB600 = rng(rb_dB600_lo, rb_dB600_hi, 0),
  rb_dC55_hi = fmt(rb_dC55_hi, 0), rb_dC55_lo = fmt(rb_dC55_lo, 0), rb_dC600_lo = fmt(rb_dC600_lo, 0),

  rb_pop_R = fmt(rb_pop_R, 0),
  rb_pop_u = paste(fmt(rb_pop_u, 2), collapse = ", "),
  rb_pop_tr = rng(rb_pop_tr_lo, rb_pop_tr_hi, 2), rb_pop_bl = rng(rb_pop_bl_lo, rb_pop_bl_hi, 2),
  rb_pop_ac = rng(rb_pop_ac_lo, rb_pop_ac_hi, 2), rb_pop_dm = rng(rb_pop_dm_lo, rb_pop_dm_hi, 2),
  rb_pop_re_lo = fmt(floor(100 * rb_pop_re_lo) / 100, 2), rb_pop_t63_lo = fmt(floor(100 * rb_pop_t63_lo) / 100, 2),
  rb_pop_dlB = rng(rb_pop_dlB_lo, rb_pop_dlB_hi, 0),
  rb_pop_retA = fmt(rb_pop_retA, 0), rb_pop_retB = rng(rb_pop_retB_lo, rb_pop_retB_hi, 0),
  rb_pop_trB = rng(rb_pop_trB_lo, rb_pop_trB_hi, 0), rb_pop_trA_hi = fmt(rb_pop_trA_hi, 1),

  rd_w10 = fmt(rd_w10, 2), rd_w30 = fmt(rd_w30, 2), rd_w10_99 = fmt(rd_w10_99, 2), rd_w30_99 = fmt(rd_w30_99, 2),

  es_null_iid = fmt(es_null_iid, 0), es_null_ar1 = fmt(es_null_ar1, 0), es_ac1 = fmt(es_ac1, 2),
  es_obs_disp = fmt(es_obs_disp, 0), es_pred_ratio = fmt(es_pred_ratio, 2),
  es_pred_nd = fmt(es_pred_nd, 0), es_pred_ret = fmt(es_pred_ret, 0), es_pred_nr = fmt(es_pred_nr, 0),
  es_ep2_n = fmt(es_ep2_n, 0), es_ref2_nd = fmt(es_ref2_nd, 0), es_ref2_ret = fmt(es_ref2_ret, 0),
  es_ref2_nr = fmt(es_ref2_nr, 0), es_len2 = fmt(es_len2, 0), es_len1 = fmt(es_len1, 0),
  es_bridge = fmt(es_bridge, 0), es_ret_total = fmt(es_ret_total, 0),
  es_conv_in = fmt(es_conv_in, 0), es_conv_disp = fmt(es_conv_disp, 0), es_conv_out = fmt(es_conv_out, 0),
  es_conv_rho = fmt(es_conv_rho, 2), es_conv_react = fmt(es_conv_react, 0), es_conv_recov = fmt(es_conv_recov, 0),
  es_lat_n = fmt(es_lat_n, 0), es_lat_conv = fmt(es_lat_conv, 0),
  es_lat_relax = fmt(es_lat_relax, 0), es_lat_relax_iqr = rng(es_lat_relax_lo, es_lat_relax_hi, 0),
  es_lat_noise = fmt(100 * es_lat_noise, 0),
  es_lat_nd = fmt(es_lat_nd, 0), es_lat_ret = fmt(es_lat_ret, 0), es_lat_nr = fmt(es_lat_nr, 0),
  es_lat_agree = fmt(es_lat_agree, 0), es_lat_kappa = fmt(es_lat_kappa, 2), es_lat_unc = fmt(es_lat_unc, 0)
))


# ---- claims ledger -------------------------------------------------------------------------------

robustness_claims <- function() with(VR, data.table::data.table(

  claim = c(
    "Sec. 6/App. B.4  conventional recovery indices taken from the same phase also separate A from B (AUC >= 0.99 or <= 0.01)",
    "Sec. 6  SD and RMSSD of the RR-like signal at baseline separate only weakly (AUC 0.45-0.6)",
    "App. A  Monte Carlo at sigma = 0.10 within 6% of the exact escape time; finer step closer at sigma = 0.20",
    "App. B.1  rule delta exceeds the basin half-width only above sigma of about 0.12 (between 0.11 and 0.13)",
    "App. B.1  a tolerance calibrated on System B's own baseline exceeds the basin half-width",
    "App. B.2  the pulse raises the regime shift well above its no-pulse level (no-pulse < 25%)",
    "App. B.3  reconstruction rises monotonically with the rate ratio, starting near the 1/sqrt(2) ceiling",
    "App. B.3  four equivalent sets; two of them reconstruct S with the wrong sign",
    "App. B.3  unconstrained fits: reconstruction of S clearly worse than with the true model (median at least 0.1 lower)",
    "App. B.3  constrained fits: kappa and mu spread widely, yet the reconstruction stays within 0.05 of the known-parameter one",
    "App. B.3  constrained multistart fits reach at least the likelihood of the true parameters in every record",
    "App. B.3  with estimated parameters from a resting record in the basin, recovery still separates (AUC >= 0.9; A returns >= 95%, B < 20%)",
    "App. B.3  most 10-min resting records of System B leave the basin (> 80%), and then B appears to return more often (> 50%)",
    "App. B.4  System C returns more often than B at H = 55 s and almost always by the long horizon (> 95%)",
    "App. B.4  rec30 ranks C as less recovered than B",
    "App. B.4  B's return is nearly flat across amplitudes (range <= 10 points); C's falls steeply (from > 90% to < 10%)",
    "App. B.4  population: recovery separates (AUC >= 0.9) while baseline does not (AUC < 0.6), and A always returns",
    "App. B.4  population: peak separation depends on amplitude (from below 0.2 to above 0.9)",
    "App. B.4  population: fixed-time indices separate at least as well as T_rec within one horizon",
    "App. D  displaced under no effect: a minority but not negligible (20-40%), below the observed share",
    "App. D  predictive tolerance and the later reference both leave at most one episode without return",
    "App. D  latent model: no episode without return, agreement with windows >= 80%",
    "App. D  conventional recovery mean within delta in most displaced episodes (> 80%)"),

  ok = c(
    rb_auc_resid30 >= 0.99 & rb_auc_T63 >= 0.99 & rb_auc_rec30 <= 0.01,
    rb_auc_sd_y_lo > 0.45 & rb_auc_sd_y < 0.6 & rb_auc_rmssd_lo > 0.45 & rb_auc_rmssd_hi < 0.6,
    abs(rb_mc10 / rb_ex10 - 1) <= 0.06 & abs(rb_mc20_fine - one(rb_val[abs(sigma - 0.20) < 1e-9 & dt == 0.02])$exact_s) <
      abs(one(rb_val[abs(sigma - 0.20) < 1e-9 & dt == 0.02])$mc_mean_s - one(rb_val[abs(sigma - 0.20) < 1e-9 & dt == 0.02])$exact_s),
    rb_sig_cross > 0.11 & rb_sig_cross < 0.13,
    rb_dl_ownB > rb_c("basin_half_width"),
    rb_pt_u0 < 25,
    all(diff(rb_map[case == "rate ratio" & sd_eps == 10][order(x)]$cor_S) > 0) & abs(rb_map_r1 - 1 / sqrt(2)) < 0.03,
    nrow(rb_eq) == 4 & rb_eq_cS2 < 0 & rb_eq_cS3 < 0 & rb_eq_cS1 > 0.7,
    one(.rb("rr_identifiability.csv")[model == "coupled"])$cor_S - rb_est_u_corS2 >= 0.1,
    (rb_est_kapiqr2_hi - rb_est_kapiqr2_lo) > 0.1 & abs(rb_est_corS2 - one(.rb("rr_identifiability.csv")[model == "coupled"])$cor_S) < 0.05,
    rb_est_better == 100,
    rb_esm_aucT >= 0.9 & rb_esm_retA >= 95 & rb_esm_retB < 20,
    rb_esm_any_crossed > 80 & rb_esm_any_retB > 50,
    rb_retC55 > rb_retB55 & rb_retC600 > 95,
    rb_rec30C < rb_rec30B,
    (rb_dB55_hi - rb_dB55_lo) <= 10 & rb_dC55_hi > 90 & rb_dC55_lo < 10,
    rb_pop_tr_lo >= 0.9 & rb_pop_bl_hi < 0.6 & rb_pop_ac_hi < 0.6 & rb_pop_retA == 100,
    rb_pop_dm_lo < 0.2 & rb_pop_dm_hi > 0.9,
    rb_pop_re_lo >= rb_pop_tr_hi & rb_pop_t63_lo >= rb_pop_tr_hi,
    es_null_iid > 20 & es_null_ar1 < 40 & es_null_ar1 < es_obs_disp,
    es_pred_nr <= 1 & es_ref2_nr <= 1,
    es_lat_nr == 0 & es_lat_agree >= 80,
    es_conv_in / es_conv_disp > 0.8)
))
