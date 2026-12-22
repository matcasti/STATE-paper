# ==============================================================================
# STATE -- numbers of the empirical example, for the manuscript
#
# Sourced by R/lib/state-numbers.R, which merges them into `V` (values) and `N`
# (formatted strings, used as `r N$key` in index.qmd). Every key starts with `e_`.
# Reads results/empirical/ (R/analysis/empirical-analysis.R) and the specification.
# Also defines empirical_claims(): the qualitative statements of the empirical section,
# checked against the results by check_claims().
# ==============================================================================

source("R/empirical/empirical-spec.R")

.emp <- function(f) {
  path <- file.path("results", "empirical", f)
  if (!file.exists(path)) {
    stop("Missing ", path, ". Run `Rscript R/analysis/empirical-analysis.R` first.", call. = FALSE)
  }
  read.csv(path, stringsAsFactors = FALSE)
}

e_cov  <- .emp("coverage.csv")
e_des  <- .emp("descriptors.csv")
e_km   <- .emp("km.csv")
e_sec  <- .emp("secondary.csv")
e_ex   <- .emp("examples.csv")
e_demo <- read.csv("data-raw/physionet/demographicCDrisk.csv", check.names = FALSE)


# ---- derived tables ------------------------------------------------------------------------------

e_prim  <- e_des[e_des$primary, ]
e_disp  <- e_prim[e_prim$category != "not displaced", ]
e_ret   <- e_prim[e_prim$category == "returned", ]
e_ids   <- unique(e_cov$id[e_cov$included])
e_both  <- names(which(table(e_prim$id) == 2))

e_count <- function(ep, cat) sum(e_prim$episode == ep & e_prim$category == cat)
e_sec_v <- function(what) e_sec$estimate[e_sec$quantity == what]

# share of episodes in each category under every (q, tau) of the grid
e_grid <- aggregate(
  cbind(not_displaced = category == "not displaced",
        no_return     = category == "no return") ~ q + tau,
  data = e_des, FUN = sum
)

e_ex_ret <- e_ex[e_ex$role == "returned", ]
e_ex_nr  <- e_ex[e_ex$role == "no return", ]

# the participant without return: share of the valid windows of the first recovery phase
# (before the second stressor) that already lay outside its tolerance band
e_win   <- .emp("windows.csv")
e_r1    <- spec$phases[spec$phases$code == "R1", ]
e_nr_w  <- e_win[e_win$id == e_ex_nr$id & e_win$t_mid > e_r1$start & e_win$t_mid < e_r1$end & !is.na(e_win$hp_ms), ]
e_nr_r1 <- mean(abs(e_nr_w$hp_ms - e_ex_nr$rest_mean) > e_ex_nr$delta)


# ---- values ---------------------------------------------------------------------------------------

VE <- list(
  e_n_part     = nrow(e_demo),
  e_n_ids      = length(e_ids),
  e_n_ep       = nrow(e_prim),
  e_n_ep_all   = nrow(e_cov),
  e_n_ep1      = sum(e_prim$episode == 1),
  e_n_ep2      = sum(e_prim$episode == 2),
  e_n_both     = length(e_both),
  e_n_female   = sum(e_demo$Gender[e_demo$Subject_ID %in% e_ids] == "F"),

  e_beats_med  = median(e_cov$n_clean[e_cov$episode == 1 & e_cov$id %in% e_ids]),
  e_beats_drop = 100 * (1 - sum(e_cov$n_clean[e_cov$episode == 1]) / sum(e_cov$n_raw[e_cov$episode == 1])),

  e_sd_med     = median(e_prim$rest_sd[!duplicated(e_prim$id)]),
  e_sd_lo      = min(e_prim$rest_sd),
  e_sd_hi      = max(e_prim$rest_sd),
  e_delta_med  = median(e_prim$delta[!duplicated(e_prim$id)]),
  e_delta_lo   = min(e_prim$delta),
  e_delta_hi   = max(e_prim$delta),

  e1_nd = e_count(1, "not displaced"), e1_ret = e_count(1, "returned"), e1_nr = e_count(1, "no return"),
  e2_nd = e_count(2, "not displaced"), e2_ret = e_count(2, "returned"), e2_nr = e_count(2, "no return"),

  e_nd     = sum(e_prim$category == "not displaced"),
  e_disp   = nrow(e_disp),
  e_ret    = nrow(e_ret),
  e_nr     = sum(e_prim$category == "no return"),
  e_short  = sum(e_disp$peak_signed < 0),
  e_long   = sum(e_disp$peak_signed > 0),
  e_first  = sum(e_ret$T_rec == spec$win_s / 2),
  e_slow   = sum(e_ret$T_rec > spec$win_s / 2),
  e_trec_max = max(e_ret$T_rec),
  e_dm_med   = median(e_disp$D_max),
  e_ratio_med = median(e_disp$D_max / e_disp$delta),

  e_nd_lo = min(e_grid$not_displaced), e_nd_hi = max(e_grid$not_displaced),
  e_nr_lo = min(e_grid$no_return),     e_nr_hi = max(e_grid$no_return),
  e_nd_q_lo  = e_grid$not_displaced[e_grid$q == min(spec$q_grid) & e_grid$tau == spec$tau_primary],
  e_nd_q_hi  = e_grid$not_displaced[e_grid$q == max(spec$q_grid) & e_grid$tau == spec$tau_primary],

  e_rho    = e_sec_v("spearman_peak_over_delta"),
  e_rho_p  = e_sec$p_value[e_sec$quantity == "spearman_peak_over_delta"],
  e_agree  = 100 * e_sec_v("category_agreement"),
  e_auc_na = is.na(e_sec_v("auc_rest_sd")),

  e_ex_ep      = e_ex$episode[1],
  e_ex_rule_ok = e_ex$rule[1] == "as specified",
  e_ex_sd_r    = e_ex_ret$rest_sd, e_ex_sd_n = e_ex_nr$rest_sd,
  e_ex_dm_r    = e_ex_ret$D_max,   e_ex_dm_n = e_ex_nr$D_max,
  e_ex_tr_r    = e_ex_ret$T_rec,
  e_ex_r1_out  = 100 * e_nr_r1,
  e_ex_h       = e_ex_nr$horizon
)


# ---- formatted strings --------------------------------------------------------------------------
# fmt() and rng() are defined in state-numbers.R, which sources this file

pct <- function(k, n) fmt(100 * k / n, 0)

NE <- list(
  e_n_part = fmt(VE$e_n_part, 0), e_n_ids = fmt(VE$e_n_ids, 0), e_n_female = fmt(VE$e_n_female, 0),
  e_n_ep = fmt(VE$e_n_ep, 0), e_n_ep_all = fmt(VE$e_n_ep_all, 0),
  e_n_ep1 = fmt(VE$e_n_ep1, 0), e_n_ep2 = fmt(VE$e_n_ep2, 0), e_n_both = fmt(VE$e_n_both, 0),
  e_beats_med = fmt(VE$e_beats_med, 0), e_beats_drop = fmt(VE$e_beats_drop, 1),

  # specification
  e_win = fmt(spec$win_s, 0), e_min_beats = fmt(spec$min_beats, 0), e_cov_min = fmt(100 * spec$min_coverage, 0),
  e_ref_start = fmt(spec$ref_start, 0), e_ref_end = fmt(spec$ref_end, 0), e_n_ref_win = fmt((spec$ref_end - spec$ref_start) / spec$win_s, 0),
  e_phase_min = fmt(diff(spec$phases$start[1:2]) / 60, 0),
  e_rr_min = fmt(spec$rr_min_ms, 0), e_rr_max = fmt(spec$rr_max_ms, 0),
  e_art = fmt(100 * spec$artifact_frac, 0), e_art_k = fmt(spec$artifact_k, 0),
  e_q = format(spec$q_primary), e_q_lo = format(min(spec$q_grid)), e_q_hi = format(max(spec$q_grid)),
  e_tau = fmt(spec$tau_primary, 0), e_tau_lo = fmt(min(spec$tau_grid), 0), e_tau_hi = fmt(max(spec$tau_grid), 0),
  e_H = fmt(spec$horizon, 0), e_first_win = fmt(spec$win_s / 2, 0),

  # reference and tolerance
  e_sd_med = fmt(VE$e_sd_med, 1), e_sd_rng = rng(VE$e_sd_lo, VE$e_sd_hi, 1),
  e_delta_med = fmt(VE$e_delta_med, 0), e_delta_rng = rng(VE$e_delta_lo, VE$e_delta_hi, 0),

  # response profile, primary specification
  e1_nd = fmt(VE$e1_nd, 0), e1_ret = fmt(VE$e1_ret, 0), e1_nr = fmt(VE$e1_nr, 0),
  e2_nd = fmt(VE$e2_nd, 0), e2_ret = fmt(VE$e2_ret, 0), e2_nr = fmt(VE$e2_nr, 0),
  e_nd = fmt(VE$e_nd, 0), e_nd_pct = pct(VE$e_nd, VE$e_n_ep),
  e_disp = fmt(VE$e_disp, 0), e_ret = fmt(VE$e_ret, 0), e_ret_pct = pct(VE$e_ret, VE$e_disp), e_nr = fmt(VE$e_nr, 0),
  e_short = fmt(VE$e_short, 0), e_long = fmt(VE$e_long, 0),
  e_first = fmt(VE$e_first, 0), e_slow = fmt(VE$e_slow, 0), e_trec_max = fmt(VE$e_trec_max, 0),
  e_dm_med = fmt(VE$e_dm_med, 0), e_ratio_med = fmt(VE$e_ratio_med, 1),

  # specification dependence
  e_nd_rng = rng(VE$e_nd_lo, VE$e_nd_hi, 0), e_nr_rng = rng(VE$e_nr_lo, VE$e_nr_hi, 0),
  e_nd_q_lo = fmt(VE$e_nd_q_lo, 0), e_nd_q_hi = fmt(VE$e_nd_q_hi, 0),

  # within-person consistency
  e_rho = fmt(VE$e_rho, 2), e_rho_p = fmt(VE$e_rho_p, 2), e_agree = fmt(VE$e_agree, 0),

  # the two participants of Figure 6 b
  e_ex_ep = fmt(VE$e_ex_ep, 0),
  e_ex_sd_r = fmt(VE$e_ex_sd_r, 1), e_ex_sd_n = fmt(VE$e_ex_sd_n, 1),
  e_ex_dm_r = fmt(VE$e_ex_dm_r, 0), e_ex_dm_n = fmt(VE$e_ex_dm_n, 0),
  e_ex_tr_r = fmt(VE$e_ex_tr_r, 0), e_ex_h = fmt(VE$e_ex_h, 0), e_win_half = fmt(spec$win_s / 2, 0), e_ex_r1_out = fmt(VE$e_ex_r1_out, 0)
)


# ---- claims ledger of the empirical section ---------------------------------------------------------

empirical_claims <- function() with(VE, data.table::data.table(
  claim = c(
    "Sec. 7  'a minority' of displaced episodes ended without sustained return (< 20%)",
    "Sec. 7  most returned episodes were back 'in the first window' (> 50%)",
    "Sec. 7  heart period 'shortened in most' displaced episodes, lengthened in some",
    "Sec. 7  the share not displaced 'grew' with q (monotone in the grid)",
    "Sec. 7  AUCs 'not estimable' (fewer than three episodes without return)",
    "Sec. 7  example pair taken from episode 2 because episode 1 had no episode without return",
    "Sec. 7  within-person correlation 'weak and imprecise' (rho < 0.5, p > 0.05)",
    "Sec. 7  the participant without return was already outside the band in 'most' of the first recovery (> 50%)"),
  ok = c(
    e_nr / e_disp < 0.2,
    e_first / e_ret > 0.5,
    e_short > e_long & e_long > 0,
    all(diff(e_grid$not_displaced[e_grid$tau == spec$tau_primary][order(e_grid$q[e_grid$tau == spec$tau_primary])]) > 0),
    e_auc_na,
    !e_ex_rule_ok & e_ex_ep == 2,
    e_rho < 0.5 & e_rho_p > 0.05,
    e_ex_r1_out > 50)
))
