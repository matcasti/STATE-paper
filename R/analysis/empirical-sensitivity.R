# ==============================================================================
# STATE -- empirical example: analyses added after the pre-specified one (Section 7)
#
# None of these was in R/empirical/empirical-spec.R; they answer questions raised in review and are
# reported as such. The pre-specified results (R/analysis/empirical-analysis.R) are not changed.
#
#   1. How often the primary rule calls an episode "displaced" when the stressor has no effect at all.
#   2. A predictive tolerance, which allows for the uncertainty of a mean and SD estimated from
#      about ten reference windows.
#   3. Episode 2 against a reference taken from the end of Recovery 1 (the reference may have drifted).
#   4. Returns whose dwell spans windows without data.
#   5. Conventional reactivity and recovery indices (stressor minus reference, recovery minus reference).
#   6. The latent model on real data: an Ornstein-Uhlenbeck heart-period level plus beat-to-beat and
#      measurement variability, fitted on the reference of each participant, and the descriptors computed
#      on posterior draws of the level, which gives each episode a probability of sustained return.
#
# Input : data-raw/physionet/, results/empirical/ (run R/analysis/empirical-analysis.R first)
# Output: results/empirical/sensitivity.csv      one row per quantity quoted in the text
#         results/empirical/latent_episodes.csv  latent-model descriptors per episode
#         results/empirical/latent_example.csv   posterior band of the two participants of Figure 6 b
#
# Run from the repository root:   Rscript R/analysis/empirical-sensitivity.R      (about 1 min)
# ==============================================================================

source("R/lib/empirical-lib.R")
source("R/lib/kalman-lib.R")

in_dir  <- "data-raw/physionet/PPG"
out_dir <- "results/empirical"

windows     <- read.csv(file.path(out_dir, "windows.csv"))
descriptors <- read.csv(file.path(out_dir, "descriptors.csv"))
examples    <- read.csv(file.path(out_dir, "examples.csv"))

prim <- descriptors[descriptors$primary, ]
z_q  <- qnorm(1 - (1 - spec$q_primary) / 2)

results <- list()
add <- function(quantity, value) results[[length(results) + 1]] <<- data.frame(quantity = quantity, value = value)


# ---- 1. "displaced" under no stressor effect --------------------------------------------------------

# Each analysed episode keeps its own numbers of valid reference and challenge windows; windows are
# Gaussian with no change at all between reference and stressor. Independent windows, and windows with
# the lag-1 autocorrelation observed in the reference segments (median across participants).
n_valid <- function(id, from, to) {
  w <- windows[windows$id == id & windows$t_mid > from & windows$t_mid < to, ]
  sum(!is.na(w$hp_ms))
}

ep <- spec$episodes
prim$n_ref  <- mapply(n_valid, prim$id, spec$ref_start, spec$ref_end)
prim$n_chal <- mapply(function(id, e) n_valid(id, ep$challenge_start[e], ep$challenge_end[e]), prim$id, prim$episode)

ref_ac1 <- vapply(unique(prim$id), function(id) {
  x <- windows$hp_ms[windows$id == id & windows$t_mid > spec$ref_start & windows$t_mid < spec$ref_end]
  x <- x[!is.na(x)]
  cor(x[-1], x[-length(x)])
}, numeric(1))

null_displaced <- function(n_ref, n_chal, phi, n_sim = 20000L) {

  n   <- n_ref + n_chal
  eps <- matrix(rnorm(n * n_sim), n)
  x   <- eps
  if (phi != 0) {
    x[1, ] <- eps[1, ] / sqrt(1 - phi^2)
    for (k in 2:n) x[k, ] <- phi * x[k - 1, ] + eps[k, ]
  }

  ref  <- x[seq_len(n_ref), , drop = FALSE]
  chal <- x[n_ref + seq_len(n_chal), , drop = FALSE]
  m    <- colMeans(ref)
  s    <- apply(ref, 2, sd)

  mean(apply(abs(chal - matrix(m, n_chal, n_sim, byrow = TRUE)), 2, max) > z_q * s)
}

set.seed(spec$seed)
phi_ref <- median(ref_ac1)
fp_iid  <- mean(mapply(null_displaced, prim$n_ref, prim$n_chal, 0))
fp_ar1  <- mean(mapply(null_displaced, prim$n_ref, prim$n_chal, phi_ref))

add("null_displaced_iid_pct", 100 * fp_iid)
add("null_displaced_ar1_pct", 100 * fp_ar1)
add("ref_ac1_median",         phi_ref)
add("observed_displaced_pct", 100 * mean(prim$category != "not displaced"))


# ---- 2. predictive tolerance --------------------------------------------------------------------------

# delta = t quantile x s x sqrt(1 + 1/n): a band that a new reference window would leave with
# probability 1 - q, allowing for the estimated mean and SD.
delta_pred <- qt(1 - (1 - spec$q_primary) / 2, df = prim$n_ref - 1) * prim$rest_sd * sqrt(1 + 1 / prim$n_ref)

recount <- function(delta_new) {

  cat_new <- character(nrow(prim))

  for (i in seq_len(nrow(prim))) {
    win <- windows[windows$id == prim$id[i], ]
    e   <- prim$episode[i]
    use <- ((win$t_mid > spec$ref_start & win$t_mid < spec$ref_end) |
            (win$t_mid > ep$challenge_start[e] & win$t_mid < ep$challenge_end[e] + spec$horizon)) &
           !is.na(win$hp_ms)

    r <- recovery_descriptors(win$t_mid[use], win$hp_ms[use], rest_end = ep$challenge_start[e],
                              challenge_end = ep$challenge_end[e], horizon = spec$horizon,
                              tau = spec$tau_primary, delta = delta_new[i])
    cat_new[i] <- response_category(r$D_max, r$delta, r$returned)
  }

  cat_new
}

cat_pred <- recount(delta_pred)

add("delta_pred_over_primary_median", median(delta_pred / prim$delta))
add("pred_not_displaced",             sum(cat_pred == "not displaced"))
add("pred_returned",                  sum(cat_pred == "returned"))
add("pred_no_return",                 sum(cat_pred == "no return"))


# ---- 3. episode 2 against the end of Recovery 1 ----------------------------------------------------------

# Reference: the last 4 min of Recovery 1 (840-1080 s), immediately before Stress 2. Same rules otherwise.
ref2 <- c(840, 1080)

ep2 <- prim[prim$episode == 2, ]
cat_ref2 <- vapply(seq_len(nrow(ep2)), function(i) {

  win <- windows[windows$id == ep2$id[i], ]
  use <- ((win$t_mid > ref2[1] & win$t_mid < ref2[2]) |
          (win$t_mid > ep$challenge_start[2] & win$t_mid < ep$challenge_end[2] + spec$horizon)) &
         !is.na(win$hp_ms)

  if (sum(use & win$t_mid < ref2[2]) < 3) return(NA_character_)

  r <- recovery_descriptors(win$t_mid[use], win$hp_ms[use], rest_end = ep$challenge_start[2],
                            challenge_end = ep$challenge_end[2], horizon = spec$horizon,
                            tau = spec$tau_primary, q = spec$q_primary)
  response_category(r$D_max, r$delta, r$returned)
}, character(1))

add("ep2_n",                     nrow(ep2))
add("ep2_ref2_not_displaced",    sum(cat_ref2 == "not displaced", na.rm = TRUE))
add("ep2_ref2_returned",         sum(cat_ref2 == "returned",      na.rm = TRUE))
add("ep2_ref2_no_return",        sum(cat_ref2 == "no return",     na.rm = TRUE))
add("ep2_primary_lengthened",    sum(ep2$category != "not displaced" & ep2$peak_signed > 0))
add("ep1_primary_lengthened",    sum(prim$episode == 1 & prim$category != "not displaced" & prim$peak_signed > 0))
add("ep2_noreturn_example_ref2", sum(ep2$id %in% examples$id[examples$role == "no return"] & cat_ref2 == "no return", na.rm = TRUE))


# ---- 4. returns whose dwell spans windows without data ----------------------------------------------------

bridged <- vapply(which(prim$category == "returned"), function(i) {
  e     <- prim$episode[i]
  start <- ep$challenge_end[e] + prim$T_rec[i]
  win   <- windows[windows$id == prim$id[i] & windows$t_mid >= start & windows$t_mid < start + spec$tau_primary, ]
  any(is.na(win$hp_ms))
}, logical(1))

add("returned_bridged_gap", sum(bridged))
add("returned_total",       sum(prim$category == "returned"))


# ---- 5. conventional reactivity and recovery --------------------------------------------------------------

seg_mean <- function(id, from, to) mean(windows$hp_ms[windows$id == id & windows$t_mid > from & windows$t_mid < to], na.rm = TRUE)

prim$reactivity <- mapply(function(id, e) seg_mean(id, ep$challenge_start[e], ep$challenge_end[e]), prim$id, prim$episode) - prim$rest_mean
prim$recovery   <- mapply(function(id, e) seg_mean(id, ep$challenge_end[e], ep$challenge_end[e] + spec$horizon), prim$id, prim$episode) - prim$rest_mean

# A conventional reading calls an episode recovered when the mean of the recovery phase lies within the
# same tolerance band as the descriptors use.
disp <- prim$category != "not displaced"
add("conv_recovered_mean_within_delta_displaced", sum(disp & abs(prim$recovery) <= prim$delta))
add("conv_displaced",                             sum(disp))
add("conv_returned_but_mean_outside",             sum(prim$category == "returned" & abs(prim$recovery) > prim$delta))
add("conv_spearman_reactivity_recovery",          cor(prim$reactivity, prim$recovery, method = "spearman"))
add("conv_median_abs_reactivity",                 median(abs(prim$reactivity)))
add("conv_median_abs_recovery",                   median(abs(prim$recovery)))


# ---- 6. the latent model on real data -----------------------------------------------------------------------

grid_step <- 5        # s; the level is estimated on a 5-s grid of mean heart period
n_draws   <- 1000L

ids_used <- unique(prim$id)

latent <- do.call(rbind, lapply(ids_used, function(id) {

  beats <- clean_beats(read_participant(file.path(in_dir, id)))
  g     <- grid_heart_period(beats, grid_step)

  ref <- g$t_mid > spec$ref_start & g$t_mid < spec$ref_end
  fit <- fit_level(g$hp_ms[ref])

  # the model is fitted on the reference only; the whole session is then smoothed with it
  draws   <- sample_level(g$hp_ms, fit, n_draws)
  sd_lat  <- sqrt(fit[["q"]] / (1 - fit[["phi"]]^2))
  delta_l <- z_q * sd_lat

  do.call(rbind, lapply(prim$episode[prim$id == id], function(e) {

    dd <- draw_descriptors(g$t_mid, draws, fit[["m"]], delta_l, ep$challenge_start[e],
                           ep$challenge_end[e], spec$horizon, spec$tau_primary)

    p_disp <- mean(dd$displaced)
    p_ret  <- mean(dd$displaced & dd$returned)
    p_nr   <- mean(dd$displaced & !dd$returned)

    data.frame(id = id, episode = e, m = fit[["m"]], phi = fit[["phi"]],
               relax_s = -grid_step / log(fit[["phi"]]), sd_level = sd_lat, sd_noise = sqrt(fit[["r"]]),
               delta = delta_l, converged = fit[["converged"]],
               P_not_displaced = 1 - p_disp, P_returned = p_ret, P_no_return = p_nr,
               category = c("not displaced", "returned", "no return")[which.max(c(1 - p_disp, p_ret, p_nr))])
  }))
}))

latent <- merge(latent, prim[, c("id", "episode", "category")], by = c("id", "episode"), suffixes = c("_latent", "_window"))
write.csv(latent, file.path(out_dir, "latent_episodes.csv"), row.names = FALSE)

agree <- mean(latent$category_latent == latent$category_window)
lv    <- c("not displaced", "returned", "no return")
tab   <- table(factor(latent$category_window, lv), factor(latent$category_latent, lv))
p_o   <- sum(diag(tab)) / sum(tab)
p_e   <- sum(rowSums(tab) * colSums(tab)) / sum(tab)^2
kappa <- (p_o - p_e) / (1 - p_e)
print(tab)

disp_l <- latent$category_latent != "not displaced"

add("latent_n",                 nrow(latent))
add("latent_converged",         sum(latent$converged == 1))
add("latent_relax_median_s",    median(latent$relax_s))
add("latent_relax_q25_s",       quantile(latent$relax_s, 0.25))
add("latent_relax_q75_s",       quantile(latent$relax_s, 0.75))
add("latent_noise_share_median", median(latent$sd_noise^2 / (latent$sd_noise^2 + latent$sd_level^2)))
add("latent_not_displaced",     sum(latent$category_latent == "not displaced"))
add("latent_returned",          sum(latent$category_latent == "returned"))
add("latent_no_return",         sum(latent$category_latent == "no return"))
add("latent_agreement_pct",     100 * agree)
add("latent_kappa",             kappa)
add("latent_uncertain",         sum(pmax(latent$P_not_displaced, latent$P_returned, latent$P_no_return) < 0.8))
add("latent_p_return_given_displaced_median",
    median((latent$P_returned / (latent$P_returned + latent$P_no_return))[disp_l]))


# the two participants of Figure 6 b: posterior band of the level (for the figure)
ex_band <- do.call(rbind, lapply(seq_len(nrow(examples)), function(i) {

  id    <- examples$id[i]
  beats <- clean_beats(read_participant(file.path(in_dir, id)))
  g     <- grid_heart_period(beats, grid_step)
  ref   <- g$t_mid > spec$ref_start & g$t_mid < spec$ref_end
  fit   <- fit_level(g$hp_ms[ref])
  draws <- sample_level(g$hp_ms, fit, n_draws)

  data.frame(id = id, role = examples$role[i], t_mid = g$t_mid, hp_ms = g$hp_ms,
             lo = apply(draws, 1, quantile, 0.05), mid = apply(draws, 1, median),
             hi = apply(draws, 1, quantile, 0.95), m = fit[["m"]],
             delta = z_q * sqrt(fit[["q"]] / (1 - fit[["phi"]]^2)))
}))
write.csv(ex_band, file.path(out_dir, "latent_example.csv"), row.names = FALSE)


# ---- write ---------------------------------------------------------------------------------------------------

results <- do.call(rbind, results)
write.csv(results, file.path(out_dir, "sensitivity.csv"), row.names = FALSE)
print(results)
cat("empirical sensitivity ->", out_dir, "\n")
