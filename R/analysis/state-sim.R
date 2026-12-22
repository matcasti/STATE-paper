# ==============================================================================
# STATE -- ensemble simulations: main ensemble, noise sweep, dose-response, delta sensitivity
# Outputs: results/simulation/*.csv, results/simulation/ensemble.rds, results/sessionInfo.txt
# ==============================================================================
source("R/lib/state-lib.R"); p <- state_params(); dir.create("results/simulation", recursive = TRUE, showWarnings = FALSE)
p$delta <- delta_rule(p); cat(sprintf("delta (a-priori rule) = %.1f a.u.\n", p$delta))
R_main <- 2000L; R_sweep <- 2000L; R_dose <- 600L; R_delta <- 1000L; R_conv <- 600L
# every count quoted in the manuscript is read back from this file (see R/lib/state-numbers.R)
fwrite(data.table(setting = c("R_main", "R_sweep", "R_dose", "R_delta", "R_conv"), value = c(R_main, R_sweep, R_dose, R_delta, R_conv)), "results/simulation/run_settings.csv")

# ---- 0. check the delta rule against simulation of the stationary A -------------------
set.seed(1); R0 <- 20000L; Sg <- stationary_cov_A(p); Z <- matrix(rnorm(2 * R0), R0) %*% chol(Sg)
cat(sprintf("check: P(|A| > delta) under exact stationary law, MC = %.4f (target 0.001)\n", mean(sqrt(rowSums(Z^2)) * p$scale > p$delta)))

# ---- 1. main ensemble (sigma = 0.10) -------------------------------------------------------
set.seed(20261027)
sim <- simulate_state(R_main, p, keep_P = c("A", "B"))
mA <- state_metrics(sim$dist$A, sim$t, p, sim$S$A); mB <- state_metrics(sim$dist$B, sim$t, p, sim$S$B)
all_m <- rbind(cbind(system = "A", mA), cbind(system = "B", mB)); fwrite(all_m, "results/simulation/ensemble_metrics.csv")

q <- function(x) sprintf("%.1f [%.1f, %.1f]", median(x), quantile(x, .025), quantile(x, .975))
pc <- function(x) { w <- wilson(sum(x), length(x)); sprintf("%.1f [%.1f, %.1f]", 100 * mean(x), 100 * w["lo"], 100 * w["hi"]) }
tab <- rbindlist(lapply(c("A", "B"), function(s) { m <- if (s == "A") mA else mB; data.table(
  system = s, baseline_SD_ms = q(m$bl_sd), baseline_excursion_pct = pc(m$bl_excursion),
  saddle_crossed_baseline_pct = pc(m$saddle_crossed_baseline), Dmax_ms = q(m$Dmax),
  P_return_H55_tau5_pct = pc(m$returned), Trec_median_s = median(m$Trec), P_transition_H55_pct = pc(m$transitioned)) }))
fwrite(tab, "results/simulation/table_ensemble.csv"); print(t(tab))
set.seed(7)
aucs <- rbindlist(lapply(c("bl_sd", "bl_ac1", "Dmax", "Trec", "resid30", "rec30", "T63"), function(f) { ci <- auc_ci(mA[[f]], mB[[f]])
  data.table(descriptor = f, AUC = auc_rank(mA[[f]], mB[[f]]), lo = ci[1], hi = ci[2]) }))
fwrite(aucs, "results/simulation/auc_main.csv"); print(aucs)
cat(sprintf("Median ratios B/A: baseline SD %.3f ; Dmax %.3f\n", median(mB$bl_sd) / median(mA$bl_sd), median(mB$Dmax) / median(mA$Dmax)))

# Tolerance under rule 2 of Section 3.3 calibrated on each system's own baseline (pooled over replicates),
# and the a priori rule at every noise level of the sweep, against the basin half-width (rule 3).
base_rows <- sim$t < p$P_start
calib <- data.table(
  quantity = c("delta_rule_A", "delta_own_A", "delta_own_B", "basin_half_width"),
  value    = c(p$delta,
               quantile(sim$dist$A[base_rows, ], formals(delta_rule)$q)[[1]],
               quantile(sim$dist$B[base_rows, ], formals(delta_rule)$q)[[1]],
               p$a * p$scale))
sigma_grid <- c(0.05, 0.075, 0.10, 0.11, 0.12, 0.125, 0.13, 0.15, 0.20, 0.25)
calib <- rbind(calib, data.table(quantity = sprintf("delta_rule_sigma_%.3f", sigma_grid),
                                 value    = vapply(sigma_grid, function(s) delta_rule(p, sigma = s), 0)))
fwrite(calib, "results/simulation/delta_calibration.csv"); print(calib)

# representative realization: replicate closest to the ensemble medians (pre-specified rule)
rep_idx <- function(m) { z <- sapply(c("bl_sd", "Dmax", "Trec"), function(f) { x <- m[[f]]; sc <- max(mad(x), 0.05 * abs(median(x)), 1e-6); (x - median(x)) / sc })
  which.min(rowSums(z^2)) }
iA <- rep_idx(mA); iB <- rep_idx(mB); keep <- seq(1, length(sim$t), by = 2L)
paths <- rbindlist(list(
  data.table(system = "A", t = sim$t[keep], S = sim$S$A[keep, iA] * p$scale, P = sim$P$A[keep, iA] * p$scale, d = sim$dist$A[keep, iA]),
  data.table(system = "B", t = sim$t[keep], S = sim$S$B[keep, iB] * p$scale, P = sim$P$B[keep, iB] * p$scale, d = sim$dist$B[keep, iB])))
kk <- seq(1, length(sim$t), by = 5L)
bands <- rbindlist(lapply(c("A", "B"), function(s) { M <- sim$dist[[s]][kk, ]
  data.table(system = s, t = sim$t[kk], q05 = apply(M, 1, quantile, .05), q50 = apply(M, 1, median), q95 = apply(M, 1, quantile, .95)) }))
saveRDS(list(paths = paths, bands = bands, rep = c(A = iA, B = iB)), "results/simulation/ensemble.rds")
cat(sprintf("representative replicates: A=%d B=%d\n", iA, iB))

# delta sensitivity (main ensemble, first R_delta replicates)
dgrid <- c(40, 60, 80, 105, 130, p$delta, 180, 210, 250, 300, 400, 450, 600)
dl <- rbindlist(lapply(c("A", "B"), function(s) return_by_delta(sim$dist[[s]][, seq_len(R_delta)], sim$t, p, dgrid)[, system := s]))
fwrite(dl, "results/simulation/delta_sensitivity.csv")

# ---- 1b. observation layer: the same replicates seen only through an RR-like signal -----------------------
# y = scale * c'A + eps every dt_obs s. Descriptors from (i) the latent truth, (ii) |y| directly, (iii) the latent
# state reconstructed by a linear smoother (analyst's model = System A, pulse unknown). Tolerances follow the a-priori
# rule: the q-quantile of the resting regime of System A (exact Gaussian law for |y|; resting segments for (iii)).
set.seed(20261031)
c_obs <- c(-1, 1); dt_obs <- 1; q_rule <- formals(delta_rule)$q
observe <- function(sim, p, eps_levels) {
  R <- ncol(sim$dist$A); ko <- seq(1, length(sim$t), by = round(dt_obs / p$dt)); to <- sim$t[ko]
  po <- p; po$dt <- dt_obs; po$win <- 1L
  sd_y0 <- sqrt(as.numeric(t(c_obs) %*% stationary_cov_A(p) %*% c_obs)) * p$scale
  rbindlist(lapply(eps_levels, function(sd_eps) {
    lv <- list(latent = list(), rr = list(), smoother = list(), sd_y = list(), rmssd_y = list())
    for (s in c("A", "B")) {
      Y <- (c_obs[1] * sim$S[[s]][ko, ] + c_obs[2] * sim$P[[s]][ko, ]) * p$scale + matrix(rnorm(length(ko) * R, 0, sd_eps), length(ko))
      Yb <- Y[to < p$P_start, , drop = FALSE]
      lv$sd_y[[s]]    <- apply(Yb, 2, sd)                              # SD of the RR-like signal at baseline (SDNN-like)
      lv$rmssd_y[[s]] <- sqrt(colMeans(diff(Yb)^2))                    # RMSSD-like: successive differences of y
      sm <- rts_smooth(Y, p, c_obs, sd_eps, dt_obs)
      lv$latent[[s]] <- sim$dist[[s]][ko, ]; lv$rr[[s]] <- abs(Y); lv$smoother[[s]] <- sqrt(sm$S^2 + sm$P^2) * p$scale
    }
    del <- c(latent = p$delta, rr = qnorm(1 - (1 - q_rule) / 2) * sqrt(sd_y0^2 + sd_eps^2),
             smoother = quantile(lv$smoother$A[to < p$P_start, ], q_rule)[[1]])
    hrv <- c(AUC_sd_y = auc_rank(lv$sd_y$A, lv$sd_y$B), AUC_rmssd_y = auc_rank(lv$rmssd_y$A, lv$rmssd_y$B))
    lv$sd_y <- lv$rmssd_y <- NULL
    rbindlist(lapply(names(lv), function(l) { a <- state_metrics(lv[[l]]$A, to, po, delta = del[[l]]); b <- state_metrics(lv[[l]]$B, to, po, delta = del[[l]])
      data.table(sd_eps = sd_eps, level = l, delta = del[[l]], AUC_bl_sd = auc_rank(a$bl_sd, b$bl_sd), AUC_Dmax = auc_rank(a$Dmax, b$Dmax),
                 AUC_Trec = auc_rank(a$Trec, b$Trec), return_A = 100 * mean(a$returned), return_B = 100 * mean(b$returned),
                 AUC_resid30 = auc_rank(a$resid30, b$resid30), AUC_rec30 = auc_rank(a$rec30, b$rec30), AUC_T63 = auc_rank(a$T63, b$T63),
                 AUC_sd_y = hrv[["AUC_sd_y"]], AUC_rmssd_y = hrv[["AUC_rmssd_y"]]) }))
  }))
}
obs <- observe(sim, p, c(10, 30))
fwrite(obs, "results/simulation/rr_observation.csv"); print(obs)

# Proposition 1 in practice (reconstruction of each coordinate) is in R/analysis/state-inference.R.

# ---- 1c. time-scale sensitivity: a fast parasympathetic (vagal) coordinate ------------------------------------
# The nominal example has similar relaxation times for both coordinates; physiologically the vagal limb is faster.
# Same systems with k_P raised to k_P_fast (all else equal): main contrast, observation layer, and reconstruction.
set.seed(20261101)
k_P_fast <- 2; R_ts <- 1000L
p_ts <- p; p_ts$k_P <- k_P_fast; p_ts$delta <- delta_rule(p_ts)
sim_ts <- simulate_state(R_ts, p_ts, keep_P = c("A", "B"))
tsB <- state_metrics(sim_ts$dist$B, sim_ts$t, p_ts, sim_ts$S$B)
ts_obs <- observe(sim_ts, p_ts, 10)[, `:=`(k_P = k_P_fast, R = R_ts, transition_B = 100 * mean(tsB$transitioned))]
fwrite(ts_obs, "results/simulation/timescale_sensitivity.csv"); print(ts_obs); rm(sim_ts)

# ---- 2. noise sweep ----------------------------------------------------------------------------
set.seed(20261028)
sweep <- rbindlist(lapply(c(0.05, 0.075, 0.10, 0.125, 0.15, 0.20, 0.25), function(sg) {
  cat(sprintf("sweep sigma=%.3f\n", sg)); s <- simulate_state(R_sweep, p, sigma = sg)
  a <- state_metrics(s$dist$A, s$t, p, s$S$A); b <- state_metrics(s$dist$B, s$t, p, s$S$B)
  wc <- wilson(sum(b$saddle_crossed_baseline), R_sweep); wt <- wilson(sum(b$transitioned), R_sweep)
  data.table(sigma = sg, saddle_crossed_baseline_B = 100 * mean(b$saddle_crossed_baseline), cross_lo = 100 * wc["lo"], cross_hi = 100 * wc["hi"],
             P_transition_B = 100 * mean(b$transitioned), ptrans_lo = 100 * wt["lo"], ptrans_hi = 100 * wt["hi"],
             P_transition_A = 100 * mean(a$transitioned), no_return_B = 100 * mean(!b$returned), no_return_A = 100 * mean(!a$returned),
             AUC_baseline_SD = auc_rank(a$bl_sd, b$bl_sd), AUC_baseline_AC1 = auc_rank(a$bl_ac1, b$bl_ac1),
             AUC_Dmax = auc_rank(a$Dmax, b$Dmax), AUC_Trec = auc_rank(a$Trec, b$Trec))
}))
fwrite(sweep, "results/simulation/noise_sweep.csv"); print(round(sweep, 3))

# ---- 3. dose-response --------------------------------------------------------------------------------
set.seed(20261029)
u_grid <- c(0.01, 0.02, 0.03, 0.04, 0.06, 0.08, 0.12, 0.20, 0.35, 0.50)
dose <- rbindlist(lapply(c(0.10, 0.20), function(sg) rbindlist(lapply(u_grid, function(u) {
  s <- simulate_state(R_dose, p, sigma = sg, u_scale = u / p$u_S)
  a <- state_metrics(s$dist$A, s$t, p, s$S$A); b <- state_metrics(s$dist$B, s$t, p, s$S$B)
  data.table(sigma = sg, u_S = u, P_transition_A = 100 * mean(a$transitioned), P_transition_B = 100 * mean(b$transitioned),
             Dmax_A = median(a$Dmax), Dmax_B = median(b$Dmax)) }))))
fwrite(dose, "results/simulation/dose_response.csv")

# ---- 3b. no pulse at all: spontaneous regime shifts over the same horizon -----------------------------
set.seed(20261225)
dose0 <- rbindlist(lapply(c(0.10, 0.20), function(sg) {
  s <- simulate_state(R_dose, p, sigma = sg, u_scale = 0)
  a <- state_metrics(s$dist$A, s$t, p, s$S$A); b <- state_metrics(s$dist$B, s$t, p, s$S$B)
  data.table(sigma = sg, u_S = 0, P_transition_A = 100 * mean(a$transitioned), P_transition_B = 100 * mean(b$transitioned),
             Dmax_A = median(a$Dmax), Dmax_B = median(b$Dmax)) }))
fwrite(rbind(dose0, dose), "results/simulation/dose_response.csv")


# ---- 4. dt convergence, with common random numbers ------------------------------------------------------
# The same Brownian paths are integrated with steps of 0.02 s and 0.005 s: the coarse step uses the sum of
# four fine increments, so the difference between the two runs is discretization error only.
simulate_crn <- function(R, p, dt_fine = 0.005, ratio = 4L) {

  lam <- lambda_rest(p)
  dS  <- list(A = function(S) -lam * S, B = function(S) cubic_drift(S, p))
  dP  <- function(P, S) -p$k_P * (P + p$gamma * S)

  out <- list()
  for (dt in c(dt_fine * ratio, dt_fine)) {
    out[[as.character(dt)]] <- list(t = seq(0, p$t_max, by = dt), dt = dt)
  }

  n_fine <- round(p$t_max / dt_fine)
  st <- lapply(c(fine = 1, coarse = 2), function(k) lapply(c(A = 1, B = 2), function(s) list(S = rep(0.02, R), P = rep(-0.02, R))))
  dist <- lapply(c(fine = 1, coarse = 2), function(k) lapply(c(A = 1, B = 2), function(s) {
    n <- if (k == 1) n_fine + 1L else n_fine / ratio + 1L
    m <- matrix(0, n, R); m[1, ] <- sqrt(2) * 0.02 * p$scale; m }))
  acc <- lapply(c(A = 1, B = 2), function(s) list(S = numeric(R), P = numeric(R)))

  for (i in seq_len(n_fine)) {

    t_i <- (i - 1) * dt_fine
    on  <- t_i >= p$P_start & t_i <= p$P_end

    for (s in c("A", "B")) {

      wS <- sqrt(dt_fine) * rnorm(R)
      wP <- sqrt(dt_fine) * rnorm(R)

      x  <- st$fine[[s]]
      Sn <- x$S + (dS[[s]](x$S) + on * p$u_S) * dt_fine + p$sigma * wS
      Pn <- x$P + (dP(x$P, x$S) + on * p$u_P) * dt_fine + p$sigma * wP
      st$fine[[s]] <- list(S = Sn, P = Pn)
      dist$fine[[s]][i + 1L, ] <- sqrt(Sn^2 + Pn^2) * p$scale

      acc[[s]]$S <- acc[[s]]$S + wS
      acc[[s]]$P <- acc[[s]]$P + wP

      if (i %% ratio == 0L) {
        dtc <- dt_fine * ratio
        tc  <- (i - ratio) * dt_fine
        onc <- tc >= p$P_start & tc <= p$P_end
        x   <- st$coarse[[s]]
        Sn  <- x$S + (dS[[s]](x$S) + onc * p$u_S) * dtc + p$sigma * acc[[s]]$S
        Pn  <- x$P + (dP(x$P, x$S) + onc * p$u_P) * dtc + p$sigma * acc[[s]]$P
        st$coarse[[s]] <- list(S = Sn, P = Pn)
        dist$coarse[[s]][i / ratio + 1L, ] <- sqrt(Sn^2 + Pn^2) * p$scale
        acc[[s]] <- list(S = numeric(R), P = numeric(R))
      }
    }
  }

  rbindlist(lapply(c("coarse", "fine"), function(k) {
    dt <- if (k == "fine") dt_fine else dt_fine * ratio
    q2 <- p; q2$dt <- dt; q2$win <- round(0.5 / dt)
    tt <- seq(0, p$t_max, by = dt)
    a  <- state_metrics(dist[[k]]$A, tt, q2); b <- state_metrics(dist[[k]]$B, tt, q2)
    data.table(dt = dt, Dmax_A = median(a$Dmax), Dmax_B = median(b$Dmax),
               P_transition_B = 100 * mean(st[[k]]$B$S > p$a), no_return_B = 100 * mean(!b$returned))
  }))
}

set.seed(20261030)
conv <- simulate_crn(R_conv, p)
fwrite(conv, "results/simulation/dt_convergence.csv"); print(conv)
writeLines(capture.output(sessionInfo()), "results/sessionInfo.txt"); cat("done\n")
