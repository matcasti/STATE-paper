# ==============================================================================
# STATE -- harder comparisons for the recovery descriptors (Appendix B.4)
#
#   1. A slow monostable system (System C): one resting state, the same linearization at rest as
#      Systems A and B, but a restoring force that weakens far from rest. With a finite horizon it
#      can look like System B. What tells them apart: the time course of return over a longer
#      horizon, and the response to graded amplitudes.
#   2. A heterogeneous population: parameters drawn per replicate, half bistable and half their own
#      linearization, each tolerance calibrated on the replicate's own baseline (recommendation 2),
#      at several pulse amplitudes; the recovery descriptors against conventional indices.
#
# Outputs: results/simulation/comparator_return.csv   P_return(H) over a 600-s horizon, A, B and C
#          results/simulation/comparator_dose.csv     B and C across pulse amplitudes
#          results/simulation/comparator_settings.csv the calibrated System C
#          results/simulation/population.csv          AUCs and return rates in the population
#
# Run from the repository root:   Rscript R/analysis/state-comparators.R      (about 4 min)
# ==============================================================================

source("R/lib/state-lib.R")

p <- state_params()
p$delta <- delta_rule(p)

dir.create("results/simulation", recursive = TRUE, showWarnings = FALSE)

lam <- lambda_rest(p)


# ---- simulator with per-replicate parameters, storing 0.5-s block means ----------------------------

# drift_S(S): sympathetic drift for the whole vector of replicates (parameters captured in a closure).
# k_P, gamma, sigma, u_S, u_P: one value, or one value per replicate.
# The stored distance is the mean over each 0.5-s block, which plays the role of the 0.5-s moving
# average of the main analysis; S and P are stored the same way.
simulate_blocks <- function(R, drift_S, t_max, k_P = p$k_P, gamma = p$gamma, sigma = p$sigma,
                            u_S = p$u_S, u_P = p$u_P, dt = p$dt, block = 0.5) {

  n_steps <- round(t_max / dt)
  per     <- round(block / dt)
  n_block <- n_steps %/% per

  S <- rep(0.02, R)
  P <- rep(-0.02, R)

  dist <- Sb <- Pb <- matrix(0, n_block, R)
  acc_d <- acc_S <- acc_P <- numeric(R)

  for (i in seq_len(n_steps)) {

    t_i <- (i - 1) * dt
    on  <- t_i >= p$P_start & t_i <= p$P_end

    S_new <- S + (drift_S(S) + on * u_S) * dt + sigma * sqrt(dt) * rnorm(R)
    P_new <- P + (-k_P * (P + gamma * S) + on * u_P) * dt + sigma * sqrt(dt) * rnorm(R)
    S <- S_new
    P <- P_new

    acc_d <- acc_d + sqrt(S^2 + P^2) * p$scale
    acc_S <- acc_S + S
    acc_P <- acc_P + P

    if (i %% per == 0L) {
      k <- i %/% per
      dist[k, ] <- acc_d / per
      Sb[k, ]   <- acc_S / per
      Pb[k, ]   <- acc_P / per
      acc_d <- acc_S <- acc_P <- numeric(R)
    }
  }

  list(t = (seq_len(n_block) - 0.5) * block, dist = dist, S = Sb, P = Pb)
}

# descriptors on the block grid: no further smoothing, dwell tau = 10 blocks of 0.5 s
block_params <- function(t_max) {
  q <- p
  q$dt    <- 0.5
  q$win   <- 1L
  q$t_max <- t_max
  q
}


# ---- 1. System C, the slow monostable comparator ------------------------------------------------------

# f_C(S) = -lambda S / (1 + (S / s0)^2): slope -lambda at rest (as A and B), a restoring force that
# peaks at S = s0 and weakens beyond it, and no other equilibrium.
s0 <- 0.3
drift_C <- function(S) -lam * S / (1 + (S / s0)^2)

# Pulse amplitude of C chosen so that its noise-free peak distance equals that of B under the nominal
# pulse (the systems are matched on peak displacement as well as on the linearization at rest).
peak_free <- function(drift, uS) {
  S <- 0.02; P <- -0.02; best <- 0
  for (i in seq_len(round(p$P_end / p$dt))) {
    t_i <- (i - 1) * p$dt
    on  <- t_i >= p$P_start
    S_new <- S + (drift(S) + on * uS) * p$dt
    P     <- P + (-p$k_P * (P + p$gamma * S) + on * (-0.4 * uS)) * p$dt
    S     <- S_new
    best  <- max(best, sqrt(S^2 + P^2))
  }
  best
}

peak_B <- peak_free(function(S) cubic_drift(S, p), p$u_S)
u_C    <- uniroot(function(u) peak_free(drift_C, u) - peak_B, c(0.01, p$u_S), tol = 1e-8)$root

fwrite(data.table(quantity = c("s0", "u_C", "u_C_over_u_B", "peak_B_free"),
                  value    = c(s0, u_C, u_C / p$u_S, peak_B * p$scale)),
       "results/simulation/comparator_settings.csv")
cat(sprintf("System C: s0 = %.2f, pulse u_C = %.3f (%.2f of the pulse of B)\n", s0, u_C, u_C / p$u_S))

# long horizon: the same three systems, followed for 600 s after the pulse
set.seed(20261226)
R_cmp  <- 1000L
H_long <- 600
t_long <- p$P_end + H_long
pl     <- block_params(t_long)

drifts <- list(
  A = function(S) -lam * S,
  B = function(S) cubic_drift(S, p),
  C = drift_C
)
pulse <- c(A = p$u_S, B = p$u_S, C = u_C)

H_grid <- c(55, 100, 150, 200, 300, 400, 600)

comparator_return <- rbindlist(lapply(names(drifts), function(s) {

  cat("comparator, system", s, "\n")
  sim <- simulate_blocks(R_cmp, drifts[[s]], t_long, u_S = pulse[[s]], u_P = -0.4 * pulse[[s]])
  m   <- state_metrics(sim$dist, sim$t, pl)

  # T_rec over the long horizon; P_return(H) needs the dwell to end within H
  rbindlist(lapply(H_grid, function(H) data.table(
    system   = s,
    H        = H,
    P_return = 100 * mean(m$returned & m$Trec <= H - p$tau),
    Trec_q25 = quantile(m$Trec[m$returned], 0.25),
    Trec_q50 = median(m$Trec[m$returned]),
    Trec_q75 = quantile(m$Trec[m$returned], 0.75),
    bl_sd    = median(m$bl_sd),
    Dmax     = median(m$Dmax),
    rec30    = median(m$rec30)
  )))
}))

fwrite(comparator_return, "results/simulation/comparator_return.csv")
print(comparator_return)

# graded amplitudes: the bistable system shows a threshold, the slow monostable system does not
set.seed(20261227)
R_dose_c <- 500L
mult     <- c(0.25, 0.5, 0.75, 1, 1.25, 1.5)

comparator_dose <- rbindlist(lapply(c("B", "C"), function(s) rbindlist(lapply(mult, function(k) {

  sim <- simulate_blocks(R_dose_c, drifts[[s]], t_long, u_S = k * pulse[[s]], u_P = -0.4 * k * pulse[[s]])
  m   <- state_metrics(sim$dist, sim$t, pl)

  data.table(
    system      = s,
    multiplier  = k,
    Dmax        = median(m$Dmax),
    P_return_55 = 100 * mean(m$returned & m$Trec <= 55 - p$tau),
    P_return_600 = 100 * mean(m$returned),
    Trec_q50    = median(m$Trec[m$returned]),
    Trec_iqr    = IQR(m$Trec[m$returned])
  )
}))))

fwrite(comparator_dose, "results/simulation/comparator_dose.csv")
print(comparator_dose)


# ---- 2. a heterogeneous population ----------------------------------------------------------------------

# Parameters drawn per replicate around the nominal values; the bistable half keeps a symmetric double
# well (b = 2a), the monostable half is the linearization at rest of its own draw.
set.seed(20261228)
R_pop <- 1000L

draw_population <- function(R) data.table(
  k_S   = p$k_S * exp(rnorm(R, 0, 0.2)),
  a     = p$a   * exp(rnorm(R, 0, 0.1)),
  k_P   = p$k_P * exp(rnorm(R, 0, 0.2)),
  gamma = runif(R, 0.4, 0.6),
  sigma = runif(R, 0.08, 0.12)
)

# delta under rule 2: the 0.999 quantile of the distance under a Gaussian law with the second moments
# of the replicate's own baseline (the rest state is at the origin)
delta_own <- function(S_base, P_base, q = formals(delta_rule)$q) {

  Sg <- matrix(c(mean(S_base^2), mean(S_base * P_base), mean(S_base * P_base), mean(P_base^2)), 2)
  Si <- solve(Sg)
  th <- seq(0, 2 * pi, length.out = 2001)[-2001]
  g  <- Si[1, 1] * cos(th)^2 + 2 * Si[1, 2] * cos(th) * sin(th) + Si[2, 2] * sin(th)^2

  tail_p <- function(r) mean(exp(-r^2 * g / 2) / g) / sqrt(det(Sg))
  uniroot(function(r) tail_p(r) - (1 - q), c(1e-6, 20), tol = 1e-10)$root * p$scale
}

pb       <- block_params(p$t_max)
amp_grid <- c(0.2, 0.35, 0.5, 0.8)
features <- c("bl_sd", "bl_ac1", "Dmax", "resid30", "rec30", "T63", "Trec")

population <- rbindlist(lapply(amp_grid, function(u) {

  cat("population, u_S =", u, "\n")

  groups <- lapply(c(A = "A", B = "B"), function(g) {

    th <- draw_population(R_pop)

    drift <- if (g == "A") {
      function(S) -th$k_S * th$a * (2 * th$a) * S
    } else {
      function(S) -th$k_S * S * (S - th$a) * (S - 2 * th$a)
    }

    sim  <- simulate_blocks(R_pop, drift, p$t_max, k_P = th$k_P, gamma = th$gamma, sigma = th$sigma,
                            u_S = u, u_P = -0.4 * u)
    base <- sim$t < p$P_start
    dl   <- vapply(seq_len(R_pop), function(j) delta_own(sim$S[base, j], sim$P[base, j]), 0)

    m <- state_metrics(sim$dist, sim$t, pb, delta = dl)
    m[, delta := dl]
    m[, transitioned := sim$S[nrow(sim$S), ] > th$a]
    m
  })

  a <- groups$A
  b <- groups$B

  rbind(
    data.table(u_S = u, feature = features,
               AUC = vapply(features, function(f) auc_rank(a[[f]], b[[f]]), 0),
               value_A = NA_real_, value_B = NA_real_),
    data.table(u_S = u, feature = c("P_return", "P_transition", "delta_median"), AUC = NA_real_,
               value_A = c(100 * mean(a$returned), 100 * mean(a$transitioned), median(a$delta)),
               value_B = c(100 * mean(b$returned), 100 * mean(b$transitioned), median(b$delta)))
  )
}))

fwrite(population, "results/simulation/population.csv")
print(population)
cat("done\n")
