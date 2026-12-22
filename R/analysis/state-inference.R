# ==============================================================================
# STATE -- what an analyst can infer from an RR-like signal (Section 4, Appendix B.3)
#
#   1. Practical observability: how well the smoother recovers each coordinate when the model
#      is known, across rate ratios, coupling and measurement noise (Proposition 1 in practice).
#   2. Parameter estimation: maximum-likelihood estimates of the linear model from stationary
#      records of 10 and 50 min (does observability imply that the dynamics can be estimated?).
#   3. The descriptors of Section 6 when the analyst's smoother uses parameters estimated from a
#      10-min resting record of the same replicate, instead of the true linearization.
#
# Outputs: results/simulation/rr_identifiability.csv   correlations quoted in Section 4 and B.3
#          results/simulation/identifiability_map.csv  grid behind Figure 4 a, b
#          results/simulation/equivalent_sets.csv      the four parameter sets of Proposition 1 (iv)
#          results/simulation/estimation.csv           one row per fitted record and fit type
#          results/simulation/estimated_smoother.csv   descriptors with estimated parameters
#
# Run from the repository root:   Rscript R/analysis/state-inference.R      (about 5 min)
# ==============================================================================

source("R/lib/state-lib.R")
source("R/lib/kalman-lib.R")

p <- state_params()
p$delta <- delta_rule(p)

dir.create("results/simulation", recursive = TRUE, showWarnings = FALSE)

c_obs  <- c(-1, 1)        # sympathetic influence shortens RR, parasympathetic lengthens it
dt_obs <- 1               # one sample per second
q_rule <- formals(delta_rule)$q

lam <- lambda_rest(p)
mu  <- p$k_P
kap <- p$k_P * p$gamma

# replicates are fitted in parallel where the platform allows forking (results do not depend on it:
# every record is drawn before the fits start)
n_cores <- if (.Platform$OS.type == "unix") max(1L, parallel::detectCores() - 1L) else 1L


# ---- helper: a stationary record of the linear model and its observation ------------------------

simulate_linear <- function(n, mod) {

  L <- t(chol(mod$V))
  X <- matrix(0, n, 2)
  X[1, ] <- t(chol(mod$P)) %*% rnorm(2)

  for (k in 2:n) {
    X[k, ] <- mod$T %*% X[k - 1, ] + L %*% rnorm(2)
  }

  y <- as.vector(X %*% mod$Z) + rnorm(n, 0, sqrt(mod$h))

  list(X = X, y = y)
}

# correlation between each true coordinate and its reconstruction by the smoother
recovery_cor <- function(rec, mod) {

  sm <- stats::KalmanSmooth(rec$y, mod)$smooth

  c(cor_S = cor(rec$X[, 1], sm[, 1]),
    cor_P = cor(rec$X[, 2], sm[, 2]))
}


# ---- 1. practical observability with known parameters ---------------------------------------------

# Long records (n_long s) so that the correlations are population values, not one realization.
set.seed(20261222)
n_long <- 50000L

known <- function(lambda, mu, kappa, sd_eps, label) {
  mod <- linear_model(lambda, mu, kappa, p$sigma, sd_eps, p$scale, c_obs, dt_obs)
  rec <- simulate_linear(n_long, mod)
  data.frame(model = label, lambda = lambda, mu = mu, kappa = kappa, sd_eps = sd_eps,
             n_s = n_long * dt_obs, t(recovery_cor(rec, mod)))
}

k_P_fast <- 2     # fast vagal coordinate of the time-scale sensitivity analysis (state-sim.R)

ident <- rbind(
  known(lam, mu,       kap,                   10, "coupled"),
  known(lam, lam,      0,                     10, "isotropic"),
  known(lam, k_P_fast, k_P_fast * p$gamma,    10, "coupled_fast_vagal")
)

# Proposition 1 (i): for c = (-1, 1) the population correlation cannot exceed 1 / sqrt(2)
stopifnot(
  "isotropic reconstruction exceeds the 1/sqrt(2) bound of Proposition 1" =
    all(ident[ident$model == "isotropic", c("cor_S", "cor_P")] <= 1 / sqrt(2) + 0.01)
)

write.csv(ident, "results/simulation/rr_identifiability.csv", row.names = FALSE)
print(ident)

# the map: (ii) uncoupled, rate ratio mu / lambda ; (iii) equal rates, coupling kappa
ratio_grid <- c(1, 1.1, 1.25, 1.5, 2, 3, 5, 8)
kappa_grid <- c(0, 0.025, 0.05, 0.1, 0.2, 0.4, 0.8)
noise_grid <- c(10, 30)

map_ratio <- do.call(rbind, lapply(noise_grid, function(e) do.call(rbind, lapply(ratio_grid, function(r)
  cbind(case = "rate ratio", x = r, known(lam, r * lam, 0, e, "map"))))))

map_kappa <- do.call(rbind, lapply(noise_grid, function(e) do.call(rbind, lapply(kappa_grid, function(k)
  cbind(case = "coupling", x = k, known(lam, lam, k, e, "map"))))))

write.csv(rbind(map_ratio, map_kappa), "results/simulation/identifiability_map.csv", row.names = FALSE)


# ---- 2. maximum-likelihood estimation from stationary records ----------------------------------------

# Proposition 1 (iv): four parameter sets give the same output spectrum, hence the same likelihood.
equiv <- equivalent_sets(lam, mu, kap, c_obs)
print(equiv)

stopifnot("Proposition 1 (iv): expected four observationally equivalent parameter sets" = nrow(equiv) == 4)

set.seed(20261223)
mod_A <- linear_model(lam, mu, kap, p$sigma, 10, p$scale, c_obs, dt_obs)
check <- simulate_linear(3000L, mod_A)

nll_equiv <- apply(equiv, 1, function(e)
  neg_loglik(check$y, linear_model(e[["lambda"]], e[["mu"]], e[["kappa"]], p$sigma, 10, p$scale, c_obs, dt_obs)))

stopifnot("Proposition 1 (iv): the equivalent sets must have the same likelihood" =
            diff(range(nll_equiv)) < 1e-6)

# what each equivalent set reconstructs, with the record's true coordinates as reference
equiv_rec <- data.frame(equiv, set = c("truth", paste0("equivalent_", 1:3)),
                        do.call(rbind, lapply(seq_len(nrow(equiv)), function(k)
                          recovery_cor(check, linear_model(equiv[k, "lambda"], equiv[k, "mu"], equiv[k, "kappa"],
                                                           p$sigma, 10, p$scale, c_obs, dt_obs)))))

write.csv(equiv_rec, "results/simulation/equivalent_sets.csv", row.names = FALSE)
print(equiv_rec)


# Each record is fitted twice from the eight starts of start_grid() (kalman-lib.R), none of which uses
# the true values: without constraints, and with mu > lambda and kappa > 0. For the unconstrained fit
# the equivalent set it is nearest to is recorded.
nearest_set <- function(fit) {
  d <- abs(log(equiv[, "lambda"] / fit[["lambda"]])) + abs(log(equiv[, "mu"] / fit[["mu"]])) +
       abs(equiv[, "kappa"] - fit[["kappa"]])
  which.min(d)
}

R_est <- 200L

estimation <- do.call(rbind, lapply(c(600L, 3000L), function(n) {

  cat("estimation, record of", n, "s\n")

  records <- lapply(seq_len(R_est), function(i) simulate_linear(n, mod_A))

  rows <- parallel::mclapply(seq_len(R_est), function(i) {

    rec <- records[[i]]

    do.call(rbind, lapply(c(FALSE, TRUE), function(cons) {

      fit <- fit_multistart(rec$y, p$scale, c_obs, dt_obs, constrained = cons)

      # reconstruction of each coordinate with the estimated model, on the same record
      mod_hat <- linear_model(fit[["lambda"]], fit[["mu"]], fit[["kappa"]], fit[["sigma"]],
                              fit[["sd_eps"]], p$scale, c_obs, dt_obs)

      data.frame(n_s = n, replicate = i, constrained = cons, t(fit),
                 nearest_set = c("truth", paste0("equivalent_", 1:3))[nearest_set(fit)],
                 neg_loglik_truth = neg_loglik(rec$y, mod_A),
                 t(recovery_cor(rec, mod_hat)))
    }))
  }, mc.cores = n_cores)

  do.call(rbind, rows)
}))

write.csv(estimation, "results/simulation/estimation.csv", row.names = FALSE)

print(aggregate(cbind(lambda, mu, kappa, cor_S, cor_P) ~ n_s + constrained, estimation, median))
print(table(estimation$n_s, estimation$nearest_set, estimation$constrained))


# ---- 3. the descriptors with parameters estimated from the data ---------------------------------------

# Each replicate of each system is observed through the protocol of Section 6. The analyst estimates
# the linear model under the constraints of Proposition 1 (iv) from a separate 10-min resting record,
# calibrates delta from the same record (the Gaussian 0.999 quantile of the reconstructed distance,
# recommendation 2), and smooths the protocol with that model.
# The protocol's own baseline (25 s) is too short to estimate a model from.
#
# For the bistable system a 10-min record is long compared with the mean first-passage time to the saddle
# (about 217 s at the nominal noise), so most such records leave the resting basin: they are no longer records of rest.
# Two resting records are therefore used:
#
#   in_basin   a 10-min record that stays in the resting basin (records that cross the saddle are
#              discarded and redrawn), the record of an individual measured in the resting regime.
#              The selection uses the latent coordinate, which an analyst cannot see;
#   any        the first 10-min record drawn, whether or not it left the basin.
set.seed(20261224)
R_es   <- 200L
sd_es  <- 10
n_rest <- 600L

p_rest <- p
p_rest$t_max <- n_rest

sim_rest <- simulate_state(R_es, p_rest, u_scale = 0, keep_P = c("A", "B"))


# Resting records that stay in the resting basin (drawn in batches; crossings are discarded).
# The same rule is applied to System A, whose rare large excursions are also discarded.
rest_in_basin <- function(s, R, batch = 400L) {

  S_keep <- NULL
  P_keep <- NULL
  drawn  <- 0L

  while (is.null(S_keep) || ncol(S_keep) < R) {

    b  <- simulate_state(batch, p_rest, u_scale = 0, systems = s, keep_P = s)
    ok <- apply(b$S[[s]], 2, max) <= p$a

    # keep records in the order drawn, and count the draws up to the R-th record kept
    need   <- R - if (is.null(S_keep)) 0L else ncol(S_keep)
    take   <- which(ok)[seq_len(min(need, sum(ok)))]
    drawn  <- drawn + if (length(take) == need) max(take) else batch

    S_keep <- cbind(S_keep, b$S[[s]][, take, drop = FALSE])
    P_keep <- cbind(P_keep, b$P[[s]][, take, drop = FALSE])
  }

  list(S = S_keep, P = P_keep, drawn = drawn)
}

basin <- lapply(c(A = "A", B = "B"), rest_in_basin, R = R_es)

sim_prot <- simulate_state(R_es, p,      keep_P = c("A", "B"))

observe_y <- function(sim, s, step) {
  ko <- seq(1, length(sim$t), by = step)
  Y  <- (c_obs[1] * sim$S[[s]][ko, ] + c_obs[2] * sim$P[[s]][ko, ]) * p$scale
  Y + matrix(rnorm(length(Y), 0, sd_es), nrow(Y))
}

step   <- round(dt_obs / p$dt)
t_prot <- sim_prot$t[seq(1, length(sim_prot$t), by = step)]

p_obs <- p
p_obs$dt  <- dt_obs
p_obs$win <- 1L

est_desc <- do.call(rbind, lapply(c("A", "B"), function(s) {

  Y_any  <- observe_y(sim_rest, s, step)
  Y_prot <- observe_y(sim_prot, s, step)

  sim_basin <- list(t = sim_rest$t, S = setNames(list(basin[[s]]$S), s), P = setNames(list(basin[[s]]$P), s))
  Y_basin   <- observe_y(sim_basin, s, step)

  do.call(rbind, lapply(c("in_basin", "any"), function(src) {

    cat("estimated smoother, system", s, "- calibration from", src, "\n")

    rows <- parallel::mclapply(seq_len(R_es), function(i) {

      y_cal   <- if (src == "in_basin") Y_basin[, i] else Y_any[, i]
      crossed <- if (src == "in_basin") FALSE else any(sim_rest$S[[s]][, i] > p$a)

      fit <- fit_multistart(y_cal, p$scale, c_obs, dt_obs, constrained = TRUE)
      mod <- tryCatch(
        linear_model(fit[["lambda"]], fit[["mu"]], fit[["kappa"]], fit[["sigma"]],
                     fit[["sd_eps"]], p$scale, c_obs, dt_obs),
        error = function(e) NULL
      )

      # a record that wandered far from rest can give a degenerate fit (no stationary covariance);
      # the analyst would have no usable model, and the replicate is reported as such
      if (is.null(mod)) {
        return(data.frame(system = s, source = src, replicate = i, delta = NA,
                          lambda = fit[["lambda"]], mu = fit[["mu"]], kappa = fit[["kappa"]],
                          rest_crossed = crossed, fit_usable = FALSE,
                          bl_sd = NA, Dmax = NA, returned = NA, Trec = NA))
      }

      cal_sm  <- stats::KalmanSmooth(y_cal, mod)$smooth
      prot_sm <- stats::KalmanSmooth(Y_prot[, i], mod)$smooth

      d_prot  <- sqrt(rowSums(prot_sm^2)) * p$scale
      delta_i <- delta_gaussian(cal_sm[, 1], cal_sm[, 2], p$scale, q_rule)

      m <- state_metrics(matrix(d_prot), t_prot, p_obs, delta = delta_i)

      data.frame(system = s, source = src, replicate = i, delta = delta_i,
                 lambda = fit[["lambda"]], mu = fit[["mu"]], kappa = fit[["kappa"]],
                 rest_crossed = crossed, fit_usable = TRUE,
                 bl_sd = m$bl_sd, Dmax = m$Dmax, returned = m$returned, Trec = m$Trec)
    }, mc.cores = n_cores)

    do.call(rbind, rows)
  }))
}))

write.csv(est_desc, "results/simulation/estimated_smoother.csv", row.names = FALSE)

for (src in c("in_basin", "any")) {

  eA <- est_desc[est_desc$system == "A" & est_desc$source == src & est_desc$fit_usable, ]
  eB <- est_desc[est_desc$system == "B" & est_desc$source == src & est_desc$fit_usable, ]

  cat(sprintf("%-9s AUC baseline SD %.2f, Dmax %.2f, Trec %.2f; return A %.1f%%, B %.1f%%; rest crossed B %.1f%%; usable fits A %d, B %d\n",
              src, auc_rank(eA$bl_sd, eB$bl_sd), auc_rank(eA$Dmax, eB$Dmax), auc_rank(eA$Trec, eB$Trec),
              100 * mean(eA$returned), 100 * mean(eB$returned), 100 * mean(eB$rest_crossed),
              nrow(eA), nrow(eB)))
}

cat(sprintf("resting records drawn to obtain %d in the basin: A %d, B %d\n",
            R_es, basin$A$drawn, basin$B$drawn))

write.csv(data.frame(system = c("A", "B"), kept = R_es, drawn = c(basin$A$drawn, basin$B$drawn)),
          "results/simulation/estimated_rest_draws.csv", row.names = FALSE)

cat("done\n")
