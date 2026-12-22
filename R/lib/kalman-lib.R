# ==============================================================================
# STATE -- linear-Gaussian state-space tools (no results are produced here)
#
#   linear_model()        the 2-D linear model of Proposition 1 as a stats::KalmanLike model
#   neg_loglik()          exact negative log-likelihood of an observed series (NA = missing sample)
#   fit_linear()          maximum-likelihood estimates of (lambda, mu, kappa, sigma, sd_eps)
#   smooth_linear()       Rauch-Tung-Striebel smoother: posterior mean of S and P
#   fit_level()           1-D model of the empirical example: OU latent level plus measurement noise
#   sample_level()        draws from the joint posterior of that latent level (forward filtering,
#                         backward sampling)
#
# The Kalman recursions themselves are those of base R (stats::KalmanLike, stats::KalmanSmooth),
# which accept missing samples.
# ==============================================================================


# ---- the 2-D model of Proposition 1 -----------------------------------------------------------

# dA = F A dt + sigma dW, with F = [-lambda, 0; -kappa, -mu]  (System A has kappa = k_P * gamma),
# sampled every dt_obs s and observed as y = scale * c'A + eps, eps ~ N(0, sd_eps^2).
linear_model <- function(lambda, mu, kappa, sigma, sd_eps, scale, c_obs, dt_obs) {

  Fm  <- matrix(c(-lambda, 0, -kappa, -mu), 2, byrow = TRUE)

  Phi <- expm2(Fm, dt_obs)                                  # transition over one sample
  Sg  <- stationary_cov_A(list(), sigma = sigma, Fm = Fm)    # stationary covariance of A
  Q   <- Sg - Phi %*% Sg %*% t(Phi)                          # covariance of the innovation

  list(
    T  = Phi,
    Z  = scale * c_obs,
    h  = sd_eps^2,
    V  = Q,
    a  = c(0, 0),
    P  = Sg,
    Pn = Sg
  )
}

# Exact negative log-likelihood. stats::KalmanLike returns a profile quantity (Lik, s2);
# with all variances fixed, the exact value follows from them.
neg_loglik <- function(y, mod) {

  kl <- stats::KalmanLike(y, mod)
  nu <- sum(!is.na(y))

  0.5 * nu * (log(2 * pi) + 2 * kl$Lik - log(kl$s2) + kl$s2)
}


# ---- maximum likelihood ------------------------------------------------------------------------

# Parameters on an unconstrained scale: log rates, log noise levels; kappa is free.
# `start` is a named vector (lambda, mu, kappa, sigma, sd_eps) on the natural scale.
fit_linear <- function(y, scale, c_obs, dt_obs, start) {

  # rates are bounded below by 0.001 / s (relaxation times under about 17 min), which keeps the
  # stationary covariance defined when a record wanders far from rest
  to_par <- function(th) list(
    lambda = 0.001 + exp(th[1]),
    mu     = 0.001 + exp(th[2]),
    kappa  = th[3],
    sigma  = exp(th[4]),
    sd_eps = exp(th[5])
  )

  objective <- function(th) {
    pr  <- to_par(th)

    # a degenerate model (no stationary covariance) scores as a very poor fit
    val <- tryCatch({
      mod <- linear_model(pr$lambda, pr$mu, pr$kappa, pr$sigma, pr$sd_eps, scale, c_obs, dt_obs)
      neg_loglik(y, mod)
    }, error = function(e) Inf)

    if (is.finite(val)) val else 1e10
  }

  th0 <- c(log(start[["lambda"]] - 0.001), log(start[["mu"]] - 0.001), start[["kappa"]],
           log(start[["sigma"]]),  log(start[["sd_eps"]]))

  opt <- optim(th0, objective, method = "Nelder-Mead", control = list(maxit = 2000, reltol = 1e-10))
  opt <- optim(opt$par, objective, method = "BFGS")

  c(unlist(to_par(opt$par)), neg_loglik = opt$value, converged = as.numeric(opt$convergence == 0))
}

# Posterior mean of (S, P) at every sample, given the model (one column per series in Y).
smooth_linear <- function(Y, mod) {

  Y  <- as.matrix(Y)
  sm <- lapply(seq_len(ncol(Y)), function(j) stats::KalmanSmooth(Y[, j], mod)$smooth)

  list(
    S = vapply(sm, function(s) s[, 1], numeric(nrow(Y))),
    P = vapply(sm, function(s) s[, 2], numeric(nrow(Y)))
  )
}


# ---- the 1-D latent level of the empirical example ---------------------------------------------

# x_k = m + z_k + e_k ;  z_k = phi z_{k-1} + w_k ;  w ~ N(0, q), e ~ N(0, r).
# z is an Ornstein-Uhlenbeck level sampled on a regular grid (relaxation time -dt / log(phi));
# e is beat-to-beat and measurement variability around it. Missing grid points are NA.
level_model <- function(phi, q, r) {

  v0 <- q / (1 - phi^2)                                      # stationary variance of z

  list(T = matrix(phi), Z = 1, h = r, V = matrix(q), a = 0, P = matrix(v0), Pn = matrix(v0))
}

# Maximum-likelihood fit on the reference segment (x centred by its own mean m).
fit_level <- function(x) {

  m  <- mean(x, na.rm = TRUE)
  xc <- x - m
  v  <- var(xc, na.rm = TRUE)

  objective <- function(th) {
    phi <- plogis(th[1])                                     # 0 < phi < 1
    mod <- level_model(phi, exp(th[2]), exp(th[3]))
    val <- tryCatch(neg_loglik(xc, mod), error = function(e) Inf)
    if (is.finite(val)) val else 1e10
  }

  th0 <- c(qlogis(0.9), log(0.5 * v * (1 - 0.9^2)), log(0.5 * v))
  opt <- optim(th0, objective, method = "Nelder-Mead", control = list(maxit = 4000, reltol = 1e-10))

  c(m = m, phi = plogis(opt$par[1]), q = exp(opt$par[2]), r = exp(opt$par[3]),
    converged = as.numeric(opt$convergence == 0))
}

# Joint posterior draws of the level m + z_k given x (forward filtering, backward sampling).
# Returns a matrix: one row per grid point, one column per draw.
sample_level <- function(x, fit, n_draws) {

  phi <- fit[["phi"]]; q <- fit[["q"]]; r <- fit[["r"]]
  xc  <- x - fit[["m"]]
  n   <- length(xc)

  # forward Kalman filter, storing filtered means and variances
  mf <- vf <- numeric(n)
  mp <- 0
  vp <- q / (1 - phi^2)

  for (k in seq_len(n)) {
    if (k > 1) {
      mp <- phi * mf[k - 1]
      vp <- phi^2 * vf[k - 1] + q
    }
    if (is.na(xc[k])) {
      mf[k] <- mp
      vf[k] <- vp
    } else {
      gain  <- vp / (vp + r)
      mf[k] <- mp + gain * (xc[k] - mp)
      vf[k] <- (1 - gain) * vp
    }
  }

  # backward sampling, vectorised over draws
  z <- matrix(0, n, n_draws)
  z[n, ] <- rnorm(n_draws, mf[n], sqrt(vf[n]))

  for (k in (n - 1):1) {
    g      <- vf[k] * phi / (phi^2 * vf[k] + q)
    mean_k <- mf[k] + g * (z[k + 1, ] - phi * mf[k])
    var_k  <- vf[k] - g * phi * vf[k]
    z[k, ] <- rnorm(n_draws, mean_k, sqrt(var_k))
  }

  fit[["m"]] + z
}
