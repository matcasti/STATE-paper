# ==============================================================================
# STATE -- Monte Carlo validation of the exact mean first-passage time
#          (Proposition 2, iii)
#
# The exact expression is compared with Euler-Maruyama first-passage times
# at three noise levels, including sigma = 0.10, the level used in the
# ensemble. At sigma = 0.20 the comparison is repeated with a finer step to
# show that the small gap there is discretisation bias of the Euler scheme.
# ==============================================================================

source("R/lib/state-lib.R")

p <- state_params()
set.seed(1)
dir.create("results/exact", recursive = TRUE, showWarnings = FALSE)

R_val  <- 3000L
S0_val <- 0.02


# --- First-passage simulation ---------------------------------------------------

fp_mc <- function(R, p, sigma, S0 = 0.02, Tmax = 800, dt = 0.02) {

  S     <- rep(S0, R)
  tau   <- rep(NA_real_, R)
  alive <- rep(TRUE, R)

  for (i in seq_len(Tmax / dt)) {

    S[alive] <- S[alive] +
      cubic_drift(S[alive], p) * dt +
      sigma * sqrt(dt) * rnorm(sum(alive))

    hit        <- alive & S > p$a
    tau[hit]   <- i * dt
    alive[hit] <- FALSE

    if (!any(alive)) break
  }

  tau
}


# --- Validation grid --------------------------------------------------------------

grid <- data.table(
  sigma = c(0.20, 0.20,  0.15, 0.10),
  dt    = c(0.02, 0.005, 0.02, 0.02),
  Tmax  = c(1000, 1000,  1000, 4000)
)

out <- rbindlist(lapply(seq_len(nrow(grid)), function(k) {

  g   <- grid[k]
  tau <- fp_mc(R_val, p, g$sigma, S0 = S0_val, Tmax = g$Tmax, dt = g$dt)

  data.table(
    sigma     = g$sigma,
    dt        = g$dt,
    n_rep     = R_val,
    S0        = S0_val,
    exact_s   = mfpt_exact(p, g$sigma, from = S0_val),
    mc_mean_s = mean(tau, na.rm = TRUE),
    mc_se_s   = sd(tau, na.rm = TRUE) / sqrt(sum(!is.na(tau))),
    censored  = sum(is.na(tau))
  )
}))

print(out)
fwrite(out, "results/exact/mfpt_validation.csv")
