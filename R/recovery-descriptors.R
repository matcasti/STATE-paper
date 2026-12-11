# ==============================================================================
# STATE -- recovery descriptors for your own data (base R only, no other file needed).
#
#   source("R/recovery-descriptors.R")
#   recovery_descriptors(t, x, rest_end = 300, challenge_end = 480, horizon = 300)
#
# t: sample times (s), increasing; may be irregular (e.g. beat times of an RR series).
# x: the signal at those times (e.g. RR intervals in ms, or a reconstructed latent distance).
# Protocol: rest for t < rest_end, challenge for rest_end <= t <= challenge_end, recovery after.
# Distance from rest is |x - resting mean|. The tolerance delta defaults to the q-quantile of that
# distance under a Gaussian fit to the resting segment (Section 7.1, recommendation 2: a few minutes of
# rest cannot support an extreme empirical quantile). Fix delta, tau, horizon and q before the analysis.
# Recovery not completed within the horizon is right-censored (returned = FALSE, T_rec = NA).
#
# Run `Rscript R/recovery-descriptors.R` to execute the self-check at the bottom.
# ==============================================================================
recovery_descriptors <- function(t, x, rest_end, challenge_end, horizon = max(t) - challenge_end,
                                 tau = 5, q = 0.999, delta = NULL) {
  stopifnot(length(t) == length(x), !anyNA(t), !anyNA(x), !is.unsorted(t, strictly = TRUE),
            rest_end < challenge_end, horizon > 0, tau > 0, q > 0, q < 1)
  rest <- t < rest_end
  if (sum(rest) < 2) stop("fewer than two samples before rest_end")
  m <- mean(x[rest]); s <- sd(x[rest])
  if (is.null(delta)) delta <- qnorm(1 - (1 - q) / 2) * s          # |N(0, s^2)| exceeds delta with probability 1 - q
  d <- abs(x - m)
  chal <- t >= rest_end & t <= challenge_end
  end <- min(challenge_end + horizon, max(t))
  post <- t > challenge_end & t <= end
  tp <- t[post]; inside <- d[post] <= delta
  T_rec <- NA_real_
  # earliest entry into the tolerance band that stays inside for at least tau and ends before the horizon
  starts <- which(inside & !c(FALSE, head(inside, -1)))
  for (i in starts) {
    out <- which(!inside & seq_along(inside) > i)[1]
    stay_until <- if (is.na(out)) end else tp[out]
    if (stay_until - tp[i] >= tau) { T_rec <- tp[i] - challenge_end; break }
  }
  data.frame(rest_mean = m, rest_sd = s, delta = delta, D_max = if (any(chal)) max(d[chal]) else NA_real_,
             returned = !is.na(T_rec), T_rec = T_rec, horizon = end - challenge_end, censored = is.na(T_rec))
}

# ---- self-check: a step response with a known return, and one that never returns ----------------------
if (sys.nframe() == 0L) {
  set.seed(1); t <- seq(0, 600, by = 0.8)                          # ~75 bpm, regular for simplicity
  base <- 800 + rnorm(length(t), 0, 20)
  step <- ifelse(t >= 300 & t <= 420, -250, ifelse(t > 420, -250 * exp(-(t - 420) / 10), 0))
  r1 <- recovery_descriptors(t, base + step, rest_end = 300, challenge_end = 420, horizon = 120)
  stopifnot(r1$returned, r1$T_rec > 10, r1$T_rec < 40, abs(r1$D_max - 250) < 90, abs(r1$rest_mean - 800) < 3)
  stuck <- ifelse(t >= 300, -250, 0)                                # stays displaced: censored at the horizon
  r2 <- recovery_descriptors(t, base + stuck, rest_end = 300, challenge_end = 420, horizon = 120)
  stopifnot(!r2$returned, r2$censored, is.na(r2$T_rec))
  cat("recovery_descriptors self-check passed\n"); print(rbind(returns = r1, stuck = r2))
}
