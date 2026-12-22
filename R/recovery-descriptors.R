# ==============================================================================
# STATE -- recovery descriptors for your own data
#          (base R only, no other file needed)
#
#   source("R/recovery-descriptors.R")
#   recovery_descriptors(t, x, rest_end = 300, challenge_end = 480, horizon = 300)
#
# Arguments
#   t              sample times (s), increasing; may be irregular
#                  (e.g. the beat times of an RR series)
#   x              the signal at those times (e.g. RR intervals in ms,
#                  or a reconstructed latent distance)
#   rest_end       end of the resting reference; the challenge starts here
#   challenge_end  end of the challenge; recovery is followed from here
#   horizon        how long recovery is followed (s)
#   tau            dwell time (s): how long the signal must stay inside
#                  the tolerance band to count as a sustained return
#   q              coverage of the tolerance band under a Gaussian fit to
#                  the resting segment (used when delta is not given)
#   delta          tolerance, in the units of x (optional)
#   rest_start     start of the resting reference (optional; default:
#                  everything before rest_end)
#
# Distance from rest is |x - resting mean|. The tolerance delta defaults to
# the q-quantile of that distance under a Gaussian fit to the resting segment
# (Section 8.1, recommendation 2: a few minutes of rest cannot support an
# extreme empirical quantile). Fix delta, tau, horizon and q before the
# analysis.
#
# Value: one row with the resting mean and SD, delta, the peak displacement
# D_max, whether the challenge displaced the signal beyond delta, whether it
# returned within the horizon, the recovery time T_rec, and the response
# category ("not displaced", "returned" or "no return"). Recovery not
# completed within the horizon is right-censored (returned = FALSE,
# T_rec = NA).
#
# Run `Rscript R/recovery-descriptors.R` to execute the self-check at the
# bottom.
# ==============================================================================

recovery_descriptors <- function(t, x, rest_end, challenge_end,
                                 horizon    = max(t) - challenge_end,
                                 tau        = 5,
                                 q          = 0.999,
                                 delta      = NULL,
                                 rest_start = -Inf) {

  stopifnot(
    length(t) == length(x),
    !anyNA(t), !anyNA(x),
    !is.unsorted(t, strictly = TRUE),
    rest_start < rest_end,
    rest_end < challenge_end,
    horizon > 0, tau > 0,
    q > 0, q < 1
  )


  # --- Resting reference and tolerance ------------------------------------------

  rest <- t >= rest_start & t < rest_end
  if (sum(rest) < 2) stop("fewer than two samples in the resting reference")

  m <- mean(x[rest])
  s <- sd(x[rest])

  # |N(0, s^2)| exceeds delta with probability 1 - q
  if (is.null(delta)) delta <- qnorm(1 - (1 - q) / 2) * s

  d <- abs(x - m)


  # --- Challenge: peak displacement ------------------------------------------------

  chal  <- t >= rest_end & t <= challenge_end
  D_max <- if (any(chal)) max(d[chal]) else NA_real_


  # --- Recovery: earliest sustained return -----------------------------------------

  end  <- min(challenge_end + horizon, max(t))
  post <- t > challenge_end & t <= end

  tp     <- t[post]
  inside <- d[post] <= delta
  T_rec  <- NA_real_

  # earliest entry into the tolerance band that stays inside for at least tau
  # and ends before the horizon
  starts <- which(inside & !c(FALSE, head(inside, -1)))

  for (i in starts) {

    out        <- which(!inside & seq_along(inside) > i)[1]
    stay_until <- if (is.na(out)) end else tp[out]

    if (stay_until - tp[i] >= tau) {
      T_rec <- tp[i] - challenge_end
      break
    }
  }


  # --- Response category ------------------------------------------------------------

  displaced <- !is.na(D_max) && D_max > delta
  returned  <- !is.na(T_rec)

  category <- if (!displaced) "not displaced"
              else if (returned) "returned"
              else "no return"

  data.frame(
    rest_mean = m,
    rest_sd   = s,
    delta     = delta,
    D_max     = D_max,
    displaced = displaced,
    returned  = returned,
    T_rec     = T_rec,
    horizon   = end - challenge_end,
    censored  = !returned,
    category  = category
  )
}


# ---- Self-check: a step response with a known return, and one that never returns ----

if (sys.nframe() == 0L) {

  set.seed(1)
  t    <- seq(0, 600, by = 0.8)                       # ~75 bpm, regular for simplicity
  base <- 800 + rnorm(length(t), 0, 20)

  step <- ifelse(t >= 300 & t <= 420, -250,
                 ifelse(t > 420, -250 * exp(-(t - 420) / 10), 0))

  r1 <- recovery_descriptors(t, base + step,
                             rest_end = 300, challenge_end = 420, horizon = 120)

  stopifnot(
    r1$displaced, r1$returned, r1$category == "returned",
    r1$T_rec > 10, r1$T_rec < 40,
    abs(r1$D_max - 250) < 90,
    abs(r1$rest_mean - 800) < 3
  )

  # stays displaced: censored at the horizon
  stuck <- ifelse(t >= 300, -250, 0)

  r2 <- recovery_descriptors(t, base + stuck,
                             rest_end = 300, challenge_end = 420, horizon = 120)

  stopifnot(!r2$returned, r2$censored, is.na(r2$T_rec), r2$category == "no return")

  # a challenge that never leaves the band: not displaced
  calm <- ifelse(t >= 300, 800 + (base - 800) / 4, base)

  r3 <- recovery_descriptors(t, calm,
                             rest_end = 300, challenge_end = 420, horizon = 120)

  stopifnot(!r3$displaced, r3$category == "not displaced")

  # a reference that starts later gives the same answer on a stationary baseline
  r4 <- recovery_descriptors(t, base + step, rest_start = 60,
                             rest_end = 300, challenge_end = 420, horizon = 120)

  stopifnot(r4$category == "returned", abs(r4$rest_mean - r1$rest_mean) < 3)

  cat("recovery_descriptors self-check passed\n")
  print(rbind(returns = r1, stuck = r2, flat = r3, later_reference = r4))
}
