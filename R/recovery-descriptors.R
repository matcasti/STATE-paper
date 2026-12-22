# ==============================================================================
# STATE -- recovery descriptors for your own data
#          (base R only, no other file needed)
#
#   source("R/recovery-descriptors.R")
#   w <- window_means(beat_t, rr, width = 30, to = 780)
#   recovery_descriptors(w$t, w$x, rest_end = 300, challenge_end = 480, horizon = 300,
#                        tau = 60, q = 0.99, rule = "predictive")
#
# Arguments
#   t              sample times (s from the start of rest), increasing; may be
#                  irregular (e.g. the beat times of an RR series)
#   x              a signed signal at those times (RR intervals or heart period
#                  in ms, or a reconstructed coordinate); not a distance that is
#                  already non-negative, because the function takes |x - mean|
#   rest_end       end of the resting reference; the challenge starts here
#   challenge_end  end of the challenge; recovery is followed from here
#   horizon        how long recovery is followed (s)
#   tau            dwell time (s): how long the signal must stay inside
#                  the tolerance band to count as a sustained return
#   q              coverage of the tolerance band (used when delta is not
#                  given)
#   delta          tolerance, in the units of x (optional)
#   rule           how delta is set from the resting segment when it is not
#                  given: "gaussian" (q-quantile of |N(0, s^2)|) or
#                  "predictive" (t quantile x s x sqrt(1 + 1/n), which allows
#                  for the estimated mean and SD of a short reference)
#   rest_start     start of the resting reference (optional; default:
#                  everything before rest_end)
#
# Distance from rest is |x - resting mean|. The tolerance delta defaults to
# the q-quantile of that distance under a Gaussian fit to the resting segment
# (manuscript, Recommendations, item 2: a few minutes of rest cannot support an
# extreme empirical quantile). With a reference of a few minutes of 30-s
# means, the Gaussian band is too narrow: use rule = "predictive". Fix delta,
# tau, horizon, q and the rule before the analysis.
#
# Dwell. Each sample stands for the interval up to the next sample, so a run
# of samples inside the band, from t_i to t_j, lasts until the next sample
# after t_j; for the last sample of the follow-up, one median sampling
# interval is added. On a regular grid of step h a run of k samples therefore
# lasts k h, and tau = 60 s with 30-s means asks for two consecutive means.
# Missing samples are removed beforehand. A gap that follows a sample inside
# the band counts as inside up to the next sample, whether that sample is
# inside or not, so with tau of two windows a single in-band window followed
# by a missing window completes a return: report the returns whose dwell
# spans a gap. A gap at the end of the follow-up (no later sample within the
# horizon) is not counted: the last sample is credited one median interval
# only, and the reported horizon ends there.
#
# Value: one row with the resting mean and SD, delta, the peak displacement
# D_max, whether the challenge displaced the signal beyond delta, whether it
# returned within the horizon, the recovery time T_rec, and the response
# category ("not displaced", "returned" or "no return"). Recovery not
# completed within the horizon is right-censored (returned = FALSE,
# censored = TRUE, T_rec = NA). For an episode that was not displaced,
# returned, T_rec and censored still describe the first sustained stay inside
# the band after the challenge: summarise recovery over displaced episodes
# only (filter on `displaced`, or use `category`), e.g. a Kaplan-Meier curve
# of time = ifelse(returned, T_rec, horizon) with event = returned.
#
# Input. Use the series the analysis was specified on. In the manuscript that
# is 30-s window means stamped at the window centre, built as window_means()
# below builds them (the pipeline uses the equivalent window_heart_period()
# in R/lib/empirical-lib.R), with tau = 60 and q = 0.99. The primary analysis
# used rule = "gaussian" with a reference from 60 to 360 s, passing each
# episode only the reference windows and its own windows (see R/README.md;
# rest_start = 60 alone would put the first stress and recovery phases into
# the reference of the second episode). rule = "predictive" is its post hoc
# variant (Appendix D), recommended for new studies with references this
# short. On a beat-by-beat series, a short tau is met by a few beats that
# fall inside the band by chance; tau should span several breaths (at least
# 20-30 s) and at least two windows of any smoothing.
#
# Run `Rscript R/recovery-descriptors.R` to execute the self-check at the
# bottom.
# ==============================================================================

recovery_descriptors <- function(t, x, rest_end, challenge_end,
                                 horizon    = max(t) - challenge_end,
                                 tau        = 5,
                                 q          = 0.999,
                                 delta      = NULL,
                                 rest_start = -Inf,
                                 rule       = c("gaussian", "predictive")) {

  rule <- match.arg(rule)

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

  n_ref <- sum(rest)
  m     <- mean(x[rest])
  s     <- sd(x[rest])

  if (is.null(delta)) {

    if (rule == "gaussian" && n_ref < 30) {
      warning("the resting reference holds ", n_ref, " samples: the Gaussian band ",
              "ignores the error in its mean and SD; consider rule = \"predictive\"")
    }

    delta <- if (rule == "gaussian") {
      qnorm(1 - (1 - q) / 2) * s                                  # |N(0, s^2)| > delta w.p. 1 - q
    } else {
      qt(1 - (1 - q) / 2, df = n_ref - 1) * s * sqrt(1 + 1 / n_ref) # a new sample leaves it w.p. 1 - q
    }
  }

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
  h      <- median(diff(t))                     # sampling interval: the span of the last sample

  # earliest entry into the tolerance band that stays inside for at least tau;
  # the last sample within the horizon counts for one sampling interval
  starts <- which(inside & !c(FALSE, head(inside, -1)))

  for (i in starts) {

    out        <- which(!inside & seq_along(inside) > i)[1]
    stay_until <- if (is.na(out)) tp[length(tp)] + h else tp[out]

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


# ---- Window means: from beat times to the smoothed series used in the manuscript ----
#
#   window_means(beat_t, rr, width = 30, from = 0, to = NULL, min_beats = 10)
#
# Mean of rr in consecutive windows of `width` seconds, from `from` to `to`,
# stamped at the window centre. Give `to` as the end of the protocol (e.g.
# 780 for 5 + 3 + 5 min); by default the windows run on to the first window
# edge at or after the last beat, so a recording that stops a little early
# keeps its last window if it still holds `min_beats` beats. `from` only sets
# where the first window starts: the returned times stay on the clock of
# `beat_t`. Windows with fewer than `min_beats` beats (artefact gaps, missing
# data) are dropped rather than returned as NA, because recovery_descriptors()
# takes no missing values. Clean the beats first (e.g. drop intervals outside
# 300-2000 ms or more than 20% away from the median of the 11 beats centred
# on them, as in the manuscript).

window_means <- function(beat_t, rr, width = 30, from = 0, to = NULL,
                         min_beats = 10) {

  if (is.null(to)) {
    to <- from + width * ceiling((max(beat_t) - from) / width)
  }

  stopifnot(length(beat_t) == length(rr), width > 0, to > from)

  edges  <- seq(from, to, by = width)
  keep   <- !is.na(rr) & beat_t >= from & beat_t < max(edges)
  window <- findInterval(beat_t[keep], edges)

  n_beats <- tabulate(window, nbins = length(edges) - 1)
  x       <- vapply(seq_along(n_beats),
                    function(k) if (n_beats[k] > 0) mean(rr[keep][window == k]) else NA_real_,
                    numeric(1))

  centre <- head(edges, -1) + width / 2
  ok     <- n_beats >= min_beats

  data.frame(t = centre[ok], x = x[ok], n_beats = n_beats[ok])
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

  # dwell: on a grid of step h, a run of k samples inside the band lasts k h, also at the horizon
  tg  <- seq(0, 100, by = 10)
  xg  <- c(rep(0, 5), 50, 50, 50, 50, 0, 0)                 # back inside for the last two samples
  rg  <- recovery_descriptors(tg, xg + rep_len(c(1, -1), 11), rest_end = 50, challenge_end = 60,
                              horizon = 40, tau = 20, delta = 5)
  stopifnot(rg$returned, rg$T_rec == 30)

  # the predictive band is wider than the Gaussian one on a short reference
  r5 <- suppressWarnings(recovery_descriptors(t[t >= 270], (base + step)[t >= 270],
                                              rest_end = 300, challenge_end = 420, horizon = 120))
  r6 <- recovery_descriptors(t[t >= 270], (base + step)[t >= 270], rest_end = 300,
                             challenge_end = 420, horizon = 120, rule = "predictive")
  stopifnot(r6$delta > r5$delta)

  # the recommended pipeline: 30-s window means at the centre, tau = 60, q = 0.99, predictive
  bt <- cumsum(rep(0.8, 1000))                              # beat times, about 75 bpm
  rr <- 800 + rnorm(1000, 0, 20) +
        ifelse(bt >= 300 & bt <= 420, -250, ifelse(bt > 420, -250 * exp(-(bt - 420) / 20), 0))
  rr[bt >= 510 & bt < 540] <- NA                            # one window lost to artefacts

  w  <- window_means(bt, rr, width = 30)
  r7 <- recovery_descriptors(w$t, w$x, rest_end = 300, challenge_end = 420, horizon = 300,
                             tau = 60, q = 0.99, rule = "predictive")

  stopifnot(!anyNA(w$x), all(w$t %% 30 == 15), !any(w$t == 525),
            max(w$t) == 795,                                # last beat at 800 s: window 780-810 kept
            r7$category == "returned")

  cat("recovery_descriptors self-check passed\n")
  print(rbind(returns = r1, stuck = r2, flat = r3, later_reference = r4))
}
