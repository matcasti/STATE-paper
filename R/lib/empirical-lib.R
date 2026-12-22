# ==============================================================================
# STATE -- functions of the empirical example (no results are produced here)
#
#   read_participant()      IBI.csv + tags.csv  ->  beat times relative to the event marker
#   clean_beats()           range and local-median artifact rules of the specification
#   window_heart_period()   mean heart period in consecutive 30-s windows
#   episode_coverage()      share of valid windows in reference, challenge and recovery
#   episode_descriptors()   recovery descriptors of one challenge episode
#   response_category()     not displaced / returned / no return
#   auc_boot(), km_curve()  small statistics used in the summaries
#
# The descriptors themselves come from recovery_descriptors() in R/recovery-descriptors.R,
# the same function offered to readers for their own recordings.
# ==============================================================================

source("R/recovery-descriptors.R")
source("R/empirical/empirical-spec.R")


# ---- reading ----------------------------------------------------------------------------------

# Beats of one participant, with times in seconds after the event marker.
# IBI.csv: first row = recording start (Unix time); then one row per beat:
#          time of the beat (s since the start), interval ending at that beat (s).
# tags.csv: event marker(s) in Unix time; the first marks the start of the Working Baseline.
read_participant <- function(dir) {

  ibi_file <- file.path(dir, "IBI.csv")
  tag_file <- file.path(dir, "tags.csv")

  start <- as.numeric(strsplit(readLines(ibi_file, n = 1), ",")[[1]][1])
  tag   <- as.numeric(readLines(tag_file, warn = FALSE)[1])

  if (is.na(start) || is.na(tag)) {
    stop("unreadable start time or event marker in ", dir)
  }

  beats <- read.csv(ibi_file, skip = 1, header = FALSE, col.names = c("t", "rr_s"))

  data.frame(
    id    = rep(basename(dir), nrow(beats)),
    t     = start + beats$t - tag,     # s after the event marker
    rr_ms = 1000 * beats$rr_s
  )
}


# ---- beat cleaning -----------------------------------------------------------------------------

# Keep beats inside the admissible range and within artifact_frac of the local median.
clean_beats <- function(beats, s = spec) {

  in_range <- beats$rr_ms >= s$rr_min_ms & beats$rr_ms <= s$rr_max_ms
  beats    <- beats[in_range, ]

  if (nrow(beats) < s$artifact_k) {
    return(beats[0, ])
  }

  local_median <- stats::runmed(beats$rr_ms, k = s$artifact_k, endrule = "median")
  keep         <- abs(beats$rr_ms - local_median) <= s$artifact_frac * local_median

  beats[keep, ]
}


# ---- 30-s windows -------------------------------------------------------------------------------

# Mean heart period in consecutive windows [k * win_s, (k + 1) * win_s) after the event marker.
# A window with fewer than min_beats clean beats is invalid (hp_ms = NA).
window_heart_period <- function(beats, id, s = spec) {

  last_end  <- max(s$phases$end)
  edges     <- seq(0, last_end, by = s$win_s)
  n_windows <- length(edges) - 1

  inside <- beats$t >= 0 & beats$t < last_end
  window <- findInterval(beats$t[inside], edges)
  rr     <- beats$rr_ms[inside]

  n_beats <- tabulate(window, nbins = n_windows)
  hp_sum  <- vapply(seq_len(n_windows), function(k) sum(rr[window == k]), numeric(1))

  data.frame(
    id      = id,
    t_mid   = head(edges, -1) + s$win_s / 2,    # window centre (s after the marker)
    n_beats = n_beats,
    hp_ms   = ifelse(n_beats >= s$min_beats, hp_sum / pmax(n_beats, 1), NA_real_)
  )
}


# ---- one episode ------------------------------------------------------------------------------

# Coverage of the three segments of an episode: share of valid windows in each.
episode_coverage <- function(win, episode, s = spec) {

  ep <- s$episodes[s$episodes$episode == episode, ]

  segments <- list(
    reference = c(s$ref_start,        s$ref_end),
    challenge = c(ep$challenge_start, ep$challenge_end),
    recovery  = c(ep$challenge_end,   ep$challenge_end + s$horizon)
  )

  vapply(segments, function(seg) {
    in_seg <- win$t_mid > seg[1] & win$t_mid < seg[2]
    mean(!is.na(win$hp_ms[in_seg]))
  }, numeric(1))
}

# Recovery descriptors of one episode. The reference windows and the windows of the episode
# are passed together (times stay increasing), so the reference ends where the challenge starts.
episode_descriptors <- function(win, episode, q, tau, s = spec) {

  ep <- s$episodes[s$episodes$episode == episode, ]

  in_ref     <- win$t_mid > s$ref_start & win$t_mid < s$ref_end
  in_episode <- win$t_mid > ep$challenge_start & win$t_mid < ep$challenge_end + s$horizon
  use        <- (in_ref | in_episode) & !is.na(win$hp_ms)

  out <- recovery_descriptors(
    t             = win$t_mid[use],
    x             = win$hp_ms[use],
    rest_end      = ep$challenge_start,
    challenge_end = ep$challenge_end,
    horizon       = s$horizon,
    tau           = tau,
    q             = q
  )

  # signed peak: heart period shortens (negative) or lengthens (positive) under the stressor
  in_chal <- use & win$t_mid >= ep$challenge_start & win$t_mid <= ep$challenge_end
  dev     <- win$hp_ms[in_chal] - out$rest_mean

  cbind(
    data.frame(id = win$id[1], episode = episode, q = q, tau = tau),
    out,
    peak_signed = dev[which.max(abs(dev))]
  )
}

# Response category of an episode (see the specification).
response_category <- function(D_max, delta, returned) {
  ifelse(D_max <= delta, "not displaced",
         ifelse(returned, "returned", "no return"))
}


# ---- small statistics -------------------------------------------------------------------------

# AUC = P(case > control) + 0.5 P(tie), with a percentile bootstrap interval
auc_boot <- function(x_case, x_ctrl, n_boot, seed) {

  auc <- function(a, b) mean(outer(a, b, ">") + 0.5 * outer(a, b, "=="))

  set.seed(seed)
  boot <- replicate(n_boot, auc(sample(x_case, replace = TRUE), sample(x_ctrl, replace = TRUE)))

  c(AUC = auc(x_case, x_ctrl), lo = quantile(boot, 0.025)[[1]], hi = quantile(boot, 0.975)[[1]])
}

# Kaplan-Meier curve (base R): proportion not yet returned, as a step function of time
km_curve <- function(time, event) {

  times   <- sort(unique(time[event]))
  at_risk <- vapply(times, function(u) sum(time >= u), numeric(1))
  events  <- vapply(times, function(u) sum(time == u & event), numeric(1))

  data.frame(
    time     = c(0, times),
    survival = c(1, cumprod(1 - events / at_risk))
  )
}


# ---- added after the pre-specified analysis (R/analysis/empirical-sensitivity.R) ----------------

# Mean heart period on a regular grid of `step` seconds (NA where no clean beat falls in a bin).
# This finer signal feeds the latent model; the pre-specified analysis uses 30-s windows.
grid_heart_period <- function(beats, step, t_end = max(spec$phases$end)) {

  edges  <- seq(0, t_end, by = step)
  inside <- beats$t >= 0 & beats$t < t_end
  bin    <- findInterval(beats$t[inside], edges)
  n_bins <- length(edges) - 1

  hp <- vapply(seq_len(n_bins), function(k) {
    rr <- beats$rr_ms[inside][bin == k]
    if (length(rr)) mean(rr) else NA_real_
  }, numeric(1))

  data.frame(t_mid = head(edges, -1) + step / 2, hp_ms = hp)
}

# Recovery descriptors on every column of a matrix of latent paths (one column per posterior draw).
# Distance from rest is |level - m|; the episode runs from challenge_start to challenge_end + horizon.
# Returns, per draw: displaced (D_max > delta), returned (sustained return within the horizon), T_rec.
draw_descriptors <- function(t, paths, m, delta, challenge_start, challenge_end, horizon, tau) {

  d    <- abs(paths - m)
  chal <- t >= challenge_start & t <= challenge_end
  post <- t > challenge_end & t <= challenge_end + horizon
  tp   <- t[post]
  step <- t[2] - t[1]
  n_tau <- round(tau / step)

  D_max  <- apply(d[chal, , drop = FALSE], 2, max)
  inside <- d[post, , drop = FALSE] <= delta

  T_rec <- apply(inside, 2, function(v) {
    r  <- rle(v)
    e  <- cumsum(r$lengths)
    ok <- which(r$values & r$lengths >= n_tau)        # a run inside the band lasting at least tau
    if (length(ok)) tp[e[ok[1]] - r$lengths[ok[1]] + 1L] - challenge_end else NA_real_
  })

  data.frame(displaced = D_max > delta, returned = !is.na(T_rec), T_rec = T_rec)
}
