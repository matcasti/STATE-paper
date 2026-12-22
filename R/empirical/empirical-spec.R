# ==============================================================================
# STATE -- empirical example: analysis specification, fixed a priori
#
# Every analytic choice of the empirical example is set here, and this file was
# committed to the repository before any descriptor was computed from the data
# (see `git log -- R/empirical/empirical-spec.R`). The analysis scripts read
# these values; none is tuned afterwards.
#
# Data: Roy & Nuamah (2026), PhysioNet, doi:10.13026/x3vc-p627
#       Empatica E4 inter-beat intervals (IBI.csv) and the event marker (tags.csv)
#       of 35 adults in a Multi-Attribute Task Battery (MATB-II) protocol.
# ==============================================================================

spec <- list(

  # ---- protocol (s after the event marker, which marks the start of the Working Baseline) ----
  # Working Baseline, Stress 1, Recovery 1, Stress 2, Recovery 2: six minutes each.
  # Recovery reinstates the Working Baseline task, so the Working Baseline is the
  # reference region: the only difference between them is the stressor.
  phases = data.frame(
    phase = c("Working baseline", "Stress 1", "Recovery 1", "Stress 2", "Recovery 2"),
    code  = c("WB", "S1", "R1", "S2", "R2"),
    start = c(   0,  360,  720, 1080, 1440),
    end   = c( 360,  720, 1080, 1440, 1800)
  ),

  # reference segment: the Working Baseline without its first minute (task-onset transient)
  ref_start = 60,
  ref_end   = 360,

  # the two challenge episodes: stressor window, then the recovery that follows it
  episodes = data.frame(
    episode         = c(1, 2),
    challenge_start = c( 360, 1080),
    challenge_end   = c( 720, 1440)
  ),

  # ---- beats -------------------------------------------------------------------------------
  rr_min_ms     = 300,    # physiologically admissible range of an inter-beat interval
  rr_max_ms     = 2000,
  artifact_frac = 0.20,   # a beat is an artifact if it departs > 20% from the local median ...
  artifact_k    = 11,     # ... of the 11 beats centred on it

  # ---- signal on which the descriptors are computed ----------------------------------------
  # mean heart period (ms) in consecutive 30-s windows aligned to the event marker;
  # a window is valid if it holds at least 10 clean beats
  win_s        = 30,
  min_beats    = 10,

  # an episode enters the analysis only if at least 75% of the windows of each of its
  # three segments (reference, challenge, recovery) are valid
  min_coverage = 0.75,

  # ---- recovery descriptors (Section 3.3 and recommendation 2 of the manuscript) ------------
  # delta: q-quantile of |x - reference mean| under a Gaussian fit to the reference windows.
  # The reference holds only 10 windows, which cannot support an extreme quantile, so the
  # primary analysis uses q = 0.99; q = 0.95 and 0.999 are sensitivity analyses.
  q_primary   = 0.99,
  q_grid      = c(0.95, 0.99, 0.999),

  # dwell time: two consecutive windows inside the tolerance band
  tau_primary = 60,
  tau_grid    = c(30, 60, 90),

  # horizon: the whole recovery phase that follows each stressor
  horizon     = 360,

  # ---- response categories (per episode) ----------------------------------------------------
  #   not displaced : D_max <= delta (the stressor never moved heart period out of the band)
  #   returned      : displaced, and sustained return within the horizon
  #   no return     : displaced, and T_rec right-censored at the horizon

  # ---- secondary, descriptive analyses -------------------------------------------------------
  # (1) Kaplan-Meier estimate of time to sustained return among displaced episodes;
  # (2) AUC of reference SD and of D_max / delta for "no return" vs "returned" (exploratory);
  # (3) within-person consistency across the two episodes: Spearman correlation of D_max / delta
  #     and agreement of the response category.

  # ---- participants shown individually in the figure ------------------------------------------
  # Episode 1, primary specification: among displaced participants, the pair (one returned,
  # one without sustained return) whose reference SD and D_max are closest on the log scale.
  example_episode = 1,

  # bootstrap replicates for confidence intervals
  n_boot = 2000,
  seed   = 20261221
)
