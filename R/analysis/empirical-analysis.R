# ==============================================================================
# STATE -- empirical example: recovery descriptors in 35 adults (public PhysioNet data)
#
# Input : data-raw/physionet/  (Rscript R/data/download-physionet.R)
# Spec  : R/empirical/empirical-spec.R  (fixed before the analysis)
# Output: results/empirical/
#           windows.csv       30-s heart period of every participant (the analysed signal)
#           coverage.csv      valid-window share per participant, episode and segment; inclusion
#           descriptors.csv   descriptors for every episode under every (q, tau) of the grid
#           km.csv            Kaplan-Meier curves of time to sustained return (primary spec)
#           secondary.csv     exploratory AUCs and within-person consistency (primary spec)
#           examples.csv      the two participants drawn individually in Figure 6 b
#
# Run from the repository root:   Rscript R/analysis/empirical-analysis.R      (a few seconds)
# ==============================================================================

source("R/lib/empirical-lib.R")

in_dir  <- "data-raw/physionet/PPG"
out_dir <- "results/empirical"

if (!dir.exists(in_dir)) {
  stop("No data in ", in_dir, ". Run `Rscript R/data/download-physionet.R` first.", call. = FALSE)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)


# ---- 1. beats -> 30-s heart period -----------------------------------------------------------

ids <- sort(list.dirs(in_dir, full.names = FALSE, recursive = FALSE))

beats_raw <- lapply(file.path(in_dir, ids), read_participant)
beats     <- lapply(beats_raw, clean_beats)

windows <- do.call(rbind, Map(window_heart_period, beats, ids))

beat_counts <- data.frame(
  id      = ids,
  n_raw   = vapply(beats_raw, nrow, numeric(1)),
  n_clean = vapply(beats,     nrow, numeric(1))
)

write.csv(windows, file.path(out_dir, "windows.csv"), row.names = FALSE)


# ---- 2. coverage and inclusion ---------------------------------------------------------------

coverage <- do.call(rbind, lapply(ids, function(id) {

  win <- windows[windows$id == id, ]

  do.call(rbind, lapply(spec$episodes$episode, function(e) {
    cv <- episode_coverage(win, e)
    data.frame(id = id, episode = e, t(cv))
  }))
}))

coverage$included <- with(coverage,
  reference >= spec$min_coverage & challenge >= spec$min_coverage & recovery >= spec$min_coverage
)
coverage <- merge(coverage, beat_counts, by = "id")

write.csv(coverage, file.path(out_dir, "coverage.csv"), row.names = FALSE)


# ---- 3. descriptors over the specification grid ----------------------------------------------

grid <- expand.grid(q = spec$q_grid, tau = spec$tau_grid)
kept <- coverage[coverage$included, c("id", "episode")]

descriptors <- do.call(rbind, lapply(seq_len(nrow(kept)), function(i) {

  win <- windows[windows$id == kept$id[i], ]

  do.call(rbind, lapply(seq_len(nrow(grid)), function(g) {
    episode_descriptors(win, kept$episode[i], q = grid$q[g], tau = grid$tau[g])
  }))
}))

descriptors$category <- response_category(descriptors$D_max, descriptors$delta, descriptors$returned)
descriptors$primary  <- descriptors$q == spec$q_primary & descriptors$tau == spec$tau_primary

write.csv(descriptors, file.path(out_dir, "descriptors.csv"), row.names = FALSE)


# ---- 4. time to sustained return (Kaplan-Meier, displaced episodes, primary spec) -------------

prim      <- descriptors[descriptors$primary, ]
displaced <- prim[prim$category != "not displaced", ]

km <- do.call(rbind, lapply(spec$episodes$episode, function(e) {

  d <- displaced[displaced$episode == e, ]

  cbind(
    episode = e,
    n       = nrow(d),
    km_curve(time = ifelse(d$returned, d$T_rec, d$horizon), event = d$returned)
  )
}))

write.csv(km, file.path(out_dir, "km.csv"), row.names = FALSE)


# ---- 5. secondary, descriptive analyses (primary spec) -----------------------------------------

# (a) exploratory AUCs: do the episodes without sustained return differ at reference or at peak?
#     An AUC is not estimable from fewer than three episodes without return (reported as NA).
min_cases <- 3

no_ret <- displaced[displaced$category == "no return", ]
ret    <- displaced[displaced$category == "returned", ]

auc_or_na <- function(case, ctrl, seed) {
  if (length(case) < min_cases) return(c(AUC = NA_real_, lo = NA_real_, hi = NA_real_))
  auc_boot(case, ctrl, spec$n_boot, seed)
}

auc_sd   <- auc_or_na(no_ret$rest_sd,              ret$rest_sd,           spec$seed)
auc_peak <- auc_or_na(no_ret$D_max / no_ret$delta, ret$D_max / ret$delta, spec$seed + 1)

# (b) within-person consistency across the two episodes
wide <- merge(
  prim[prim$episode == 1, c("id", "D_max", "delta", "category")],
  prim[prim$episode == 2, c("id", "D_max", "delta", "category")],
  by = "id", suffixes = c("_1", "_2")
)

rho <- suppressWarnings(cor.test(
  wide$D_max_1 / wide$delta_1,
  wide$D_max_2 / wide$delta_2,
  method = "spearman"
))

secondary <- data.frame(
  quantity = c("auc_rest_sd", "auc_peak_over_delta", "spearman_peak_over_delta", "category_agreement"),
  estimate = c(auc_sd[["AUC"]], auc_peak[["AUC"]], unname(rho$estimate), mean(wide$category_1 == wide$category_2)),
  lo       = c(auc_sd[["lo"]],  auc_peak[["lo"]],  NA, NA),
  hi       = c(auc_sd[["hi"]],  auc_peak[["hi"]],  NA, NA),
  p_value  = c(NA, NA, rho$p.value, NA),
  n        = c(nrow(displaced), nrow(displaced), nrow(wide), nrow(wide)),
  n_case   = c(nrow(no_ret), nrow(no_ret), NA, NA)
)

write.csv(secondary, file.path(out_dir, "secondary.csv"), row.names = FALSE)


# ---- 6. the two participants drawn in Figure 6 b (rule fixed in the specification) -------------

# Deviation from the specification, recorded in examples.csv (column `rule`): the rule names
# episode 1, but if that episode holds no displaced episode without return, no pair exists;
# the same rule is then applied to the other episode.
has_pair <- function(e) {
  d <- displaced[displaced$episode == e, ]
  any(d$category == "returned") && any(d$category == "no return")
}

ex_episode <- spec$example_episode
rule       <- "as specified"

if (!has_pair(ex_episode)) {
  ex_episode <- setdiff(spec$episodes$episode, spec$example_episode)[1]
  rule       <- sprintf("episode %d had no episode without return; rule applied to episode %d",
                        spec$example_episode, ex_episode)
  if (!has_pair(ex_episode)) stop("no returned / no-return pair in either episode")
}

ex <- displaced[displaced$episode == ex_episode, ]
r1 <- ex[ex$category == "returned", ]
r0 <- ex[ex$category == "no return", ]

pairs <- expand.grid(i = seq_len(nrow(r1)), j = seq_len(nrow(r0)))
pairs$distance <- sqrt(
  (log(r1$rest_sd[pairs$i]) - log(r0$rest_sd[pairs$j]))^2 +
  (log(r1$D_max[pairs$i])   - log(r0$D_max[pairs$j]))^2
)
best <- pairs[which.min(pairs$distance), ]

examples <- rbind(
  cbind(role = "returned",  r1[best$i, ]),
  cbind(role = "no return", r0[best$j, ])
)
examples$rule <- rule

write.csv(examples, file.path(out_dir, "examples.csv"), row.names = FALSE)


# ---- summary on screen ---------------------------------------------------------------------------

cat("participants:", length(ids), "\n")
cat("episodes included:", sum(coverage$included), "of", nrow(coverage), "\n")
print(table(prim$episode, prim$category))
print(secondary)
cat("examples:", paste(examples$id, examples$role), "\n")
cat("empirical results ->", out_dir, "\n")
