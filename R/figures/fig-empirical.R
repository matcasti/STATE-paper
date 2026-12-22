# ==============================================================================
# STATE -- Figure 6: the recovery descriptors in real recordings (public PhysioNet data)
#
# Reads results/empirical/ (R/analysis/empirical-analysis.R); every printed number comes
# from R/lib/state-numbers.R. Same visual language as the other figures (R/lib/state-theme.R).
# Output: manuscript/figures/png/fig-empirical.png (text) and
#         manuscript/figures/print/Figure_6.pdf     (vector, for upload)
# ==============================================================================

source("R/lib/state-numbers.R")
source("R/lib/state-theme.R")

read_emp <- function(f) read.csv(file.path("results", "empirical", f), stringsAsFactors = FALSE)

windows     <- read_emp("windows.csv")
descriptors <- read_emp("descriptors.csv")
km          <- read_emp("km.csv")
examples    <- read_emp("examples.csv")

primary <- descriptors[descriptors$primary, ]
n_ep    <- nrow(primary)

cat_levels <- c("not displaced", "returned", "no return")
cat_cols   <- c("not displaced" = pal$guide, "returned" = pal$A, "no return" = pal$B)
ep_cols    <- c("1" = pal$ink, "2" = pal$guide)

to_min <- function(s) s / 60

# stressor windows, shaded in every time panel
stress <- spec$phases[spec$phases$code %in% c("S1", "S2"), ]

shade_stress <- function() {
  annotate("rect",
           xmin = to_min(stress$start), xmax = to_min(stress$end),
           ymin = -Inf, ymax = Inf, fill = pal$pulse)
}



# ---- signal relative to each participant's reference ----------------------------------------------

reference <- primary[!duplicated(primary$id), c("id", "rest_mean", "delta")]

signal   <- merge(windows, reference, by = "id")
signal$z <- (signal$hp_ms - signal$rest_mean) / signal$delta     # signed, in multiples of delta
signal   <- signal[order(signal$id, signal$t_mid), ]

# phase boundaries and labels, drawn above the time panels
phase_mid  <- to_min((spec$phases$start + spec$phases$end) / 2)
phase_cuts <- to_min(spec$phases$start[-1])


# ==== (a) every participant: signed displacement, participant x time ================================

# rows ordered by the mean signed displacement during the two stressors
in_stress <- signal$t_mid > stress$start[1] & signal$t_mid < stress$end[1] |
             signal$t_mid > stress$start[2] & signal$t_mid < stress$end[2]

row_order <- aggregate(z ~ id, data = signal[in_stress, ], FUN = mean)
row_order <- row_order$id[order(row_order$z)]

heat     <- signal
heat$row <- match(heat$id, row_order)
heat$fill <- pmin(pmax(heat$z, -3), 3)                         # beyond +/- 3 delta: drawn at the end of the scale
n_rows   <- length(row_order)

# diverging scale, near-neutral inside the tolerance band (|z| <= 1)
z_short <- "#B7791F"     # heart period shorter than the reference (faster heart rate)
z_long  <- "#2C6E8F"     # heart period longer than the reference
heat_cols <- c(z_short, "#E9C891", "#F1EFEA", "#F1EFEA", "#A9C9DA", z_long)
heat_vals <- scales::rescale(c(-3, -1.2, -1, 1, 1.2, 3))

pa <- ggplot(heat, aes(to_min(t_mid), row, fill = fill)) +
  geom_tile(width = to_min(spec$win_s) * 0.96, height = 0.88, na.rm = TRUE) +
  geom_vline(xintercept = phase_cuts, colour = pal$ink, linewidth = 0.25) +
  annotate("rect", xmin = to_min(stress$start), xmax = to_min(stress$end),
           ymin = n_rows + 0.8, ymax = n_rows + 2, fill = pal$mute) +
  annotate("rect", xmin = to_min(spec$ref_start), xmax = to_min(spec$ref_end),
           ymin = n_rows + 0.8, ymax = n_rows + 2, fill = pal$guide) +
  txt(to_min(stress$start + stress$end) / 2, n_rows + 1.4, "stressor", colour = "white", size = 1.9) +
  txt(to_min(spec$ref_start + spec$ref_end) / 2, n_rows + 1.4, "reference", colour = "white", size = 1.9) +
  txt(phase_mid, n_rows + 2.5, spec$phases$phase, colour = pal$ink, vjust = 0) +
  scale_fill_gradientn(colours = heat_cols, values = heat_vals, limits = c(-3, 3),
                       na.value = "white", breaks = c(-3, -1, 1, 3),
                       labels = c("\u2264 \u22123  faster", "\u22121", "+1", "\u2265 +3  slower"),
                       name = "Heart period\nvs reference\n(multiples of \u03b4)") +
  scale_x_continuous(breaks = seq(0, 30, 6), expand = c(0, 0)) +
  scale_y_continuous(breaks = NULL, expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 30), ylim = c(0.5, n_rows + 3.9), clip = "off") +
  labs(title = "Displacement from the working-baseline reference",
       subtitle = sprintf(paste0("%s adults, one row each (ordered by mean displacement under stress); ",
                                 "%s-s windows; white: too few beats detected"),
                          N$e_n_ids, N$e_win),
       x = "Time after the event marker (min)", y = "Participants") +
  theme_state() +
  theme(axis.line.y = element_blank(),
        legend.position = "right",
        legend.title = element_text(size = 6.5, margin = margin(b = 3)),
        legend.text = element_text(size = 6),
        legend.key.width = unit(5, "pt"), legend.key.height = unit(16, "pt"),
        legend.margin = margin(0, 0, 0, 4))


# ==== (b) two participants: similar reference and peak, different fate ===============================

ep     <- spec$episodes[spec$episodes$episode == examples$episode[1], ]
ex_ret <- examples[examples$role == "returned", ]
ex_nr  <- examples[examples$role == "no return", ]

strip_lab <- c(
  sprintf("%s  \u2013  \u25bc sustained return %s s after the stressor", ex_ret$id, N$e_ex_tr_r),
  sprintf("%s  \u2013  + no sustained return before the end of the recovery phase", ex_nr$id)
)
ex_info <- data.frame(
  id    = c(ex_ret$id, ex_nr$id),
  role  = c("returned", "no return"),
  strip = factor(strip_lab, levels = strip_lab),
  mean  = c(ex_ret$rest_mean, ex_nr$rest_mean),
  delta = c(ex_ret$delta, ex_nr$delta)
)

ex_sig <- merge(signal[signal$id %in% ex_info$id, ], ex_info[, c("id", "role", "strip")], by = "id")
ex_sig <- ex_sig[order(ex_sig$id, ex_sig$t_mid), ]

# display guide only: running mean of 3 valid windows, joined across gaps
# (the descriptors are computed on the windows themselves, shown as points)
ex_line <- do.call(rbind, lapply(split(ex_sig, ex_sig$id), function(d) {
  d <- d[!is.na(d$hp_ms), ]
  d$guide <- as.numeric(stats::filter(d$hp_ms, rep(1 / 3, 3), sides = 2))
  d[!is.na(d$guide), ]
}))

marks <- data.frame(
  strip = ex_info$strip,
  t     = to_min(ep$challenge_end + c(ex_ret$T_rec, ex_nr$horizon)),
  role  = ex_info$role
)
marks$y <- c(ex_ret$rest_mean, ex_nr$rest_mean + ex_nr$delta)

pb <- ggplot() +
  shade_stress() +
  geom_rect(data = ex_info, aes(xmin = -Inf, xmax = Inf, ymin = mean - delta, ymax = mean + delta),
            fill = pal$faint, alpha = 0.8) +
  geom_hline(data = ex_info, aes(yintercept = mean), colour = pal$guide, linewidth = 0.3, linetype = "22") +
  geom_point(data = ex_sig, aes(to_min(t_mid), hp_ms, colour = role),
             size = 0.75, stroke = 0, alpha = 0.45, na.rm = TRUE) +
  geom_line(data = ex_line, aes(to_min(t_mid), guide, colour = role),
            linewidth = 0.75, lineend = "round") +
  geom_point(data = marks[marks$role == "returned", ], aes(t, y),
             shape = 25, size = 1.8, fill = pal$A, colour = pal$A) +
  geom_point(data = marks[marks$role == "no return", ], aes(t, y),
             shape = 3, size = 2, stroke = 0.6, colour = pal$B) +
  geom_text(data = data.frame(strip = ex_info$strip[1], t = to_min(stress$start + stress$end) / 2),
            aes(t, Inf, label = "stress"), vjust = 1.4, size = 2.1, family = fam, colour = pal$accent) +
  facet_wrap(~ strip, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = cat_cols) +
  scale_x_continuous(breaks = seq(0, 30, 6), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, 30), clip = "off") +
  labs(title = "Same rule, two outcomes: a return and a drift",
       subtitle = sprintf(paste0("Episode %s: reference SD %s vs %s ms, peak displacement %s vs %s ms\n",
                                 "band: reference mean \u00b1 \u03b4; line: running mean of 3 windows"),
                          N$e_ex_ep, N$e_ex_sd_r, N$e_ex_sd_n, N$e_ex_dm_r, N$e_ex_dm_n),
       x = "Time after the event marker (min)", y = "Heart period (ms)") +
  theme_state() +
  theme(strip.background = element_blank(),
        strip.text = element_text(hjust = 0, size = 6.8, colour = pal$ink, margin = margin(b = 2, t = 3)),
        panel.spacing.y = unit(6, "pt"))


# ==== (c) response profile per episode =================================================================

profile <- as.data.frame(table(
  episode  = factor(primary$episode),
  category = factor(primary$category, levels = rev(cat_levels))
))

# direct labels: above the episode-1 bar, and below the episode-2 bar for its last segment
label_at <- function(ep, cat) {
  d   <- profile[profile$episode == ep, ]
  d   <- d[match(cat_levels, d$category), ]
  end <- cumsum(d$Freq)
  mid <- end - d$Freq / 2
  mid[match(cat, cat_levels)]
}

profile_labels <- data.frame(
  category = cat_levels,
  x        = c(0.4, label_at(1, "returned"), sum(profile$Freq[profile$episode == 2])),
  y        = c(2.36, 2.36, 0.64),
  vjust    = c(0, 0, 1),
  hjust    = c(0, 0.5, 1)
)
profile_labels$category <- factor(profile_labels$category, levels = cat_levels)

pc <- ggplot(profile, aes(Freq, paste("Episode", episode), fill = category)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(Freq > 1, Freq, "")),
            position = position_stack(vjust = 0.5), colour = "white",
            size = 2.4, family = fam, fontface = "bold") +
  scale_fill_manual(values = cat_cols, breaks = cat_levels) +
  geom_text(data = profile_labels, aes(x, y, label = category, colour = category, vjust = vjust, hjust = hjust),
            inherit.aes = FALSE, size = 2.2, family = fam) +
  scale_colour_manual(values = cat_cols) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
  scale_y_discrete(limits = rev) +
  coord_cartesian(clip = "off") +
  labs(title = "Response profile",
       subtitle = sprintf("q = %s, \u03c4 = %s s, H = %s s", N$e_q, N$e_tau, N$e_H),
       x = "Episodes", y = NULL) +
  theme_state()


# ==== (d) time to sustained return (Kaplan-Meier) =========================================================

km_step <- do.call(rbind, lapply(split(km, km$episode), function(d) {
  rbind(d, transform(d[nrow(d), ], time = spec$horizon))
}))
km_step$episode <- factor(km_step$episode)

km_end <- tapply(km$survival, km$episode, min)
km_n   <- tapply(km$n, km$episode, max)

censored <- primary[primary$category == "no return", ]
cens_pts <- data.frame(
  episode  = factor(censored$episode, levels = levels(km_step$episode)),
  time     = censored$horizon,
  survival = km_end[as.character(censored$episode)]
)

pd <- ggplot(km_step, aes(time, 100 * survival, colour = episode)) +
  geom_step(linewidth = 0.7, direction = "hv") +
  geom_point(data = cens_pts, shape = 3, size = 1.8, stroke = 0.5) +
  scale_colour_manual(values = ep_cols) +
  txt(spec$horizon * 0.97, 92, sprintf("episode 1 (n = %s)", km_n[["1"]]), colour = ep_cols[["1"]], hjust = 1) +
  txt(spec$horizon * 0.97, 82, sprintf("episode 2 (n = %s)", km_n[["2"]]), colour = ep_cols[["2"]], hjust = 1) +
  coord_cartesian(xlim = c(0, spec$horizon), ylim = c(0, 102), expand = FALSE, clip = "off") +
  scale_x_continuous(breaks = seq(0, spec$horizon, 120)) +
  scale_y_continuous(breaks = seq(0, 100, 25)) +
  labs(title = "Time to sustained return",
       subtitle = "displaced episodes; + right-censored",
       x = "Time after the stressor (s)", y = "% not yet returned") +
  theme_state() +
  theme(plot.margin = margin(3, 8, 2, 2))


# ==== (e) dependence on the specification ====================================================================

grid_counts <- as.data.frame(table(
  q        = descriptors$q,
  tau      = descriptors$tau,
  category = factor(descriptors$category, levels = rev(cat_levels))
))
grid_counts$q   <- as.numeric(as.character(grid_counts$q))
grid_counts$tau <- as.numeric(as.character(grid_counts$tau))

offset        <- c(-0.28, 0, 0.28)
grid_counts$x <- match(grid_counts$q, spec$q_grid) + offset[match(grid_counts$tau, spec$tau_grid)]

primary_x <- match(spec$q_primary, spec$q_grid) + offset[match(spec$tau_primary, spec$tau_grid)]

last_bar <- grid_counts[grid_counts$x == max(grid_counts$x), ]
last_bar <- last_bar[match(cat_levels, last_bar$category), ]
last_bar$y <- cumsum(last_bar$Freq) - last_bar$Freq / 2
last_bar$y[last_bar$category == "no return"] <- n_ep + 0.6      # thin top segment: label just above

pe <- ggplot(grid_counts, aes(x, Freq, fill = category)) +
  geom_col(width = 0.25, colour = "white", linewidth = 0.2) +
  annotate("rect", xmin = primary_x - 0.145, xmax = primary_x + 0.145, ymin = -0.4, ymax = n_ep + 0.4,
           fill = NA, colour = pal$ink, linewidth = 0.35) +
  scale_fill_manual(values = cat_cols, breaks = cat_levels) +
  geom_text(data = last_bar, aes(max(grid_counts$x) + 0.17, y, label = category, colour = category),
            hjust = 0, size = 2, family = fam, inherit.aes = FALSE) +
  scale_colour_manual(values = cat_cols) +
  scale_x_continuous(breaks = seq_along(spec$q_grid), labels = format(spec$q_grid)) +
  scale_y_continuous(breaks = seq(0, n_ep, 15), expand = expansion(mult = c(0, 0))) +
  coord_cartesian(ylim = c(0, n_ep + 1), clip = "off") +
  labs(title = "Depends on the specification",
       subtitle = sprintf("bars: \u03c4 = %s s; framed: primary", paste(spec$tau_grid, collapse = ", ")),
       x = expression("Tolerance quantile"~italic(q)), y = "Episodes") +
  theme_state() +
  theme(plot.margin = margin(3, 42, 2, 2))


# ==== (f) within-person consistency across the two episodes =======================================================

both <- merge(
  primary[primary$episode == 1, c("id", "D_max", "delta")],
  primary[primary$episode == 2, c("id", "D_max", "delta", "category")],
  by = "id", suffixes = c("_1", "_2")
)
both$r1 <- both$D_max_1 / both$delta_1
both$r2 <- both$D_max_2 / both$delta_2

lims <- range(c(both$r1, both$r2)) * c(0.85, 1.15)

pf <- ggplot(both, aes(r1, r2)) +
  annotate("rect", xmin = lims[1], xmax = 1, ymin = lims[1], ymax = 1, fill = pal$faint, alpha = 0.6) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", colour = pal$guide, linewidth = 0.3) +
  geom_point(aes(colour = category), size = 1.7, stroke = 0, alpha = 0.9) +
  scale_colour_manual(values = cat_cols) +
  scale_x_log10(breaks = c(0.5, 1, 2)) +
  scale_y_log10(breaks = c(0.5, 1, 2)) +
  coord_cartesian(xlim = lims, ylim = lims, expand = FALSE) +
  txt(lims[1] * 1.06, lims[2] * 0.92, sprintf("Spearman \u03c1 = %s\nn = %s", N$e_rho, N$e_n_both),
      colour = pal$mute, hjust = 0, vjust = 1) +
  txt(0.97, lims[1] * 1.06, "within \u03b4\nin both", colour = pal$mute, hjust = 1, vjust = 0, size = 2) +
  labs(title = "Within-person consistency",
       subtitle = "color: category in episode 2",
       x = expression(italic(D)[max]/delta*", episode 1"),
       y = expression(italic(D)[max]/delta*", episode 2")) +
  theme_state()


# ==== assemble and save ===================================================================================

row_b <- pb + pc + plot_layout(widths = c(2.4, 1))
row_c <- pd + pe + pf

fig4 <- pa / row_b / row_c +
  plot_layout(heights = c(1.05, 1.15, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 10, family = fam))

save_fig(fig4,
         png    = "manuscript/figures/png/fig-empirical.png",
         pdf    = "manuscript/figures/print/Figure_6.pdf",
         width  = 7.48,     # 190 mm: double column
         height = 8.8)

cat("figure 6 saved\n")
