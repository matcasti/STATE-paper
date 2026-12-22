# ==============================================================================
# STATE -- Graphical abstract (Computers in Biology and Medicine)
#
# Three cards, read left to right:
#   1  Model      two simulated systems, same challenge, different fate
#   2  Test       how well each descriptor tells them apart (AUC)
#   3  Real data  response of the stress episodes in public wrist recordings, by tolerance
#
# Data and every printed number come from results/ via R/lib/state-numbers.R.
#
# Output (Elsevier: at least 1328 x 531 px, readable at 13 x 5 cm):
#   manuscript/figures/png/graphical-abstract.png
#   manuscript/figures/print/Graphical_abstract.pdf
# ==============================================================================

source("R/lib/state-numbers.R")
source("R/lib/state-theme.R")


# ---- data --------------------------------------------------------------------

bands <- readRDS("results/simulation/ensemble.rds")$bands

auc_labels <- c("Baseline variability", "Peak reactivity", "Recovery")

auc <- fread("results/simulation/auc_main.csv")
auc <- merge(
  data.table(descriptor = c("bl_sd", "Dmax", "Trec"), label = auc_labels),
  auc, by = "descriptor"
)
auc[, label := factor(label, levels = rev(auc_labels))]
auc[, highlight := descriptor == "Trec"]

episodes <- fread("results/empirical/descriptors.csv")[tau == spec$tau_primary]


# ---- shared look ---------------------------------------------------------------

base_size  <- 7.2
label_size <- 2.3
card_fill  <- "#F4F5F7"

cat_levels <- c("not displaced", "returned", "no return")
cat_cols   <- c("not displaced" = pal$guide, "returned" = pal$A, "no return" = pal$B)

# each panel is drawn as a card: light background, generous margins, numbered header
card <- function(number, title, subtitle) {
  list(
    labs(title = paste0(number, "   ", title), subtitle = subtitle),
    theme_state(base = base_size),
    theme(
      plot.background  = element_rect(fill = card_fill, colour = NA),
      panel.background = element_rect(fill = card_fill, colour = NA),
      plot.title       = element_text(face = "bold", size = base_size + 1, colour = pal$ink),
      plot.subtitle    = element_text(size = base_size - 0.5, colour = pal$mute, margin = margin(b = 8)),
      plot.margin      = margin(10, 12, 8, 10)
    )
  )
}


# ---- 1  model: same challenge, different fate ------------------------------------

end_y <- function(s) bands[system == s][which.max(t)]$q50

panel_model <- ggplot(bands) +

  annotate("rect", xmin = p$P_start, xmax = p$P_end, ymin = -Inf, ymax = Inf,
           fill = pal$pulse) +

  geom_ribbon(aes(t, ymin = q05, ymax = q95, fill = system), alpha = 0.14) +

  geom_line(aes(t, q50, colour = system), linewidth = 0.95, lineend = "round") +

  txt(p$P_start / 2, 905, "rest", colour = pal$mute, size = label_size - 0.2) +
  txt((p$P_start + p$P_end) / 2, 905, "challenge", colour = pal$accent, size = label_size - 0.2) +
  txt((p$P_end + p$t_max) / 2, 905, "recovery", colour = pal$mute, size = label_size - 0.2) +

  txt(p$P_end + 14, end_y("B") + 185, "B  no return", colour = pal$B,
      hjust = 0, size = label_size, face = "bold") +
  txt(p$P_end + 14, 160, "A  returns", colour = pal$A,
      hjust = 0, size = label_size, face = "bold") +

  scale_colour_manual(values = cols) +
  scale_fill_manual(values = cols) +
  scale_x_continuous(breaks = NULL) +
  scale_y_continuous(breaks = NULL) +
  coord_cartesian(xlim = c(0, p$t_max), ylim = c(0, 980), expand = FALSE) +

  card("1", "Model", "Two systems, identical near rest") +
  labs(x = "time", y = "distance from rest") +
  theme(axis.title = element_text(size = base_size - 0.5, colour = pal$mute))


# ---- 2  test: which descriptor tells them apart? ---------------------------------

panel_test <- ggplot(auc, aes(y = label)) +

  geom_segment(aes(x = 0, xend = 1, yend = label), colour = "white",
               linewidth = 3.2, lineend = "round") +

  geom_vline(xintercept = 0.5, linetype = "22", colour = pal$guide, linewidth = 0.35) +

  geom_point(aes(AUC, colour = highlight), size = 3.4) +

  # values in one column, right of the tracks
  geom_text(aes(1.1, label = sprintf("%.2f", AUC), colour = highlight),
            hjust = 0, family = fam, size = label_size, fontface = "bold") +

  # axis drawn from 0 to 1 only (the panel continues to make room for the values)
  annotate("segment", x = 0, xend = 1, y = 0.4, yend = 0.4, colour = pal$ink, linewidth = 0.3) +

  txt(0.48, 3.55, "chance", colour = pal$mute, size = label_size - 0.4, hjust = 1, vjust = 0) +

  scale_colour_manual(values = c(`FALSE` = pal$mute, `TRUE` = pal$B)) +
  scale_x_continuous(limits = c(-0.1, 1.3), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"),
                     expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.75))) +
  coord_cartesian(clip = "off") +

  card("2", "What tells them apart?",
       sprintf("AUC, %s runs each; returned: A %s%%, B %s%%", N$R_main, N$retA0, N$retB0)) +
  labs(x = "AUC", y = NULL) +
  theme(axis.text.y  = element_text(size = base_size, colour = pal$ink),
        axis.title.x = element_text(hjust = (0.5 + 0.1) / 1.4),     # centred under 0-1, not the whole panel
        axis.line    = element_blank(),
        axis.ticks.y = element_blank())


# ---- 3  real data: response of each episode, by tolerance ------------------------

profile <- episodes[, .N, by = .(q, category)]
profile[, category := factor(category, levels = rev(cat_levels))]
profile[, q_lab := factor(paste0("q = ", q), levels = paste0("q = ", rev(spec$q_grid)))]

# text colours: the light grey of the bars is too faint for text on the card
text_cols <- c("not displaced" = pal$mute, "returned" = pal$A, "no return" = pal$B)

# category names above the top bar (q = 0.95), centred on its segments
label_row <- profile[q == min(spec$q_grid)][order(-as.integer(category))]
label_row[, x := cumsum(N) - N / 2]

panel_data <- ggplot(profile, aes(N, q_lab, fill = category)) +

  geom_col(width = 0.62, colour = card_fill, linewidth = 0.4) +

  geom_text(aes(label = ifelse(N > 2, N, "")), position = position_stack(vjust = 0.5),
            colour = "white", family = fam, size = label_size - 0.2, fontface = "bold") +

  geom_text(data = label_row, aes(x, 3.48, label = category, colour = category),
            inherit.aes = FALSE, family = fam, size = label_size - 0.3, vjust = 0) +

  scale_fill_manual(values = cat_cols) +
  scale_colour_manual(values = text_cols) +
  scale_x_continuous(breaks = NULL, expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.75))) +
  coord_cartesian(clip = "off") +

  card("3", "Real recordings",
       sprintf("%s stress episodes, %s adults (PhysioNet)", N$e_n_ep, N$e_n_ids)) +
  labs(x = sprintf("\u03b4 from quantile q, \u03c4 = %s s, H = %s s, fixed in advance", N$e_tau, N$e_H),
       y = NULL) +
  theme(axis.text.y  = element_text(size = base_size - 0.5, colour = pal$ink, hjust = 0,
                                      margin = margin(r = 6)),
        axis.title.x = element_text(size = base_size - 0.5, colour = pal$mute),
        axis.line    = element_blank(),
        axis.ticks   = element_blank(),
        plot.margin  = margin(10, 46, 8, 10))


# ---- assemble and save -------------------------------------------------------

graphical_abstract <- (panel_model | plot_spacer() | panel_test | plot_spacer() | panel_data) +

  plot_layout(widths = c(1.3, 0.04, 1.05, 0.04, 1.15)) +

  plot_annotation(
    title = "In simulation, recovery after a challenge separates regimes that baseline variability and peak reactivity miss",
    theme = theme(
      plot.title  = element_text(family = fam, face = "bold", size = base_size + 2.6,
                                 colour = pal$ink, margin = margin(b = 8)),
      plot.margin = margin(10, 10, 10, 10)
    )
  )

save_fig(
  graphical_abstract,
  png    = "manuscript/figures/png/graphical-abstract.png",
  pdf    = "manuscript/figures/print/Graphical_abstract.pdf",
  width  = 7.5,
  height = 2.9,
  dpi    = 600
)

cat("graphical abstract saved\n")
