# ==============================================================================
# STATE -- Graphical abstract (Computers in Biology and Medicine)
#
#   Left:  distance from rest for the monostable (A) and bistable (B) systems
#          under the same challenge (median and 5-95% band of the ensemble).
#   Right: how well each descriptor tells the two systems apart (AUC).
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

ensemble <- readRDS("results/simulation/ensemble.rds")
bands    <- ensemble$bands

auc <- fread("results/simulation/auc_main.csv")

descriptors <- data.table(
  descriptor = c("bl_sd", "Dmax", "Trec"),
  label      = c("Resting variability", "Peak reactivity", "Recovery time")
)

auc <- merge(descriptors, auc, by = "descriptor")
auc[, label := factor(label, levels = rev(descriptors$label))]
auc[, is_recovery := descriptor == "Trec"]


# ---- shared settings ---------------------------------------------------------

base_size <- 9
label_size <- 2.9

phase_labels <- data.table(
  t     = c(p$P_start / 2, (p$P_start + p$P_end) / 2, (p$P_end + p$t_max) / 2),
  label = c("rest", "challenge", "recovery")
)

end_labels <- data.table(
  system = c("A", "B"),
  label  = c(
    paste0("A  monostable\n", N$retA0, "% return"),
    paste0("B  bistable\n", N$retB0, "% return")
  )
)
end_labels[, d := bands[t == max(t)][match(end_labels$system, system), q50]]


# ---- left: same challenge, different fate ------------------------------------

panel_fate <- ggplot(bands) +

  annotate(
    "rect",
    xmin = p$P_start, xmax = p$P_end, ymin = -Inf, ymax = Inf,
    fill = pal$pulse
  ) +

  geom_hline(
    yintercept = p$delta,
    linetype = "22", colour = pal$guide, linewidth = 0.35
  ) +

  geom_ribbon(
    aes(t, ymin = q05, ymax = q95, fill = system),
    alpha = 0.18
  ) +

  geom_line(
    aes(t, q50, colour = system),
    linewidth = 0.7, lineend = "round"
  ) +

  geom_text(
    data = phase_labels,
    aes(t, 930, label = label),
    family = fam, size = label_size, colour = pal$mute, fontface = "bold"
  ) +

  geom_text(
    data = end_labels,
    aes(p$t_max + 2, d, label = label, colour = system),
    family = fam, size = label_size, fontface = "bold",
    hjust = 0, lineheight = 0.9
  ) +

  txt(1, p$delta + 45, "tolerance~delta", hjust = 0, parse = TRUE, size = label_size) +

  scale_colour_manual(values = cols) +
  scale_fill_manual(values = cols) +
  scale_x_continuous(breaks = seq(0, 100, 25)) +
  scale_y_continuous(breaks = seq(0, 800, 400)) +

  coord_cartesian(
    xlim = c(0, p$t_max), ylim = c(0, 980),
    expand = FALSE, clip = "off"
  ) +

  labs(
    title    = "Same challenge, different fate",
    subtitle = "Distance from rest, median and 5-95% band",
    x = "Time (s)",
    y = "Distance from rest (a.u.)"
  ) +

  theme_state(base = base_size) +
  theme(plot.margin = margin(4, 62, 4, 4))


# ---- right: which descriptor tells them apart? -------------------------------

panel_auc <- ggplot(auc, aes(AUC, label)) +

  geom_vline(
    xintercept = 0.5,
    linetype = "22", colour = pal$guide, linewidth = 0.35
  ) +

  geom_segment(
    aes(x = 0.5, xend = AUC, yend = label, colour = is_recovery),
    linewidth = 0.9, lineend = "round"
  ) +

  geom_point(
    aes(colour = is_recovery),
    size = 2.6
  ) +

  geom_text(
    aes(label = sprintf("%.2f", AUC), colour = is_recovery),
    nudge_y = 0.32, family = fam, size = label_size, fontface = "bold"
  ) +

  scale_colour_manual(values = c(`FALSE` = pal$mute, `TRUE` = pal$B)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.9))) +
  scale_x_continuous(limits = c(0.3, 1.05), breaks = c(0.5, 0.75, 1)) +

  labs(
    title    = "What tells A from B?",
    subtitle = "Area under the ROC curve (0.5 = chance)",
    x = "AUC, B vs A",
    y = NULL
  ) +

  theme_state(base = base_size) +
  theme(axis.text.y = element_text(size = base_size, colour = pal$ink))


# ---- assemble and save -------------------------------------------------------

graphical_abstract <- (panel_fate | panel_auc) +

  plot_layout(widths = c(1.35, 1)) +

  plot_annotation(
    title    = "Recovery, not resting HRV or peak reactivity, reveals the hidden regime",
    subtitle = sprintf("Two simulated autonomic systems with identical dynamics near rest (STATE; %s replicates each)", N$R_main),
    theme = theme(
      plot.title    = element_text(family = fam, face = "bold", size = base_size + 2, colour = pal$ink),
      plot.subtitle = element_text(family = fam, size = base_size, colour = pal$mute, margin = margin(b = 4))
    )
  )

save_fig(
  graphical_abstract,
  png    = "manuscript/figures/png/graphical-abstract.png",
  pdf    = "manuscript/figures/print/Graphical_abstract.pdf",
  width  = 7.5,
  height = 3.0,
  dpi    = 600
)

cat("graphical abstract saved\n")
