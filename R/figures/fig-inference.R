# ==============================================================================
# STATE -- Figure 4 (what can be inferred from an RR-like signal, Appendix B.3) and
#          Figure 5 (slow recovery versus regime shift, Appendix B.4)
#
# Reads results/simulation/ (R/analysis/state-inference.R and state-comparators.R); every
# printed number comes from R/lib/state-numbers.R. Same visual language as the other figures.
#
# Output: manuscript/figures/png/fig-inference.png    and print/Figure_4.pdf
#         manuscript/figures/png/fig-comparators.png  and print/Figure_5.pdf
# ==============================================================================

source("R/lib/state-numbers.R")
source("R/lib/state-theme.R")

read_sim <- function(f) data.table::fread(file.path("results", "simulation", f))

id_map     <- read_sim("identifiability_map.csv")
estimation <- read_sim("estimation.csv")
est_smooth <- read_sim("estimated_smoother.csv")
cmp_return <- read_sim("comparator_return.csv")
cmp_dose   <- read_sim("comparator_dose.csv")
population <- read_sim("population.csv")

col_C   <- pal$accent                                   # the slow monostable System C
cols3   <- c(A = pal$A, B = pal$B, C = col_C)
ceiling <- 1 / sqrt(2)                                  # reconstruction when the two rates are equal

lab_end <- function(x, y, label, colour, ...) txt(x, y, label, colour = colour, hjust = 0, ...)
right   <- function(m = 46) theme(plot.margin = margin(3, m, 2, 2))
tag     <- theme(plot.tag = element_text(face = "bold", size = 10, family = fam))



# =============================== Figure 4 =====================================================

# ---- (a, b) reconstruction with the model known -----------------------------------------------

recon_panel <- function(which_case, x_lab, title, subtitle, log_x) {

  d <- id_map[case == which_case]
  d <- melt(d, id.vars = c("x", "sd_eps"), measure.vars = c("cor_S", "cor_P"),
            variable.name = "coord", value.name = "r")

  d[, coord := ifelse(coord == "cor_S", "S", "P")]
  d[, g := paste(coord, sd_eps)]

  x_hi  <- max(d$x)
  ends  <- d[x == x_hi & sd_eps == 10]

  scale_x <- if (log_x) {
    scale_x_log10(breaks = c(1, 2, 4, 8))
  } else {
    scale_x_continuous(breaks = seq(0, 0.8, 0.2))
  }

  ggplot(d, aes(x, r, group = g, colour = coord, linetype = factor(sd_eps))) +

    geom_hline(yintercept = ceiling, colour = pal$guide, linewidth = 0.3, linetype = "22") +
    txt(max(d$x), ceiling - 0.015, "equal rates,\nno coupling", hjust = 1, vjust = 1, size = 2) +

    geom_line(linewidth = 0.65, lineend = "round") +
    geom_point(data = d[sd_eps == 10], size = 1, stroke = 0) +

    scale_colour_manual(values = c(S = pal$B, P = pal$A)) +
    scale_linetype_manual(values = c("10" = "solid", "30" = "42")) +

    lab_end(x_hi * (if (log_x) 1.08 else 1) + (if (log_x) 0 else 0.02), ends[coord == "S"]$r,
            "sympathetic S", pal$B) +
    lab_end(x_hi * (if (log_x) 1.08 else 1) + (if (log_x) 0 else 0.02), ends[coord == "P"]$r,
            "vagal P", pal$A) +

    coord_cartesian(ylim = c(0.3, 1), clip = "off") +
    scale_x +
    scale_y_continuous(breaks = seq(0.3, 1, 0.1)) +

    labs(title = title, subtitle = subtitle, x = x_lab, y = "Correlation with truth") +
    theme_state() + right(52)
}

f5a <- recon_panel(
  "rate ratio", expression("Rate ratio"~mu/lambda),
  "Faster vagal relaxation",
  "true model, no coupling; solid: noise 10, dashed: 30",
  log_x = TRUE
)

f5b <- recon_panel(
  "coupling", expression("Coupling"~kappa),
  "Stronger coupling",
  "equal rates; solid: noise 10, dashed: 30",
  log_x = FALSE
)


# ---- (c) four parameter sets, one likelihood (Proposition 1 (iv)) -----------------------------

est <- estimation[n_s == max(n_s)]
est[, fit := ifelse(constrained, "constrained", "unconstrained")]

equiv <- read_sim("equivalent_sets.csv")
equiv[, label := sprintf("r[S] == '%s'", fmt(cor_S, 2))]

f5c <- ggplot(est, aes(lambda, kappa, colour = fit)) +

  geom_hline(yintercept = 0, colour = pal$guide, linewidth = 0.3, linetype = "22") +

  geom_point(size = 0.8, stroke = 0, alpha = 0.6) +

  geom_point(data = equiv, aes(lambda, kappa), inherit.aes = FALSE,
             shape = 21, size = 2.4, stroke = 0.6, fill = "white", colour = pal$ink) +
  geom_label(data = equiv, aes(lambda + 0.03, kappa, label = label),
             inherit.aes = FALSE, parse = TRUE, hjust = 0, size = 2.1, family = fam, colour = pal$ink,
             fill = "white", label.size = 0, label.padding = unit(0.08, "lines")) +

  scale_colour_manual(values = c(unconstrained = pal$guide, constrained = pal$A)) +

  txt(0.02, 2.45, "no constraint", hjust = 0, vjust = 1, colour = pal$guide) +
  txt(0.02, 2.1, "\u03bc > \u03bb and \u03ba > 0", hjust = 0, vjust = 1, colour = pal$A) +

  coord_cartesian(xlim = c(-0.02, 0.62), ylim = c(-1.5, 2.5), expand = FALSE) +
  scale_x_continuous(breaks = seq(0, 0.6, 0.2)) +

  labs(title = "Four parameter sets fit equally well",
       subtitle = sprintf("ML fits to %s-min records; circles: the equivalent sets", fmt(max(est$n_s) / 60, 0)),
       x = expression("Estimated sympathetic rate"~lambda), y = expression("Estimated coupling"~kappa)) +
  theme_state()


# ---- (d) descriptors when the analyst estimates the model -------------------------------------

src_lab <- c(in_basin = "rest record\nin the basin", any = "first 10-min\nrecord")

ret <- est_smooth[fit_usable == TRUE, .(returned = 100 * mean(returned)), by = .(system, source)]
ret[, source := factor(src_lab[source], levels = src_lab)]

auc_by_src <- est_smooth[fit_usable == TRUE, .(
  auc = auc_rank(Trec[system == "A"], Trec[system == "B"])
), by = source]
auc_by_src[, source := factor(src_lab[source], levels = src_lab)]

f5d <- ggplot(ret, aes(source, returned, colour = system, group = system)) +

  geom_line(linewidth = 0.5, linetype = "22") +
  geom_point(size = 2.2, stroke = 0) +

  scale_colour_manual(values = cols) +

  geom_text(data = ret, aes(label = sprintf("%.0f%%", returned)),
            nudge_y = 4, vjust = 0, size = 2.3, family = fam, show.legend = FALSE) +
  geom_text(data = auc_by_src, aes(source, 50, label = sprintf("AUC(Trec) %.2f", auc)),
            inherit.aes = FALSE, size = 2.1, family = fam, colour = pal$mute) +

  lab_end(2.35, ret[system == "A" & source == src_lab[["any"]]]$returned, "A", pal$A, size = 2.6) +
  lab_end(2.35, ret[system == "B" & source == src_lab[["any"]]]$returned, "B", pal$B, size = 2.6) +

  coord_cartesian(ylim = c(0, 100), clip = "off") +
  scale_y_continuous(breaks = seq(0, 100, 25)) +
  scale_x_discrete(expand = expansion(add = c(0.4, 0.6))) +

  labs(title = "Estimated model, same protocol",
       subtitle = sprintf("%% returned within the horizon; B kept %s of %s rest records",
                          N$rb_esm_R, N$rb_esm_drawnB),
       x = "Record used to estimate the model and \u03b4", y = "% returned") +
  theme_state() + right(14)


fig5 <- (f5a | f5b) / (f5c | f5d) +
  plot_annotation(tag_levels = "a") & tag

save_fig(fig5, "manuscript/figures/png/fig-inference.png", "manuscript/figures/print/Figure_4.pdf", 7.5, 5.6)



# =============================== Figure 5 =====================================================

H_prot <- min(cmp_return$H)                              # the horizon of the protocol (55 s)
H_long <- max(cmp_return$H)

# ---- (a) probability of return against the horizon --------------------------------------------

ends6 <- cmp_return[H == H_long]

f6a <- ggplot(cmp_return, aes(H, P_return, colour = system)) +

  geom_vline(xintercept = H_prot, colour = pal$guide, linewidth = 0.3, linetype = "22") +
  txt(H_prot + 14, 76, "protocol horizon", angle = 90, size = 2) +

  geom_line(linewidth = 0.65, lineend = "round") +
  geom_point(size = 1.1, stroke = 0) +

  scale_colour_manual(values = cols3) +

  lab_end(H_long + 15, ends6[system == "A"]$P_return + 3, "A  monostable", pal$A) +
  lab_end(H_long + 15, ends6[system == "C"]$P_return - 4, "C  slow\n    monostable", col_C) +
  lab_end(H_long + 15, ends6[system == "B"]$P_return, "B  bistable", pal$B) +

  coord_cartesian(ylim = c(0, 100), clip = "off") +
  scale_x_continuous(breaks = c(55, 200, 400, 600)) +
  scale_y_continuous(breaks = seq(0, 100, 25)) +

  labs(title = "Longer horizons",
       subtitle = "% returned within the horizon",
       x = "Horizon H (s)", y = "% returned") +
  theme_state() + right(58)


# ---- (b) graded challenges ----------------------------------------------------------------------

dose <- melt(cmp_dose, id.vars = c("system", "multiplier"),
             measure.vars = c("P_return_55", "P_return_600"),
             variable.name = "horizon", value.name = "P_return")

dose[, horizon := ifelse(horizon == "P_return_55", "55", "600")]
dose[, g := paste(system, horizon)]

m_hi <- max(dose$multiplier)

f6b <- ggplot(dose, aes(multiplier, P_return, colour = system, linetype = horizon, group = g)) +

  geom_vline(xintercept = 1, colour = pal$guide, linewidth = 0.3, linetype = "22") +
  txt(1.02, 50, "nominal\npulse", hjust = 0, size = 2) +

  geom_line(linewidth = 0.65, lineend = "round") +
  geom_point(size = 1, stroke = 0) +

  scale_colour_manual(values = cols3) +
  scale_linetype_manual(values = c("55" = "solid", "600" = "42")) +

  lab_end(m_hi + 0.05, dose[system == "C" & horizon == "600" & multiplier == m_hi]$P_return, "C, 600 s", col_C) +
  lab_end(m_hi + 0.05, dose[system == "B" & horizon == "600" & multiplier == m_hi]$P_return, "B, 600 s", pal$B) +
  lab_end(m_hi + 0.05, dose[system == "B" & horizon == "55" & multiplier == m_hi]$P_return + 5, "B, 55 s", pal$B) +
  lab_end(m_hi + 0.05, dose[system == "C" & horizon == "55" & multiplier == m_hi]$P_return - 4, "C, 55 s", col_C) +

  coord_cartesian(ylim = c(0, 100), clip = "off") +
  scale_x_continuous(breaks = c(0.25, 0.5, 1, 1.5)) +
  scale_y_continuous(breaks = seq(0, 100, 25)) +

  labs(title = "Graded challenges",
       subtitle = "% returned; B's return does not depend on dose",
       x = "Pulse amplitude (\u00d7 each system's nominal pulse)", y = "% returned") +
  theme_state() + right(40)


# ---- (c) heterogeneous population ---------------------------------------------------------------

feat_lab <- c(Trec = "T[rec]", T63 = "T[63]", resid30 = "resid[30]", rec30 = "rec[30]",
              Dmax = "D[max]", bl_sd = "baseline~SD", bl_ac1 = "baseline~AC")

feat_col <- c(Trec = pal$B, T63 = pal$mute, resid30 = pal$mute, rec30 = pal$mute,
              Dmax = pal$accent, bl_sd = pal$guide, bl_ac1 = pal$guide)

feat_lty <- c(Trec = "solid", T63 = "42", resid30 = "22", rec30 = "12",
              Dmax = "solid", bl_sd = "solid", bl_ac1 = "42")

pop <- population[feature %in% names(feat_lab)]
u_hi <- max(pop$u_S)

pop_end <- pop[u_S == u_hi]
# labels at the line ends, spread apart where lines end close together
pop_end[, y_lab := AUC + c(T63 = 0.07, resid30 = 0, Trec = -0.06, bl_sd = 0.04, bl_ac1 = -0.04,
                           Dmax = 0.04, rec30 = -0.03)[feature]]

f6c <- ggplot(pop, aes(u_S, AUC, colour = feature, linetype = feature, group = feature)) +

  annotate("segment", x = min(pop$u_S), xend = u_hi, y = 0.5, yend = 0.5,
           colour = pal$guide, linewidth = 0.3, linetype = "22") +

  geom_line(linewidth = 0.6, lineend = "round") +
  geom_point(size = 1, stroke = 0) +

  scale_colour_manual(values = feat_col) +
  scale_linetype_manual(values = feat_lty) +

  geom_text(data = pop_end, aes(u_hi * 1.07, y_lab, label = feat_lab[feature], colour = feature),
            parse = TRUE, hjust = 0, size = 2.2, family = fam) +

  coord_cartesian(ylim = c(0, 1), clip = "off") +
  scale_x_continuous(breaks = sort(unique(pop$u_S))) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) +

  labs(title = "Heterogeneous population",
       subtitle = sprintf("AUC = P(B > A), %s per system", N$rb_pop_R),
       x = expression("Pulse amplitude"~italic(u)[S]), y = "AUC") +
  theme_state() + right(48)


fig6 <- (f6a | f6b | f6c) +
  plot_annotation(tag_levels = "a") & tag

save_fig(fig6, "manuscript/figures/png/fig-comparators.png", "manuscript/figures/print/Figure_5.pdf", 7.5, 2.9)
