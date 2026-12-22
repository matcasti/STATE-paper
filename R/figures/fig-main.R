# ==============================================================================
# STATE -- Figure 1 (schematic of the theory)
# (a, b) two replicates of the bistable System B under the same pulse: one returns to rest, one stays in the
#        alternative region; (c) couplings and the observation model. Drawn from the model, not by hand.
# Output: manuscript/figures/png/fig-main.png and vector PDF manuscript/figures/print/Figure_1.pdf
# ==============================================================================
source("R/lib/state-numbers.R"); source("R/lib/state-theme.R")

# ---- two fates under the same pulse: a returning and a shifting replicate with similar peak displacement ----
set.seed(20261211)
sim <- simulate_state(400, p, systems = "B", keep_S = "B", keep_P = "B")
m <- state_metrics(sim$dist$B, sim$t, p, S_mat = sim$S$B)
calm <- !m$bl_excursion & !m$saddle_crossed_baseline                         # both start from a quiet rest
ret <- which(calm & m$returned & !m$transitioned); shf <- which(calm & m$transitioned)
stopifnot(length(ret) > 0, length(shf) > 0)
pairs <- CJ(r = ret, s = shf)[, gap := abs(m$Dmax[r] - m$Dmax[s]) + abs(m$Dmax[r] - median(m$Dmax))]
pick <- pairs[which.min(gap)]
w <- p$win; sm <- function(x) as.vector(smooth_cols(matrix(x), w))            # 0.5-s moving average, as for T_rec
fate <- function(j, lab) data.table(fate = lab, t = sim$t, S = sm(sim$S$B[, j]) * p$scale, P = sm(sim$P$B[, j]) * p$scale,
                                    d = sm(sim$dist$B[, j]))
tr <- rbind(fate(pick$r, "return"), fate(pick$s, "shift"))
fc <- c(return = pal$A, shift = pal$B)
Trec <- m$Trec[pick$r]; H <- p$t_max - p$P_end

# ---- (a) autonomic space ------------------------------------------------------------------------------------------
half_w <- V$half; Sx <- p$b * p$scale; Px <- -p$gamma * Sx
grid <- CJ(S = seq(-120, 660, length.out = 14), P = seq(-470, 150, length.out = 11))
grid[, `:=`(u = cubic_drift(S / p$scale, p) * p$scale, v = -p$k_P * (P + p$gamma * S))]
grid[, len := sqrt(u^2 + v^2) + 1e-9][, `:=`(xe = S + 26 * u / len, ye = P + 26 * v / len)]
ring <- data.table(S = p$delta * cos(seq(0, 2 * pi, length.out = 240)), P = p$delta * sin(seq(0, 2 * pi, length.out = 240)))
dir <- c(p$u_S, p$u_P) / sqrt(p$u_S^2 + p$u_P^2)
pa <- ggplot() +
  annotate("rect", xmin = half_w, xmax = Inf, ymin = -Inf, ymax = Inf, fill = pal$basin) +
  geom_vline(xintercept = half_w, linetype = "22", colour = pal$guide, linewidth = 0.35) +
  geom_segment(data = grid, aes(S, P, xend = xe, yend = ye), colour = "#C3CAD2", linewidth = 0.22,
               arrow = arrow(length = unit(1.5, "pt"), type = "closed")) +
  geom_polygon(data = ring, aes(S, P), fill = "#E7EEF5", colour = pal$A, linetype = "22", linewidth = 0.35) +
  geom_path(data = tr, aes(S, P, colour = fate), linewidth = 0.35, lineend = "round", linejoin = "round") +
  annotate("segment", x = 40, y = 110, xend = 40 + 230 * dir[1], yend = 110 + 230 * dir[2],   # pulse direction (u_S, u_P)
           colour = pal$accent, linewidth = 0.6, arrow = arrow(length = unit(4, "pt"), type = "closed")) +
  annotate("point", x = 0, y = 0, size = 1.5, colour = pal$ink) +
  annotate("point", x = Sx, y = Px, shape = 17, size = 2, colour = pal$B) +
  scale_colour_manual(values = fc) +
  txt(40 + 240 * dir[1], 110 + 240 * dir[2] - 10, "challenge", colour = pal$accent, hjust = 0, vjust = 1) +
  txt(-160, -175, "resting region", colour = pal$A, hjust = 0) +
  txt(-160, -210, "italic(R)[rest]~'within tolerance'~delta", colour = pal$A, hjust = 0, parse = TRUE) +
  txt(half_w + 10, 140, "separatrix", hjust = 0) +
  annotate("segment", x = 560, y = 20, xend = Sx + 12, yend = Px + 12, colour = pal$B, linewidth = 0.25) +
  txt(690, 40, "alternative\npersistent region", colour = pal$B, hjust = 1, vjust = 0) +
  coord_fixed(xlim = c(-170, 700), ylim = c(-500, 170), expand = FALSE) +
  labs(title = "Autonomic space", subtitle = "Latent state A = (S, P); arrows: drift; blue returns to rest, red shifts regime",
       x = "Sympathetic coordinate S", y = "Parasympathetic coordinate P") +
  theme_state() + theme(axis.text = element_blank(), axis.ticks = element_blank())

# ---- (b) reactivity and recovery over time --------------------------------------------------------------------------
pk <- tr[t >= p$P_start & t <= p$P_end, .SD[which.max(d)], by = fate]
y_top <- 900; t_ret <- p$P_end + Trec
pb <- ggplot() +
  annotate("rect", xmin = p$P_start, xmax = p$P_end, ymin = -Inf, ymax = Inf, fill = pal$pulse) +
  geom_hline(yintercept = p$delta, linetype = "22", colour = pal$guide, linewidth = 0.35) +
  geom_line(data = tr, aes(t, d, colour = fate), linewidth = 0.45, lineend = "round") +
  geom_point(data = pk, aes(t, d, colour = fate), size = 1.6, stroke = 0) +
  scale_colour_manual(values = fc) +
  txt(c(p$P_start / 2, (p$P_start + p$P_end) / 2, (p$P_end + p$t_max) / 2), y_top, c("rest", "challenge", "recovery"),
      colour = pal$mute, face = "bold") +
  txt(max(pk$t) + 1.5, max(pk$d) + 20, "italic(D)[max]", colour = pal$ink, hjust = 0, parse = TRUE) +
  txt(1, p$delta + 35, "tolerance~delta", hjust = 0, parse = TRUE) +
  txt(p$t_max + 1.5, tr[fate == "return" & t == p$t_max]$d, "return", colour = pal$A, face = "bold", hjust = 0) +
  txt(p$t_max + 1.5, tr[fate == "shift" & t == p$t_max]$d, "regime\nshift", colour = pal$B, face = "bold", hjust = 0) +
  # T_rec and the dwell time tau for the returning replicate
  annotate("segment", x = p$P_end, xend = t_ret, y = -45, yend = -45, colour = pal$A, linewidth = 0.4,
           arrow = arrow(ends = "both", length = unit(2.5, "pt"), type = "closed")) +
  txt((p$P_end + t_ret) / 2, -95, "italic(T)[rec]", colour = pal$A, parse = TRUE) +
  annotate("segment", x = t_ret, xend = t_ret + p$tau, y = -45, yend = -45, colour = pal$A, linewidth = 1.4, alpha = 0.45) +
  txt(t_ret + p$tau + 1, -45, "dwell~tau", colour = pal$A, hjust = 0, parse = TRUE) +
  # horizon H: the shifting replicate is censored
  annotate("segment", x = p$P_end, xend = p$t_max, y = -175, yend = -175, colour = pal$B, linewidth = 0.4,
           arrow = arrow(ends = "both", length = unit(2.5, "pt"), type = "closed")) +
  txt((p$P_end + p$t_max) / 2, -225, "horizon~italic(H)*':'~no~return~(censored)", colour = pal$B, parse = TRUE) +
  coord_cartesian(xlim = c(0, p$t_max), ylim = c(-260, 950), expand = FALSE, clip = "off") +
  scale_x_continuous(breaks = seq(0, 100, 25)) + scale_y_continuous(breaks = seq(0, 800, 200)) +
  labs(title = "Same challenge, different fate", subtitle = "Distance from rest over a rest-challenge-recovery protocol",
       x = "Time (s)", y = "Distance from rest (a.u.)") +
  theme_state() + theme(plot.margin = margin(3, 34, 2, 2))

# ---- (c) couplings and observation ----------------------------------------------------------------------------------
bx <- data.table(x = c(12, 37, 63, 88, 63), y = c(22, 22, 22, 22, 4),
                 lab = c("Exposome E\ncontext and challenges", "Multidomain state M\nbrain, behavior, immune, ...",
                         "Autonomic state A = (S, P)\nlatent", "Clinical or functional\nstate C", "RR intervals, HRV\nobserved"),
                 fill = c(pal$faint, pal$faint, "#E7EEF5", pal$faint, "white"))
bw <- 10.5; bh <- 4.4
link <- function(x0, x1, y) annotate("segment", x = x0 + bw, xend = x1 - bw, y = y, yend = y, colour = pal$ink, linewidth = 0.35,
                                     arrow = arrow(ends = "both", length = unit(3, "pt"), type = "closed"))
pc <- ggplot() +
  geom_rect(data = bx, aes(xmin = x - bw, xmax = x + bw, ymin = y - bh, ymax = y + bh, fill = I(fill)), colour = pal$ink, linewidth = 0.3) +
  geom_text(data = bx, aes(x, y, label = lab), family = fam, size = 2.3, colour = pal$ink, lineheight = 0.95) +
  link(12, 37, 22) + link(37, 63, 22) + link(63, 88, 22) +
  annotate("segment", x = 61, xend = 61, y = 22 - bh, yend = 4 + bh, colour = pal$ink, linewidth = 0.35,
           arrow = arrow(length = unit(3, "pt"), type = "closed")) +
  annotate("segment", x = 65, xend = 65, y = 4 + bh, yend = 22 - bh, colour = pal$mute, linewidth = 0.35, linetype = "22",
           arrow = arrow(length = unit(3, "pt"), type = "closed")) +
  txt(60, 13, "observation model", colour = pal$ink, hjust = 1) +
  txt(66, 13, "inference of the latent trajectory", colour = pal$mute, hjust = 0) +
  coord_cartesian(xlim = c(0, 100), ylim = c(-1, 27), expand = FALSE) +
  labs(title = "Couplings and observation", subtitle = "Context-dependent, not uniformly causal; only the RR series is measured", x = NULL, y = NULL) +
  theme_state() + theme(axis.line = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.title = element_blank())

fig1 <- (pa | pb) / pc + plot_layout(heights = c(1, 0.42)) +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 10, family = fam))
save_fig(fig1, "manuscript/figures/png/fig-main.png", "manuscript/figures/print/Figure_1.pdf", 7.5, 5.1)
cat(sprintf("Figure 1: replicates %d (return, T_rec = %.1f s) and %d (shift); D_max %.0f vs %.0f a.u.\n",
            pick$r, Trec, pick$s, m$Dmax[pick$r], m$Dmax[pick$s]))
