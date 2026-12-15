# =============================================================================
# Prevalence immediately after one MDA round, relative to baseline, as a
# function of baseline prevalence (polygamous mating, nu -> Inf).
# The dashed line is the reduction in the quantity MDA acts on (r = 1 - delta).
# =============================================================================
library(ggplot2)

p_f   <- 0.5
alpha <- 1.0
omega <- 0.5      # constant aggregation; value at 40% baseline under density dependence
xi    <- 0.75     # density dependence, close to the hookworm estimate
delta <- 0.6
r0    <- 1 - delta

prev_mate <- function(mu, om, a = alpha) {
  eta <- 1 + (1 - p_f) * mu / (p_f * om)
  1 - eta^(-om) - (om / (om + mu * (1 - exp(-a))))^om +
    (om / (om + mu * (1 / p_f - exp(-a))))^om
}
prev_nomate <- function(mu, om, a = alpha) 1 - (om / (om + mu * (1 - exp(-a))))^om

inv <- function(p, f) uniroot(function(m) f(m) - p, c(1e-8, 1e5), tol = 1e-12)$root

mu40   <- inv(0.40, function(m) prev_mate(m, omega))
omega0 <- omega / mu40^xi

p_grid <- seq(0.02, 0.90, by = 0.005)
rel <- function(p) {
  m1 <- inv(p, function(m) prev_nomate(m, omega))
  m2 <- inv(p, function(m) prev_mate(m, omega))
  m3 <- inv(p, function(m) prev_mate(m, omega0 * m^xi))
  c(prev_nomate(r0 * m1, omega) / p,
    prev_mate(r0 * m2, omega) / p,
    prev_mate(r0 * m3, omega0 * (r0 * m3)^xi) / p,
    prev_mate(m2, omega, alpha * r0) / p)
}
res <- t(sapply(p_grid, rel))
labs_sc <- c("On burden, no mating",
             "On burden, mating",
             "On burden, mating, density-dependent aggregation",
             "On output, mating")
df <- data.frame(p = rep(p_grid, 4), rel = c(res),
                 scenario = factor(rep(labs_sc, each = length(p_grid)), levels = labs_sc))

cols <- c("#7F7F7F", "#2166AC", "#B2182B", "#E08214")
names(cols) <- labs_sc

g <- ggplot(df, aes(100 * p, 100 * rel, colour = scenario)) +
  geom_hline(yintercept = 100 * r0, linetype = "dashed", colour = "grey20") +
  annotate("text", x = 88, y = 100 * r0 - 3, hjust = 1, size = 3.3, colour = "grey20",
           label = "reduction in burden or output") +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_x_continuous(breaks = seq(0, 90, 10)) +
  scale_y_continuous(breaks = seq(0, 100, 20)) +
  coord_cartesian(ylim = c(0, 100)) +
  labs(x = "Baseline prevalence (%)",
       y = "Prevalence after MDA, relative to baseline (%)") +
  guides(colour = guide_legend(ncol = 2)) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

ggsave("mda_prevalence_illustration.pdf", g, width = 7, height = 5.2, device = cairo_pdf)
ggsave("mda_prevalence_illustration.png", g, width = 7, height = 5.2, dpi = 200)

for (p in c(0.1, 0.4, 0.75)) cat(p, round(rel(p), 2), "\n")
