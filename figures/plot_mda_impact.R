# =============================================================================
# MDA temporal decay: worm burden vs prevalence,
# under constant and density-dependent aggregation
#
# Panel (a): constant omega
# Panel (b): density-dependent omega = omega0 * mu^xi
#
# In each panel the black dashed line is the mean worm burden relative to
# baseline (identical for all baselines and in both panels). Coloured lines
# are prevalence relative to baseline for three baseline endemicity levels.
# With constant omega, prevalence never falls by more than worm burden.
# With density-dependent omega, it can, especially at low endemicity.
# =============================================================================
library(ggplot2)
library(dplyr)
library(patchwork)

# ------ Model parameters ------------------------------------------------------
alpha   <- 1.0     # per-worm output rate
delta   <- 0.6     # immediate proportional reduction in mean worm burden
kappa   <- 2.0     # recovery timescale (years)
omega_c <- 0.5     # constant aggregation parameter (panel a)
xi      <- 1.5     # strength of density dependence (panel b)

# ------ Functions -------------------------------------------------------------
# Proportion of baseline mean worm burden remaining t years after one round
r_fun <- function(t) 1 - delta * exp(-t / kappa)

# Prevalence for given mean worm burden and aggregation
prev <- function(mu, omega) {
  1 - (omega / (omega + mu * (1 - exp(-alpha))))^omega
}

# Baseline mean worm burden giving prevalence p0, constant omega (closed form)
mu_from_prev_const <- function(p0) {
  omega_c * ((1 - p0)^(-1 / omega_c) - 1) / (1 - exp(-alpha))
}

# omega0 chosen so that omega = omega_c at the medium baseline (p* = 40%),
# making the two panels directly comparable
omega0 <- omega_c / mu_from_prev_const(0.40)^xi
omega_dd <- function(mu) omega0 * mu^xi

# Baseline mean worm burden giving prevalence p0, density-dependent omega
mu_from_prev_dd <- function(p0) {
  uniroot(function(m) prev(m, omega_dd(m)) - p0,
          lower = 1e-8, upper = 1e4, tol = 1e-12)$root
}

# ------ Baselines -------------------------------------------------------------
baselines <- data.frame(
  label  = c("Low (p* = 10%)", "Medium (p* = 40%)", "High (p* = 75%)"),
  p_star = c(0.10, 0.40, 0.75)
)

cols <- c("Low (p* = 10%)"    = "#2166AC",
          "Medium (p* = 40%)" = "#F4A582",
          "High (p* = 75%)"   = "#B2182B")

t_seq <- seq(0, 8, length.out = 400)

# ------ Build data ------------------------------------------------------------
make_df <- function(scenario) {
  lapply(seq_len(nrow(baselines)), function(k) {
    p_star <- baselines$p_star[k]
    if (scenario == "constant") {
      mu_star <- mu_from_prev_const(p_star)
      mu_t    <- mu_star * r_fun(t_seq)
      p_t     <- prev(mu_t, omega_c)
    } else {
      mu_star <- mu_from_prev_dd(p_star)
      mu_t    <- mu_star * r_fun(t_seq)
      p_t     <- prev(mu_t, omega_dd(mu_t))
    }
    data.frame(t = t_seq, label = baselines$label[k],
               rel_prev = p_t / p_star)
  }) |>
    bind_rows() |>
    mutate(label = factor(label, levels = baselines$label))
}

df_const <- make_df("constant")
df_dd    <- make_df("dd")
df_burden <- data.frame(t = t_seq, rel_mu = r_fun(t_seq))

theme_paper <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "bottom",
        legend.title     = element_blank())

make_panel <- function(df, title) {
  ggplot() +
    geom_hline(yintercept = 100, linetype = "dotted", colour = "grey60") +
    geom_line(data = df_burden,
              aes(x = t, y = rel_mu * 100, linetype = "Mean worm burden"),
              colour = "black", linewidth = 0.9) +
    geom_line(data = df,
              aes(x = t, y = rel_prev * 100, colour = label),
              linewidth = 1.0) +
    scale_colour_manual(values = cols) +
    scale_linetype_manual(values = c("Mean worm burden" = "dashed")) +
    scale_x_continuous(breaks = 0:8) +
    scale_y_continuous(limits = c(20, 105), breaks = seq(20, 100, 20)) +
    labs(x = "Years since MDA",
         y = "Relative to baseline (%)",
         title = title) +
    guides(linetype = guide_legend(order = 1),
           colour   = guide_legend(order = 2)) +
    theme_paper
}

p_a <- make_panel(df_const, expression("(a) Constant " * omega))
p_b <- make_panel(df_dd, bquote("(b) Density-dependent " * omega ))

combined <- (p_a | p_b) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave("mda_prevalence_illustration.pdf",
       plot = combined, width = 11, height = 5, device = cairo_pdf)
ggsave("mda_prevalence_illustration.png",
       plot = combined, width = 11, height = 5, dpi = 300)

# ------ Immediate effect (t = 0+) ---------------------------------------------
cat(sprintf("\nMean worm burden immediately after MDA: %.1f%% of baseline\n",
            r_fun(0) * 100))
cat(sprintf("omega0 = %.3f, xi = %.1f\n\n", omega0, xi))
cat(sprintf("%-20s %18s %22s\n", "Baseline",
            "Constant omega", "Density-dependent"))
for (k in seq_len(nrow(baselines))) {
  cat(sprintf("%-20s %17.1f%% %21.1f%%\n", baselines$label[k],
              df_const$rel_prev[df_const$label == baselines$label[k]][1] * 100,
              df_dd$rel_prev[df_dd$label == baselines$label[k]][1] * 100))
}
