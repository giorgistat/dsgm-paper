rm(list = ls())
library(RiskMapNTDtest)
library(ggplot2)

# -----------------------------------------------------------------------------
# 1. Load all replicate files and the full-data reference fit
# -----------------------------------------------------------------------------
files <- list.files("res_red", pattern = "^lf_fits_par_reduction_.*\\.rds$",
                    full.names = TRUE)
cat(sprintf("Replicate files found: %d\n", length(files)))

# Reference fit at x = 0. This must be the fit the reduction runs started
# from (same worm family and gamma_sens), otherwise the 0% point is not
# comparable with the rest of the curve.
fit_full <- readRDS("lf_fit_pois.rds")
class(fit_full) <- "RiskMapNTDtest"

# -----------------------------------------------------------------------------
# 2. Extract the alpha estimate (a) from every replicate and level
# -----------------------------------------------------------------------------
rep_tab <- do.call(rbind, lapply(seq_along(files), function(j) {
  r <- readRDS(files[j])
  do.call(rbind, lapply(names(r), function(k) {
    data.frame(
      rep = j,
      x   = as.numeric(sub("^x_", "", k)),
      est = as.numeric(r[[k]]$a[1, "Estimate"])
    )
  }))
}))

# -----------------------------------------------------------------------------
# 3. Mean across replicates for each fraction removed, plus x = 0 point
# -----------------------------------------------------------------------------
alpha_tab <- do.call(rbind, lapply(split(rep_tab, rep_tab$x), function(d) {
  data.frame(
    x     = d$x[1],
    mean  = mean(d$est),
    q025  = unname(quantile(d$est, 0.025)),
    q975  = unname(quantile(d$est, 0.975)),
    n_rep = nrow(d)
  )
}))

a_full <- as.numeric(summary(fit_full)$fecundity[1, "Estimate"])
alpha_tab <- rbind(
  data.frame(x = 0, mean = a_full, q025 = a_full, q975 = a_full, n_rep = 1),
  alpha_tab
)
alpha_tab <- alpha_tab[order(alpha_tab$x), ]
rownames(alpha_tab) <- NULL

# Number of MF rows retained at each level, for the secondary axis
n_par_full <- sum(fit_full$which_diag == 1)
alpha_tab$n_par <- round((1 - alpha_tab$x) * n_par_full)

print(alpha_tab)

# -----------------------------------------------------------------------------
# 4. Plot
# -----------------------------------------------------------------------------
p <- ggplot(alpha_tab, aes(x = x, y = mean)) +
  geom_hline(yintercept = a_full, linetype = "dashed",
             colour = "grey50", linewidth = 0.4) +
  geom_ribbon(aes(ymin = q025, ymax = q975), fill = "steelblue", alpha = 0.18) +
  geom_line(colour = "steelblue", linewidth = 0.6) +
  geom_point(colour = "steelblue", size = 2) +
  scale_x_continuous(
    breaks = seq(0, 0.9, by = 0.1),
    labels = scales::percent_format(accuracy = 1),
    sec.axis = sec_axis(~ ., breaks = alpha_tab$x, labels = alpha_tab$n_par,
                        name = "MF observations retained")
  ) +
  labs(
    x = "Proportion of MF observations removed",
    y = expression("Mean estimate of " * alpha)
  ) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())

print(p)

dir.create("figures", showWarnings = FALSE)
ggsave("figures/lf_alpha_par_reduction.pdf", p, width = 7, height = 4.5)
