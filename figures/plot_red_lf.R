## =============================================================================
## Summarise the MF data-reduction simulation for the LF DSGM and plot
##   (a) the point estimates of alpha
##   (b) the width of the 95% confidence interval for alpha
## against the proportion of MF observations removed.
## Reads every lf_fits_par_reduction_<id>.rds written by the simulation
## script, and the summary of the full data fit (fit_lf_pois.rds), which
## provides the dashed reference lines.
## File: plot_lf_par_reduction.R
## =============================================================================
rm(list = ls())
library(dplyr)
library(ggplot2)
library(patchwork)

## ---- 0. Settings -------------------------------------------------------------
sim_dir   <- "res_red2/"              # folder holding the replicate files
fig_dir   <- "figures"
dir.create(fig_dir, showWarnings = FALSE)

# Estimate and 95% CI of alpha are taken, by column name, from
# summary(fit)$fecundity, for the full data fit and for every replicate.
alpha_from_summary <- function(fec) {
  fec <- as.data.frame(fec)
  stopifnot(nrow(fec) == 1,
            all(c("Estimate", "Lower limit", "Upper limit") %in% names(fec)))
  data.frame(alpha_hat = fec[["Estimate"]],
             lower     = fec[["Lower limit"]],
             upper     = fec[["Upper limit"]])
}

## ---- 1. Full data fit: reference values ------------------------------------
# full_file holds the full data dsgm() fit (or its summary)
full_file <- "fit_lf_pois.rds"
sum_full  <- readRDS(full_file)
if (inherits(sum_full, "RiskMapNTDtest")) {
  library(RiskMapNTDtest)
  sum_full <- summary(sum_full)
}
print(sum_full$fecundity)

a_full     <- alpha_from_summary(sum_full$fecundity)
alpha_full <- a_full$alpha_hat
width_full <- a_full$upper - a_full$lower

message(sprintf("Full data fit: alpha = %.3f, 95%% CI [%.3f, %.3f], width = %.3f",
                alpha_full, a_full$lower, a_full$upper, width_full))

## ---- 2. Read replicates ------------------------------------------------------
files <- list.files(sim_dir, pattern = "^lf_fits_par_reduction_\\d+\\.rds$",
                    full.names = TRUE)
if (!length(files)) stop("No simulation files found in ", sim_dir)

# Rebuild alpha_hat, lower and upper from the saved summary(fit)$fecundity
# rows (x$raw_summary).
read_one <- function(f) {
  x <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(x) || is.null(x$results) || is.null(x$raw_summary)) return(NULL)
  r <- x$results
  key <- sprintf("x_%.1f", r$prop_drop)
  s <- lapply(key, function(k) {
    fec <- x$raw_summary[[k]]
    if (is.null(fec)) return(data.frame(alpha_hat = NA, lower = NA, upper = NA))
    tryCatch(alpha_from_summary(fec),
             error = function(e) data.frame(alpha_hat = NA, lower = NA, upper = NA))
  })
  s <- do.call(rbind, s)
  r$alpha_hat <- s$alpha_hat
  r$lower     <- s$lower
  r$upper     <- s$upper
  r
}
res_list <- lapply(files, read_one)
n_skip   <- sum(vapply(res_list, is.null, logical(1)))
res      <- bind_rows(res_list)

message(sprintf("Files: %d found, %d read, %d skipped (unreadable or old format)",
                length(files), length(files) - n_skip, n_skip))

res <- res %>%
  filter(is.finite(alpha_hat), is.finite(lower), is.finite(upper),
         upper > lower)

## ---- 3. Summaries by reduction level -----------------------------------------
agg <- res %>%
  group_by(prop_drop) %>%
  summarise(
    n_rep       = n(),
    n_par_kept  = round(median(n_par_kept)),
    est_mean    = mean(alpha_hat),
    est_q025    = quantile(alpha_hat, 0.025),
    est_q975    = quantile(alpha_hat, 0.975),
    est_sd      = sd(alpha_hat),
    width_mean  = mean(upper - lower),
    width_med   = median(upper - lower),
    width_q025  = quantile(upper - lower, 0.025),
    width_q975  = quantile(upper - lower, 0.975),
    cover_full  = mean(lower <= alpha_full & upper >= alpha_full),
    .groups = "drop"
  ) %>%
  arrange(prop_drop)   # simulated levels only (0.1 to 0.9); full data shown as dashed line

print(as.data.frame(agg), digits = 3)
write.csv(agg, file.path(fig_dir, "lf_alpha_par_reduction_summary.csv"),
          row.names = FALSE)

## ---- 4. Plots -----------------------------------------------------------------
x_breaks <- agg$prop_drop
x_scale  <- scale_x_continuous(
  name   = "Proportion of MF observations removed",
  breaks = x_breaks,
  limits = range(x_breaks),
  expand = expansion(mult = 0.02),
  sec.axis = sec_axis(~ ., name = "Number of MF observations retained",
                      breaks = x_breaks, labels = agg$n_par_kept)
)
theme_set(theme_bw(base_size = 11) +
            theme(panel.grid.minor = element_blank()))

p_est <- ggplot(agg, aes(prop_drop)) +
  geom_ribbon(aes(ymin = est_q025, ymax = est_q975), fill = "grey80") +
  geom_line(aes(y = est_mean), colour = "black") +
  geom_point(aes(y = est_mean), colour = "black", size = 1.8) +
  geom_hline(yintercept = alpha_full, linetype = "dashed") +
  x_scale +
  labs(y = expression(hat(alpha)))

p_width <- ggplot(agg, aes(prop_drop)) +
  geom_ribbon(aes(ymin = width_q025, ymax = width_q975), fill = "grey80") +
  geom_line(aes(y = width_mean), colour = "black") +
  geom_point(aes(y = width_mean), colour = "black", size = 1.8) +
  geom_hline(yintercept = width_full, linetype = "dashed") +
  x_scale +
  labs(y = expression("Width of 95% CI for " * alpha))

ggsave(file.path(fig_dir, "lf_alpha_par_reduction.pdf"),         p_est,   width = 6, height = 4)
ggsave(file.path(fig_dir, "lf_alpha_ciwidth_par_reduction.pdf"), p_width, width = 6, height = 4)

p_both <- p_est + p_width + plot_annotation(tag_levels = "a",
                                            tag_prefix = "(", tag_suffix = ")")
ggsave(file.path(fig_dir, "lf_alpha_par_reduction_both.pdf"), p_both,
       width = 11, height = 4)

message("Saved figures to ", fig_dir)
