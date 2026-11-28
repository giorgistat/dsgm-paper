# =============================================================================
# PROFILE LIKELIHOOD FOR alpha_W (immediate worm burden reduction after MDA)
# Hookworm, Kenya: DSGM fit in fit_sth_dsgm.rds
#
# Requires RiskMapNTDtest from the profile-likelihood branch:
#   remotes::install_github("giorgistat/RiskMapNTDtest@profile-likelihood")
#
# Outputs
#   fit_sth_dsgm_prof_ref.rds   reference fit with S sampled at the estimate
#   profile_alpha_hec.rds       profile object + summary tables
#   profile_alpha_hec.pdf       LR statistic, gamma_W path and IS ESS
# =============================================================================
rm(list = ls())
set.seed(12345)
library(sf)
library(RiskMapNTDtest)
library(ggplot2)
library(patchwork)

fit_dsgm <- readRDS("fit_sth_dsgm.rds")

# Settings
REFIT      <- TRUE    # resample S at the current estimate before profiling
alpha_grid <- c(0.02, seq(0.05, 0.95, by = 0.05), 0.98)
level      <- 0.95

# =============================================================================
# 1. REFERENCE FIT
# The MCML objective is an importance sampling approximation built from S
# samples drawn at par0. Refitting with par0 = current estimate centres the
# sampler where the profile starts, so the ESS is as high as possible there.
# All data inputs are taken from the stored fit so the model is identical.
# =============================================================================
needed <- c("data_sf", "int_mat", "mda_times", "call")
miss   <- needed[!vapply(needed, function(nm) !is.null(fit_dsgm[[nm]]), logical(1))]
if (length(miss) > 0)
  stop("fit_sth_dsgm.rds lacks: ", paste(miss, collapse = ", "),
       ". Rebuild the data as in fit_dsgm_vk_hec.R and pass them to dsgm() directly.")

if (REFIT) {
  dat       <- fit_dsgm$data_sf
  int_mat   <- fit_dsgm$int_mat
  mda_times <- fit_dsgm$mda_times
  pen       <- fit_dsgm$penalty
  par0      <- coef(fit_dsgm)

  cl            <- fit_dsgm$call
  cl[[1]]       <- quote(RiskMapNTDtest::dsgm)
  cl$data       <- quote(dat)
  cl$int_mat    <- quote(int_mat)
  cl$mda_times  <- quote(mda_times)
  cl$penalty    <- quote(pen)
  cl$par0       <- quote(par0)
  cl$messages   <- TRUE

  fit_ref <- eval(cl)
  saveRDS(fit_ref, "fit_sth_dsgm_prof_ref.rds")
} else {
  fit_ref <- fit_dsgm
}

cat("\nReference fit\n")
print(unlist(coef(fit_ref)))

# =============================================================================
# 2. SURVEY TIMING RELATIVE TO MDA
# alpha_W is informed by contrasts in time since MDA. A narrow spread of
# time since the last round means only alpha_W * exp(-dt / gamma_W) is
# identified, not alpha_W and gamma_W separately.
# =============================================================================
st   <- fit_ref$survey_times_data
im   <- fit_ref$int_mat
mt   <- fit_ref$mda_times
treated  <- (im > 0) & outer(st, mt, ">")
n_rounds_before <- rowSums(treated)
last_mda <- apply(treated, 1, function(r) if (any(r)) max(mt[r]) else NA_real_)
dt_last  <- st - last_mda

cat("\nNumber of MDA rounds before survey (individuals)\n")
print(table(n_rounds_before))
cat("\nYears since last MDA round (individuals, NA = untreated)\n")
print(table(cut(dt_last, c(0, 0.5, 1, 2, 3, 5, Inf)), useNA = "ifany"))

# =============================================================================
# 3. PROFILE
# One pass gives both curves: 'nll' has the Beta penalty on alpha_W removed,
# 'nll_penalised' keeps it. The gamma_W and rho penalties are kept in both.
# =============================================================================
prof <- profile(fit_ref, which = "alpha_W", grid = alpha_grid,
                include_penalty = FALSE, level = level)
print(prof)

pr  <- prof$profile
nui <- prof$nuisance
pr$lrs_pen  <- 2 * (pr$nll_penalised - min(pr$nll_penalised, na.rm = TRUE))
pr$gamma_W  <- exp(nui[, "log_gamma"])
pr$rho      <- exp(nui[, "log_rho"])
pr$k        <- exp(nui[, "log_k"])
pr$sigma2   <- exp(nui[, "log_sigma2"])
pr$phi      <- exp(nui[, "log_phi"])

# Penalised interval from the penalised curve
crit   <- qchisq(level, 1)
ci_pen <- function(x, y) {
  i0 <- which.min(y)
  lo <- if (i0 > 1 && any(y[1:i0] > crit))
    approx(y[1:i0], x[1:i0], crit)$y else NA
  up <- if (i0 < length(y) && any(y[i0:length(y)] > crit))
    approx(y[i0:length(y)], x[i0:length(y)], crit)$y else NA
  c(lower = lo, upper = up)
}
ok <- is.finite(pr$lrs_pen)

# Interval implied by the Beta penalty alone, for comparison
a_pen <- fit_ref$penalty$alpha_param1
b_pen <- fit_ref$penalty$alpha_param2

summary_tab <- rbind(
  "Data only (penalty removed)" = c(estimate = prof$profile_max, prof$ci),
  "Penalised"                   = c(estimate = prof$estimate,
                                    ci_pen(pr$value[ok], pr$lrs_pen[ok])),
  "Beta penalty alone"          = if (!is.null(a_pen))
    c(estimate = (a_pen - 1) / (a_pen + b_pen - 2),
      lower = qbeta((1 - level) / 2, a_pen, b_pen),
      upper = qbeta((1 + level) / 2, a_pen, b_pen))
  else c(NA, NA, NA)
)
cat("\nalpha_W summary\n")
print(round(summary_tab, 3))

# Correlations of the internal parameters at the reference fit
cr <- cov2cor(fit_ref$tmb_sdr$cov.fixed)
cat("\nCorrelation of logit(alpha_W) with the other parameters\n")
print(round(cr["logit_alpha", colnames(cr) != "logit_alpha"], 3))

cat("\nNuisance parameters along the profile\n")
print(round(pr[, c("value", "lrs", "lrs_pen", "gamma_W", "rho", "k",
                   "sigma2", "phi", "ess", "convergence")], 3))

saveRDS(list(profile = prof, table = pr, summary = summary_tab,
             correlation = cr, dt_last = dt_last),
        "profile_alpha_hec.rds")

# =============================================================================
# 4. FIGURE
# =============================================================================
long <- rbind(
  data.frame(alpha = pr$value, lrs = pr$lrs,     curve = "Penalty on alpha_W removed"),
  data.frame(alpha = pr$value, lrs = pr$lrs_pen, curve = "Penalised")
)
long <- long[is.finite(long$lrs), ]

p1 <- ggplot(long, aes(alpha, lrs, linetype = curve)) +
  geom_line() + geom_point(size = 1) +
  geom_hline(yintercept = crit, colour = "grey50") +
  coord_cartesian(ylim = c(0, max(3 * crit, min(max(long$lrs), 30)))) +
  labs(x = expression(alpha[W]), y = "Likelihood ratio statistic",
       linetype = NULL) +
  theme_minimal() + theme(legend.position = "top")

p2 <- ggplot(pr, aes(value, gamma_W)) +
  geom_line() + geom_point(size = 1) +
  scale_y_log10() +
  labs(x = expression(alpha[W]), y = expression(hat(gamma)[W](alpha[W]))) +
  theme_minimal()

p3 <- ggplot(pr, aes(value, ess)) +
  geom_line() + geom_point(size = 1) +
  geom_hline(yintercept = 0.1 * prof$n_samples, linetype = "dashed", colour = "grey50") +
  labs(x = expression(alpha[W]), y = "IS effective sample size") +
  theme_minimal()

fig <- p1 / (p2 | p3) + plot_layout(heights = c(1.3, 1))
ggsave("profile_alpha_hec.pdf", fig, width = 8, height = 7)
