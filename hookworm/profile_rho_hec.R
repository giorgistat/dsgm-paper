# =============================================================================
# PROFILE LIKELIHOOD FOR rho (egg detection rate per worm)
# Hookworm, Kenya: DSGM fit in fit_sth_dsgm.rds
#
# Requires RiskMapNTDtest from the profile-likelihood branch:
#   remotes::install_github("giorgistat/RiskMapNTDtest@profile-likelihood")
#
# Reuses fit_sth_dsgm_prof_ref.rds from profile_alpha_hec.R if present.
#
# Outputs
#   profile_rho_hec.rds   profile object + summary tables
#   profile_rho_hec.pdf   LR statistic, beta0 and k along the profile, IS ESS
# =============================================================================
rm(list = ls())
set.seed(12345)
library(sf)
library(RiskMapNTDtest)
library(ggplot2)
library(patchwork)

level    <- 0.95
log_span <- 2.5   # grid covers rho_hat * exp(-2.5) to rho_hat * exp(2.5)
n_grid   <- 21

# =============================================================================
# 1. REFERENCE FIT (S sampled at the current estimate)
# =============================================================================
if (file.exists("fit_sth_dsgm_prof_ref.rds")) {
  fit_ref <- readRDS("fit_sth_dsgm_prof_ref.rds")
} else {
  fit_dsgm  <- readRDS("fit_sth_dsgm.rds")
  dat       <- fit_dsgm$data_sf
  int_mat   <- fit_dsgm$int_mat
  mda_times <- fit_dsgm$mda_times
  pen       <- fit_dsgm$penalty
  par0      <- coef(fit_dsgm)

  cl           <- fit_dsgm$call
  cl[[1]]      <- quote(RiskMapNTDtest::dsgm)
  cl$data      <- quote(dat)
  cl$penalty   <- quote(pen)
  cl$par0      <- quote(par0)
  cl$messages  <- TRUE
  if (isTRUE(fit_dsgm$use_mda)) {
    cl$int_mat   <- quote(int_mat)
    cl$mda_times <- quote(mda_times)
  }
  fit_ref <- eval(cl)
  saveRDS(fit_ref, "fit_sth_dsgm_prof_ref.rds")
}

cat("\nReference fit\n")
print(unlist(coef(fit_ref)))

# =============================================================================
# 2. PROFILE
# =============================================================================
rho_hat  <- coef(fit_ref)$rho
rho_grid <- rho_hat * exp(seq(-log_span, log_span, length.out = n_grid))

prof <- profile(fit_ref, which = "rho", grid = rho_grid,
                include_penalty = FALSE, level = level)
print(prof)

pr  <- prof$profile
nui <- prof$nuisance
pr$beta0  <- nui[, which(colnames(nui) == "beta")[1]]
pr$k      <- exp(nui[, "log_k"])
pr$sigma2 <- exp(nui[, "log_sigma2"])
pr$phi    <- exp(nui[, "log_phi"])
if ("logit_alpha" %in% colnames(nui)) pr$alpha_W <- plogis(nui[, "logit_alpha"])
if ("log_gamma"   %in% colnames(nui)) pr$gamma_W <- exp(nui[, "log_gamma"])
if ("omega1"      %in% colnames(nui)) pr$omega1  <- nui[, "omega1"]

cr <- cov2cor(fit_ref$tmb_sdr$cov.fixed)
cat("\nCorrelation of log(rho) with the other parameters\n")
print(round(cr["log_rho", colnames(cr) != "log_rho"], 3))

cat("\nNuisance parameters along the profile\n")
print(round(pr[, setdiff(names(pr), c("internal", "nll_penalised"))], 3))

saveRDS(list(profile = prof, table = pr, correlation = cr),
        "profile_rho_hec.rds")

# =============================================================================
# 3. FIGURE
# A ridge between rho and the worm burden level shows up as beta0 rising
# steadily as rho falls, with a flat LR curve on the left.
# =============================================================================
crit <- qchisq(level, 1)
pr_ok <- pr[is.finite(pr$lrs), ]

p1 <- ggplot(pr_ok, aes(value, lrs)) +
  geom_line() + geom_point(size = 1) +
  geom_hline(yintercept = crit, colour = "grey50") +
  geom_vline(xintercept = prof$ci[is.finite(prof$ci)], linetype = "dotted") +
  scale_x_log10() +
  coord_cartesian(ylim = c(0, max(3 * crit, min(max(pr_ok$lrs), 30)))) +
  labs(x = expression(rho), y = "Likelihood ratio statistic") +
  theme_minimal()

p2 <- ggplot(pr_ok, aes(value, beta0)) +
  geom_line() + geom_point(size = 1) + scale_x_log10() +
  labs(x = expression(rho), y = expression(hat(beta)[0](rho))) +
  theme_minimal()

p3 <- ggplot(pr_ok, aes(value, k)) +
  geom_line() + geom_point(size = 1) + scale_x_log10() + scale_y_log10() +
  labs(x = expression(rho), y = expression(hat(omega)(rho))) +
  theme_minimal()

p4 <- ggplot(pr_ok, aes(value, ess)) +
  geom_line() + geom_point(size = 1) + scale_x_log10() +
  geom_hline(yintercept = 0.1 * prof$n_samples, linetype = "dashed", colour = "grey50") +
  labs(x = expression(rho), y = "IS effective sample size") +
  theme_minimal()

fig <- (p1 | p2) / (p3 | p4)
ggsave("profile_rho_hec.pdf", fig, width = 8, height = 7)
