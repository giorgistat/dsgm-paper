# =============================================================================
# PROFILE LIKELIHOOD FOR alpha (MF detection rate per worm)
# Lymphatic filariasis, West Africa: DSGM multi-diagnostic fit (lf_mdiag)
#
# Requires RiskMapNTDtest from the profile-likelihood branch:
#   remotes::install_github("giorgistat/RiskMapNTDtest@profile-likelihood")
#
# In the package alpha is stored as 'rho' (coef(fit)$rho), so the profile
# is requested with which = "rho".
#
# Outputs (FIT_FILE stem used as prefix)
#   <stem>_prof_ref.rds        reference fit with S sampled at the estimate
#   profile_alpha_<stem>.rds   profile object + summary tables
#   profile_alpha_<stem>.pdf   LR statistic, beta0 and omega along the profile, IS ESS
# =============================================================================
rm(list = ls())
set.seed(12345)
library(sf)
library(RiskMapNTDtest)
library(ggplot2)
library(patchwork)

FIT_FILE <- "lf_fit.rds"   # e.g. the NegBin or the Poisson fit
REFIT    <- TRUE           # resample S at the current estimate before profiling
level    <- 0.95
log_span <- 2.5            # grid covers alpha_hat * exp(-2.5) to alpha_hat * exp(2.5)
n_grid   <- 21

stem   <- tools::file_path_sans_ext(basename(FIT_FILE))
fit_lf <- readRDS(FIT_FILE)
if (!identical(fit_lf$family, "lf_mdiag"))
  stop(FIT_FILE, " is not a dsgm(model = 'lf_mdiag') fit")

# =============================================================================
# 1. REFERENCE FIT
# Data, settings and penalties are taken from the stored fit.
# =============================================================================
ref_file <- paste0(stem, "_prof_ref.rds")
if (!REFIT) {
  fit_ref <- fit_lf
} else if (file.exists(ref_file)) {
  fit_ref <- readRDS(ref_file)
} else {
  dat  <- fit_lf$data_sf
  pen  <- fit_lf$penalty
  par0 <- coef(fit_lf)

  cl          <- fit_lf$call
  cl[[1]]     <- quote(RiskMapNTDtest::dsgm)
  cl$data     <- quote(dat)
  cl$penalty  <- quote(pen)
  cl$par0     <- quote(par0)
  cl$messages <- TRUE
  if (isTRUE(fit_lf$use_mda)) {
    int_mat      <- fit_lf$int_mat
    mda_times    <- fit_lf$mda_times
    cl$int_mat   <- quote(int_mat)
    cl$mda_times <- quote(mda_times)
  }
  fit_ref <- eval(cl)
  saveRDS(fit_ref, ref_file)
}

cat("\nReference fit (worm_family = ", fit_ref$worm_family, ")\n", sep = "")
print(unlist(coef(fit_ref)))
cat(sprintf("\nMF observations: %d   ICT observations: %d\n",
            sum(fit_ref$which_diag == 1), sum(fit_ref$which_diag == 0)))

# =============================================================================
# 2. PROFILE
# =============================================================================
alpha_hat  <- coef(fit_ref)$rho
alpha_grid <- alpha_hat * exp(seq(-log_span, log_span, length.out = n_grid))

prof <- profile(fit_ref, which = "rho", grid = alpha_grid,
                include_penalty = FALSE, level = level)
print(prof)

pr  <- prof$profile
nui <- prof$nuisance
pr$beta0  <- nui[, which(colnames(nui) == "beta")[1]]
pr$sigma2 <- exp(nui[, "log_sigma2"])
pr$phi    <- exp(nui[, "log_phi"])
if ("log_omega" %in% colnames(nui)) pr$omega <- exp(nui[, "log_omega"])
if ("log_nu2"   %in% colnames(nui)) pr$tau2  <- exp(nui[, "log_nu2"]) * pr$sigma2

cr <- cov2cor(fit_ref$tmb_sdr$cov.fixed)
cat("\nCorrelation of log(alpha) with the other parameters\n")
print(round(cr["log_alpha", colnames(cr) != "log_alpha"], 3))

cat("\nNuisance parameters along the profile\n")
print(round(pr[, setdiff(names(pr), c("internal", "nll_penalised"))], 3))

saveRDS(list(profile = prof, table = pr, correlation = cr),
        paste0("profile_alpha_", stem, ".rds"))

# =============================================================================
# 3. FIGURE
# The ICT data inform mean worm burden directly, while MF prevalence depends
# on mean worm burden times (1 - exp(-alpha)). A ridge shows up as beta0
# falling steadily as alpha rises, with a flat LR curve on one side.
# =============================================================================
crit  <- qchisq(level, 1)
pr_ok <- pr[is.finite(pr$lrs), ]

p1 <- ggplot(pr_ok, aes(value, lrs)) +
  geom_line() + geom_point(size = 1) +
  geom_hline(yintercept = crit, colour = "grey50") +
  geom_vline(xintercept = prof$ci[is.finite(prof$ci)], linetype = "dotted") +
  scale_x_log10() +
  coord_cartesian(ylim = c(0, max(3 * crit, min(max(pr_ok$lrs), 30)))) +
  labs(x = expression(alpha), y = "Likelihood ratio statistic") +
  theme_minimal()

p2 <- ggplot(pr_ok, aes(value, beta0)) +
  geom_line() + geom_point(size = 1) + scale_x_log10() +
  labs(x = expression(alpha), y = expression(hat(beta)[0](alpha))) +
  theme_minimal()

p3 <- if (!is.null(pr_ok$omega)) {
  ggplot(pr_ok, aes(value, omega)) +
    geom_line() + geom_point(size = 1) + scale_x_log10() + scale_y_log10() +
    labs(x = expression(alpha), y = expression(hat(omega)(alpha))) +
    theme_minimal()
} else {
  ggplot(pr_ok, aes(value, sigma2)) +
    geom_line() + geom_point(size = 1) + scale_x_log10() +
    labs(x = expression(alpha), y = expression(hat(sigma)^2*(alpha))) +
    theme_minimal()
}

p4 <- ggplot(pr_ok, aes(value, ess)) +
  geom_line() + geom_point(size = 1) + scale_x_log10() +
  geom_hline(yintercept = 0.1 * prof$n_samples, linetype = "dashed", colour = "grey50") +
  labs(x = expression(alpha), y = "IS effective sample size") +
  theme_minimal()

fig <- (p1 | p2) / (p3 | p4)
ggsave(paste0("profile_alpha_", stem, ".pdf"), fig, width = 8, height = 7)
