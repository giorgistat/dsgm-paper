# =============================================================================
# FIT DSGM WITH MATING, EGG-OUTPUT OVERDISPERSION (nu) AND THE EXACT LIKELIHOOD
#   mating = TRUE: eggs come from mated females only (a host's females are
#   mated if it harbours at least one male; p_f = 0.5), as in Section 4.
#   intensity_family = "exact": a positive count has the model's own
#   distribution, P(C = c) = sum_w P(W = w) NB2(c; (rho / v) w, nu).
#   Y | W ~ NB2((rho / v) W, nu): Gamma(nu, mean 1) multiplier on egg output,
#   coefficient of variation 1 / sqrt(nu); nu -> Inf is the Poisson model.
#
#   Penalties in this run:
#     nu     : log(nu) ~ N(log 0.8, 0.5^2)            (Truscott et al., 2019)
#     alpha  : none (rho estimated freely). The unpenalised estimate, ~115 EPG
#              per mated female, is consistent with a maximum of ~200 EPG per
#              female (Truscott et al., 2016; Coffeng et al., 2015) reduced by
#              density-dependent fecundity (z = 0.95; Anderson et al., 2014)
#              at the fitted burdens: implied average 96-148 EPG.
#     delta  : Beta(66.88, 11.8), mean 0.85, sd 0.04, 95% in [0.76, 0.92];
#              sd matched to the uncertainty in the egg reduction rate of
#              single-dose albendazole against hookworm, 89.6% (81.9% to 97.3%)
#              (Moser et al., 2017, BMJ 358:j4307), mean lowered for incomplete
#              coverage and for mating
#     kappa  : log(kappa) ~ N(log 5, 1), weak, 95% in about [0.7, 35] years
#
# Requires RiskMapNTDtest with mating:
#   remotes::install_github("giorgistat/RiskMapNTDtest")
# =============================================================================
rm(list = ls())
set.seed(12345)
library(sf)
library(RiskMapNTDtest)

# -----------------------------------------------------------------------------
# Choose what to run
# -----------------------------------------------------------------------------
run_penalised <- TRUE   # VARIANT A: nu estimated with a penalty
run_fixed     <- FALSE  # VARIANT B: nu fixed (switch on if wanted)
nu_fixed      <- 0.8    # value used in VARIANT B (Truscott et al., 2019)

# Penalty on nu: log(nu) ~ N(nu_mean, nu_sd^2).
#   nu_mean = log(0.8): aggregation of egg output given mated females,
#   k_e = 0.8, in Truscott et al. (2019, Parasit Vectors 12:442, Table 1 and
#   Text S2), following de Vlas et al. (1992).
#   nu_sd = 0.5 -> about 95% of the penalty mass for nu in [0.3, 2.1]
nu_mean <- log(0.8)
nu_sd   <- 0.5

# Optional penalty on alpha (rho in the package): log(rho) ~ N(rho_mean, rho_sd^2).
#   Not used in this run: with mating, alpha is identified by the data, and the
#   unpenalised estimate is consistent with the hookworm literature (see header).
rho_mean <- log(200)
rho_sd   <- 0.5

# Which alpha settings to run: penalised ("rho200") and/or unpenalised ("rhofree")
run_rho_penalty    <- FALSE
run_rho_no_penalty <- TRUE

# Penalties on the MDA parameters.
#   delta: informative, from drug efficacy. Albendazole against hookworm has an
#     egg reduction rate of 89.6% (81.9% to 97.3%) (Moser et al., 2017). The
#     mean is set slightly lower, at 0.85, because delta also reflects
#     incomplete coverage, and mated females fall faster than females; the sd,
#     0.04, matches the uncertainty in the egg reduction rate.
#     Beta(66.88, 11.8): mean 0.85, sd 0.04, 95% in [0.76, 0.92].
#   kappa: weak, log(kappa) ~ N(log 5, 1), 95% in about [0.7, 35] years.
#   Earlier runs: with Beta(2, 2), delta = 0.986 and kappa = 4.3; with
#   Beta(21.25, 3.75), delta = 0.973 and kappa = 4.5 after one iteration.
#   With survey and MDA times known only as calendar years, the data identify
#   delta and kappa mainly through their combination.
delta_a    <- 66.88
delta_b    <- 11.8
kappa_mean <- log(5)
kappa_sd   <- 1
run_label <- "mdastrong_final_"
warm_file <- "fit_sth_mating_nu_pen_mdastrong_rhofree_6.rds"

n_iter  <- 1            # MCML iterations to run in this job
i_start <- 1            # first iteration number; > 1 continues from fit_..._<i_start-1>.rds
n_samp  <- 10000         # Stan samples per iteration (more = less Monte Carlo noise)

# =============================================================================
# 1. DATA
# =============================================================================
sth <- read.csv("sth_ken_pi_sw.csv")
sth <- sth[complete.cases(sth[, c("longitude", "latitude", "hkepg")]), ]
sth <- st_as_sf(sth, coords = c("longitude", "latitude"), crs = 4326)
data_utm <- propose_utm(sth)
sth <- st_transform(sth, crs = data_utm)
sth$year <- as.numeric(substr(sth$surveydate, 7, 10))
sth$x    <- st_coordinates(sth)[, 1]
sth$y    <- st_coordinates(sth)[, 2]

# Standardisation factor (duplicate Kato-Katz) and raw egg counts
sth$v   <- 12
print(table(sth$hkepg %% sth$v))       # non-zero = EPG not a multiple of 12
sth$raw <- round(sth$hkepg / sth$v)

# =============================================================================
# 2. MDA DATA AND INTERVENTION MATRIX
# =============================================================================
mda_data_sf <- st_read("KenyaCoverage_TotalMDA.shp", quiet = TRUE)
mda_data_sf <- st_transform(mda_data_sf, crs = data_utm)
cov_columns <- names(mda_data_sf)[grepl("^cov", names(mda_data_sf), ignore.case = TRUE)]
mda_times   <- sort(as.numeric(sub("cov", "", tolower(cov_columns)))) + 2000

unique_coords <- unique(data.frame(x = sth$x, y = sth$y))
unique_locs   <- st_as_sf(unique_coords, coords = c("x", "y"), crs = data_utm)
joined        <- st_drop_geometry(st_join(unique_locs, mda_data_sf,
                                          join = st_intersects, left = TRUE))
int_unique    <- ifelse(as.matrix(joined[, cov_columns, drop = FALSE]) > 0, 1L, 0L)
int_unique[is.na(int_unique)] <- 0L
key_u        <- paste(unique_coords$x, unique_coords$y, sep = "_")
key_obs      <- paste(sth$x, sth$y, sep = "_")
intervention <- int_unique[match(key_obs, key_u), , drop = FALSE]

# =============================================================================
# 3. STARTING VALUES: warm start from warm_file if available, otherwise from
#    the last exact fit without mating, otherwise from the earliest DSGM fit
# =============================================================================
prev_runs <- list.files(pattern = "^fit_sth_exact_nu_pen_rho200_[0-9]+\\.rds$")
if (length(prev_runs) > 0) {
  last <- prev_runs[which.max(as.integer(gsub("\\D", "", sub("rho200", "", prev_runs))))]
  par0 <- readRDS(last)$model_params
  message("Warm start from ", last)
} else {
  par0 <- readRDS("fit_sth_dsgm.rds")$model_params
  message("Warm start from fit_sth_dsgm.rds")
}
if (file.exists(warm_file)) {
  par0 <- readRDS(warm_file)$model_params
  message("Warm start from ", warm_file)
}
if (is.null(par0$omega1)) par0$omega1 <- 0.5
if (is.null(par0$nu))     par0$nu     <- 0.8

# Start delta inside the bulk of its penalty (the warm start has 0.973)
par0$alpha_W <- min(par0$alpha_W, 0.88)

# Alpha settings to loop over; the tag is added to output file names, so
# earlier runs are not overwritten
rho_settings <- list()
if (run_rho_penalty)    rho_settings$rho200  <- TRUE
if (run_rho_no_penalty) rho_settings$rhofree <- FALSE

# Penalty list for a given alpha setting (with or without the nu penalty)
make_pen <- function(use_rho_penalty, with_nu_penalty) {
  penalty_to_dsgm(make_penalty(
    alpha_a    = delta_a, alpha_b = delta_b,
    gamma_type = "lognormal",
    gamma_mean = kappa_mean, gamma_sd = kappa_sd,
    nu_mean    = if (with_nu_penalty) nu_mean else NULL,
    nu_sd      = if (with_nu_penalty) nu_sd   else NULL,
    rho_type   = if (use_rho_penalty) "lognormal" else NULL,
    rho_mean   = if (use_rho_penalty) rho_mean    else NULL,
    rho_sd     = if (use_rho_penalty) rho_sd      else NULL
  ))
}

fits <- list()

# =============================================================================
# 4. FITTING FUNCTION (MCML iterations with warm starts)
# =============================================================================
fit_nu <- function(par_start, penalty, fix_nu, tag) {
  par_i <- par_start
  prev  <- sprintf("fit_sth_mating_%s_%d.rds", tag, i_start - 1)
  if (i_start > 1 && file.exists(prev)) {
    par_i <- readRDS(prev)$model_params
    message("Continuing ", tag, " from ", prev)
  }
  for (i in i_start:(i_start + n_iter - 1)) {
    message(sprintf("\n===== %s: iteration %d of %d =====", tag, i, i_start + n_iter - 1))
    fit_i <- dsgm(
      raw ~ gp(sf),
      data             = sth,
      std_factor       = v,
      time             = year,
      mda_times        = mda_times,
      int_mat          = intervention,
      penalty          = penalty,
      intensity_family = "exact",
      mating           = TRUE,
      p_f              = 0.5,
      vary_k           = TRUE,
      omega1_start     = 0.5,
      egg_overdisp     = TRUE,
      fix_nu           = fix_nu,
      w_max            = NULL,         # chosen from the data at each iteration
      par0             = par_i,
      n_samples        = n_samp,
      n_warmup         = 1000,
      n_chains         = 1,
      adapt_delta      = 0.9,
      messages         = TRUE
    )
    par_i <- fit_i$model_params
    saveRDS(fit_i, sprintf("fit_sth_mating_%s_%d.rds", tag, i))
    message(sprintf("  w_max used: %d", fit_i$w_max))
    print(unlist(coef(fit_i)))
  }
  fit_i
}

# =============================================================================
# 5A. nu ESTIMATED with a log-normal penalty centred at 0.8
# =============================================================================
if (run_penalised) {
  for (rt in names(rho_settings)) {
    tag <- paste0("nu_pen_", run_label, rt)
    fits[[tag]] <- fit_nu(par0, make_pen(rho_settings[[rt]], TRUE),
                          fix_nu = NULL, tag = tag)
    print(summary(fits[[tag]]))
  }
}

# =============================================================================
# 5B. nu FIXED at nu_fixed
# =============================================================================
if (run_fixed) {
  par0_B    <- par0
  par0_B$nu <- nu_fixed
  for (rt in names(rho_settings)) {
    tag <- paste0(sprintf("nu_fix%g_", nu_fixed), run_label, rt)
    fits[[tag]] <- fit_nu(par0_B, make_pen(rho_settings[[rt]], FALSE),
                          fix_nu = nu_fixed, tag = tag)
    print(summary(fits[[tag]]))
  }
}

# =============================================================================
# 6. SIDE-BY-SIDE COMPARISON OF THE FINAL ITERATIONS
# =============================================================================
if (length(fits) > 0) {
  comp <- sapply(fits, function(f) unlist(coef(f)))
  comp <- rbind(comp, "alpha*exp(beta0)" =
                  comp["rho", ] * exp(comp["beta.(Intercept)", ]))
  print(round(comp, 3))
  saveRDS(comp, paste0("comparison_mating_", run_label, "nu_rho.rds"))
}
