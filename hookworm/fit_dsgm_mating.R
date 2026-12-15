# =============================================================================
# FIT DSGM WITH MATING, EGG-OUTPUT OVERDISPERSION (nu) AND THE EXACT LIKELIHOOD
#   mating = TRUE: eggs come from mated females only (a host's females are
#   mated if it harbours at least one male; p_f = 0.5), as in Section 4.
#   intensity_family = "exact": a positive count has the model's own
#   distribution, P(C = c) = sum_w P(W = w) NB2(c; (rho / v) w, nu), not the
#   moment-matched shifted NegBin2 used in fit_dsgm_v2.R.
#   Y | W ~ NB2((rho / v) W, nu): Gamma(nu, mean 1) multiplier on egg output,
#   coefficient of variation 1 / sqrt(nu); nu -> Inf is the Poisson model.
#
#   VARIANT A: nu estimated with a log-normal penalty centred at nu = 0.8
#   VARIANT B: nu fixed at a given value
#   Each variant is fitted WITH and WITHOUT the penalty on alpha (rho), to show
#   how much of the estimate of alpha comes from the data and how much from
#   the penalty.
#
# Requires RiskMapNTDtest with mating (the "mating" PR, then main):
#   remotes::install_github("giorgistat/RiskMapNTDtest")
#   then devtools::document() in your local copy, to update the help pages
# =============================================================================
rm(list = ls())
set.seed(12345)
library(sf)
library(RiskMapNTDtest)

# -----------------------------------------------------------------------------
# Choose what to run
# -----------------------------------------------------------------------------
run_penalised <- TRUE   # VARIANT A
run_fixed     <- FALSE  # VARIANT B (switch on if wanted)
nu_fixed      <- 0.8    # value used in VARIANT B (Truscott et al., 2019)

# Penalty on nu: log(nu) ~ N(nu_mean, nu_sd^2), on the log scale.
#   nu_mean = log(0.8): aggregation of egg output given fertilized females,
#   k_e = 0.8, in Truscott et al. (2019, Parasit Vectors 12:442, Table 1 and
#   Text S2), following de Vlas et al. (1992); hookworm, Kenya, duplicate
#   Kato-Katz, same raw-count scale as here.
#   nu_sd = 0.5 -> about 95% of the penalty mass for nu in [0.3, 2.1]
nu_mean <- log(0.8)
nu_sd   <- 0.5

# Penalty on alpha (rho in the package), to help separate it from the
# intercept: log(rho) ~ N(rho_mean, rho_sd^2), on the log scale.
#   Only female worms lay eggs: W_f | W ~ Bin(W, p_f) gives W_f ~ NB(p_f mu, omega),
#   so the fitted model is in terms of FEMALE worms: rho = EPG per female worm,
#   and exp(beta0 + S) is the mean number of females (total = females / p_f,
#   with p_f = 0.5 for a 1:1 sex ratio).
#   lambda = 200 EPG per female worm without density dependence
#   (Truscott et al., 2016, Table 1); burdens here are low, so density-dependent
#   fecundity is negligible and alpha_0 = 200.
#   rho_sd = 0.5 -> 95% of penalty mass in about [75, 530]
rho_mean <- log(200)
rho_sd   <- 0.5

# Which alpha settings to run: penalised ("rho200") and/or unpenalised ("rhofree")
run_rho_penalty    <- TRUE
run_rho_no_penalty <- TRUE

n_iter  <- 5          # MCML iterations (refit from the previous estimates)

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
# 3. STARTING VALUES: first iteration of the earlier nu run if available,
#    otherwise the previous Poisson-egg fit (nu starts at 0.8)
# =============================================================================
# warm start: last exact fit without mating (alpha penalised), if available
prev_runs <- list.files(pattern = "^fit_sth_exact_nu_pen_rho200_[0-9]+\\.rds$")
if (length(prev_runs) > 0) {
  last <- prev_runs[which.max(as.integer(gsub("\\D", "", sub("rho200", "", prev_runs))))]
  par0 <- readRDS(last)$model_params
  message("Warm start from ", last)
} else {
  par0 <- readRDS("fit_sth_dsgm.rds")$model_params
  message("Warm start from fit_sth_dsgm.rds")
}
if (is.null(par0$omega1)) par0$omega1 <- 0.5
if (is.null(par0$nu))     par0$nu     <- 0.8

# Alpha settings to loop over; the tag is added to output file names, so
# earlier runs are not overwritten
rho_settings <- list()
if (run_rho_penalty)    rho_settings$rho200  <- TRUE
if (run_rho_no_penalty) rho_settings$rhofree <- FALSE

# Penalty list for a given alpha setting (with or without the nu penalty)
make_pen <- function(use_rho_penalty, with_nu_penalty) {
  penalty_to_dsgm(make_penalty(
    alpha_a    = 27 * 3, alpha_b = 9 * 3,
    gamma_type = "lognormal",
    gamma_mean = log(10), gamma_sd = 0.2,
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
  for (i in seq_len(n_iter)) {
    message(sprintf("\n===== %s: iteration %d of %d =====", tag, i, n_iter))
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
      n_samples        = 1000,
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
    tag <- paste0("nu_pen_", rt)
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
    tag <- paste0(sprintf("nu_fix%g_", nu_fixed), rt)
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
  saveRDS(comp, "comparison_mating_nu_rho.rds")
}
