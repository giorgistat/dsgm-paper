# =============================================================================
# FIT SCRIPT FOR DAST (prevalence only), SCHOOL-AGE CHILDREN (5-14 YEARS)
#   Four dichotomised outcomes: ANY / LIGHT / MODERATE / HEAVY intensity
#   Penalties on the MDA parameters as for the DSGM:
#     delta ~ Beta(66.88, 11.8): mean 0.85, sd 0.04, 95% in [0.76, 0.92]
#             (egg reduction rate of albendazole, Moser et al. 2017)
#     log(kappa) ~ N(log 5, 1): weak, 95% in about [0.7, 35] years
# =============================================================================
rm(list = ls())
set.seed(12345)
library(sf)
library(RiskMapNTDtest)

age_col <- "age"                  # age variable in the csv
age_min <- 5;  age_max <- 14      # school-age children
run_label <- "age514"             # added to output file names
n_iter  <- 3                      # MCML iterations per outcome

# =============================================================================
# 1. LOAD AND PREPARE DATA
# =============================================================================
sth <- read.csv("sth_ken_pi_sw.csv")
sth <- sth[complete.cases(sth[, c("longitude", "latitude", "hkepg")]), ]
n_all <- nrow(sth)
sth$age <- as.numeric(sth[[age_col]])
sth <- sth[!is.na(sth$age) & sth$age >= age_min & sth$age <= age_max, ]
message(sprintf("Age restriction %d-%d: kept %d of %d children (%.1f%%)",
                age_min, age_max, nrow(sth), n_all, 100 * nrow(sth) / n_all))

sth <- st_as_sf(sth, coords = c("longitude", "latitude"), crs = 4326)
data_utm <- propose_utm(sth)
sth <- st_transform(sth, crs = data_utm)
sth$year <- as.numeric(substr(sth$surveydate, 7, 10))

# Dichotomise EPG (duplicate Kato-Katz, values are multiples of 12) into
# four binary outcomes using WHO hookworm intensity cut-offs snapped
# to the nearest achievable multiple of 12:
#   any      : EPG > 0
#   light    : 12   <= EPG <= 1992  (WHO 1-1999)
#   moderate : 2004 <= EPG <= 3996  (WHO 2000-3999)
#   heavy    : EPG >= 4008          (WHO >= 4000)
sth$hkw_pos   <- as.integer(sth$hkepg > 0)
sth$hkw_light <- as.integer(sth$hkepg >= 12   & sth$hkepg <= 1992)
sth$hkw_mod   <- as.integer(sth$hkepg >= 2004 & sth$hkepg <= 3996)
sth$hkw_high  <- as.integer(sth$hkepg >= 4008)

sth$x <- st_coordinates(sth)[, 1]
sth$y <- st_coordinates(sth)[, 2]

# MDA data
mda_data_sf <- st_read("KenyaCoverage_TotalMDA.shp", quiet = TRUE)
mda_data_sf <- st_transform(mda_data_sf, crs = data_utm)
cov_columns <- names(mda_data_sf)[grepl("^cov", names(mda_data_sf), ignore.case = TRUE)]
mda_times   <- sort(as.numeric(sub("cov", "", tolower(cov_columns)))) + 2000

# =============================================================================
# 2. AGGREGATE OUTCOMES BY SURVEY (location x year)
# =============================================================================
sth_df  <- st_drop_geometry(sth)
sth_agg <- aggregate(
  cbind(hkw_pos, hkw_light, hkw_mod, hkw_high, hkw_den = 1) ~ x + y + year,
  data = sth_df, FUN = sum
)
names(sth_agg)[names(sth_agg) == "hkw_den"] <- "n_tested"
sth_agg <- st_as_sf(sth_agg, coords = c("x", "y"), crs = data_utm)
sth_agg$x <- st_coordinates(sth_agg)[, 1]
sth_agg$y <- st_coordinates(sth_agg)[, 2]
message(sprintf("%d surveys, %d children", nrow(sth_agg), sum(sth_agg$n_tested)))

# =============================================================================
# 3. INTERVENTION MATRIX (shared across outcomes)
# =============================================================================
unique_coords  <- unique(data.frame(x = sth_agg$x, y = sth_agg$y))
unique_locs_sf <- st_as_sf(unique_coords, coords = c("x", "y"), crs = data_utm)
spatial_join   <- st_join(unique_locs_sf, mda_data_sf, join = st_intersects, left = TRUE)
cov_matrix          <- as.matrix(st_drop_geometry(spatial_join)[, cov_columns, drop = FALSE])
intervention_unique <- ifelse(cov_matrix > 0, 1L, 0L)
intervention_unique[is.na(intervention_unique)] <- 0L

key_u <- paste(unique_coords$x, unique_coords$y, sep = "_")
key_s <- paste(sth_agg$x, sth_agg$y, sep = "_")
intervention_prev <- intervention_unique[match(key_s, key_u), , drop = FALSE]

# =============================================================================
# 4. PENALTY (same as the DSGM, shared across the four outcomes)
# =============================================================================
pen_prev <- make_penalty(
  alpha_a    = 66.88,
  alpha_b    = 11.8,
  gamma_type = "lognormal",
  gamma_mean = log(5),
  gamma_sd   = 1
)

# =============================================================================
# 5. ITERATIVE MCML FIT, LOOPED OVER OUTCOME
#    Warm start from the earlier all-ages fit of the same outcome if present
# =============================================================================
par_hat_start <- list(beta = -3.034348, sigma2 = 2.034045, phi = 29.486620,
                      gamma = 5, alpha = 0.85)

outcomes <- list(
  any      = list(col = "hkw_pos",   old = "fit_sth_prev_dast.rds"),
  light    = list(col = "hkw_light", old = "fit_sth_light_dast.rds"),
  moderate = list(col = "hkw_mod",   old = "fit_sth_mod_dast.rds"),
  high     = list(col = "hkw_high",  old = "fit_sth_high_dast.rds")
)

fits <- list()
for (outcome_name in names(outcomes)) {
  outcome_col <- outcomes[[outcome_name]]$col
  outfile     <- sprintf("fit_sth_%s_dast_%s.rds", outcome_name, run_label)
  cat(sprintf("\n=============================\nFitting DAST: outcome = %s (%s)\n=============================\n",
              outcome_name, outcome_col))

  sth_agg$n_pos <- sth_agg[[outcome_col]]
  par_hat_prev  <- par_hat_start
  if (file.exists(outcomes[[outcome_name]]$old)) {
    par_hat_prev <- as.list(coef(readRDS(outcomes[[outcome_name]]$old)))
    par_hat_prev$alpha <- min(par_hat_prev$alpha, 0.88)   # start inside the new penalty
    par_hat_prev$gamma <- min(par_hat_prev$gamma, 8)
    message("Warm start from ", outcomes[[outcome_name]]$old)
  }

  for (i in seq_len(n_iter)) {
    cat(sprintf("\n--- %s: iteration %d ---\n", outcome_name, i))
    fit_prev <- dast(
      n_pos ~ gp(),
      data        = sth_agg,
      den         = n_tested,
      time        = year,
      mda_times   = mda_times,
      int_mat     = intervention_prev,
      penalty     = penalty_to_dast(pen_prev),
      power_val   = 1,
      scale_to_km = TRUE,
      par0        = par_hat_prev,
      start_pars  = par_hat_prev
    )
    par_hat_prev <- as.list(coef(fit_prev))
    print(unlist(par_hat_prev))
  }

  saveRDS(fit_prev, outfile)
  fits[[outcome_name]] <- fit_prev
  cat(sprintf("\nDone: %s. Model saved to %s\n", outcome_name, outfile))
}

# Side-by-side estimates
comp <- sapply(fits, function(f) unlist(coef(f)))
print(round(comp, 3))
saveRDS(comp, sprintf("comparison_dast_%s.rds", run_label))
