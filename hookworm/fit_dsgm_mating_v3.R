# =============================================================================
# FIT DSGM, SCHOOL-AGE CHILDREN (5-14 YEARS), NO SURVEY-LEVEL EFFECT
#
#   Same model as the "mdastrong_" run (mating, nu, exact likelihood, strong
#   penalty on delta, alpha free):
#     log mu_ij = d(x_i)' beta + S(x_i) + log MDA_i(t_i).
#   Data restricted to children aged 5 to 14 years (target population).
# =============================================================================
rm(list = ls())
set.seed(12345)
library(sf)
library(RiskMapNTDtest)

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
nu_mean    <- log(0.8); nu_sd <- 0.5          # nu penalty (Truscott et al., 2019)
delta_a    <- 66.88;    delta_b <- 11.8       # delta ~ Beta: mean .85, 95% [0.76, 0.92] (Moser et al., 2017)
kappa_mean <- log(5);   kappa_sd <- 1         # log(kappa) ~ N(log 5, 1)

age_col   <- "age"                            # age variable in the csv
age_min   <- 5;  age_max <- 14                # school-age children

run_label <- "age514_"
warm_file <- "fit_sth_mating_nu_pen_mdastrong_rhofree_6.rds"   # warm start (all ages)
n_iter    <- 6         # MCML iterations in this job
i_start   <- 1         # > 1 continues from fit_..._<i_start - 1>.rds
n_samp    <- 2000      # Stan samples per iteration

# =============================================================================
# 1. DATA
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
sth$x    <- st_coordinates(sth)[, 1]
sth$y    <- st_coordinates(sth)[, 2]
sth$v    <- 12                                # duplicate Kato-Katz
sth$raw  <- round(sth$hkepg / sth$v)          # raw egg counts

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

n_surv <- nrow(unique(data.frame(x = sth$x, y = sth$y, year = sth$year)))
message(sprintf("%d children, %d locations, %d surveys", nrow(sth), nrow(unique_coords), n_surv))

# =============================================================================
# 3. STARTING VALUES AND PENALTY
# =============================================================================
par0 <- readRDS(warm_file)$model_params
message("Warm start from ", warm_file)
par0$alpha_W <- min(par0$alpha_W, 0.88)

pen <- penalty_to_dsgm(make_penalty(
  alpha_a = delta_a, alpha_b = delta_b,
  gamma_type = "lognormal", gamma_mean = kappa_mean, gamma_sd = kappa_sd,
  nu_mean = nu_mean, nu_sd = nu_sd))

tag  <- paste0("nu_pen_", run_label, "rhofree")
prev <- sprintf("fit_sth_mating_%s_%d.rds", tag, i_start - 1)
if (i_start > 1 && file.exists(prev)) {
  par0 <- readRDS(prev)$model_params
  message("Continuing from ", prev)
}

# =============================================================================
# 4. MCML ITERATIONS
# =============================================================================
par_i <- par0
for (i in i_start:(i_start + n_iter - 1)) {
  message(sprintf("\n===== %s: iteration %d of %d =====", tag, i, i_start + n_iter - 1))
  fit_i <- dsgm(
    raw ~ gp(sf),
    data             = sth,
    std_factor       = v,
    time             = year,
    mda_times        = mda_times,
    int_mat          = intervention,
    penalty          = pen,
    intensity_family = "exact",
    mating           = TRUE,
    p_f              = 0.5,
    vary_k           = TRUE,
    omega1_start     = 0.5,
    egg_overdisp     = TRUE,
    w_max            = NULL,
    par0             = par_i,
    n_samples        = n_samp,
    n_warmup         = 1000,
    n_chains         = 1,
    adapt_delta      = 0.9,
    messages         = TRUE
  )
  par_i <- fit_i$model_params
  saveRDS(fit_i, sprintf("fit_sth_mating_%s_%d.rds", tag, i))
  print(round(unlist(par_i), 4))
}
print(summary(fit_i))

est <- sapply(i_start:(i_start + n_iter - 1), function(i)
  unlist(readRDS(sprintf("fit_sth_mating_%s_%d.rds", tag, i))$model_params))
colnames(est) <- paste0("it", i_start:(i_start + n_iter - 1))
print(round(est, 3))
saveRDS(est, paste0("trace_", tag, ".rds"))
