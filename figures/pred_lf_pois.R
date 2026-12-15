rm(list = ls())
library(RiskMapNTDtest)
library(rgeoboundaries)
library(sf)

fit <- readRDS("lf_fit_pois.rds")
lf  <- fit$data_sf

class(fit) <- "RiskMapNTDtest"
stopifnot(identical(fit$worm_family, "poisson"))

# Option 3 — use rnaturalearth which has pre-aligned borders
library(rnaturalearth)
wa_sf <- ne_countries(
  country = c("Togo", "Benin", "Ghana", "Burkina Faso"),
  scale   = "medium",
  returnclass = "sf"
)
wa_sf        <- st_transform(wa_sf, crs = st_crs(fit$data_sf))
study_region <- st_as_sf(st_union(wa_sf) |> st_make_valid())

# -----------------------------------------------------------------------------
# 2. Prediction grid
# -----------------------------------------------------------------------------
study_region <- st_transform(study_region, crs = 3857)
grid_pred <- create_grid(study_region, spat_res = 20)   # 10 km spacing

# -----------------------------------------------------------------------------
# 3. Predict spatial random effects over the grid
# -----------------------------------------------------------------------------
pred_grid <- pred_over_grid(
  fit,
  grid_pred   = grid_pred,
  control_sim = set_control_sim(n_sim = 1000, burnin = 200)
)

# -----------------------------------------------------------------------------
# 4. Predictive targets
#    pred_target_grid() only ships built-in f_target defaults for the STH
#    (sth_model) branch -- lf_mdiag has no default f_target list, so it must
#    be supplied explicitly here. Under worm_family = "poisson", k -> Inf and
#    the exact omega -> infinity limit is used instead of the Negative
#    Binomial expression (which would evaluate to NaN, i.e. Inf/Inf).
# -----------------------------------------------------------------------------
rho_hat <- coef(fit)$rho
gs      <- fit$gamma_sens

f_target_pois <- list(
  mf_prevalence = function(lp) {
    mu_W <- exp(lp)
    1 - exp(-mu_W * (1 - exp(-rho_hat)))
  },
  antigen_prevalence = function(lp) {
    mu_W <- exp(lp)
    gs * (1 - exp(-mu_W))
  },
  worm_burden = function(lp) {
    exp(lp)
  }
)

pred_target <- pred_target_grid(pred_grid, f_target = f_target_pois)

plot(pred_target, "mf_prevalence", "mean")
plot(pred_target, "antigen_prevalence", "mean")
plot(pred_target, "worm_burden", "mean")
