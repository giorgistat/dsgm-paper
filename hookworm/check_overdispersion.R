# =============================================================================
# SELF-CONTAINED CHECK: does the fitted DSGM reproduce the share of low
# positive hookworm egg counts (1-2 raw eggs)?
# Needs only: sth_ken_pi_sw.csv and fit_sth_std_vary_k_10.rds in the working dir
# =============================================================================
rm(list = ls())
library(RiskMapNTDtest)

# -----------------------------------------------------------------------------
# 1. DATA
# -----------------------------------------------------------------------------
sth <- read.csv("sth_ken_pi_sw.csv")
sth <- sth[complete.cases(sth[, c("longitude", "latitude", "hkepg")]), ]
sth$year <- as.numeric(substr(sth$surveydate, 7, 10))
sth$v    <- 12

cat("EPG remainders mod 12 (non-zero = not a multiple of 12, will be rounded):\n")
print(table(sth$hkepg %% sth$v))
sth$raw <- round(sth$hkepg / sth$v)

# survey id = location x year
sth$sid <- paste(sth$longitude, sth$latitude, sth$year)

# -----------------------------------------------------------------------------
# 2. FITTED PARAMETERS (names as returned by coef() for a dsgm fit)
# -----------------------------------------------------------------------------
fit <- readRDS("fit_sth_std_vary_k_10.rds")
cf  <- coef(fit)
rho <- cf[["rho"]]      # alpha: EPG per worm
om0 <- cf[["k"]]        # omega_0
xi  <- cf[["omega1"]]   # xi
stopifnot(length(rho) == 1, length(om0) == 1, length(xi) == 1)
cat("\nalpha =", rho, " omega_0 =", om0, " xi =", xi, "\n")

# -----------------------------------------------------------------------------
# 3. OBSERVED
# -----------------------------------------------------------------------------
pos <- sth$raw[sth$raw > 0]
cat("\nChildren:", nrow(sth), " Positive:", length(pos), "\n")

# -----------------------------------------------------------------------------
# 4. MODEL-IMPLIED (exact likelihood, no shifted-NB approximation)
#    Per survey, mu_s = mean(raw_s) / alpha_s since E(Y) = alpha_s * mu.
#    nu = Inf : current model, Y | W ~ Poisson(alpha_s W)
#    nu = 1   : with Gamma multiplier, Y | W ~ NB(alpha_s W, nu)
# -----------------------------------------------------------------------------
ymax <- 100
w    <- 0:600

expected_counts <- function(nu) {
  exp_y <- numeric(ymax + 1)                 # expected n. children with y = 0..ymax
  for (s in split(sth, sth$sid)) {
    a_s <- rho / s$v[1]
    mu  <- mean(s$raw) / a_s
    if (mu <= 0) { exp_y[1] <- exp_y[1] + nrow(s); next }
    om  <- om0 * mu^xi
    pw  <- dnbinom(w, size = om, mu = mu)
    lam <- a_s * w
    py  <- sapply(0:ymax, function(y) {
      cond <- if (is.infinite(nu)) dpois(y, lam) else dnbinom(y, size = nu, mu = lam)
      sum(pw * cond)
    })
    exp_y <- exp_y + nrow(s) * py
  }
  exp_y
}

e_pois <- expected_counts(Inf)
e_nb1  <- expected_counts(1)

n_all     <- nrow(sth)
n_pos_obs <- length(pos)
share12   <- function(e) sum(e[2:3]) / (n_all - e[1])
scale_pos <- function(e) e[-1] / (n_all - e[1]) * n_pos_obs

tab <- data.frame(
  eggs      = 1:ymax,
  observed  = sapply(1:ymax, function(y) sum(pos == y)),
  model     = round(scale_pos(e_pois), 1),
  model_nu1 = round(scale_pos(e_nb1), 1)
)
print(tab)

cat("\nShare of positives with 1-2 eggs\n")
cat("  observed         :", round(mean(pos %in% 1:2), 3), "\n")
cat("  current model    :", round(share12(e_pois), 3), "\n")
cat("  model with nu = 1:", round(share12(e_nb1), 3), "\n")

# -----------------------------------------------------------------------------
# 5. PLOT: observed vs expected, raw counts 1..20
# -----------------------------------------------------------------------------
matplot(1:ymax, cbind(tab$observed, tab$model, tab$model_nu1),
        type = c("h", "b", "b"), pch = c(NA, 16, 17), lty = 1, lwd = c(6, 1, 1),
        col = c("grey70", "black", "red"),
        xlab = "Raw egg count (sum of two smears)", ylab = "Number of children",
        main = "Positive hookworm counts: observed vs model")
legend("topright", c("Observed", "Current model (Poisson)", "With nu = 1"),
       col = c("grey70", "black", "red"), lwd = c(6, 1, 1), pch = c(NA, 16, 17),
       bty = "n")
