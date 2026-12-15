rm(list = ls())
library(MASS)
library(sf)
library(RiskMap)

age_col <- "age"
age_min <- 5;  age_max <- 14
min_pos <- 5                                # minimum positives per survey

# =============================================================================
# 1. LOAD AND PREPARE DATA (children aged 5-14, as in the model fits)
# =============================================================================
sth <- read.csv("sth_ken_pi_sw.csv")
sth <- sth[complete.cases(sth[, c("longitude", "latitude", "hkepg")]), ]
sth$age <- as.numeric(sth[[age_col]])
sth <- sth[!is.na(sth$age) & sth$age >= age_min & sth$age <= age_max, ]

sth <- st_as_sf(sth, coords = c("longitude", "latitude"), crs = 4326)
data_utm <- propose_utm(sth)
sth <- st_transform(sth, crs = data_utm)
sth$year <- as.numeric(substr(sth$surveydate, 7, 10))
sth$x    <- st_coordinates(sth)[, 1]
sth$y    <- st_coordinates(sth)[, 2]
sth$raw  <- round(sth$hkepg / 12)          # raw egg counts, duplicate Kato-Katz

sth_df <- st_drop_geometry(sth)

# =============================================================================
# 2. NEGATIVE BINOMIAL FIT FOR EACH SURVEY (location x year)
#    Surveys with at least min_pos positives and two zeros, so that the
#    aggregation parameter can be estimated reliably
# =============================================================================
surveys <- split(sth_df, list(sth_df$x, sth_df$y, sth_df$year), drop = TRUE)

results <- lapply(surveys, function(g) {
  y <- g$raw
  n <- length(y)
  if (n < 10 || sum(y > 0) < min_pos || sum(y == 0) < 2) return(NULL)
  fit <- tryCatch(fitdistr(y, "negative binomial"), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  data.frame(n = n, mean_epg = 12 * mean(y), prev = mean(y > 0),
             omega = unname(fit$estimate["size"]),
             omega_se = unname(fit$sd["size"]))
})
results_df <- do.call(rbind, Filter(Negate(is.null), results))
message(sprintf("%d of %d surveys with at least %d positives and a negative binomial fit",
                nrow(results_df), length(surveys), min_pos))

# =============================================================================
# 3. PLOT
# =============================================================================
fit_lm <- lm(log(omega) ~ log(mean_epg), data = results_df)
print(summary(fit_lm)$coefficients)

pdf("agg_vs_mean.pdf", width = 8, height = 8)
plot(log(results_df$mean_epg), log(results_df$omega),
     xlab = "Mean eggs per gram (log scale)",
     ylab = "Aggregation parameter (log scale)",
     pch  = 20,
     cex  = sqrt(results_df$n) / max(sqrt(results_df$n)) * 2)
abline(fit_lm, col = "red")
dev.off()
