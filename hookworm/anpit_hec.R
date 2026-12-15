rm(list = ls())
library(RiskMapNTDtest)

fit_dsgm <- readRDS("fit_sth_mating_nu_pen_age514_rhofree_6.rds")

# 20% of the 145 locations per test set (29), at least 5 km apart
anpit_hk <-
  assess_pp(list(DSGM_hk = fit_dsgm),
            method   = "regularized",
            n_size   = 29,
            min_dist = 5,
            iter     = 1)
saveRDS(anpit_hk, file = "anpit_hk_one_age514.rds")

anpit_hk_mult <-
  assess_pp(list(DSGM_hk = fit_dsgm),
            method   = "regularized",
            n_size   = 29,
            min_dist = 5,
            iter     = 10)
saveRDS(anpit_hk_mult, file = "anpit_hk_mult_age514.rds")
