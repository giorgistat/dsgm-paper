# =============================================================================
# CALIBRATION FIGURES FOR THE DSGM (children aged 5-14)
#   hk_anpit.pdf : AnPIT curve for the positive counts, averaged over 10 test sets
#   hk_zero.pdf  : observed against predicted prevalence by held-out location,
#                  coloured by test set
# =============================================================================
rm(list = ls())
library(RiskMapNTDtest)
library(ggplot2)

anpit <- readRDS("anpit_hk_mult_age514.rds")

# -----------------------------------------------------------------------------
# 1. AnPIT for the positive counts
# -----------------------------------------------------------------------------
p_anpit <- plot_AnPIT(anpit, mode = "average", which = "conditional") +
  ggtitle("") + xlab("u") + ylab("AnPIT(u)")

pdf("hk_anpit.pdf")
print(p_anpit,mode = "all")
dev.off()

# -----------------------------------------------------------------------------
# 2. Observed against predicted prevalence by held-out location
#    pos_cal holds, for each test set, the observed indicator Y > 0, the
#    predicted P(Y > 0) and a location identifier for each held-out child
# -----------------------------------------------------------------------------
pc <- anpit$model[[1]]$pos_cal
loc_df <- do.call(rbind, lapply(seq_along(pc), function(i) {
  d <- data.frame(obs = pc[[i]]$obs_ind, pred = pc[[i]]$pred_prob,
                  loc = pc[[i]]$loc_id)
  out <- aggregate(cbind(obs, pred) ~ loc, data = d, FUN = mean)
  out$test_set <- factor(i)
  out
}))

lim <- c(0, max(c(loc_df$obs, loc_df$pred)) * 1.05)
p_zero <- ggplot(loc_df, aes(pred, obs, colour = test_set)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "red") +
  geom_point(alpha = 0.8) +
  coord_cartesian(xlim = lim, ylim = lim) +
  labs(x = "Predicted hookworm prevalence", y = "Empirical hookworm prevalence",
       colour = "Test set") +
  theme_minimal() +
  theme(axis.title = element_text(size = 16), axis.text = element_text(size = 13))

pdf("hk_zero.pdf")
print(p_zero)
dev.off()
