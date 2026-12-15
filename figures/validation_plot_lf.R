
cv_pois <- readRDS("cv_lf_pois.rds")

p_anpit <- plot_AnPIT(cv_pois, mode = "average")
p_anpit <- p_anpit + ggplot2::ggtitle("") +
  ggplot2::ylab("AnPIT(u)") +
  ggplot2::xlab("u")

pdf("anpit_lf.pdf", width = 8, height = 8)
p_anpit
dev.off()
