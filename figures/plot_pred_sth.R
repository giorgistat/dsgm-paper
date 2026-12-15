# =============================================================================
# DSGM AND DAST PREDICTION MAPS, CHILDREN AGED 5-14
#   Rows: any / light / moderate / heavy intensity. Each DSGM/DAST pair shares
#   a colour scale. If the DAST predictions are not available yet, the figure
#   shows the DSGM maps only.
# =============================================================================
rm(list = ls())
library(terra)
library(sf)
library(ggplot2)
library(patchwork)
library(RColorBrewer)

classes <- c("any", "light", "moderate", "heavy")
labels  <- c(any = "any intensity", light = "light intensity",
             moderate = "moderate intensity", heavy = "heavy intensity")

# =============================================================================
# 1. PREDICTED MEANS (the prediction files are large: keep only the means)
# =============================================================================
grid_pred <- readRDS("ken_grid_pred.rds")
grid_xy <- if (inherits(grid_pred, "sf")) st_coordinates(grid_pred) else
  as.matrix(grid_pred[, c("x", "y")])

p_dsgm <- readRDS("pred_classes_dsgm_age514.rds")
mean_dsgm <- sapply(classes, function(o) p_dsgm$target[[o]]$mean)
rm(p_dsgm); invisible(gc())
saveRDS(mean_dsgm, "pred_classes_dsgm_age514_means.rds")   # small file for later use

dast_files <- sprintf("pred_prev_dast_%s_age514.rds", classes)
has_dast   <- all(file.exists(dast_files))
if (has_dast) {
  mean_dast <- sapply(seq_along(classes), function(i)
    readRDS(dast_files[i])$target$prevalence$mean)
  colnames(mean_dast) <- classes
} else message("DAST predictions not found: plotting the DSGM maps only")

make_df <- function(vals) {
  r  <- rast(cbind(grid_xy, vals), type = "xyz", crs = "EPSG:32736")
  df <- as.data.frame(r, xy = TRUE)
  names(df)[3] <- "prevalence"
  df$prevalence <- 100 * df$prevalence
  df
}

# =============================================================================
# 2. PANELS
# =============================================================================
theme_map <- theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(), legend.position = "right",
        axis.text = element_blank(), axis.ticks = element_blank(),
        plot.title = element_text(size = 13, hjust = 0.5, margin = margin(b = 3)),
        plot.margin = margin(2, 1, 2, 1),
        legend.title = element_text(size = 12), legend.text = element_text(size = 11))

make_panel <- function(df, title, zlim) {
  ggplot() +
    geom_raster(data = df, aes(x, y, fill = prevalence)) +
    scale_fill_gradientn(colours = brewer.pal(9, "YlOrRd"), limits = zlim,
                         name = "Prev. (%)") +
    scale_x_continuous(expand = expansion(0)) +
    scale_y_continuous(expand = expansion(0)) +
    coord_equal() + labs(title = title, x = NULL, y = NULL) + theme_map
}

pairs <- lapply(classes, function(o) {
  df_s <- make_df(mean_dsgm[, o])
  if (has_dast) {
    df_a <- make_df(mean_dast[, o])
    zlim <- range(c(df_s$prevalence, df_a$prevalence), na.rm = TRUE)
    pr <- (make_panel(df_s, paste("DSGM —", labels[o]), zlim) |
             make_panel(df_a, paste("DAST —", labels[o]), zlim)) +
      plot_layout(guides = "collect") & theme(legend.position = "right")
    wrap_elements(full = pr)
  } else {
    make_panel(df_s, paste("DSGM —", labels[o]), range(df_s$prevalence, na.rm = TRUE))
  }
})

fig <- (pairs[[1]] | pairs[[2]]) / (pairs[[3]] | pairs[[4]])

# =============================================================================
# 3. SAVE, SIZED TO THE ASPECT RATIO OF THE STUDY AREA
# =============================================================================
data_asp   <- diff(range(grid_xy[, 2])) / diff(range(grid_xy[, 1]))
panel_w    <- 4
legend_w   <- 1
n_per_pair <- if (has_dast) 2 else 1
fig_width  <- 2 * (n_per_pair * panel_w + legend_w)
fig_height <- 2 * panel_w * data_asp

out <- if (has_dast) "dsgm_dast_comparison" else "dsgm_classes_age514"
ggsave(paste0(out, ".png"), fig, width = fig_width, height = fig_height, dpi = 600)
ggsave(paste0(out, ".pdf"), fig, width = fig_width, height = fig_height, device = cairo_pdf)
