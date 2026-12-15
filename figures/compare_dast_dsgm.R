library(terra)
library(sf)
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(metR)
library(RiskMap)
library(rgeoboundaries)

# =============================================================================
# 0. MAP FURNITURE SETTINGS (borders, scale bar, north arrow)
# =============================================================================
map_epsg     <- 32736      # CRS of the prediction grid
## Same boundaries as the motivating-examples figure: geoBoundaries adm1
## counties, restricted to the south west Kenya study area.
sw_kenya <- c("Bungoma", "Kakamega", "Busia", "Vihiga", "Kericho",
              "Kisumu", "Bomet", "Kisii", "Nyamira",
              "Homa Bay", "Migori")
bar_x_frac   <- 0.04       # scale bar inset, as a fraction of the map extent
bar_y_frac   <- 0.05

# =============================================================================
# 1. LOAD SAVED FITS / PREDICTIONS
# =============================================================================
fit_dsgm <- readRDS("hookworm/Data/fit_sth_dsgm.rds")

pred_prev_dsgm      <- readRDS("hookworm/Data/pred_prev_dsgm.rds")       # DSGM: any (target$prevalence)
pred_intensity_dsgm <- readRDS("hookworm/Data/pred_intensity_dsgm.rds")  # DSGM: light/moderate/heavy
pred_prev_dast      <- readRDS("hookworm/Data/pred_prev_dast.rds")       # DAST: list(any, light, moderate, heavy)

grid_pred <- readRDS("hookworm/Data/ken_grid_pred.rds")

# =============================================================================
# 2. GRID COORDINATES AND HELPER TO BUILD A PLOTTING DATA FRAME
# =============================================================================
if (inherits(grid_pred, "sf")) {
  grid_xy <- st_coordinates(grid_pred)
} else {
  grid_xy <- as.matrix(grid_pred[, c("x", "y")])
}

make_df <- function(mean_vals) {
  r  <- rast(cbind(grid_xy, mean_vals), type = "xyz", crs = "EPSG:32736")
  df <- as.data.frame(r, xy = TRUE)
  names(df)[3] <- "prevalence"
  df$prevalence <- df$prevalence * 100
  df
}

# DSGM: any / light / moderate / heavy
df_dsgm_any      <- make_df(pred_prev_dsgm$target$prevalence$mean)
df_dsgm_light    <- make_df(pred_intensity_dsgm$target$light_prev$mean)
df_dsgm_moderate <- make_df(pred_intensity_dsgm$target$moderate_prev$mean)
df_dsgm_heavy     <- make_df(pred_intensity_dsgm$target$high_prev$mean)

# DAST: any / light / moderate / heavy
df_dast_any      <- make_df(pred_prev_dast$any$target$prevalence$mean)
df_dast_light    <- make_df(pred_prev_dast$light$target$prevalence$mean)
df_dast_moderate <- make_df(pred_prev_dast$moderate$target$prevalence$mean)
df_dast_heavy     <- make_df(pred_prev_dast$high$target$prevalence$mean)

# =============================================================================
# 2b. MAP FURNITURE
#     Borders are drawn as a path rather than with geom_sf, so that
#     geom_raster and coord_equal can be kept exactly as before. The scale bar
#     is measured off the grid coordinates, so it is correct whatever the CRS
#     units, and is drawn with annotate so that no layer maps the fill
#     aesthetic and the surfaces keep the only fill scale.
# =============================================================================
crs_map   <- st_crs(map_epsg)
unit_km   <- switch(crs_map$units, "m" = 1000, "km" = 1,
                    stop("Unexpected CRS units: ", crs_map$units, call. = FALSE))

## Boundaries. A local copy is used if present, so that this figure and the
## motivating-examples figure are drawn from exactly the same object and
## neither depends on the network. Otherwise rgeoboundaries is tried, and if
## its zip handling fails, which it does when geoBoundaries renames files, the
## GeoJSON is fetched straight from their API.
f_bound <- "hookworm/Data/kenya_adm1.gpkg"

get_kenya <- function() {
  if (file.exists(f_bound)) {
    cat("reading", f_bound, "\n")
    return(st_read(f_bound, quiet = TRUE))
  }
  k <- try(rgeoboundaries::geoboundaries(country = "Kenya", adm_lvl = "adm1"),
           silent = TRUE)
  if (!inherits(k, "try-error")) return(k)
  message("rgeoboundaries failed, fetching the GeoJSON from the API instead.")
  if (!requireNamespace("jsonlite", quietly = TRUE))
    stop("Install jsonlite, or set f_bound to a local boundary file.",
         call. = FALSE)
  u <- jsonlite::fromJSON(
    "https://www.geoboundaries.org/api/current/gbOpen/KEN/ADM1/")$gjDownloadURL
  st_read(u, quiet = TRUE)
}

kenya <- get_kenya()
nm_col <- intersect(c("shapeName", "NAME_1", "name"), names(kenya))[1]
if (is.na(nm_col))
  stop("No county name column found. Names available are: ",
       paste(names(kenya), collapse = ", "), call. = FALSE)
if (!file.exists(f_bound))
  try(st_write(kenya, f_bound, quiet = TRUE), silent = TRUE)

kenya <- st_transform(st_make_valid(kenya), crs_map)
bord  <- kenya[kenya[[nm_col]] %in% sw_kenya, ]
if (nrow(bord) == 0)
  stop("None of the county names in sw_kenya matched. Names available are: ",
       paste(sort(kenya[[nm_col]]), collapse = ", "), call. = FALSE)
cat("Counties drawn:", nrow(bord), "of", length(sw_kenya), "requested\n")

bord_cs <- st_coordinates(st_cast(st_geometry(bord), "MULTILINESTRING"))
bord_df <- data.frame(x = bord_cs[, "X"], y = bord_cs[, "Y"],
                      grp = interaction(bord_cs[, "L1"], bord_cs[, "L2"],
                                        drop = TRUE))

bb <- c(xmin = min(grid_xy[, 1]), xmax = max(grid_xy[, 1]),
        ymin = min(grid_xy[, 2]), ymax = max(grid_xy[, 2]))
w  <- unname(bb["xmax"] - bb["xmin"])
h  <- unname(bb["ymax"] - bb["ymin"])
cand   <- c(10, 25, 50, 100, 150, 200, 250, 500)
bar_km <- if (any(cand * unit_km <= 0.25 * w)) {
  max(cand[cand * unit_km <= 0.25 * w])
} else {
  cand[1]
}
bar_len <- bar_km * unit_km

border_layer <- function()
  geom_path(data = bord_df, aes(x, y, group = grp), inherit.aes = FALSE,
            colour = "grey20", linewidth = 0.35)

scale_bar <- function() {
  x0 <- unname(bb["xmin"]) + bar_x_frac * w
  y0 <- unname(bb["ymin"]) + bar_y_frac * h
  th <- 0.012 * h
  list(
    # translucent backing, so the bar reads over the dark end of the palette
    annotate("rect", xmin = x0 - 0.012 * w, xmax = x0 + bar_len + 0.012 * w,
             ymin = y0 - 0.022 * h, ymax = y0 + 3.4 * th,
             fill = "white", alpha = 0.75, colour = NA),
    annotate("rect", xmin = x0, xmax = x0 + bar_len / 2, ymin = y0,
             ymax = y0 + th, fill = "grey15", colour = "grey15",
             linewidth = 0.25),
    annotate("rect", xmin = x0 + bar_len / 2, xmax = x0 + bar_len, ymin = y0,
             ymax = y0 + th, fill = "white", colour = "grey15",
             linewidth = 0.25),
    annotate("text", x = x0 + bar_len / 2, y = y0 + 2.1 * th,
             label = paste(bar_km, "km"), size = 3, colour = "grey15"))
}

north_arrow <- function() {
  xc <- unname(bb["xmax"]) - 0.08 * w
  yb <- unname(bb["ymax"]) - 0.19 * h
  list(
    annotate("rect", xmin = xc - 0.045 * w, xmax = xc + 0.045 * w,
             ymin = yb - 0.025 * h, ymax = yb + 0.175 * h,
             fill = "white", alpha = 0.75, colour = NA),
    annotate("polygon", x = xc + c(-0.02 * w, 0.02 * w, 0),
             y = yb + c(0, 0, 0.085 * h), fill = "grey15", colour = "grey15"),
    annotate("text", x = xc, y = yb + 0.13 * h, label = "N", size = 3.4,
             fontface = "bold", colour = "grey15"))
}

# =============================================================================
# 3. PER-BAND COLOUR SCALE (DSGM + DAST share a scale within each band,
#    but the scale range adapts separately per band)
# =============================================================================
zlim_any      <- range(c(df_dsgm_any$prevalence,      df_dast_any$prevalence),      na.rm = TRUE)
zlim_light    <- range(c(df_dsgm_light$prevalence,    df_dast_light$prevalence),    na.rm = TRUE)
zlim_moderate <- range(c(df_dsgm_moderate$prevalence, df_dast_moderate$prevalence), na.rm = TRUE)
zlim_heavy     <- range(c(df_dsgm_heavy$prevalence,     df_dast_heavy$prevalence),     na.rm = TRUE)

# =============================================================================
# 4. SHARED THEME
# =============================================================================
theme_map <- theme_bw(base_size = 11) +
  theme(panel.grid   = element_blank(),
        legend.position = "right",
        axis.text    = element_blank(),
        axis.ticks   = element_blank(),
        plot.title   = element_text(size = 13, hjust = 0.5, margin = margin(b = 3)),
        plot.margin  = margin(2, 1, 2, 1),
        legend.title = element_text(size = 12),
        legend.text  = element_text(size = 11))

# =============================================================================
# 5. PANEL BUILDER (takes the band-specific colour limits)
# =============================================================================
make_panel <- function(df, title, zlim) {
  ggplot() +
    geom_raster(data = df, aes(x, y, fill = prevalence)) +
    scale_fill_gradientn(
      colours = brewer.pal(9, "YlOrRd"),
      limits  = zlim,
      name    = "Prev. (%)"
    ) +
    border_layer() +
    scale_bar() +
    north_arrow() +
    scale_x_continuous(expand = expansion(0)) +
    scale_y_continuous(expand = expansion(0)) +
    coord_equal(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")]) +
    labs(title = title, x = NULL, y = NULL) +
    theme_map
}

# =============================================================================
# 6. BUILD ALL 8 PANELS (rows: any / light / moderate / heavy;
#    left column: DSGM, right column: DAST)
# =============================================================================
p_dsgm_any      <- make_panel(df_dsgm_any,      "DSGM — any intensity",      zlim_any)
p_dast_any      <- make_panel(df_dast_any,      "DAST — any intensity",      zlim_any)
p_dsgm_light    <- make_panel(df_dsgm_light,    "DSGM — light intensity",    zlim_light)
p_dast_light    <- make_panel(df_dast_light,    "DAST — light intensity",    zlim_light)
p_dsgm_moderate <- make_panel(df_dsgm_moderate, "DSGM — moderate intensity", zlim_moderate)
p_dast_moderate <- make_panel(df_dast_moderate, "DAST — moderate intensity", zlim_moderate)
p_dsgm_heavy     <- make_panel(df_dsgm_heavy,     "DSGM — heavy intensity",     zlim_heavy)
p_dast_heavy     <- make_panel(df_dast_heavy,     "DAST — heavy intensity",     zlim_heavy)

# =============================================================================
# 7. BUILD EACH DSGM/DAST PAIR AS ITS OWN UNIT.
#    Each pair shares a legend (band-specific colour scale).
# =============================================================================
make_pair <- function(dsgm_panel, dast_panel) {
  pair <- (dsgm_panel | dast_panel) +
    plot_layout(guides = "collect") &
    theme(legend.position = "right")
  wrap_elements(full = pair)
}

pair_any      <- make_pair(p_dsgm_any,      p_dast_any)
pair_light    <- make_pair(p_dsgm_light,    p_dast_light)
pair_moderate <- make_pair(p_dsgm_moderate, p_dast_moderate)
pair_heavy     <- make_pair(p_dsgm_heavy,     p_dast_heavy)

# =============================================================================
# 8. COMBINE — 2 rows x 2 pair-columns (any & light on row 1;
#    moderate & heavy on row 2).
# =============================================================================
fig <- (pair_any | pair_light) / (pair_moderate | pair_heavy)

fig

# =============================================================================
# 9. SIZE OUTPUT TO MATCH THE DATA'S ASPECT RATIO (avoids blank margins left
#    by coord_equal() when the canvas doesn't match the true extent shape)
# =============================================================================
data_asp   <- diff(range(grid_xy[, 2])) / diff(range(grid_xy[, 1]))  # height / width
panel_w    <- 4    # inches per map panel (excluding legend)
legend_w   <- 1    # inches reserved for each pair's legend
fig_width  <- 2 * (2 * panel_w + legend_w)
fig_height <- 2 * panel_w * data_asp

ggsave("dsgm_dast_comparison_bands.png", fig, width = fig_width, height = fig_height, dpi = 900)
ggsave("dsgm_dast_comparison_bands.pdf", fig, width = fig_width, height = fig_height, device = cairo_pdf)

cat("Scale bar:", bar_km, "km\n")
