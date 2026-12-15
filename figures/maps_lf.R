# =============================================================================
# Predictive maps for the lymphatic filariasis application, with national
# borders, a scale bar and a north arrow.
#
#   Plotting only. It reads the posterior means already saved by lf_full.R in
#   lf_map_values_vol.rds, so nothing is refitted and nothing is re-simulated.
#   Grid points outside the four countries are dropped, the borders are drawn
#   over the surfaces, and a scale bar and north arrow are added.
#
#   The scale bar is drawn by hand rather than with ggspatial, because these
#   coordinates are in kilometres and ggspatial::annotation_scale assumes
#   metres. The bar is measured directly off the coordinates, so its length is
#   correct by construction.
#
#   Borders come from borders_file if you set it, otherwise from the
#   rnaturalearth package. Set borders_file to a shapefile or GeoPackage of
#   admin level 0 boundaries if that package is unavailable, or if you already
#   have the polygons used for the published maps.
# =============================================================================
rm(list = ls())
library(sf)
library(ggplot2)

## ---- settings ---------------------------------------------------------------
f_map        <- "lf_map_values_vol.rds"   # written by lf_full.R
f_fit        <- "lf_fit_pois_vol.rds"     # read only to recover the CRS
borders_file <- NULL                      # optional path to admin 0 boundaries
countries    <- c("Benin", "Burkina Faso", "Ghana", "Togo")
map_crs      <- NULL                      # set only if f_fit is unavailable
grid_res     <- 10                        # grid spacing, in CRS units
clip_to_land <- TRUE                      # drop grid points outside the borders
out_pdf      <- "pred_maps_lf_vol.pdf"
pdf_width    <- 12       # larger page, so each panel is larger
pdf_height   <- 11.5
bar_x_frac   <- 0.015    # scale bar inset from the left edge, as a fraction
bar_y_frac   <- 0.04     # of the width and height of the plotted grid
title_size   <- 15       # panel title size in points
top_space    <- 12       # space above each panel title, in points. Increasing
# this shrinks the map slightly, since coord_sf holds
# the aspect ratio fixed

## ---- inputs -----------------------------------------------------------------
if (!file.exists(f_map))
  stop("Cannot find ", f_map, ". Run lf_full.R with make_maps = TRUE first.",
       call. = FALSE)
map_df <- readRDS(f_map)
if (!all(c("X", "Y", "mf", "ict", "worm") %in% names(map_df)))
  stop(f_map, " does not have the expected columns.", call. = FALSE)
if (is.null(map_df$diff)) map_df$diff <- map_df$ict - map_df$mf

crs_map <- if (!is.null(map_crs)) {
  st_crs(map_crs)
} else {
  if (!file.exists(f_fit))
    stop("Cannot recover the coordinate reference system. Either keep ", f_fit,
         " alongside ", f_map, " or set map_crs in the settings.", call. = FALSE)
  st_crs(readRDS(f_fit)$data_sf)
}
cat("Grid points:", nrow(map_df), "\n")
cat("CRS units:", crs_map$units, "\n")

## ---- national borders -------------------------------------------------------
get_borders <- function() {
  if (!is.null(borders_file)) {
    b  <- st_read(borders_file, quiet = TRUE)
    nm <- intersect(c("NAME", "name", "NAME_0", "ADMIN", "admin", "COUNTRY",
                      "SOVEREIGNT"), names(b))
    if (length(nm)) b <- b[tolower(b[[nm[1]]]) %in% tolower(countries), ]
    return(b)
  }
  if (requireNamespace("rnaturalearth", quietly = TRUE))
    return(rnaturalearth::ne_countries(country = countries, scale = "medium",
                                       returnclass = "sf"))
  stop("No source of national borders. Either install rnaturalearth, with\n",
       "  install.packages(c(\"rnaturalearth\", \"rnaturalearthdata\"))\n",
       "or set borders_file to a shapefile or GeoPackage of admin 0 ",
       "boundaries.", call. = FALSE)
}
bord <- st_transform(st_make_valid(get_borders()), crs_map)
cat("Border polygons:", nrow(bord), "\n")

## ---- clip the grid to land --------------------------------------------------
if (clip_to_land) {
  pts     <- st_as_sf(map_df, coords = c("X", "Y"), crs = crs_map,
                      remove = FALSE)
  on_land <- lengths(st_intersects(pts, st_union(bord))) > 0
  cat("Grid points inside the borders:", sum(on_land), "of", nrow(map_df), "\n")
  map_df  <- map_df[on_land, ]
  if (nrow(map_df) == 0)
    stop("Clipping removed every grid point, so the borders and the grid are ",
         "probably in different places. Check that borders_file covers the ",
         "study region.", call. = FALSE)
}

## ---- scale bar and north arrow ----------------------------------------------
## Both are placed from the extent of the plotted grid, so they stay sensible
## whatever that extent is. The bar length is the roundest value below a quarter
## of the width of the map. Everything is drawn with annotate, so no layer maps
## the fill aesthetic and the surface keeps the only fill scale.
bb      <- c(xmin = min(map_df$X), xmax = max(map_df$X),
             ymin = min(map_df$Y), ymax = max(map_df$Y))
w       <- unname(bb["xmax"] - bb["xmin"])
h       <- unname(bb["ymax"] - bb["ymin"])
cand    <- c(25, 50, 100, 150, 200, 250, 500, 1000)
bar_len <- if (any(cand <= 0.25 * w)) max(cand[cand <= 0.25 * w]) else cand[1]

scale_bar <- function() {
  x0 <- unname(bb["xmin"]) + bar_x_frac * w
  y0 <- unname(bb["ymin"]) + bar_y_frac * h
  th <- 0.012 * h
  list(
    ## Translucent backing, so the bar reads on both the dark and the light
    ## colour scales.
    annotate("rect", xmin = x0 - 0.012 * w, xmax = x0 + bar_len + 0.012 * w,
             ymin = y0 - 0.022 * h, ymax = y0 + 3.4 * th,
             fill = "white", alpha = 0.75, colour = NA),
    annotate("rect", xmin = x0, xmax = x0 + bar_len / 2,
             ymin = y0, ymax = y0 + th,
             fill = "grey15", colour = "grey15", linewidth = 0.25),
    annotate("rect", xmin = x0 + bar_len / 2, xmax = x0 + bar_len,
             ymin = y0, ymax = y0 + th,
             fill = "white", colour = "grey15", linewidth = 0.25),
    annotate("text", x = x0 + bar_len / 2, y = y0 + 2.1 * th,
             label = paste(bar_len, "km"), size = 3, colour = "grey15")
  )
}

north_arrow <- function() {
  if (requireNamespace("ggspatial", quietly = TRUE))
    return(list(ggspatial::annotation_north_arrow(
      location = "tr", which_north = "grid",
      height = unit(0.9, "cm"), width = unit(0.9, "cm"),
      style = ggspatial::north_arrow_minimal())))
  ## Hand drawn fallback, a filled triangle with an N above it.
  xc <- unname(bb["xmax"]) - 0.08 * w
  yb <- unname(bb["ymax"]) - 0.19 * h
  list(
    annotate("rect", xmin = xc - 0.045 * w, xmax = xc + 0.045 * w,
             ymin = yb - 0.025 * h, ymax = yb + 0.175 * h,
             fill = "white", alpha = 0.75, colour = NA),
    annotate("polygon", x = xc + c(-0.02 * w, 0.02 * w, 0),
             y = yb + c(0, 0, 0.085 * h), fill = "grey15", colour = "grey15"),
    annotate("text", x = xc, y = yb + 0.13 * h, label = "N",
             size = 3.4, fontface = "bold", colour = "grey15")
  )
}

## ---- panels ------------------------------------------------------------------
## geom_tile rather than geom_raster, because clipping to the borders leaves a
## grid with holes that geom_raster will not accept.
mk_map <- function(z, title, lims = NULL, pal = "viridis") {
  ## Each tile is outlined in its own colour. Adjacent tiles in a vector PDF
  ## are antialiased against the background and leave thin white seams, and
  ## drawing the outline from the same scale as the fill covers them exactly,
  ## without the colour shift that an oversized tile would cause.
  scales <- if (identical(pal, "viridis"))
    list(scale_fill_viridis_c(name = "", limits = lims),
         scale_colour_viridis_c(limits = lims, guide = "none"))
  else
    list(scale_fill_distiller(name = "", palette = "YlOrRd", direction = 1,
                              limits = lims),
         scale_colour_distiller(palette = "YlOrRd", direction = 1,
                                limits = lims, guide = "none"))
  ggplot() +
    geom_tile(data = map_df,
              aes(X, Y, fill = .data[[z]], colour = .data[[z]]),
              width = grid_res, height = grid_res, linewidth = 0.3) +
    scales +
    geom_sf(data = bord, fill = NA, colour = "grey20", linewidth = 0.35) +
    scale_bar() +
    north_arrow() +
    coord_sf(crs = crs_map, datum = NA, expand = FALSE) +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(axis.text = element_blank(), panel.grid = element_blank(),
          plot.title = element_text(size = title_size, hjust = 0.5,
                                    margin = margin(b = 6)),
          legend.key.height = unit(1.1, "cm"),
          legend.key.width  = unit(0.32, "cm"),
          legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(0.15, "cm"),
          plot.margin = margin(top_space, 1, 1, 1))
}

pl   <- range(c(map_df$mf, map_df$ict), na.rm = TRUE)
maps <- list(
  mk_map("mf",   "MF prevalence",    pl),
  mk_map("ict",  "ICT prevalence",   pl),
  mk_map("diff", "ICT minus MF"),
  mk_map("worm", "Mean worm burden", pal = "heat"))

pdf(out_pdf, width = pdf_width, height = pdf_height)
if (requireNamespace("gridExtra", quietly = TRUE)) {
  gridExtra::grid.arrange(grobs = maps, ncol = 2, padding = unit(0.2, "line"))
} else {
  for (g in maps) print(g)
}
invisible(dev.off())

cat("\nWritten:", out_pdf, "\n")
cat("Scale bar:", bar_len, "km\n")
cat("\nSurfaces over the plotted grid:\n")
print(summary(map_df[, c("mf", "ict", "diff", "worm")]))
