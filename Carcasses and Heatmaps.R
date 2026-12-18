
# ============================================================
# WHITE RHINO POACHING:
# REVISED SPATIAL MAP VISUALISATION
#
# Pooled conditional logistic regression model, 2011-2017
#
# Uses the annual predictions already stored in poaching_maps.
# No model refitting or recalculation of predictions.
#
# MAIN MANUSCRIPT:
#   Seven annual relative-selection maps
#
# SUPPLEMENTARY INFORMATION:
#   Seven annual transformed 95% CI-width maps
#
# Additional outputs:
#   - Alternative colour palettes
#   - Alternative common classification methods
#   - Common percentile-stretched continuous maps
#   - Classification breaks and annual summaries
# ============================================================


# ============================================================
# 0. PACKAGES
# ============================================================


install.packages(c("ggplot2", "patchwork", "scales"))

library(survival)
library(raster)
library(terra)
library(sf)
library(sp)
library(ggplot2)
library(viridis)
library(gridExtra)
library(scales)
library(dplyr)
library(patchwork)
library(grid)

# ============================================================
# 1. SETTINGS AND INPUT CHECKS
# ============================================================

years <- 2011:2017

prediction_model <- m_interaction

# Use the Model 5 raster stack in the mapping script
raster_stack <- raster_stack_M5

required_objects <- c(
  "raster_stack",
  "Krugershape",
  "dw_pooled",
  "m_interaction"
)

missing_objects <- required_objects[
  !vapply(
    required_objects,
    exists,
    logical(1),
    inherits = TRUE
  )
]

if (length(missing_objects) > 0) {
  stop(
    paste(
      "The following objects are missing:",
      paste(missing_objects, collapse = ", "),
      "\nRun the raster preparation and new pooled model scripts first."
    )
  )
}

if (!inherits(raster_stack, "SpatRaster")) {
  stop("'raster_stack' must be a terra SpatRaster.")
}

if (!"Year" %in% names(dw_pooled)) {
  stop("'dw_pooled' must contain the factor variable 'Year'.")
}

if (!is.factor(dw_pooled$Year)) {
  stop("'dw_pooled$Year' must be a factor.")
}

if (!all(as.character(years) %in% levels(dw_pooled$Year))) {
  stop("The Year factor in dw_pooled does not contain all years 2011–2017.")
}

# ============================================================
# 2. CONSTRUCT THE PREDICTION GRID
# ============================================================

# ------------------------------------------------------------
# 2.1 Identify the raster layers required for prediction
# ------------------------------------------------------------

prediction_layers <- c(
  "distRivers_12",
  "distRoads_both",
  "elevation",
  "slope",
  "WnoPdist",
  "WPdist",
  "Sdist",
  paste0("EVI_", years)
)

missing_layers <- setdiff(
  prediction_layers,
  names(raster_stack)
)

if (length(missing_layers) > 0) {
  stop(
    paste(
      "Missing raster layers:",
      paste(missing_layers, collapse = ", ")
    )
  )
}

# ------------------------------------------------------------
# 2.2 Select the required layers
# ------------------------------------------------------------

prediction_stack <- raster_stack[[prediction_layers]]

# ------------------------------------------------------------
# 2.3 Convert raster layers into a prediction data frame
# ------------------------------------------------------------

grid_df_raw <- terra::as.data.frame(
  prediction_stack,
  xy = TRUE,
  na.rm = FALSE
)

cat("\nPrediction grid dimensions:\n")

cat(
  nrow(grid_df_raw),
  "cells x",
  ncol(grid_df_raw),
  "columns\n"
)

cat("\nPrediction grid variables:\n")
print(names(grid_df_raw))

# ------------------------------------------------------------
# 2.4 Check spatial reference systems
# ------------------------------------------------------------

cat("\nRaster CRS:\n")
print(terra::crs(prediction_stack))

cat("\nKNP boundary CRS:\n")
print(sf::st_crs(Krugershape))

Krugershape_sp <- as(
  sf::st_transform(
    Krugershape,
    terra::crs(prediction_stack)
  ),
  "Spatial"
)

# ------------------------------------------------------------
# 2.5 Check prediction variables
# ------------------------------------------------------------

summary_variables <- c(
  "distRivers_12",
  "distRoads_both",
  "elevation",
  "slope",
  "WnoPdist",
  "WPdist",
  "Sdist"
)

cat("\nMissing values in prediction grid:\n")

print(
  colSums(is.na(grid_df_raw))
)

cat("\nPrediction grid summary:\n")

print(
  summary(
    grid_df_raw[, summary_variables, drop = FALSE]
  )
)

cat("\nAnnual EVI summaries:\n")

print(
  summary(
    grid_df_raw[
      ,
      paste0("EVI_", years),
      drop = FALSE
    ]
  )
)

# ============================================================
# 3. PREDICTION FUNCTION
# ============================================================

predict_poaching_map <- function(
    year,
    model,
    grid,
    polygon,
    model_data,
    prediction_crs
) {
  
  # ----------------------------------------------------------
  # 3.1 Prepare prediction data
  # ----------------------------------------------------------
  
  nd <- grid
  
  nd$Year <- factor(
    as.character(year),
    levels = levels(model_data$Year)
  )
  
  # Select the corresponding annual EVI layer
  
  evi_layer <- paste0("EVI_", year)
  
  if (!evi_layer %in% names(nd)) {
    stop(
      "Missing EVI layer for year ",
      year,
      ": ",
      evi_layer
    )
  }
  
  nd$EVI <- nd[[evi_layer]]
  

  
  required_vars <- c(
    "Year",
    "distRivers_12",
    "distRoads_both",
    "elevation",
    "WnoPdist",
    "WPdist",
    "Sdist",
    "slope",
    "EVI"
  )
  
  # Identify valid prediction cells
  
  valid <- complete.cases(
    nd[, required_vars, drop = FALSE]
  )
  
  numeric_vars <- setdiff(
    required_vars,
    "Year"
  )
  
  valid <- valid &
    apply(
      nd[, numeric_vars, drop = FALSE],
      1,
      function(x) all(is.finite(x))
    )
  
  cat(
    "\nYear:", year,
    "\nValid prediction cells:", sum(valid),
    "\nInvalid prediction cells:", sum(!valid),
    "\n"
  )
  
  if (sum(valid) == 0) {
    stop(
      paste("No valid prediction cells for", year)
    )
  }
  
  # Initialise prediction columns
  
  nd$lp <- NA_real_
  nd$lp_se <- NA_real_
  
  # ----------------------------------------------------------
  # 3.2 Predict linear predictor and standard errors
  # ----------------------------------------------------------
  
  pred <- predict(
    model,
    newdata = nd[valid, , drop = FALSE],
    type = "lp",
    se.fit = TRUE,
    reference = "zero"
  )
  
  nd$lp[valid] <- as.numeric(pred$fit)
  
  nd$lp_se[valid] <- as.numeric(pred$se.fit)
  
  # ----------------------------------------------------------
  # 3.3 Convert linear predictor into a raster
  # ----------------------------------------------------------
  
  r_lp <- raster::rasterFromXYZ(
    nd[, c("x", "y", "lp")],
    crs = prediction_crs
  )
  
  # Crop and mask to KNP
  
  r_lp_crop <- raster::crop(
    r_lp,
    polygon
  )
  
  r_lp_mask <- raster::mask(
    r_lp_crop,
    polygon
  )
  
  # ----------------------------------------------------------
  # 3.4 Calculate annual maximum LP within KNP
  # ----------------------------------------------------------
  
  lp_values <- raster::getValues(r_lp_mask)
  
  if (all(!is.finite(lp_values))) {
    stop(
      paste(
        "No valid linear predictor values within KNP for",
        year
      )
    )
  }
  
  max_lp <- max(
    lp_values,
    na.rm = TRUE
  )
  
  # ----------------------------------------------------------
  # 3.5 Identify the annual maximum-selection pixel
  # ----------------------------------------------------------
  
  max_cells <- which(
    is.finite(lp_values) &
      lp_values == max_lp
  )
  
  max_xy <- raster::xyFromCell(
    r_lp_mask,
    max_cells
  )
  
  max_point <- data.frame(
    x = max_xy[1, 1],
    y = max_xy[1, 2]
  )
  
  cat(
    "\nAnnual maximum pixel:",
    "\nYear:", year,
    "\nX:", max_point$x,
    "\nY:", max_point$y,
    "\nMaximum LP:", max_lp,
    "\n"
  )
  
  # ----------------------------------------------------------
  # 3.6 Relative selection scores
  # ----------------------------------------------------------
  
  nd$rel_sel <- exp(
    nd$lp - max_lp
  )
  
  # ----------------------------------------------------------
  # 3.7 Pointwise 95% confidence intervals on LP scale
  # ----------------------------------------------------------
  
  nd$lp_lower <- nd$lp - 1.96 * nd$lp_se
  
  nd$lp_upper <- nd$lp + 1.96 * nd$lp_se
  
  # ----------------------------------------------------------
  # 3.8 Transform confidence limits
  # ----------------------------------------------------------
  
  nd$rel_sel_lower <- exp(
    nd$lp_lower - max_lp
  )
  
  nd$rel_sel_upper <- exp(
    nd$lp_upper - max_lp
  )
  
  nd$rel_sel_ci_width <-
    nd$rel_sel_upper - nd$rel_sel_lower
  
  # ----------------------------------------------------------
  # 3.9 Diagnostics
  # ----------------------------------------------------------
  
  cat(
    "\nYear:", year,
    "\nMaximum LP within KNP:", max_lp,
    "\nMaximum relative selection:",
    max(nd$rel_sel, na.rm = TRUE),
    "\n"
  )
  
  # ----------------------------------------------------------
  # 3.10 Convert predictions to rasters
  # ----------------------------------------------------------
  
  r_sel <- raster::rasterFromXYZ(
    nd[, c("x", "y", "rel_sel")],
    crs = prediction_crs
  )
  
  r_ci <- raster::rasterFromXYZ(
    nd[, c("x", "y", "rel_sel_ci_width")],
    crs = prediction_crs
  )
  
  r_se <- raster::rasterFromXYZ(
    nd[, c("x", "y", "lp_se")],
    crs = prediction_crs
  )
  
  # ----------------------------------------------------------
  # 3.11 Crop and mask to KNP
  # ----------------------------------------------------------
  
  r_sel <- raster::mask(
    raster::crop(r_sel, polygon),
    polygon
  )
  
  r_ci <- raster::mask(
    raster::crop(r_ci, polygon),
    polygon
  )
  
  r_se <- raster::mask(
    raster::crop(r_se, polygon),
    polygon
  )
  
  # ----------------------------------------------------------
  # 3.12 Convert rasters to data frames
  # ----------------------------------------------------------
  
  sel_df <- as.data.frame(
    r_sel,
    xy = TRUE
  )
  
  ci_df <- as.data.frame(
    r_ci,
    xy = TRUE
  )
  
  se_df <- as.data.frame(
    r_se,
    xy = TRUE
  )
  
  names(sel_df)[3] <- "rel_sel"
  
  names(ci_df)[3] <- "rel_sel_ci_width"
  
  names(se_df)[3] <- "lp_se"
  
  # ----------------------------------------------------------
  # 3.13 Return results
  # ----------------------------------------------------------
  
  return(
    list(
      year = year,
      max_lp = max_lp,
      max_point = max_point,
      prediction = nd,
      selection_raster = r_sel,
      uncertainty_raster = r_ci,
      standard_error_raster = r_se,
      selection_df = sel_df,
      uncertainty_df = ci_df,
      standard_error_df = se_df
    )
  )
}

# ============================================================
# 4. GENERATE ANNUAL PREDICTIONS
# ============================================================

prediction_crs <- terra::crs(prediction_stack)

poaching_maps <- setNames(
  
  lapply(years, function(y) {
    
    predict_poaching_map(
      year = y,
      model = prediction_model,
      grid = grid_df_raw,
      polygon = Krugershape_sp,
      model_data = dw_pooled,
      prediction_crs = prediction_crs
    )
    
  }),
  
  as.character(years)
)

# Save the predictions generated using the new model

# saveRDS(
#   poaching_maps,
#   file = "poaching_maps_Model5.rds"
# )

# ============================================================
# 5. PACKAGES AND SETTINGS
# ============================================================

packages <- c(
  "ggplot2",
  "viridisLite",
  "classInt",
  "scales",
  "grid"
)

missing <- packages[
  !packages %in% installed.packages()[, 1]
]

if (length(missing) > 0) {
  install.packages(missing)
}

library(ggplot2)
library(viridisLite)
library(classInt)
library(scales)
library(grid)


years <- 2011:2017

# ------------------------------------------------------------
# USER SETTINGS
# ------------------------------------------------------------

# Number of discrete classes
n_classes <- 7

# Classification used for the final main-manuscript figure
# Options: "Equal", "Quantile", "Jenks", "Fisher"
final_method <- "Quantile"

# Palette used for the final figures
final_palette <- "YlOrRd"

# Use a cross to identify the annual maximum-selection pixel
show_maximum <- TRUE

# Number of columns in the annual figures
map_columns <- 3

# Common percentile limits for continuous maps
percentile_limits <- c(0.02, 0.98)

# Output directory
output_dir <- "Poaching_Heatmaps_Revised"

comparison_dir <- file.path(
  output_dir,
  "Classification_Comparisons"
)

palette_dir <- file.path(
  output_dir,
  "Palette_Comparisons"
)

supplementary_dir <- file.path(
  output_dir,
  "Supplementary_Uncertainty"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  comparison_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  palette_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  supplementary_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# MAP EXTENT
# ------------------------------------------------------------

map_xlim <- range(
  sf::st_bbox(Krugershape)[c("xmin", "xmax")]
)

map_ylim <- range(
  sf::st_bbox(Krugershape)[c("ymin", "ymax")]
)

# ============================================================
# 5. PREPARE OBSERVED WHITE RHINO CARCASS LOCATIONS
# ============================================================

# ------------------------------------------------------------
# 5.1 Read carcass shapefile
# ------------------------------------------------------------

carcass_file <- "rhino_dead_geo_krugerSouth_2007_to_2017.shp"

if (!exists("dead_white")) {
  
  if (!file.exists(carcass_file)) {
    stop("White rhino carcass shapefile not found.")
  }
  
  dead <- sf::st_read(
    carcass_file,
    quiet = TRUE
  )
  
  dead_white <- dead[
    dead$Species == "White",
  ]
}

# ------------------------------------------------------------
# 5.2 Correct YearDied
# ------------------------------------------------------------

dead_white$Year <- as.numeric(
  as.character(dead_white$Year)
)

dead_white$YearDied <- as.numeric(
  as.character(dead_white$YearDied)
)

replace_year <- is.na(dead_white$YearDied) |
  dead_white$YearDied == 0

dead_white$YearDied[replace_year] <-
  dead_white$Year[replace_year]

# ------------------------------------------------------------
# 5.3 Retain 2011-2017
# ------------------------------------------------------------

dead_white <- dead_white[
  !is.na(dead_white$YearDied) &
    dead_white$YearDied %in% years,
]

# ------------------------------------------------------------
# 5.4 Optional filtering by carcass method
# ------------------------------------------------------------

# Leave NULL if all retained white rhino records were
# included as observed events in the model.

included_methods <- NULL

if (!is.null(included_methods)) {
  
  if (!"Method" %in% names(dead_white)) {
    stop("Method variable not found in dead_white.")
  }
  
  dead_white <- dead_white[
    dead_white$Method %in% included_methods,
  ]
}

# ------------------------------------------------------------
# 5.5 Transform carcass locations to prediction CRS
# ------------------------------------------------------------

prediction_crs <- sf::st_crs(
  terra::crs(prediction_stack)
)

if (is.na(prediction_crs)) {
  stop("Prediction raster CRS is undefined.")
}

if (is.na(sf::st_crs(dead_white))) {
  stop("Carcass CRS is undefined.")
}

if (!isTRUE(sf::st_crs(dead_white) == prediction_crs)) {
  
  dead_white <- sf::st_transform(
    dead_white,
    prediction_crs
  )
}

# ------------------------------------------------------------
# 5.6 Extract carcass coordinates
# ------------------------------------------------------------

if (!all(
  as.character(sf::st_geometry_type(dead_white)) == "POINT"
)) {
  stop(
    "Expected POINT geometries in dead_white. ",
    "Inspect the geometry types before extracting coordinates."
  )
}

carcass_coordinates <- sf::st_coordinates(
  dead_white
)

if (nrow(carcass_coordinates) != nrow(dead_white)) {
  stop("Carcass coordinate extraction changed the number of records.")
}

carcass_df <- data.frame(
  x = carcass_coordinates[, 1],
  y = carcass_coordinates[, 2],
  Year = factor(
    dead_white$YearDied,
    levels = years
  )
)

# ------------------------------------------------------------
# 5.7 Annual carcass counts
# ------------------------------------------------------------

carcass_summary <- as.data.frame(
  table(carcass_df$Year)
)

names(carcass_summary) <- c(
  "Year",
  "N_carcasses"
)

cat("\nOBSERVED WHITE RHINO CARCASSES BY YEAR\n")

print(carcass_summary)

write.csv(
  carcass_summary,
  file.path(
    output_dir,
    "Annual_Observed_Carcass_Counts.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 6. CHECK AND EXTRACT ANNUAL PREDICTIONS
# ============================================================

if (!exists("poaching_maps")) {
  stop(
    "Object 'poaching_maps' not found. ",
    "Run the original prediction sections first."
  )
}

missing_years <- setdiff(
  as.character(years),
  names(poaching_maps)
)

if (length(missing_years) > 0) {
  stop(
    "Missing annual predictions: ",
    paste(missing_years, collapse = ", ")
  )
}


# ------------------------------------------------------------
# 6.1 Relative-selection scores
# ------------------------------------------------------------

selection_list <- lapply(years, function(y) {
  
  d <- poaching_maps[[as.character(y)]]$selection_df
  
  required <- c("x", "y", "rel_sel")
  
  if (!all(required %in% names(d))) {
    stop(
      "Missing selection variables for year ",
      y
    )
  }
  
  d <- d[, required]
  
  d$Year <- y
  
  d
  
})

selection_df <- do.call(
  rbind,
  selection_list
)

selection_df <- selection_df[
  is.finite(selection_df$rel_sel),
]

selection_df$Year <- factor(
  selection_df$Year,
  levels = years
)

names(selection_df)[
  names(selection_df) == "rel_sel"
] <- "Score"


# ------------------------------------------------------------
# 6.2 Transformed confidence-interval widths
# ------------------------------------------------------------

uncertainty_list <- lapply(years, function(y) {
  
  d <- poaching_maps[[as.character(y)]]$uncertainty_df
  
  required <- c("x", "y", "rel_sel_ci_width")
  
  if (!all(required %in% names(d))) {
    stop(
      "Missing uncertainty variables for year ",
      y
    )
  }
  
  d <- d[, required]
  
  d$Year <- y
  
  d
  
})

uncertainty_df <- do.call(
  rbind,
  uncertainty_list
)

uncertainty_df <- uncertainty_df[
  is.finite(uncertainty_df$rel_sel_ci_width),
]

uncertainty_df$Year <- factor(
  uncertainty_df$Year,
  levels = years
)

names(uncertainty_df)[
  names(uncertainty_df) == "rel_sel_ci_width"
] <- "CI_width"


# ------------------------------------------------------------
# 6.3 Annual maximum-selection locations
# ------------------------------------------------------------

maximum_df <- do.call(
  rbind,
  lapply(years, function(y) {
    
    p <- poaching_maps[[as.character(y)]]$max_point
    
    data.frame(
      x = p$x[1],
      y = p$y[1],
      Year = y
    )
    
  })
)

maximum_df$Year <- factor(
  maximum_df$Year,
  levels = years
)


# ------------------------------------------------------------
# 6.4 Basic numerical checks
# ------------------------------------------------------------

cat("\nRELATIVE-SELECTION SCORES\n")

print(
  summary(selection_df$Score)
)

cat("\nTRANSFORMED CI WIDTHS\n")

print(
  summary(uncertainty_df$CI_width)
)

cat("\nNumber of mapped cells by year:\n")

print(
  table(selection_df$Year)
)


# ============================================================
# 7. COMMON CLASSIFICATION BREAKS
# ============================================================

# All annual values are pooled before calculating breaks.
# Therefore, the same numerical breakpoints are applied
# to every year.


all_values <- selection_df$Score

all_values <- all_values[
  is.finite(all_values)
]

if (length(all_values) == 0) {
  stop("No finite relative-selection scores found.")
}

min_all <- min(all_values)

max_all <- max(all_values)


# ------------------------------------------------------------
# 7.1 Function to calculate common breaks
# ------------------------------------------------------------

make_common_breaks <- function(
    x,
    n = 7,
    method = "Quantile"
) {
  
  x <- x[is.finite(x)]
  
  if (length(unique(x)) < 2) {
    stop("Insufficient unique values for classification.")
  }
  
  n <- min(
    n,
    length(unique(x)) - 1
  )
  
  if (method == "Equal") {
    
    b <- seq(
      min(x),
      max(x),
      length.out = n + 1
    )
    
  } else if (method == "Quantile") {
    
    b <- quantile(
      x,
      probs = seq(0, 1, length.out = n + 1),
      na.rm = TRUE,
      names = FALSE
    )
    
  } else {
    
    # Sample values to make natural-break calculations
    # computationally manageable.
    
    set.seed(123)
    
    if (length(x) > 10000) {
      x_sample <- sample(x, 10000)
    } else {
      x_sample <- x
    }
    
    style <- if (method == "Jenks") {
      "jenks"
    } else if (method == "Fisher") {
      "fisher"
    } else {
      stop("Unknown classification method.")
    }
    
    b <- classInt::classIntervals(
      x_sample,
      n = n,
      style = style
    )$brks
    
  }
  
  # Ensure that the actual full data range is included.
  
  b[1] <- min(x)
  b[length(b)] <- max(x)
  
  # Remove duplicated breakpoints.
  # This can occur when many cells have identical values.
  
  b <- sort(unique(b))
  
  if (length(b) < 3) {
    stop(
      "Too few unique classification breaks for method: ",
      method
    )
  }
  
  b
}


# ------------------------------------------------------------
# 7.2 Calculate alternative common classifications
# ------------------------------------------------------------

common_breaks <- list(
  
  Equal = make_common_breaks(
    all_values,
    n_classes,
    "Equal"
  ),
  
  Quantile = make_common_breaks(
    all_values,
    n_classes,
    "Quantile"
  ),
  
  Jenks = make_common_breaks(
    all_values,
    n_classes,
    "Jenks"
  ),
  
  Fisher = make_common_breaks(
    all_values,
    n_classes,
    "Fisher"
  )
  
)


# ------------------------------------------------------------
# 7.3 Inspect classification breaks
# ------------------------------------------------------------

cat("\nCOMMON CLASSIFICATION BREAKS\n")

print(common_breaks)


# Save classification breaks

break_table <- do.call(
  rbind,
  lapply(names(common_breaks), function(nm) {
    
    data.frame(
      Method = nm,
      Class = seq_len(
        length(common_breaks[[nm]]) - 1
      ),
      Lower = head(common_breaks[[nm]], -1),
      Upper = tail(common_breaks[[nm]], -1)
    )
    
  })
)

# write.csv(
#   break_table,
#   file.path(
#     output_dir,
#     "Common_Classification_Breaks.csv"
#   ),
#   row.names = FALSE
# )


# ============================================================
# 8. COMMON CONTINUOUS COLOUR LIMITS
# ============================================================

# Calculate the common 2nd and 98th percentiles using
# values pooled across all seven years.
#
# Values outside these limits are displayed using the
# endpoint colours. The underlying predictions are unchanged.


common_limits <- quantile(
  all_values,
  probs = percentile_limits,
  na.rm = TRUE,
  names = FALSE
)

cat("\nCOMMON CONTINUOUS COLOUR LIMITS\n")

print(common_limits)


# ============================================================
# 9. MAP THEME AND PALETTES
# ============================================================

map_theme <- theme_void(base_size = 10) +
  theme(
    strip.text = element_text(
      face = "bold",
      size = 11
    ),
    panel.spacing = unit(0.5, "lines"),
    legend.position = "bottom",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    legend.ticks = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      face = "bold",
      size = 12,
      hjust = 0.5
    ),
    plot.background = element_rect(
      fill = "white",
      colour = NA
    )
  )


palette_list <- list(
  
  Viridis = viridisLite::viridis(100),
  
  Plasma = viridisLite::plasma(100),
  
  Inferno = viridisLite::inferno(100),
  
  Magma = viridisLite::magma(100),
  
  Cividis = viridisLite::cividis(100),
  
  YlOrRd = hcl.colors(
    100,
    "YlOrRd"
  )
  
)


# ============================================================
# 10. FUNCTION FOR CLASSIFIED ANNUAL MAPS
# ============================================================

annual_class_maps <- function(
    d,
    b,
    method = "Quantile",
    palette = "YlOrRd",
    add_maximum = TRUE
) {
  
  plot_data <- d
  
  plot_data$Class <- cut(
    plot_data$Score,
    breaks = b,
    include.lowest = TRUE,
    ordered_result = TRUE
  )
  
  cols <- hcl.colors(
    length(b) - 1,
    palette
  )
  
  p <- ggplot(
    plot_data,
    aes(
      x = x,
      y = y,
      fill = Class
    )
  ) +
    
    geom_raster() +
    
    facet_wrap(
      ~Year,
      ncol = map_columns
    ) +
    
    scale_fill_manual(
      values = cols,
      drop = FALSE,
      name = "Relative selection score",
      na.translate = FALSE
    ) +
    
    coord_quickmap(
      expand = FALSE
    ) +
    
    guides(
      fill = guide_legend(
        nrow = 2,
        byrow = TRUE
      )
    ) +
    
    labs(
      title = paste(
        "Common",
        method,
        "classification"
      )
    ) +
    
    map_theme
  
  if (add_maximum) {
    
    p <- p +
      
      geom_point(
        data = maximum_df,
        aes(
          x = x,
          y = y
        ),
        inherit.aes = FALSE,
        shape = 4,
        colour = "black",
        size = 1.8,
        stroke = 0.7
      )
    
  }
  
  p
}


# ============================================================
# 11. COMPARE CLASSIFICATION METHODS
# ============================================================

for (method in names(common_breaks)) {
  
  p <- annual_class_maps(
    d = selection_df,
    b = common_breaks[[method]],
    method = method,
    palette = final_palette,
    add_maximum = show_maximum
  )
  
  print(p)
  
  # ggsave(
  #   filename = file.path(
  #     comparison_dir,
  #     paste0(
  #       "Annual_Selection_",
  #       method,
  #       ".png"
  #     )
  #   ),
  #   plot = p,
  #   width = 180,
  #   height = 135,
  #   units = "mm",
  #   dpi = 300,
  #   bg = "white"
  # )
  
}


# ============================================================
# 12. COMPARE ALTERNATIVE COLOUR PALETTES
# ============================================================

# All palette comparisons use the same continuous limits.
# This allows the colour palettes to be compared without
# changing the underlying numerical scale.


for (palette_name in names(palette_list)) {
  
  p <- ggplot(
    selection_df,
    aes(
      x = x,
      y = y,
      fill = Score
    )
  ) +
    
    geom_raster() +
    
    facet_wrap(
      ~Year,
      ncol = map_columns
    ) +
    
    scale_fill_gradientn(
      colours = palette_list[[palette_name]],
      limits = common_limits,
      oob = scales::squish,
      name = "Relative selection score",
      labels = scales::label_number(
        accuracy = 0.01
      )
    ) +
    
    coord_quickmap(
      expand = FALSE
    ) +
    
    labs(
      title = paste(
        "Relative selection:",
        palette_name
      )
    ) +
    
    map_theme
  
  if (show_maximum) {
    
    p <- p +
      
      geom_point(
        data = maximum_df,
        aes(
          x = x,
          y = y
        ),
        inherit.aes = FALSE,
        shape = 4,
        colour = "black",
        size = 1.8,
        stroke = 0.7
      )
    
  }
  
  print(p)
  
  # ggsave(
  #   filename = file.path(
  #     palette_dir,
  #     paste0(
  #       "Annual_Selection_Palette_",
  #       palette_name,
  #       ".png"
  #     )
  #   ),
  #   plot = p,
  #   width = 180,
  #   height = 135,
  #   units = "mm",
  #   dpi = 300,
  #   bg = "white"
  # )
  
}


# ============================================================
# 13. COMMON CONTINUOUS MAP
# ============================================================

# Continuous scale with common 2nd-98th percentile limits.
# Values outside the limits are clamped to the endpoint
# colours for display only.


p_continuous <- ggplot(
  selection_df,
  aes(
    x = x,
    y = y,
    fill = Score
  )
) +
  
  geom_raster() +
  
  facet_wrap(
    ~Year,
    ncol = map_columns
  ) +
  
  scale_fill_gradientn(
    colours = palette_list[[final_palette]],
    limits = common_limits,
    oob = scales::squish,
    name = "Relative selection score",
    labels = scales::label_number(
      accuracy = 0.01
    )
  ) +
  
  coord_quickmap(
    expand = FALSE
  ) +
  
  labs(
    title = "Annual relative selection scores"
  ) +
  
  map_theme

if (show_maximum) {
  
  p_continuous <- p_continuous +
    
    geom_point(
      data = maximum_df,
      aes(
        x = x,
        y = y
      ),
      inherit.aes = FALSE,
      shape = 4,
      colour = "black",
      size = 1.8,
      stroke = 0.7
    )
  
}

print(p_continuous)

# ggsave(
#   filename = file.path(
#     comparison_dir,
#     "Annual_Selection_Continuous_Percentile_Stretch.png"
#   ),
#   plot = p_continuous,
#   width = 180,
#   height = 135,
#   units = "mm",
#   dpi = 300,
#   bg = "white"
# )



# ============================================================
# 14. FINAL MAIN-MANUSCRIPT FIGURE
#
# Seven annual relative-selection maps (2011-2017)
# Observed white rhino carcass locations
# Annual maximum-selection locations
# Common discrete legend in bottom-right position
#
# Layout:
#
#  a) 2011   b) 2012   c) 2013   d) 2014
#  e) 2015   f) 2016   g) 2017   LEGEND
# ============================================================


# ------------------------------------------------------------
# 14.1 Common map extent
# ------------------------------------------------------------

# Use the same geographic extent for every annual panel.
# Include prediction cells, carcass locations and maxima.

map_xlim <- range(
  c(
    selection_df$x,
    carcass_df$x,
    maximum_df$x
  ),
  finite = TRUE
)

map_ylim <- range(
  c(
    selection_df$y,
    carcass_df$y,
    maximum_df$y
  ),
  finite = TRUE
)


# ------------------------------------------------------------
# 14.2 Common classification and colours
# ------------------------------------------------------------

final_breaks <- common_breaks[[final_method]]

class_levels <- levels(
  cut(
    all_values,
    breaks = final_breaks,
    include.lowest = TRUE,
    ordered_result = TRUE
  )
)

final_colours <- setNames(
  hcl.colors(
    length(class_levels),
    final_palette
  ),
  class_levels
)


# ------------------------------------------------------------
# 14.3 Individual annual map function
# ------------------------------------------------------------

annual_class_map_final <- function(
    year,
    d,
    b,
    palette,
    add_maximum = TRUE,
    add_carcasses = TRUE
) {
  
  # Select annual prediction data
  
  plot_data <- d[
    as.character(d$Year) == as.character(year),
    ,
    drop = FALSE
  ]
  
  # Apply common classification breaks
  
  plot_data$Class <- cut(
    plot_data$Score,
    breaks = b,
    include.lowest = TRUE,
    ordered_result = TRUE
  )
  
  plot_data$Class <- factor(
    plot_data$Class,
    levels = class_levels,
    ordered = TRUE
  )
  
  # Select annual carcass locations
  
  annual_carcasses <- carcass_df[
    as.character(carcass_df$Year) == as.character(year),
    ,
    drop = FALSE
  ]
  
  # Select annual maximum-selection location
  
  annual_maximum <- maximum_df[
    as.character(maximum_df$Year) == as.character(year),
    ,
    drop = FALSE
  ]
  
  # Construct map
  
  p <- ggplot(
    plot_data,
    aes(
      x = x,
      y = y,
      fill = Class
    )
  ) +
    
    geom_raster() +
    
    scale_fill_manual(
      values = final_colours,
      limits = class_levels,
      drop = FALSE,
      name = "Relative selection score",
      na.translate = FALSE
    ) +
    
    coord_quickmap(
      xlim = map_xlim,
      ylim = map_ylim,
      expand = FALSE
    ) +
    
    guides(
      fill = guide_legend(
        ncol = 1,
        byrow = TRUE,
        keyheight = unit(3.5, "mm"),
        keywidth = unit(4, "mm")
      )
    ) +
    
    labs(
      title = paste0(
        letters[match(as.numeric(year), years)],
        ") ",
        year
      )
    ) +
    
    map_theme +
    
    theme(
      plot.title = element_text(
        face = "bold",
        size = 11,
        hjust = 0.5
      ),
      
      legend.position = "right",
      
      legend.title = element_text(
        size = 8,
        face = "bold"
      ),
      
      legend.text = element_text(
        size = 7
      ),
      
      plot.margin = margin(
        3, 3, 3, 3,
        unit = "pt"
      )
    )
  
  # ----------------------------------------------------------
  # Add observed carcass locations
  # ----------------------------------------------------------
  
  if (add_carcasses && nrow(annual_carcasses) > 0) {
    
    p <- p +
      
      geom_point(
        data = annual_carcasses,
        aes(
          x = x,
          y = y
        ),
        inherit.aes = FALSE,
        shape = 21,
        size = 0.8,
        stroke = 0.5,
        colour = "black",
        fill = "white"
      )
    
  }
  
  # ----------------------------------------------------------
  # Add annual maximum-selection location
  # ----------------------------------------------------------
  
  if (add_maximum && nrow(annual_maximum) > 0) {
    
    p <- p +
      
      geom_point(
        data = annual_maximum,
        aes(
          x = x,
          y = y
        ),
        inherit.aes = FALSE,
        shape = 3,
        colour = "black",
        size = 1.8,
        stroke = 1.5
      )
    
  }
  
  return(p)
  
}


# ------------------------------------------------------------
# 14.4 Generate seven annual maps
# ------------------------------------------------------------

annual_final_plots <- setNames(
  
  lapply(years, function(yr) {
    
    annual_class_map_final(
      year = yr,
      d = selection_df,
      b = final_breaks,
      palette = final_palette,
      add_maximum = show_maximum,
      add_carcasses = TRUE
    )
    
  }),
  
  as.character(years)
  
)


# ------------------------------------------------------------
# 14.5 Assemble the 4 x 2 composite figure
# ------------------------------------------------------------

p_final <- patchwork::wrap_plots(
  
  annual_final_plots[["2011"]],
  annual_final_plots[["2012"]],
  annual_final_plots[["2013"]],
  annual_final_plots[["2014"]],
  
  annual_final_plots[["2015"]],
  annual_final_plots[["2016"]],
  annual_final_plots[["2017"]],
  
  patchwork::guide_area(),
  
  ncol = 4,
  
  guides = "collect"
  
) &
  
  theme(
    legend.position = "right"
  )


# ------------------------------------------------------------
# 14.6 Display final figure
# ------------------------------------------------------------

print(p_final)


# ------------------------------------------------------------
# 14.7 Save final figure as TIFF
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    output_dir,
    "Figure_05_Relative_Selection.tiff"
  ),
  plot = p_final,
  width = 180,
  height = 135,
  units = "mm",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


# ------------------------------------------------------------
# 14.8 Save final figure as PNG
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    output_dir,
    "Figure_05_Relative_Selection.png"
  ),
  plot = p_final,
  width = 180,
  height = 135,
  units = "mm",
  dpi = 300,
  bg = "white"
)


# ------------------------------------------------------------
# 14.9 Save final figure as PDF
# ------------------------------------------------------------

# ggsave(
#   filename = file.path(
#     output_dir,
#     "Figure_05_Relative_Selection.pdf"
#   ),
#   plot = p_final,
#   width = 180,
#   height = 135,
#   units = "mm",
#   bg = "white"
# )


# ------------------------------------------------------------
# 14.10 Report figure information
# ------------------------------------------------------------

cat(
  "\nFINAL MAIN-MANUSCRIPT FIGURE SAVED\n",
  "\nClassification:", final_method,
  "\nPalette:", final_palette,
  "\nNumber of annual maps:", length(annual_final_plots),
  "\nCarcass locations overlaid:", nrow(carcass_df),
  "\nMaximum locations displayed:", show_maximum,
  "\nOutput directory:", output_dir,
  "\n"
)



# ============================================================
# 15. SUPPLEMENTARY UNCERTAINTY MAPS
# ============================================================

# Seven annual maps of transformed 95% CI width.
#
# A single common continuous scale is used across years.
# The figure uses the same 4-column x 2-row layout and
# spatial extent as the main manuscript figure.
#
# The eighth panel contains the shared colour legend.


# ------------------------------------------------------------
# 15.1. Common uncertainty limits
# ------------------------------------------------------------

all_ci_values <- uncertainty_df$CI_width

all_ci_values <- all_ci_values[
  is.finite(all_ci_values)
]

if (length(all_ci_values) == 0) {
  stop("No finite uncertainty values found.")
}

common_ci_limits <- quantile(
  all_ci_values,
  probs = percentile_limits,
  na.rm = TRUE,
  names = FALSE
)

cat("\nCOMMON CI-WIDTH COLOUR LIMITS\n")
print(common_ci_limits)


# ------------------------------------------------------------
# 15.2. Individual annual uncertainty maps
# ------------------------------------------------------------

annual_uncertainty_map <- function(year_value) {
  
  df <- uncertainty_df[
    uncertainty_df$Year == year_value,
    ,
    drop = FALSE
  ]
  
  if (nrow(df) == 0) {
    stop(
      paste(
        "No uncertainty data available for year",
        year_value
      )
    )
  }
  
  ggplot(
    df,
    aes(
      x = x,
      y = y,
      fill = CI_width
    )
  ) +
    
    geom_raster() +
    
    scale_fill_gradientn(
      colours = palette_list[[final_palette]],
      limits = common_ci_limits,
      oob = scales::squish,
      name = "Transformed\n95% CI width",
      labels = scales::label_scientific()
    ) +
    
    coord_quickmap(
      xlim = map_xlim,
      ylim = map_ylim,
      expand = FALSE
    ) +
    
    labs(
      title = paste0(
        letters[match(year_value, years)],
        ") ",
        year_value
      ),
      x = NULL,
      y = NULL
    ) +
    
    map_theme +
    
    theme(
      plot.title = element_text(
        hjust = 0,
        face = "bold"
      ),
      legend.position = "right",
      legend.ticks = element_blank()
    )
}


# ------------------------------------------------------------
# 15.3. Generate the seven annual maps
# ------------------------------------------------------------

uncertainty_plots <- lapply(
  years,
  annual_uncertainty_map
)


# ------------------------------------------------------------
# 15.4. Assemble the final supplementary figure
# ------------------------------------------------------------

p_uncertainty <- patchwork::wrap_plots(
  c(
    uncertainty_plots,
    list(patchwork::guide_area())
  ),
  ncol = 4,
  guides = "collect"
) &
  
  theme(
    legend.position = "right",
    legend.ticks = element_blank()
  )


print(p_uncertainty)


# ------------------------------------------------------------
# 15.5. Save high-resolution TIFF
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    supplementary_dir,
    "Figure_S1_Annual_05_CI_Width.tiff"
  ),
  plot = p_uncertainty,
  width = 180,
  height = 135,
  units = "mm",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


# ------------------------------------------------------------
# 15.6. Save PNG
# ------------------------------------------------------------

ggsave(
  filename = file.path(
    supplementary_dir,
    "Figure_S1_Annual_05_CI_Width.png"
  ),
  plot = p_uncertainty,
  width = 180,
  height = 135,
  units = "mm",
  dpi = 300,
  bg = "white"
)


# ------------------------------------------------------------
# 15.7. Save PDF
# ------------------------------------------------------------
# 
# ggsave(
#   filename = file.path(
#     supplementary_dir,
#     "Figure_S1_Annual_05_CI_Width.pdf"
#   ),
#   plot = p_uncertainty,
#   width = 180,
#   height = 135,
#   units = "mm",
#   bg = "white"
# )



# ============================================================
# 16. ANNUAL NUMERICAL SUMMARIES
# ============================================================

selection_summary <- do.call(
  rbind,
  lapply(years, function(y) {
    
    z <- selection_df$Score[
      selection_df$Year == y
    ]
    
    data.frame(
      Year = y,
      N = length(z),
      Minimum = min(z),
      Q05 = quantile(z, 0.05),
      Median = median(z),
      Mean = mean(z),
      Q95 = quantile(z, 0.95),
      Maximum = max(z)
    )
    
  })
)

uncertainty_summary <- do.call(
  rbind,
  lapply(years, function(y) {
    
    z <- uncertainty_df$CI_width[
      uncertainty_df$Year == y
    ]
    
    data.frame(
      Year = y,
      N = length(z),
      Minimum = min(z),
      Q05 = quantile(z, 0.05),
      Median = median(z),
      Mean = mean(z),
      Q95 = quantile(z, 0.95),
      Maximum = max(z)
    )
    
  })
)

cat("\nANNUAL RELATIVE-SELECTION SUMMARY\n")

print(
  selection_summary,
  digits = 5,
  row.names = FALSE
)

cat("\nANNUAL UNCERTAINTY SUMMARY\n")

print(
  uncertainty_summary,
  digits = 5,
  row.names = FALSE
)


write.csv(
  selection_summary,
  file.path(
    output_dir,
    "Annual_Relative_Selection_Summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  uncertainty_summary,
  file.path(
    supplementary_dir,
    "Annual_CI_Width_Summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 17. SAVE SETTINGS AND SESSION INFORMATION
# ============================================================

# writeLines(
#   capture.output(sessionInfo()),
#   file.path(
#     output_dir,
#     "R_session_info.txt"
#   )
# )
# 
# writeLines(
#   c(
#     paste("Years:", paste(years, collapse = ", ")), 
#     paste(
#       "Prediction model:",
#       deparse(formula(prediction_model))
#     ),
#     paste("Number of classes:", n_classes),
#     paste("Final classification:", final_method),
#     paste("Final palette:", final_palette),
#     paste(
#       "Continuous percentile limits:",
#       paste(percentile_limits, collapse = " - ")
#     ),
#     paste(
#       "Common continuous score limits:",
#       paste(common_limits, collapse = " - ")
#     ),
#     paste(
#       "Common uncertainty limits:",
#       paste(common_ci_limits, collapse = " - ")
#     ),
#     paste("Maximum locations displayed:", show_maximum)
#   ),
# 
#   file.path(
#     output_dir,
#     "Map_Settings.txt"
#   )
# )


# ============================================================
# 18. CONFIRM OUTPUT FILES
# ============================================================

all_output_files <- list.files(
  output_dir,
  recursive = TRUE,
  full.names = TRUE
)

cat(
  "\n============================================================",
  "\nMODEL 5 MAP GENERATION COMPLETED",
  "\n============================================================",
  "\nOutput directory:",
  output_dir,
  "\nNumber of output files:",
  length(all_output_files),
  "\n"
)

print(all_output_files)


# ============================================================
# END
# ============================================================
