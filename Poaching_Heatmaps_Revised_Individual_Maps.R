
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


# ============================================================
# 1. SETTINGS AND INPUT CHECKS
# ============================================================

years <- 2011:2017

prediction_model <- m_interaction

# Check that the objects from the previous scripts exist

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
      "\nRun the data preparation and pooled model scripts first."
    )
  )
}


# ============================================================
# 2. CONSTRUCT THE PREDICTION GRID
# ============================================================

# ------------------------------------------------------------
# 2.1 Identify the raster layers required for prediction
# ------------------------------------------------------------

prediction_layers <- c(
  "distRivers",
  "distRoads",
  "elevation",
  "slope",
  paste0("evi", years),
  "WnoPdist",
  "WPdist",
  "Sdist"
)

# Check that the required layers exist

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

# Retain NA cells at this stage.
# Valid cells will be identified separately for each year.

grid_df_raw <- terra::as.data.frame(
  prediction_stack,
  xy = TRUE,
  na.rm = FALSE
)

# Check coordinates and variable names

head(grid_df_raw)

names(grid_df_raw)

# Check dimensions

cat(
  "\nPrediction grid dimensions:",
  nrow(grid_df_raw),
  "cells x",
  ncol(grid_df_raw),
  "columns\n"
)

# ------------------------------------------------------------
# 2.4 Check spatial reference systems
# ------------------------------------------------------------

cat("\nRaster CRS:\n")
print(terra::crs(prediction_stack))

cat("\nKNP boundary CRS:\n")
print(sf::st_crs(Krugershape))

# Convert the sf polygon into a Spatial object
# for compatibility with raster::crop() and raster::mask()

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

cat("\nMissing values in prediction grid:\n")

print(
  colSums(is.na(grid_df_raw))
)

cat("\nPrediction grid summary:\n")

print(
  summary(
    grid_df_raw[
      ,
      c(
        "distRivers",
        "distRoads",
        "elevation",
        "slope",
        "WnoPdist",
        "WPdist",
        "Sdist"
      )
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
    model_data
) {
  
  # ----------------------------------------------------------
  # 3.1 Prepare prediction data
  # ----------------------------------------------------------
  
  nd <- grid
  
  nd$Year <- factor(
    as.character(year),
    levels = levels(model_data$Year)
  )
  
  # Select annual EVI
  
  nd$EVI <- nd[[paste0("evi", year)]]
  
  required_vars <- c(
    "Year",
    "distRivers",
    "distRoads",
    "elevation",
    "WnoPdist",
    "WPdist",
    "Sdist",
    "slope",
    "EVI"
  )
  
  # Identify valid cells
  
  valid <- complete.cases(
    nd[, required_vars]
  )
  
  valid <- valid &
    apply(
      nd[, required_vars[-1], drop = FALSE],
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
    newdata = nd[valid, ],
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
    crs = terra::crs(prediction_stack)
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
  
  max_lp <- raster::cellStats(
    r_lp_mask,
    stat = "max",
    na.rm = TRUE
  )
  
  if (!is.finite(max_lp)) {
    stop(
      paste(
        "No valid linear predictor values within KNP for",
        year
      )
    )
  }
  
  # ----------------------------------------------------------
  # 3.4.1 Identify all pixels attaining the maximum LP
  # ----------------------------------------------------------
  
  # Extract raster values within KNP
  lp_values <- raster::getValues(r_lp_mask)
  
  max_lp <- max(lp_values, na.rm = TRUE)
  
  # Identify the cell(s) with the maximum linear predictor
  
  max_cells <- which(
    is.finite(lp_values) &
      lp_values == max_lp
  )
  
  # Extract the geographic coordinates of that cell
  max_xy <- raster::xyFromCell(
    r_lp_mask,
    max_cells
  )
  
  # Store coordinates as a data frame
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
  # 3.5 Relative selection scores
  # ----------------------------------------------------------
  
  nd$rel_sel <- exp(
    nd$lp - max_lp
  )
  
  # ----------------------------------------------------------
  # 3.6 Pointwise 95% confidence intervals on LP scale
  # ----------------------------------------------------------
  
  nd$lp_lower <- nd$lp - 1.96 * nd$lp_se
  
  nd$lp_upper <- nd$lp + 1.96 * nd$lp_se
  
  # ----------------------------------------------------------
  # 3.7 Transform and normalise confidence limits
  # ----------------------------------------------------------
  
  nd$rel_sel_lower <- exp(
    nd$lp_lower - max_lp
  )
  
  nd$rel_sel_upper <- exp(
    nd$lp_upper - max_lp
  )
  
  # Width of transformed confidence intervals
  
  nd$rel_sel_ci_width <-
    nd$rel_sel_upper - nd$rel_sel_lower
  
  # ----------------------------------------------------------
  # 3.8 Diagnostic
  # ----------------------------------------------------------
  
  cat(
    "\nYear:", year,
    "\nMaximum LP within KNP:", max_lp,
    "\nMaximum relative selection:",
    max(nd$rel_sel, na.rm = TRUE),
    "\n"
  )
  
  # ----------------------------------------------------------
  # 3.9 Convert predictions to rasters
  # ----------------------------------------------------------
  
  r_sel <- raster::rasterFromXYZ(
    nd[, c("x", "y", "rel_sel")],
    crs = terra::crs(prediction_stack)
  )
  
  r_ci <- raster::rasterFromXYZ(
    nd[, c("x", "y", "rel_sel_ci_width")],
    crs = terra::crs(prediction_stack)
  )
  
  r_se <- raster::rasterFromXYZ(
    nd[, c("x", "y", "lp_se")],
    crs = terra::crs(prediction_stack)
  )
  
  # ----------------------------------------------------------
  # 3.10 Crop and mask to KNP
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
  # 3.11 Convert rasters to data frames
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
  # 3.12 Return results
  # ----------------------------------------------------------
  
  return(
    list(
      
      year = year,
      
      max_lp = max_lp,
      
      max_point=max_point,
      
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

poaching_maps <- setNames(
  
  lapply(years, function(y) {
    
    predict_poaching_map(
      year = y,
      model = prediction_model,
      grid = grid_df_raw,
      polygon = Krugershape_sp,
      model_data = dw_pooled
    )
    
  }),
  
  as.character(years)
)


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

# Also plot and save each annual map separately
plot_individual_maps <- TRUE
save_individual_maps <- TRUE

# Common percentile limits for continuous maps
percentile_limits <- c(0.02, 0.98)

# Output directory
output_dir <- "Poaching_Heatmaps"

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

individual_selection_dir <- file.path(
  output_dir,
  "Individual_Annual_Selection_Maps"
)

individual_uncertainty_dir <- file.path(
  supplementary_dir,
  "Individual_Annual_CI_Width_Maps"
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

if (plot_individual_maps || save_individual_maps) {
  dir.create(
    individual_selection_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  dir.create(
    individual_uncertainty_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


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

write.csv(
  break_table,
  file.path(
    output_dir,
    "Common_Classification_Breaks.csv"
  ),
  row.names = FALSE
)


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
    
    panel.spacing = unit(
      0.5,
      "lines"
    ),
    
    legend.position = "bottom",
    
    legend.title = element_text(
      size = 9
    ),
    
    legend.text = element_text(
      size = 8
    ),
    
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
  
  ggsave(
    filename = file.path(
      comparison_dir,
      paste0(
        "Annual_Selection_",
        method,
        ".png"
      )
    ),
    plot = p,
    width = 180,
    height = 135,
    units = "mm",
    dpi = 300,
    bg = "white"
  )
  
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
  
  ggsave(
    filename = file.path(
      palette_dir,
      paste0(
        "Annual_Selection_Palette_",
        palette_name,
        ".png"
      )
    ),
    plot = p,
    width = 180,
    height = 135,
    units = "mm",
    dpi = 300,
    bg = "white"
  )
  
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

ggsave(
  filename = file.path(
    comparison_dir,
    "Annual_Selection_Continuous_Percentile_Stretch.png"
  ),
  plot = p_continuous,
  width = 180,
  height = 135,
  units = "mm",
  dpi = 300,
  bg = "white"
)


# ============================================================
# 14. FINAL MAIN-MANUSCRIPT FIGURE
# ============================================================

if (!final_method %in% names(common_breaks)) {
  stop("Invalid final_method setting.")
}

p_final <- annual_class_maps(
  d = selection_df,
  b = common_breaks[[final_method]],
  method = final_method,
  palette = final_palette,
  add_maximum = show_maximum
) +
  
  labs(
    title = NULL
  )

print(p_final)


# High-resolution TIFF

ggsave(
  filename = file.path(
    output_dir,
    "Figure_02_Relative_Selection.tiff"
  ),
  plot = p_final,
  width = 180,
  height = 135,
  units = "mm",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


# PNG for manuscript preparation

ggsave(
  filename = file.path(
    output_dir,
    "Figure_02_Relative_Selection.png"
  ),
  plot = p_final,
  width = 180,
  height = 135,
  units = "mm",
  dpi = 300,
  bg = "white"
)


# ============================================================
# 15. SUPPLEMENTARY UNCERTAINTY MAPS
# ============================================================

# Seven annual maps of transformed 95% CI width.
#
# A single common continuous scale is used across years.
# These maps are intended for the Supplementary Information.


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


p_uncertainty <- ggplot(
  uncertainty_df,
  aes(
    x = x,
    y = y,
    fill = CI_width
  )
) +
  
  geom_raster() +
  
  facet_wrap(
    ~Year,
    ncol = map_columns
  ) +
  
  scale_fill_gradientn(
    colours = palette_list[[final_palette]],
    limits = common_ci_limits,
    oob = scales::squish,
    name = "Transformed 95% CI width",
    labels = scales::label_scientific()
  ) +
  
  coord_quickmap(
    expand = FALSE
  ) +
  
  labs(
    title = "Annual uncertainty in relative selection scores"
  ) +
  
  map_theme

print(p_uncertainty)


# High-resolution TIFF

ggsave(
  filename = file.path(
    supplementary_dir,
    "Figure_S1_Annual_CI_Width.tiff"
  ),
  plot = p_uncertainty,
  width = 180,
  height = 135,
  units = "mm",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


# PNG

ggsave(
  filename = file.path(
    supplementary_dir,
    "Figure_S1_Annual_CI_Width.png"
  ),
  plot = p_uncertainty,
  width = 180,
  height = 135,
  units = "mm",
  dpi = 300,
  bg = "white"
)


# ============================================================
# 16. INDIVIDUAL ANNUAL MAPS
# ============================================================

# In addition to the combined seven-year figures, this section
# creates one separate map for each year.
#
# Relative-selection maps use the same common classification
# breaks and palette as the final main-manuscript figure.
#
# CI-width maps use the same common continuous colour limits
# across all years.
#
# Each map is printed separately and, if enabled, saved as both
# a high-resolution TIFF and a PNG.


# Theme for individual relative-selection maps
selection_map_theme <- map_theme +
  theme(
    legend.position = "right",
    legend.box = "vertical",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    plot.margin = margin(5, 10, 5, 5)
  )


# Theme for individual CI-width maps
uncertainty_map_theme <- map_theme +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    plot.margin = margin(5, 5, 10, 5)
  )

if (plot_individual_maps || save_individual_maps) {

  # ----------------------------------------------------------
  # 16.1 Individual relative-selection maps
  # ----------------------------------------------------------

  for (y in years) {

    d_year <- selection_df[
      as.character(selection_df$Year) == as.character(y),
      ,
      drop = FALSE
    ]

    p_year <- ggplot(
      d_year,
      aes(
        x = x,
        y = y,
        fill = cut(
          Score,
          breaks = common_breaks[[final_method]],
          include.lowest = TRUE,
          ordered_result = TRUE
        )
      )
    ) +
      geom_raster() +
      scale_fill_manual(
        values = hcl.colors(
          length(common_breaks[[final_method]]) - 1,
          final_palette
        ),
        drop = FALSE,
        name = "Relative selection score",
        na.translate = FALSE
      ) +
      coord_quickmap(
        expand = FALSE
      ) +
      labs(
        #title = paste("Relative selection:", y)
        title=y
      ) +
      selection_map_theme

    if (show_maximum) {

      p_year <- p_year +
        geom_point(
          data = maximum_df[
            as.character(maximum_df$Year) == as.character(y),
            ,
            drop = FALSE
          ],
          aes(
            x = x,
            y = y
          ),
          inherit.aes = FALSE,
          shape = 3,
          colour = "black",
          size = 2,
          stroke = 1.5
        )
    }

    if (plot_individual_maps) {
      print(p_year)
    }

    if (save_individual_maps) {

      ggsave(
        filename = file.path(
          individual_selection_dir,
          paste0("Relative_Selection_", y, ".tiff")
        ),
        plot = p_year,
        width = 120,
        height = 100,
        units = "mm",
        dpi = 600,
        compression = "lzw",
        bg = "white"
      )

      ggsave(
        filename = file.path(
          individual_selection_dir,
          paste0("Relative_Selection_", y, ".png")
        ),
        plot = p_year,
        width = 120,
        height = 100,
        units = "mm",
        dpi = 300,
        bg = "white"
      )
    }
  }


  # ----------------------------------------------------------
  # 16.2 Individual transformed CI-width maps
  # ----------------------------------------------------------

  for (y in years) {

    d_year <- uncertainty_df[
      as.character(uncertainty_df$Year) == as.character(y),
      ,
      drop = FALSE
    ]

    p_year_ci <- ggplot(
      d_year,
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
        name = "Transformed 95% CI width",
        labels = scales::label_scientific()
      ) +
      coord_quickmap(
        expand = FALSE
      ) +
      labs(
        title = paste("Uncertainty in relative selection -", y)
        #title=y
      ) +
      uncertainty_map_theme

    if (plot_individual_maps) {
      print(p_year_ci)
    }

    if (save_individual_maps) {

      ggsave(
        filename = file.path(
          individual_uncertainty_dir,
          paste0("CI_Width_", y, ".tiff")
        ),
        plot = p_year_ci,
        width = 120,
        height = 100,
        units = "mm",
        dpi = 600,
        compression = "lzw",
        bg = "white"
      )

      ggsave(
        filename = file.path(
          individual_uncertainty_dir,
          paste0("CI_Width_", y, ".png")
        ),
        plot = p_year_ci,
        width = 120,
        height = 100,
        units = "mm",
        dpi = 300,
        bg = "white"
      )
    }
  }
}


# ============================================================
# 17. ANNUAL NUMERICAL SUMMARIES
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
# 18. SAVE SETTINGS AND SESSION INFORMATION
# ============================================================

writeLines(
  capture.output(sessionInfo()),
  file.path(
    output_dir,
    "R_session_info.txt"
  )
)

writeLines(
  c(
    paste("Years:", paste(years, collapse = ", ")),
    paste("Number of classes:", n_classes),
    paste("Final classification:", final_method),
    paste("Final palette:", final_palette),
    paste(
      "Continuous percentile limits:",
      paste(percentile_limits, collapse = " - ")
    ),
    paste(
      "Common continuous score limits:",
      paste(common_limits, collapse = " - ")
    ),
    paste(
      "Common uncertainty limits:",
      paste(common_ci_limits, collapse = " - ")
    ),
    paste("Maximum locations displayed:", show_maximum),
    paste("Plot individual maps:", plot_individual_maps),
    paste("Save individual maps:", save_individual_maps)
  ),
  file.path(
    output_dir,
    "Map_Settings.txt"
  )
)


# ============================================================
# 19. CONFIRM OUTPUT FILES
# ============================================================

all_output_files <- list.files(
  output_dir,
  recursive = TRUE,
  full.names = TRUE
)

cat(
  "\n============================================================",
  "\nREVISED MAP GENERATION COMPLETED",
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
