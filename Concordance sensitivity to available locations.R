
# ============================================================
# WHITE RHINO POACHING:
# SENSITIVITY TO THE NUMBER OF AVAILABLE LOCATIONS
#
# Full-model apparent concordance
# Southern Kruger National Park, 2011-2017
#
# Numbers of available locations:
#   1, 2, 3, 5, 10, 20, 30
#
# 100 random selections per number of available locations
# (one fit for k = 30, as in the original analysis)
#
# Current Model 5:
#   Year interactions
#   distRivers_12
#   distRoads_both
#   elevation
#   WnoPdist
#   WPdist
#   Sdist
#   slope
#   EVI
#
# coxph(), method = "breslow"
#
# ============================================================

# ============================================================
# WHITE RHINO POACHING
# DATA PREPARATION FOR AVAILABLE-LOCATION SENSITIVITY
# 30 available locations per carcass
# Southern Kruger National Park, 2011-2017
# ============================================================

library(sf)
library(terra)
library(dplyr)

set.seed(420)

n.pseudo <- 30
years <- 2011:2017

# ------------------------------------------------------------
# 1. Load carcass records and study-area boundary
# ------------------------------------------------------------

Krugershape <- st_read(
  "boundary_kruger_H7_south_geo.shp",
  quiet = TRUE
)

dead <- st_read(
  "rhino_dead_geo_krugerSouth_2007_to_2017.shp",
  quiet = TRUE
)

# Correct year of death and retain white rhinos from 2011-2017

dead_white <- dead %>%
  mutate(
    Year = as.numeric(as.character(Year)),
    YearDied = as.numeric(as.character(YearDied)),
    YearDied = ifelse(
      is.na(YearDied) | YearDied == 0,
      Year,
      YearDied
    )
  ) %>%
  filter(
    Species == "White",
    YearDied %in% years
  )

# ------------------------------------------------------------
# 2. Prepare the current Model 5 raster layers
# ------------------------------------------------------------

# Use the existing raster stack.
# Do not rebuild the distance-to-border rasters.

required_layers <- c(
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
  required_layers,
  names(raster_stack_M5)
)

if (length(missing_layers) > 0) {
  stop(
    "Missing raster layers: ",
    paste(missing_layers, collapse = ", ")
  )
}

env_sensitivity <- raster_stack_M5[[required_layers]]

# Transform spatial data to the raster CRS

Krugershape <- st_transform(
  Krugershape,
  crs(raster_stack_M5)
)

dead_white <- st_transform(
  dead_white,
  crs(raster_stack_M5)
)

# ------------------------------------------------------------
# 3. Prepare observed carcass locations
# ------------------------------------------------------------

dead_coords <- st_coordinates(dead_white)

dw_cases <- st_drop_geometry(dead_white)

dw_cases$POINT_X <- dead_coords[, 1]
dw_cases$POINT_Y <- dead_coords[, 2]

dw_cases$used <- 1L
dw_cases$stratum <- seq_len(nrow(dw_cases))

# ------------------------------------------------------------
# 4. Generate 30 available locations per carcass
# ------------------------------------------------------------

knp_bbox <- st_bbox(Krugershape)

# Environmental variables that must be available
# for a sampled location to be retained.

fixed_layers <- c(
  "distRivers_12",
  "distRoads_both",
  "elevation",
  "slope",
  "WnoPdist",
  "WPdist",
  "Sdist"
)

generate_pseudo_points <- function(
    case_row,
    polygon,
    bbox,
    env_raster,
    n = 30
) {
  
  accepted <- matrix(
    ncol = 2,
    nrow = 0
  )
  
  colnames(accepted) <- c(
    "POINT_X",
    "POINT_Y"
  )
  
  year_layer <- paste0(
    "EVI_",
    case_row$YearDied
  )
  
  required_values <- c(
    fixed_layers,
    year_layer
  )
  
  attempts <- 0
  
  while (nrow(accepted) < n) {
    
    attempts <- attempts + 1
    
    if (attempts > 1000) {
      stop(
        "Unable to generate enough valid locations for stratum ",
        case_row$stratum
      )
    }
    
    remaining <- n - nrow(accepted)
    
    # Generate candidate locations within the bounding box
    
    candidates <- data.frame(
      POINT_X = runif(
        max(remaining * 3, 100),
        bbox["xmin"],
        bbox["xmax"]
      ),
      POINT_Y = runif(
        max(remaining * 3, 100),
        bbox["ymin"],
        bbox["ymax"]
      )
    )
    
    candidates_sf <- st_as_sf(
      candidates,
      coords = c("POINT_X", "POINT_Y"),
      crs = st_crs(polygon)
    )
    
    # Retain locations inside the study-area boundary
    
    inside <- lengths(
      st_intersects(
        candidates_sf,
        polygon
      )
    ) > 0
    
    valid <- candidates[inside, , drop = FALSE]
    
    if (nrow(valid) == 0) {
      next
    }
    
    # Check environmental values at candidate locations
    
    valid_sf <- st_as_sf(
      valid,
      coords = c("POINT_X", "POINT_Y"),
      crs = st_crs(polygon)
    )
    
    candidate_values <- terra::extract(
      env_raster[[required_values]],
      terra::vect(valid_sf)
    )
    
    candidate_values <- candidate_values[
      ,
      -1,
      drop = FALSE
    ]
    
    environmental_ok <- complete.cases(
      candidate_values
    ) &
      apply(
        candidate_values,
        1,
        function(x) all(is.finite(x))
      )
    
    valid <- valid[
      environmental_ok,
      ,
      drop = FALSE
    ]
    
    if (nrow(valid) > 0) {
      
      accepted <- rbind(
        accepted,
        as.matrix(valid)
      )
      
    }
  }
  
  # Retain exactly 30 available locations
  
  accepted <- accepted[
    seq_len(n),
    ,
    drop = FALSE
  ]
  
  # Duplicate carcass attributes
  
  pseudo <- case_row[
    rep(1, n),
    ,
    drop = FALSE
  ]
  
  pseudo$POINT_X <- accepted[, "POINT_X"]
  pseudo$POINT_Y <- accepted[, "POINT_Y"]
  
  pseudo$used <- 0L
  
  pseudo
}

# Generate available locations for every carcass

pseudo_list <- lapply(
  seq_len(nrow(dw_cases)),
  function(i) {
    
    generate_pseudo_points(
      case_row = dw_cases[i, , drop = FALSE],
      polygon = Krugershape,
      bbox = knp_bbox,
      env_raster = env_sensitivity,
      n = n.pseudo
    )
    
  }
)

dw_available <- bind_rows(pseudo_list)

# Combine observed and available locations

dw_sensitivity_points <- bind_rows(
  dw_cases,
  dw_available
)

dw_sensitivity_points$used <- as.integer(
  dw_sensitivity_points$used
)

dw_sensitivity_points$stratum <- as.integer(
  dw_sensitivity_points$stratum
)

# ------------------------------------------------------------
# 5. Check the sampling design
# ------------------------------------------------------------

cat("\nSAMPLED LOCATIONS\n")
cat("-----------------\n")

cat(
  "Observed carcasses:",
  sum(dw_sensitivity_points$used == 1),
  "\n"
)

cat(
  "Available locations:",
  sum(dw_sensitivity_points$used == 0),
  "\n"
)

cat(
  "Total spatial locations:",
  nrow(dw_sensitivity_points),
  "\n"
)

stratum_check <- dw_sensitivity_points %>%
  group_by(stratum) %>%
  summarise(
    n_used = sum(used == 1),
    n_available = sum(used == 0),
    .groups = "drop"
  )

print(
  table(stratum_check$n_available)
)

stopifnot(
  all(stratum_check$n_used == 1),
  all(stratum_check$n_available == 30)
)

# ------------------------------------------------------------
# 6. Extract environmental variables
# ------------------------------------------------------------

points_sf <- st_as_sf(
  dw_sensitivity_points,
  coords = c("POINT_X", "POINT_Y"),
  crs = st_crs(Krugershape),
  remove = FALSE
)

points_v <- terra::vect(points_sf)

raster_values <- terra::extract(
  env_sensitivity,
  points_v
)

raster_values <- raster_values[
  ,
  -1,
  drop = FALSE
]

# Combine spatial data and environmental values

dw_sensitivity_30 <- bind_cols(
  dw_sensitivity_points,
  as.data.frame(raster_values)
)

# ------------------------------------------------------------
# 7. Prepare annual EVI and Year variables
# ------------------------------------------------------------

dw_sensitivity_30 <- dw_sensitivity_30 %>%
  mutate(
    Year = factor(
      as.character(YearDied),
      levels = as.character(years)
    ),
    
    EVI = case_when(
      YearDied == 2011 ~ EVI_2011,
      YearDied == 2012 ~ EVI_2012,
      YearDied == 2013 ~ EVI_2013,
      YearDied == 2014 ~ EVI_2014,
      YearDied == 2015 ~ EVI_2015,
      YearDied == 2016 ~ EVI_2016,
      YearDied == 2017 ~ EVI_2017,
      TRUE ~ NA_real_
    )
  )

# ------------------------------------------------------------
# 8. Final checks
# ------------------------------------------------------------

model_variables <- c(
  "used",
  "Year",
  "stratum",
  "distRivers_12",
  "distRoads_both",
  "elevation",
  "WnoPdist",
  "WPdist",
  "Sdist",
  "slope",
  "EVI"
)

numeric_variables <- setdiff(
  model_variables,
  c("Year", "stratum")
)

# Check for missing or non-finite model values

cat("\nMISSING VALUES\n")
print(
  colSums(
    is.na(
      dw_sensitivity_30[, model_variables]
    )
  )
)

# Retain complete observations

dw_sensitivity_30 <- dw_sensitivity_30 %>%
  filter(
    complete.cases(
      across(all_of(model_variables))
    )
  ) %>%
  filter(
    if_all(
      all_of(numeric_variables),
      ~ is.finite(.x)
    )
  ) %>%
  droplevels()

# Check the final sampling sets

final_set_check <- dw_sensitivity_30 %>%
  group_by(Year, stratum) %>%
  summarise(
    n_used = sum(used == 1),
    n_available = sum(used == 0),
    .groups = "drop"
  )

cat("\nFINAL SENSITIVITY DATASET\n")
cat("------------------------\n")

cat(
  "Total observations:",
  nrow(dw_sensitivity_30),
  "\n"
)

cat(
  "Observed carcasses:",
  sum(dw_sensitivity_30$used == 1),
  "\n"
)

cat(
  "Available locations:",
  sum(dw_sensitivity_30$used == 0),
  "\n"
)

cat(
  "Sampling sets:",
  nrow(final_set_check),
  "\n"
)

print(
  table(final_set_check$n_available)
)

# Every retained set must contain one case and 30 controls

stopifnot(
  all(final_set_check$n_used == 1),
  all(final_set_check$n_available == 30)
)

# ------------------------------------------------------------
# 9. Save the independent sensitivity dataset
# ------------------------------------------------------------

# saveRDS(
#   dw_sensitivity_30,
#   "dw_sensitivity_30_2011_2017.rds"
# )
# 
# write.csv(
#   dw_sensitivity_30,
#   "dw_sensitivity_30_2011_2017.csv",
#   row.names = FALSE
# )

# ============================================================
# END OF DATA PREPARATION
# ============================================================


# ============================================================
# 0. PACKAGES AND RANDOM SEED
# ============================================================

library(dplyr)
library(tidyr)
library(survival)
library(ggplot2)
library(tibble)

set.seed(420)


# ============================================================
# 1. SETTINGS
# ============================================================

n_available_values <- c(
  1, 2, 3, 5, 10, 20, 30
)

n_repetitions <- 100

years <- as.character(2011:2017)

predictors <- c(
  "distRivers_12",
  "distRoads_both",
  "elevation",
  "WnoPdist",
  "WPdist",
  "Sdist",
  "slope",
  "EVI"
)

output_dir <- "Available_location_sensitivity_Model5"

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# ============================================================
# 2. PREPARE COMPLETE-CASE DATA
# ============================================================

# The input dataset must contain the original 30 available
# locations per carcass, together with the extracted
# environmental variables.

required_variables <- c(
  "used",
  "YearDied",
  "stratum",
  "distRivers_12",
  "distRoads_both",
  "elevation",
  "WnoPdist",
  "WPdist",
  "Sdist",
  "slope",
  paste0("EVI_", 2011:2017)
)

missing_variables <- setdiff(
  required_variables,
  names(dw_sensitivity_30)
)

if (length(missing_variables) > 0) {
  stop(
    "Missing variables in dw_sensitivity_30: ",
    paste(missing_variables, collapse = ", ")
  )
}


# Construct the annual EVI variable and pooled year factor.

dw_pooled <- dw_sensitivity_30 %>%
  mutate(
    YearDied = as.numeric(as.character(YearDied)),
    
    Year = factor(
      as.character(YearDied),
      levels = years
    ),
    
    EVI = case_when(
      YearDied == 2011 ~ EVI_2011,
      YearDied == 2012 ~ EVI_2012,
      YearDied == 2013 ~ EVI_2013,
      YearDied == 2014 ~ EVI_2014,
      YearDied == 2015 ~ EVI_2015,
      YearDied == 2016 ~ EVI_2016,
      YearDied == 2017 ~ EVI_2017,
      TRUE ~ NA_real_
    ),
    
    # Unique sampling-set identifier across years.
    
    stratum_pool = interaction(
      YearDied,
      stratum,
      drop = TRUE
    )
  ) %>%
  filter(
    YearDied %in% 2011:2017
  )


# Remove incomplete and non-finite observations.

model_variables <- c(
  "used",
  "Year",
  "stratum_pool",
  predictors
)

dw_valid_rows <- dw_pooled %>%
  filter(
    complete.cases(
      across(all_of(model_variables))
    )
  ) %>%
  filter(
    if_all(
      all_of(predictors),
      ~ is.finite(.x)
    )
  ) %>%
  mutate(
    used = as.integer(used)
  ) %>%
  droplevels()


# ============================================================
# 3. IDENTIFY VALID SAMPLING SETS
#
# Retain the same sampling sets for every value of k.
#
# Each set must contain:
#   - exactly one used observation
#   - at least 30 available observations
# ============================================================

set_check <- dw_valid_rows %>%
  group_by(
    Year,
    stratum_pool
  ) %>%
  summarise(
    n_used = sum(used == 1),
    n_available = sum(used == 0),
    .groups = "drop"
  )


valid_set_ids <- set_check %>%
  filter(
    n_used == 1,
    n_available >= max(n_available_values)
  ) %>%
  dplyr::select(
    Year,
    stratum_pool
  )


dw_sensitivity <- dw_valid_rows %>%
  semi_join(
    valid_set_ids,
    by = c("Year", "stratum_pool")
  ) %>%
  droplevels()


# Diagnostics.

sensitivity_set_check <- dw_sensitivity %>%
  group_by(
    Year,
    stratum_pool
  ) %>%
  summarise(
    n_used = sum(used == 1),
    n_available = sum(used == 0),
    .groups = "drop"
  )


cat("\nSENSITIVITY DATASET\n")
cat("-------------------\n")

cat(
  "Number of sampling sets:",
  nrow(sensitivity_set_check),
  "\n"
)

cat(
  "Number of recorded incidents:",
  sum(dw_sensitivity$used == 1),
  "\n"
)

cat(
  "Number of available locations:",
  sum(dw_sensitivity$used == 0),
  "\n"
)

cat("\nSampling sets retained per year:\n")

print(
  sensitivity_set_check %>%
    count(
      Year,
      name = "N_sampling_sets"
    )
)

cat("\nDistribution of available locations per set:\n")

print(
  table(sensitivity_set_check$n_available)
)


if (nrow(sensitivity_set_check) == 0) {
  stop(
    "No valid sampling sets contain at least 30 available locations."
  )
}

stopifnot(
  all(sensitivity_set_check$n_used == 1),
  all(sensitivity_set_check$n_available >= 30)
)


# ============================================================
# 4. DEFINE THE CURRENT MODEL
# ============================================================

fit_sensitivity_model <- function(data) {
  
  model_formula <- as.formula(
    paste0(
      "Surv(rep(1, nrow(data)), used) ~ ",
      "Year:(",
      paste(predictors, collapse = " + "),
      ") + ",
      paste(predictors, collapse = " + ")
    ),
    env = environment()
  )
  
  survival::coxph(
    formula = model_formula,
    data = data,
    method = "breslow"
  )
}


# ============================================================
# 5. SET-LEVEL CONCORDANCE FUNCTION
#
#   1   = case prediction > control prediction
#   0.5 = tied predictions
#   0   = case prediction < control prediction
#
# First calculate the mean across controls within each set,
# then average across sampling sets.
# ============================================================

calculate_set_concordance <- function(data, predictions) {
  
  if (length(predictions) != nrow(data)) {
    stop("Prediction length does not match the number of observations.")
  }
  
  scored_data <- data %>%
    mutate(
      predicted_score = as.numeric(predictions)
    )
  
  set_results <- scored_data %>%
    group_by(
      Year,
      stratum_pool
    ) %>%
    summarise(
      
      concordance = {
        
        case_value <- predicted_score[used == 1]
        
        control_values <- predicted_score[used == 0]
        
        mean(
          as.numeric(case_value > control_values) +
            0.5 * as.numeric(case_value == control_values)
        )
      },
      
      .groups = "drop"
    )
  
  mean(
    set_results$concordance,
    na.rm = TRUE
  )
}


# ============================================================
# 6. RANDOMLY SELECT k AVAILABLE LOCATIONS PER SET
# ============================================================

sample_available_locations <- function(data, k) {
  
  sampled_data <- data %>%
    group_by(
      Year,
      stratum_pool
    ) %>%
    group_modify(
      ~ {
        
        case_row <- .x %>%
          filter(used == 1)
        
        control_rows <- .x %>%
          filter(used == 0)
        
        selected_controls <- control_rows[
          sample(
            seq_len(nrow(control_rows)),
            size = k,
            replace = FALSE
          ),
          ,
          drop = FALSE
        ]
        
        bind_rows(
          case_row,
          selected_controls
        )
      }
    ) %>%
    ungroup() %>%
    droplevels()
  
  sampled_data
}


# ============================================================
# 7. FIT THE MODEL AND CALCULATE APPARENT CONCORDANCE
# ============================================================

run_full_model <- function(k, repetition) {
  
  result <- tibble(
    N_available = k,
    Repetition = repetition,
    Concordance = NA_real_,
    Fit_warning = FALSE,
    Fit_error = NA_character_
  )
  
  
  # Randomly select k available locations per sampling set.
  
  sampled_data <- sample_available_locations(
    dw_sensitivity,
    k
  )
  
  
  # Fit the current model.
  
  warning_detected <- FALSE
  
  fitted_model <- tryCatch(
    
    withCallingHandlers(
      
      fit_sensitivity_model(sampled_data),
      
      warning = function(w) {
        
        warning_detected <<- TRUE
        
        invokeRestart("muffleWarning")
      }
    ),
    
    error = function(e) e
  )
  
  
  result$Fit_warning <- warning_detected
  
  
  if (inherits(fitted_model, "error")) {
    
    result$Fit_error <- conditionMessage(fitted_model)
    
    return(result)
  }
  
  
  # Predict all observations used in the model.
  
  predictions <- tryCatch(
    
    predict(
      fitted_model,
      newdata = sampled_data,
      type = "lp"
    ),
    
    error = function(e) NULL
  )
  
  
  if (
    !is.null(predictions) &&
    length(predictions) == nrow(sampled_data) &&
    all(is.finite(predictions))
  ) {
    
    result$Concordance <- calculate_set_concordance(
      sampled_data,
      predictions
    )
  }
  
  result
}


# ============================================================
# 8. RUN THE SENSITIVITY ANALYSIS
# ============================================================

sensitivity_results <- bind_rows(
  
  lapply(
    n_available_values,
    
    function(k) {
      
      # One fit for k = 30.
      # For k < 30, use 100 random repetitions.
      
      n_rep_k <- if (
        k == max(n_available_values)
      ) {
        1
      } else {
        n_repetitions
      }
      
      
      cat(
        "\nNumber of available locations:",
        k,
        "\n"
      )
      
      
      bind_rows(
        
        lapply(
          seq_len(n_rep_k),
          
          function(r) {
            
            if (r %% 10 == 0) {
              
              cat(
                "  Repetition",
                r,
                "of",
                n_rep_k,
                "\n"
              )
            }
            
            run_full_model(
              k = k,
              repetition = r
            )
          }
        )
      )
    }
  )
)


# ============================================================
# 9. SUMMARISE RESULTS
# ============================================================

sensitivity_summary <- sensitivity_results %>%
  
  group_by(N_available) %>%
  
  summarise(
    
    N_repetitions = n(),
    
    N_successful = sum(
      is.finite(Concordance)
    ),
    
    N_failed = sum(
      !is.finite(Concordance)
    ),
    
    N_fits_with_warnings = sum(
      Fit_warning
    ),
    
    Mean_concordance = ifelse(
      N_successful > 0,
      mean(Concordance, na.rm = TRUE),
      NA_real_
    ),
    
    SD_concordance = ifelse(
      N_successful > 1,
      sd(Concordance, na.rm = TRUE),
      NA_real_
    ),
    
    Minimum = ifelse(
      N_successful > 0,
      min(Concordance, na.rm = TRUE),
      NA_real_
    ),
    
    Maximum = ifelse(
      N_successful > 0,
      max(Concordance, na.rm = TRUE),
      NA_real_
    ),
    
    .groups = "drop"
  ) %>%
  
  arrange(N_available)


cat("\nSENSITIVITY ANALYSIS RESULTS\n")
cat("----------------------------\n")

print(
  sensitivity_summary,
  n = Inf
)


# ============================================================
# 10. PLOT CONCORDANCE AGAINST NUMBER OF AVAILABLE LOCATIONS
# ============================================================

p_sensitivity <- ggplot(
  sensitivity_summary,
  
  aes(
    x = N_available,
    y = Mean_concordance
  )
) +
  
  geom_errorbar(
    aes(
      ymin = Mean_concordance - SD_concordance,
      ymax = Mean_concordance + SD_concordance
    ),
    width = 0.15,
    linewidth = 0.5
  ) +
  
  geom_line(
    linewidth = 0.8
  ) +
  
  geom_point(
    size = 2.8
  ) +
  
  scale_x_continuous(
    breaks = n_available_values
  ) +
  coord_cartesian(
    ylim = c(0.705, 0.735)
  ) +
  labs(
    x = "Number of available locations per sampling set",
    y = "Apparent concordance"
  ) +
  
  theme_bw() +
  
  theme(
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  )


print(p_sensitivity)


# ============================================================
# 11. CHECK WARNINGS AND FAILED MODELS
# ============================================================

sensitivity_check <- sensitivity_results %>%
  group_by(N_available) %>%
  summarise(
    
    Total_Repetitions = n(),
    
    Successful_Models = sum(
      is.finite(Concordance)
    ),
    
    Failed_Models = sum(
      !is.finite(Concordance)
    ),
    
    Models_With_Warnings = sum(
      Fit_warning
    ),
    
    .groups = "drop"
  ) %>%
  arrange(N_available)


cat("\nSENSITIVITY VALIDATION CHECK\n")
cat("----------------------------\n")

print(
  sensitivity_check,
  n = Inf
)


# ============================================================
# 12. SAVE RESULTS
# ============================================================

# write.csv(
#   sensitivity_results,
#   file.path(
#     output_dir,
#     "Available_location_sensitivity_raw.csv"
#   ),
#   row.names = FALSE
# )
# 
# write.csv(
#   sensitivity_summary,
#   file.path(
#     output_dir,
#     "Available_location_sensitivity_summary.csv"
#   ),
#   row.names = FALSE
# )
# 
# write.csv(
#   sensitivity_check,
#   file.path(
#     output_dir,
#     "Available_location_sensitivity_check.csv"
#   ),
#   row.names = FALSE
# )
# 
# 
# # Save warnings and errors separately.
# 
# sensitivity_warnings <- sensitivity_results %>%
#   filter(
#     Fit_warning |
#       !is.na(Fit_error)
#   )
# 
# write.csv(
#   sensitivity_warnings,
#   file.path(
#     output_dir,
#     "Available_location_sensitivity_warnings.csv"
#   ),
#   row.names = FALSE
# )


ggsave(
  filename = file.path(
    output_dir,
    "Available_location_05_sensitivity.png"
  ),
  plot = p_sensitivity,
  width = 7,
  height = 5,
  dpi = 300
)
# 
# ggsave(
#   filename = file.path(
#     output_dir,
#     "Available_location_sensitivity.pdf"
#   ),
#   plot = p_sensitivity,
#   width = 7,
#   height = 5
# )


# Save complete analysis objects.

saveRDS(
  list(
    sensitivity_data = dw_sensitivity,
    sensitivity_results = sensitivity_results,
    sensitivity_summary = sensitivity_summary,
    sensitivity_check = sensitivity_check,
    sensitivity_plot = p_sensitivity
  ),
  file.path(
    output_dir,
    "Available_location_sensitivity_Model5.rds"
  )
)


# ============================================================
# 13. FINAL SUMMARY
# ============================================================

cat("\n")
cat("============================================\n")
cat("AVAILABLE-LOCATION SENSITIVITY COMPLETED\n")
cat("============================================\n")

cat(
  "\nSampling sets included:",
  nrow(sensitivity_set_check),
  "\n"
)

cat(
  "Successful model fits:",
  sum(is.finite(sensitivity_results$Concordance)),
  "\n"
)

cat(
  "Failed model fits:",
  sum(!is.finite(sensitivity_results$Concordance)),
  "\n"
)

cat(
  "\nResults saved in:",
  output_dir,
  "\n"
)

print(sensitivity_summary)

