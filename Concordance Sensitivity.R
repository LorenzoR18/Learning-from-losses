
# ============================================================
# WHITE RHINO POACHING: DATA PREPARATION
# Pooled multi-year conditional logistic regression
# Southern Kruger National Park, 2011-2017
# ============================================================

# ------------------------------------------------------------
# 1. Load packages and set working directory
# ------------------------------------------------------------

library(sf)
library(terra)
library(raster)
library(dplyr)
library(ggplot2)
library(survival)
library(car)

setwd("C:/Users/Lorenzo/OneDrive - Stellenbosch University/LorenzosProject/Data")

set.seed(420)

n.pseudo <- 30
years <- 2011:2017

# ------------------------------------------------------------
# 2. Load KNP boundary and white rhino carcass data
# ------------------------------------------------------------

Krugershape <- st_read(
  "boundary_kruger_H7_south_geo.shp",
  quiet = TRUE
)

dead <- st_read(
  "rhino_dead_geo_krugerSouth_2007_to_2017.shp",
  quiet = TRUE
)

# Retain white rhinos
dead_white <- dead %>%
  filter(Species == "White")

# Remove geometry for attribute inspection
dw_df <- st_drop_geometry(dead_white)

# ------------------------------------------------------------
# 3. Inspect carcass records
# ------------------------------------------------------------

# Frequency of carcass records by method/status
histdead <- ggplot(dw_df, aes(x = Method)) +
  geom_bar() +
  xlab("Status") +
  ylab("Frequency") +
  labs(
    title = "Frequency of white rhino carcasses by status"
  ) +
  theme_classic()

print(histdead)

unique(dw_df$Method)

# Identify records where Year and YearDied differ
dw_df$Year <- as.numeric(as.character(dw_df$Year))
dw_df$YearDied <- as.numeric(as.character(dw_df$YearDied))

Differentyears <- dw_df %>%
  filter(
    !is.na(Year),
    !is.na(YearDied),
    Year != YearDied
  )

# Correct YearDied where it is recorded as zero
dw_df <- dw_df %>%
  mutate(
    YearDied = ifelse(
      YearDied == 0,
      Year,
      YearDied
    )
  )

# Check remaining discrepancies
Differentyears1 <- dw_df %>%
  filter(
    !is.na(Year),
    !is.na(YearDied),
    Year != YearDied
  )

# Frequency of white rhino carcasses by year of death
histdeadperyeardead <- ggplot(
  dw_df,
  aes(x = factor(YearDied))
) +
  geom_bar() +
  xlab("Year of death") +
  ylab("Count") +
  labs(
    title = "Frequency of white rhino carcasses by year of death"
  ) +
  theme_classic()

print(histdeadperyeardead)

# ------------------------------------------------------------
# 4. Retain records from 2011-2017
# ------------------------------------------------------------

dw_df <- dw_df %>%
  filter(
    YearDied %in% years
  )

# Retain corresponding spatial features
dead_white <- dead_white[
  as.numeric(as.character(dead_white$YearDied)) %in% years |
    (
      as.numeric(as.character(dead_white$YearDied)) == 0 &
        as.numeric(as.character(dead_white$Year)) %in% years
    ),
]

# Correct YearDied in the spatial object as well
dead_white$YearDied <- as.numeric(
  as.character(dead_white$YearDied)
)

dead_white$Year <- as.numeric(
  as.character(dead_white$Year)
)

dead_white$YearDied[
  is.na(dead_white$YearDied) |
    dead_white$YearDied == 0
] <- dead_white$Year[
  is.na(dead_white$YearDied) |
    dead_white$YearDied == 0
]

# Final year filter
dead_white <- dead_white[
  dead_white$YearDied %in% years,
]

# Check number of recorded deaths per year
table(dead_white$YearDied)

# ------------------------------------------------------------
# 5. Prepare carcass coordinates
# ------------------------------------------------------------

# Load environmental raster stack
Envrast <- rast(
  "dataUpdate/newEnviroStack_geo.tif"
)

# Read the corresponding layer names
env_names <- read.csv(
  "dataUpdate/newEnviroStack_geo_names.csv"
)$x

if (length(env_names) != nlyr(Envrast)) {
  stop("The number of environmental layer names does not match the raster stack.")
}

names(Envrast) <- env_names

# Transform spatial data to the environmental raster CRS
Krugershape <- st_transform(
  Krugershape,
  crs(Envrast)
)

dead_white <- st_transform(
  dead_white,
  crs(Envrast)
)

# Extract coordinates of observed carcass locations
dead_coords <- st_coordinates(dead_white)

dw_s1 <- st_drop_geometry(dead_white)

dw_s1$POINT_X <- dead_coords[, 1]
dw_s1$POINT_Y <- dead_coords[, 2]

# Add used and stratum identifiers
dw_s1$used <- 1
dw_s1$stratum <- seq_len(nrow(dw_s1))

# ------------------------------------------------------------
# 6. Generate five random available locations per carcass
# ------------------------------------------------------------

# Bounding box of southern KNP
knp_bbox <- st_bbox(Krugershape)

# Function to generate available points inside KNP
generate_pseudo_points <- function(
    case_row,
    polygon,
    bbox,
    n = 5
) {
  
  accepted <- matrix(
    ncol = 2,
    nrow = 0
  )
  
  colnames(accepted) <- c("POINT_X", "POINT_Y")
  
  while (nrow(accepted) < n) {
    
    remaining <- n - nrow(accepted)
    
    # Generate candidate locations
    candidates <- data.frame(
      POINT_X = runif(
        max(remaining * 2, 100),
        bbox["xmin"],
        bbox["xmax"]
      ),
      POINT_Y = runif(
        max(remaining * 2, 100),
        bbox["ymin"],
        bbox["ymax"]
      )
    )
    
    candidates_sf <- st_as_sf(
      candidates,
      coords = c("POINT_X", "POINT_Y"),
      crs = st_crs(polygon)
    )
    
    # Retain candidates falling inside KNP
    inside <- lengths(
      st_intersects(candidates_sf, polygon)
    ) > 0
    
    valid <- candidates[inside, , drop = FALSE]
    
    if (nrow(valid) > 0) {
      
      accepted <- rbind(
        accepted,
        as.matrix(valid)
      )
      
    }
  }
  
  accepted <- accepted[seq_len(n), , drop = FALSE]
  
  # Duplicate carcass attributes for available locations
  pseudo <- case_row[
    rep(1, n),
    ,
    drop = FALSE
  ]
  
  pseudo$POINT_X <- accepted[, "POINT_X"]
  pseudo$POINT_Y <- accepted[, "POINT_Y"]
  
  pseudo$used <- 0
  
  pseudo
}

# Generate five available locations for every carcass
pseudo_list <- lapply(
  seq_len(nrow(dw_s1)),
  function(i) {
    
    generate_pseudo_points(
      case_row = dw_s1[i, , drop = FALSE],
      polygon = Krugershape,
      bbox = knp_bbox,
      n = n.pseudo
    )
    
  }
)

dw_s_a <- bind_rows(pseudo_list)

# Combine observed and available locations
dw_st1 <- bind_rows(
  dw_s1,
  dw_s_a
)

# Ensure appropriate data types
dw_st1$used <- as.integer(dw_st1$used)
dw_st1$stratum <- as.integer(dw_st1$stratum)

# Check sampling design
table(dw_st1$used)

# Every stratum should contain one observed and five available locations
table(table(dw_st1$stratum))

# ------------------------------------------------------------
# 7. Load border shapefiles
# ------------------------------------------------------------

Eborder <- st_read(
  "Distance from E border.shp",
  quiet = TRUE
)

WBnoP <- st_read(
  "W border no private reserves.shp",
  quiet = TRUE
)

WBP <- st_read(
  "W border private reserves.shp",
  quiet = TRUE
)

SB <- st_read(
  "South border.shp",
  quiet = TRUE
)

# Transform all border layers to the environmental CRS
Eborder <- st_transform(Eborder, crs(Envrast))
WBnoP <- st_transform(WBnoP, crs(Envrast))
WBP <- st_transform(WBP, crs(Envrast))
SB <- st_transform(SB, crs(Envrast))

# Convert polygons to SpatVectors
mask_area <- vect(Krugershape)

Eborder_v <- vect(Eborder)
WBnoP_v <- vect(WBnoP)
WBP_v <- vect(WBP)
SB_v <- vect(SB)

# ------------------------------------------------------------
# 8. Generate distance-to-border rasters
# ------------------------------------------------------------

# Use the first environmental layer as the raster template
template <- Envrast[[1]]

# Rasterize each border
Eborder_ras <- rasterize(
  Eborder_v,
  template,
  field = 1
)

WBnoP_ras <- rasterize(
  WBnoP_v,
  template,
  field = 1
)

WBP_ras <- rasterize(
  WBP_v,
  template,
  field = 1
)

SB_ras <- rasterize(
  SB_v,
  template,
  field = 1
)

# Calculate Euclidean/geodesic distance from each border
Edist <- distance(Eborder_ras)
WnoPdist <- distance(WBnoP_ras)
WPdist <- distance(WBP_ras)
Sdist <- distance(SB_ras)

# Mask distances to the study area
Edist <- mask(Edist, mask_area)
WnoPdist <- mask(WnoPdist, mask_area)
WPdist <- mask(WPdist, mask_area)
Sdist <- mask(Sdist, mask_area)

# Assign variable names
names(Edist) <- "Edist"
names(WnoPdist) <- "WnoPdist"
names(WPdist) <- "WPdist"
names(Sdist) <- "Sdist"

# Optional visual inspection

# Save current graphical parameters
old_par <- par(no.readonly = TRUE)

# Arrange plots in 2 rows and 2 columns
par(mfrow = c(2, 2), mar = c(2, 2, 3, 4))

plot(Edist, colNA = "white")
plot(mask_area, add = TRUE, border = "black")

plot(Sdist, colNA = "white")
plot(mask_area, add = TRUE, border = "black")

plot(WnoPdist, colNA = "white")
plot(mask_area, add = TRUE, border = "black")

plot(WPdist, colNA = "white")
plot(mask_area, add = TRUE, border = "black")

# Restore graphical parameters
par(old_par)

# Save distance rasters
writeRaster(
  Edist,
  "Edist.tif",
  overwrite = TRUE
)

writeRaster(
  WnoPdist,
  "WnoPdist.tif",
  overwrite = TRUE
)

writeRaster(
  WPdist,
  "WPdist.tif",
  overwrite = TRUE
)

writeRaster(
  Sdist,
  "Sdist.tif",
  overwrite = TRUE
)

# ------------------------------------------------------------
# 9. Select environmental variables
# ------------------------------------------------------------

# Required environmental layers
required_layers <- c(
  "distRivers",
  "distRoads",
  "elevation",
  "slope",
  paste0("evi", years)
)

# Check that all requested layers exist
missing_layers <- setdiff(
  required_layers,
  names(Envrast)
)

if (length(missing_layers) > 0) {
  stop(
    paste(
      "Missing environmental layers:",
      paste(missing_layers, collapse = ", ")
    )
  )
}

# Select environmental layers
env_selected <- Envrast[[required_layers]]

# Combine environmental and border-distance rasters
Borderdist <- c(
  Edist,
  WnoPdist,
  WPdist,
  Sdist
)

names(Borderdist) <- c(
  "Edist",
  "WnoPdist",
  "WPdist",
  "Sdist"
)

# Complete raster stack for extraction
raster_stack <- c(
  env_selected,
  Borderdist
)

# ------------------------------------------------------------
# 10. Extract raster values at observed and available locations
# ------------------------------------------------------------

# Convert sampling locations to sf
knpData_sf <- st_as_sf(
  dw_st1,
  coords = c("POINT_X", "POINT_Y"),
  crs = st_crs(Krugershape),
  remove = FALSE
)

# Convert to terra SpatVector
knpData_v <- vect(knpData_sf)

# Extract all environmental values
raster_values <- terra::extract(
  raster_stack,
  knpData_v
)

# Remove the ID column returned by extract()
raster_values <- raster_values[
  ,
  -1,
  drop = FALSE
]

# Combine extracted values with carcass and pseudo-location data
dw_stv1 <- bind_cols(
  dw_st1,
  as.data.frame(raster_values)
)

# ------------------------------------------------------------
# 11. Prepare the annual EVI variable for pooled analysis
# ------------------------------------------------------------

# Select the EVI corresponding to each observation's year of death
dw_stv1 <- dw_stv1 %>%
  mutate(
    EVI = case_when(
      YearDied == 2011 ~ evi2011,
      YearDied == 2012 ~ evi2012,
      YearDied == 2013 ~ evi2013,
      YearDied == 2014 ~ evi2014,
      YearDied == 2015 ~ evi2015,
      YearDied == 2016 ~ evi2016,
      YearDied == 2017 ~ evi2017,
      TRUE ~ NA_real_
    ),
    Year = factor(
      YearDied,
      levels = years
    )
  )

# ------------------------------------------------------------
# 12. Clean extracted observations
# ------------------------------------------------------------

# Set negative distances to zero where appropriate
dw_stv1$distRivers[
  dw_stv1$distRivers < 0
] <- 0

dw_stv1$distRoads[
  dw_stv1$distRoads < 0
] <- 0

# Inspect missing values
colSums(is.na(dw_stv1))

#Inspect EVI missing values

sum(is.na(dw_stv1$EVI))

dw_stv1 %>%
  group_by(YearDied) %>%
  summarise(
    N = n(),
    Missing_EVI = sum(is.na(EVI)),
    Percentage = 100 * Missing_EVI / N
  )


# Retain only complete observations for the model variables
model_variables <- c(
  "used",
  "stratum",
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

dw_stv1 <- dw_stv1 %>%
  filter(
    if_all(
      all_of(model_variables),
      ~ !is.na(.x) & is.finite(.x)
    )
  )

# ------------------------------------------------------------
# 13. Final checks: pooled dataset
# ------------------------------------------------------------

# Number of observations
nrow(dw_stv1)

# Number of recorded deaths and available locations
table(dw_stv1$used)

# Number of sampling strata
length(unique(dw_stv1$stratum))

# Number of observations per stratum
table(table(dw_stv1$stratum))

# Number of observed deaths per year
table(
  dw_stv1$Year[dw_stv1$used == 1]
)

# Number of available locations per year
table(
  dw_stv1$Year[dw_stv1$used == 0]
)

# Check predictor distributions
summary(
  dw_stv1[, model_variables]
)

# Save pooled dataset
saveRDS(
  dw_stv1,
  "dw_stv1_pooled_upto30_2011_2017.rds"
)

write.csv(
  dw_stv1,
  "dw_stv1_pooled_upto30_2011_2017.csv",
  row.names = FALSE
)

# ============================================================
# END OF DATA PREPARATION
# ============================================================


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
#
# No training/test split.
# The model is fitted using all retained sampling sets
# for every combination.
# ============================================================


# ============================================================
# 0. PACKAGES AND RANDOM SEED
# ============================================================

library(dplyr)
library(survival)
library(ggplot2)
library(tibble)

set.seed(420)


# ============================================================
# 1. SETTINGS
# ============================================================

n_available_values <- c(1, 2, 3, 5, 10, 20, 30)

n_repetitions <- 100

predictors <- c(
  "distRivers",
  "distRoads",
  "elevation",
  "WnoPdist",
  "WPdist",
  "Sdist",
  "slope",
  "EVI"
)


# ============================================================
# 2. PREPARE COMPLETE-CASE DATA
# ============================================================

required_variables <- c(
  "used",
  "Year",
  "stratum_pool",
  predictors
)


# Combine all years
dw_pooled <- dw_stv1 %>%
  filter(YearDied >= 2011 & YearDied <= 2017) %>%
  mutate(
    Year = factor(YearDied),
    
    # Select the EVI value corresponding to the year
    EVI = case_when(
      YearDied == 2011 ~ evi2011,
      YearDied == 2012 ~ evi2012,
      YearDied == 2013 ~ evi2013,
      YearDied == 2014 ~ evi2014,
      YearDied == 2015 ~ evi2015,
      YearDied == 2016 ~ evi2016,
      YearDied == 2017 ~ evi2017
    ),
    
    # Ensure that strata are unique across years
    stratum_pool = interaction(YearDied, stratum, drop = TRUE)
  )

# Remove incomplete observations
dw_pooled <- dw_pooled %>%
  filter(complete.cases(
    used, Year, stratum_pool,
    distRivers, distRoads, elevation,
    WnoPdist, WPdist, Sdist, slope, EVI
  )) %>%
  droplevels()


dw_pooled %>%
  group_by(Year, stratum_pool) %>%
  summarise(
    n = n(),
    n_used = sum(used == 1),
    n_available = sum(used == 0),
    .groups = "drop"
  ) %>%
  count(Year, n, n_used, n_available)


dw_valid_rows <- dw_pooled %>%
  filter(
    complete.cases(
      across(all_of(required_variables))
    ),
    if_all(
      all_of(predictors),
      ~ is.finite(.x)
    )
  )


# ============================================================
# 3. IDENTIFY SAMPLING SETS WITH AT LEAST 30 CONTROLS
#
# Retaining the same sampling sets for all values of k
# ensures that differences in concordance are not caused
# by changes in the set of recorded incidents.
# ============================================================

set_check <- dw_valid_rows %>%
  group_by(Year, stratum_pool) %>%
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
  select(Year, stratum_pool)


dw_sensitivity <- dw_valid_rows %>%
  semi_join(
    valid_set_ids,
    by = c("Year", "stratum_pool")
  ) %>%
  droplevels()


# Diagnostics

sensitivity_set_check <- dw_sensitivity %>%
  group_by(Year, stratum_pool) %>%
  summarise(
    n_used = sum(used == 1),
    n_available = sum(used == 0),
    .groups = "drop"
  )

cat("\nSENSITIVITY DATASET\n")

cat(
  "Sampling sets:",
  nrow(sensitivity_set_check),
  "\n"
)

cat(
  "Recorded incidents:",
  sum(dw_sensitivity$used == 1),
  "\n"
)

cat(
  "Available locations:",
  sum(dw_sensitivity$used == 0),
  "\n"
)

cat("\nSampling sets retained per year:\n")

print(
  sensitivity_set_check %>%
    count(Year, name = "N_sampling_sets")
)

cat("\nDistribution of available locations per set:\n")

print(
  table(sensitivity_set_check$n_available)
)

stopifnot(
  all(sensitivity_set_check$n_used == 1),
  all(sensitivity_set_check$n_available >= 30)
)


# ============================================================
# 4. DEFINE THE MODEL
#
# Use the same model specification as in the holdout analysis.
# ============================================================

model_formula <- used ~
  Year:(distRivers + distRoads +
          elevation + WnoPdist + WPdist +
          Sdist + slope + EVI) +
  distRivers + distRoads +
  elevation + WnoPdist + WPdist +
  Sdist + slope + EVI


# ============================================================
# 5. SET-LEVEL CONCORDANCE FUNCTION
#
# Identical to the function in the holdout code:
#   1   = case prediction > control prediction
#   0.5 = tied predictions
#   0   = case prediction < control prediction
#
# First calculate the mean across controls within each set,
# then average across sampling sets.
# ============================================================

calculate_set_concordance <- function(data, predictions) {
  
  data$predicted_score <- as.numeric(predictions)
  
  set_results <- data %>%
    group_by(stratum_pool) %>%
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
  
  mean(set_results$concordance)
}


# ============================================================
# 6. RANDOMLY SELECT k AVAILABLE LOCATIONS PER SET
# ============================================================

sample_available_locations <- function(data, k) {
  
  sampled_data <- data %>%
    group_by(Year, stratum_pool) %>%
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
# 7. FIT THE FULL MODEL AND CALCULATE APPARENT CONCORDANCE
# ============================================================

run_full_model <- function(k, repetition) {
  
  result <- tibble(
    N_available = k,
    Repetition = repetition,
    Concordance = NA_real_,
    Fit_warning = FALSE,
    Fit_error = NA_character_
  )
  
  sampled_data <- sample_available_locations(
    dw_sensitivity,
    k
  )
  
  warning_detected <- FALSE
  
  fitted_model <- tryCatch(
    
    withCallingHandlers(
      
      clogit(
        formula = model_formula,
        data = sampled_data,
        method = "approximate"
      ),
      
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
      
      # Use only one fit when all 30 available locations
      # are included; otherwise, use 100 random repetitions.
      n_rep_k <- if (k == max(n_available_values)) 1 else n_repetitions
      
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
              cat("  Repetition", r, "of", n_repetitions, "\n")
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
    
    N_fits_with_warnings = sum(Fit_warning),
    
    Mean_concordance = mean(
      Concordance,
      na.rm = TRUE
    ),
    
    SD_concordance = sd(
      Concordance,
      na.rm = TRUE
    ),
    
    Minimum = min(
      Concordance,
      na.rm = TRUE
    ),
    
    Maximum = max(
      Concordance,
      na.rm = TRUE
    ),
    
    .groups = "drop"
    
  ) %>%
  
  arrange(N_available)


cat("\nSENSITIVITY ANALYSIS RESULTS\n")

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
    ylim = c(0.7, 0.75)
  ) +
  
  labs(
    x = "Number of available locations",
    y = "Concordance"
  ) +
  
  theme_bw() +
  
  theme(
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  )


print(p_sensitivity)


# ============================================================
# 11. SAVE RESULTS
# ============================================================

write.csv(
  sensitivity_results,
  "Available_location_sensitivity_raw.csv",
  row.names = FALSE
)

write.csv(
  sensitivity_summary,
  "Available_location_sensitivity_summary.csv",
  row.names = FALSE
)

ggsave(
  "Available_location_sensitivity.png",
  plot = p_sensitivity,
  width = 7,
  height = 5,
  dpi = 300
)


cat("\nSensitivity analysis completed.\n")


