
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

n.pseudo <- 5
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
#    title = "Frequency of white rhino carcasses by status"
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
#    title = "Frequency of white rhino carcasses by year of death"
  ) +
  theme_classic()

print(histdeadperyeardead)

library(patchwork)

histdead_combined <- histdead /
  histdeadperyeardead +
  plot_layout(ncol = 1) +
  plot_annotation(
    tag_levels = "a",
    tag_suffix = ")"
  ) &
  theme(
    plot.tag = element_text(
      face = "bold",
      size = 11
    ),
    plot.tag.position = c(0, 1)
  )

print(histdead_combined)

ggsave(
  filename = "Figure_carcass_status_year.png",
  plot = histdead_combined,
  width = 12.25,
  height = 17.88,
  units = "cm",
  dpi = 600,
  bg = "white"
)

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

# Calculate Euclidean/geodesic distance from each border in km
Edist <- distance(Eborder_ras)/1000
WnoPdist <- distance(WBnoP_ras)/1000
WPdist <- distance(WBP_ras)/1000
Sdist <- distance(SB_ras)/1000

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


# Save current graphical parameters
old_par <- par(no.readonly = TRUE)

png(
  filename = "Figure_boundary_distances.png",
  width = 12,
  height = 12,
  units = "cm",
  res = 600
)


par(
  mfrow = c(2, 2),
  mar = c(3, 4.5, 3.5, 5),
  oma = c(0, 0, 0, 0),
  mgp = c(2.5, 0.7, 0)
)


plot(Edist, colNA = "white",
     main = "(a)")
plot(mask_area, add = TRUE, border = "black")

plot(Sdist, colNA = "white",
     main = "(b)")
plot(mask_area, add = TRUE, border = "black")

plot(WnoPdist, colNA = "white",
     main = "(c)")
plot(mask_area, add = TRUE, border = "black")

plot(WPdist, colNA = "white",
     main = "(d)")
plot(mask_area, add = TRUE, border = "black")

dev.off()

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
  "dw_stv1_pooled_2011_2017.rds"
)

write.csv(
  dw_stv1,
  "dw_stv1_pooled_2011_2017.csv",
  row.names = FALSE
)

# ============================================================
# END OF DATA PREPARATION
# ============================================================
