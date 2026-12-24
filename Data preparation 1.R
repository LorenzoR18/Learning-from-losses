# ============================================================
# WHITE RHINO POACHING: DATA PREPARATION
# Model 5 environmental predictors
# Southern Kruger National Park, 2011-2017
#
# Predictors:
#   - distRoads_both       
#   - distRivers_12        
#   - EVI_2011 to EVI_2017 (new annual EVI rasters)
#   - elevation
#   - slope
#   - Edist
#   - WnoPdist
#   - WPdist
#   - Sdist
#
# Reference grid:
#   Original environmental raster grid
#   533 rows x 371 columns
#   WGS84 (EPSG:4326)
#
# Distances are expressed in kilometres.
# ============================================================


# ------------------------------------------------------------
# 1. Packages and working directory
# ------------------------------------------------------------

library(sf)
library(terra)
library(dplyr)
library(ggplot2)

setwd(
  "C:/Users/Lorenzo/OneDrive - Stellenbosch University/LorenzosProject/Data"
)

set.seed(420)

n.pseudo <- 5
years <- 2011:2017


# ------------------------------------------------------------
# 2. Load original environmental raster
# ------------------------------------------------------------

Envrast <- terra::rast(
  "dataUpdate/newEnviroStack_geo.tif"
)

env_names <- read.csv(
  "dataUpdate/newEnviroStack_geo_names.csv"
)$x

if (length(env_names) != terra::nlyr(Envrast)) {
  stop(
    "The number of environmental layer names does not ",
    "match the original raster stack."
  )
}

names(Envrast) <- env_names

# Use the original environmental grid as the reference grid.
template <- Envrast[[1]]

cat("\nREFERENCE GRID\n")
print(template)

# Check required original layers.
original_required <- c(
  "elevation",
  "slope"
)

missing_original <- setdiff(
  original_required,
  names(Envrast)
)

if (length(missing_original) > 0) {
  stop(
    "Missing original environmental layers: ",
    paste(missing_original, collapse = ", ")
  )
}


# ------------------------------------------------------------
# 3. Load distance to roads and rivers surfaces
# ------------------------------------------------------------

RoadRiver_dist <- terra::rast(
  "Sandra'sData/distance_surfaces_unique_20m.tif"
)

cat("\nROADS AND RIVERS'S ORIGINAL DISTANCE RASTER\n")
print(RoadRiver_dist)
print(names(RoadRiver_dist))

required_RoadRiver_layers <- c(
  "DRDG",
  "DRDT",
  "DRV1",
  "DRV2"
)

missing_RoadRiver <- setdiff(
  required_RoadRiver_layers,
  names(RoadRiver_dist)
)

if (length(missing_RoadRiver) > 0) {
  stop(
    "Missing layers in roads and rivers's distance raster: ",
    paste(missing_RoadRiver, collapse = ", ")
  )
}


# ------------------------------------------------------------
# 4. Reconstruct selected road-distance raster
# ------------------------------------------------------------

roads <- RoadRiver_dist[[
  c("DRDG", "DRDT")
]]

distRoads_both <- terra::app(
  roads,
  fun = min,
  na.rm = TRUE
)

names(distRoads_both) <- "distRoads_both"


# ------------------------------------------------------------
# 5. Reconstruct selected river-distance raster
# ------------------------------------------------------------

rivers <- RoadRiver_dist[[
  c("DRV1", "DRV2")
]]

distRivers_12 <- terra::app(
  rivers,
  fun = min,
  na.rm = TRUE
)

names(distRivers_12) <- "distRivers_12"


# ------------------------------------------------------------
# 6. Check reconstructed distance to roads and rivers rasters
# ------------------------------------------------------------

cat("\nRECONSTRUCTED DISTANCE TO ROADS AND RIVERS RASTERS\n")

print(distRoads_both)
print(terra::minmax(distRoads_both))

print(distRivers_12)
print(terra::minmax(distRivers_12))

# The two reconstructed rasters must have identical geometry.
if (!terra::compareGeom(
  distRoads_both,
  distRivers_12,
  stopOnError = FALSE
)) {
  stop(
    "Reconstructed road and river rasters ",
    "do not have identical geometry."
  )
}


# ------------------------------------------------------------
# 7. Load annual EVI rasters
# ------------------------------------------------------------

evi_dir <- paste0(
  "C:/Users/Lorenzo/OneDrive - Stellenbosch University/",
  "LorenzosProject/Raster/",
  "Annual_EVI_MOD13Q1_2011_2017_Kruger"
)

evi_files <- file.path(
  evi_dir,
  paste0(
    "Annual_EVI_",
    years,
    "_Kruger.tif"
  )
)

if (!all(file.exists(evi_files))) {
  stop(
    "The following EVI files could not be found:\n",
    paste(
      evi_files[!file.exists(evi_files)],
      collapse = "\n"
    )
  )
}

evi_rasters <- lapply(
  evi_files,
  terra::rast
)

names(evi_rasters) <- paste0(
  "EVI_",
  years
)

# Each file must contain exactly one raster layer.
if (!all(
  vapply(
    evi_rasters,
    terra::nlyr,
    numeric(1)
  ) == 1
)) {
  stop(
    "At least one annual EVI file contains more than ",
    "one raster layer."
  )
}

# Assign explicit names, irrespective of internal TIFF names.
for (i in seq_along(evi_rasters)) {
  names(evi_rasters[[i]]) <- paste0(
    "EVI_",
    years[i]
  )
}


# ------------------------------------------------------------
# 8. Check source raster geometry
# ------------------------------------------------------------

cat("\nCHECKING SOURCE RASTER GEOMETRY\n")

for (i in seq_along(evi_rasters)) {
  
  x <- evi_rasters[[i]]
  
  cat("\n", names(evi_rasters)[i], "\n")
  
  cat("\nDimensions:\n")
  print(c(
    rows = terra::nrow(x),
    columns = terra::ncol(x)
  ))
  
  cat("\nResolution:\n")
  print(terra::res(x), digits = 15)
  
  cat("\nExtent:\n")
  print(terra::ext(x), digits = 15)
  
  cat("\nOrigin:\n")
  print(terra::origin(x), digits = 15)
  
  cat("\nCRS:\n")
  print(terra::crs(x))
}

cat("\nRECONSTRUCTED DISTANCE TO ROADS AND RIVERS RASTERS\n")

cat("\nDimensions:\n")
print(c(
  rows = terra::nrow(distRoads_both),
  columns = terra::ncol(distRoads_both)
))

cat("\nResolution:\n")
print(terra::res(distRoads_both), digits = 15)

cat("\nExtent:\n")
print(terra::ext(distRoads_both), digits = 15)

cat("\nOrigin:\n")
print(terra::origin(distRoads_both), digits = 15)

cat("\nCRS:\n")
print(terra::crs(distRoads_both))

# ------------------------------------------------------------
# 9. Reproject distance and EVI rasters
# ------------------------------------------------------------

# Road and river distance rasters are in WGS 84 / UTM zone 36S.
# Annual EVI rasters are in the MODIS sinusoidal projection.
# The original environmental stack is in WGS 84 (EPSG:4326).
#
# All new rasters are projected onto the original
# environmental raster template.


# ------------------------------------------------------------
# 9a. Reproject road distance
# ------------------------------------------------------------

distRoads_projected <- terra::project(
  distRoads_both,
  template,
  method = "bilinear"
)

names(distRoads_projected) <- "distRoads_both"


# ------------------------------------------------------------
# 9b. Reproject river distance
# ------------------------------------------------------------

distRivers_projected <- terra::project(
  distRivers_12,
  template,
  method = "bilinear"
)

names(distRivers_projected) <- "distRivers_12"


# ------------------------------------------------------------
# 9c. Convert new distances from metres to kilometres
# ------------------------------------------------------------

# Road and river distances rasters are in metres.
# The model preparation data use kilometres.

distRoads_projected <- distRoads_projected / 1000
distRivers_projected <- distRivers_projected / 1000

names(distRoads_projected) <- "distRoads_both"
names(distRivers_projected) <- "distRivers_12"


# ------------------------------------------------------------
# 9d. Reproject annual EVI rasters
# ------------------------------------------------------------

evi_projected <- lapply(
  evi_rasters,
  function(x) {
    
    terra::project(
      x,
      template,
      method = "bilinear"
    )
    
  }
)

names(evi_projected) <- paste0(
  "EVI_",
  years
)

for (i in seq_along(evi_projected)) {
  names(evi_projected[[i]]) <- paste0(
    "EVI_",
    years[i]
  )
}


# ------------------------------------------------------------
# 10. Verify all new rasters against reference grid
# ------------------------------------------------------------

new_rasters <- c(
  list(distRoads_projected),
  list(distRivers_projected),
  evi_projected
)

names(new_rasters) <- c(
  "distRoads_both",
  "distRivers_12",
  paste0("EVI_", years)
)

cat("\nVERIFYING NEW RASTER GEOMETRY\n")

for (i in seq_along(new_rasters)) {
  
  cat("\nChecking:", names(new_rasters)[i], "\n")
  
  if (!terra::compareGeom(
    new_rasters[[i]],
    template,
    stopOnError = FALSE
  )) {
    stop(
      "Geometry mismatch after projection: ",
      names(new_rasters)[i]
    )
  }
  
  print(
    c(
      rows = terra::nrow(new_rasters[[i]]),
      columns = terra::ncol(new_rasters[[i]])
    )
  )
}

cat(
  "\nAll new rasters now match the original ",
  "environmental reference grid.\n"
)


# ------------------------------------------------------------
# 11. Load KNP boundary and create old boundary distances
# ------------------------------------------------------------

Krugershape <- sf::st_read(
  "boundary_kruger_H7_south_geo.shp",
  quiet = TRUE
)

Krugershape <- sf::st_transform(
  Krugershape,
  terra::crs(template)
)

mask_area <- terra::vect(Krugershape)


# ------------------------------------------------------------
# 12. Load original boundary shapefiles
# ------------------------------------------------------------

Eborder <- sf::st_read(
  "Distance from E border.shp",
  quiet = TRUE
)

WBnoP <- sf::st_read(
  "W border no private reserves.shp",
  quiet = TRUE
)

WBP <- sf::st_read(
  "W border private reserves.shp",
  quiet = TRUE
)

SB <- sf::st_read(
  "South border.shp",
  quiet = TRUE
)

# Transform all boundary layers to the reference CRS.

Eborder <- sf::st_transform(
  Eborder,
  terra::crs(template)
)

WBnoP <- sf::st_transform(
  WBnoP,
  terra::crs(template)
)

WBP <- sf::st_transform(
  WBP,
  terra::crs(template)
)

SB <- sf::st_transform(
  SB,
  terra::crs(template)
)

# Convert to SpatVectors.

Eborder_v <- terra::vect(Eborder)
WBnoP_v <- terra::vect(WBnoP)
WBP_v <- terra::vect(WBP)
SB_v <- terra::vect(SB)


# ------------------------------------------------------------
# 13. Rasterise boundaries on original reference grid
# ------------------------------------------------------------

Eborder_ras <- terra::rasterize(
  Eborder_v,
  template,
  field = 1
)

WBnoP_ras <- terra::rasterize(
  WBnoP_v,
  template,
  field = 1
)

WBP_ras <- terra::rasterize(
  WBP_v,
  template,
  field = 1
)

SB_ras <- terra::rasterize(
  SB_v,
  template,
  field = 1
)


# ------------------------------------------------------------
# 14. Calculate original boundary distances
# ------------------------------------------------------------

# Distances are calculated in metres and converted to km.

Edist <- terra::distance(
  Eborder_ras
) / 1000

WnoPdist <- terra::distance(
  WBnoP_ras
) / 1000

WPdist <- terra::distance(
  WBP_ras
) / 1000

Sdist <- terra::distance(
  SB_ras
) / 1000


# ------------------------------------------------------------
# 15. Mask boundary distances to southern KNP
# ------------------------------------------------------------

Edist <- terra::mask(
  Edist,
  mask_area
)

WnoPdist <- terra::mask(
  WnoPdist,
  mask_area
)

WPdist <- terra::mask(
  WPdist,
  mask_area
)

Sdist <- terra::mask(
  Sdist,
  mask_area
)

names(Edist) <- "Edist"
names(WnoPdist) <- "WnoPdist"
names(WPdist) <- "WPdist"
names(Sdist) <- "Sdist"


# ------------------------------------------------------------
# 16. Check original boundary-distance geometry
# ------------------------------------------------------------

old_boundary_rasters <- list(
  Edist,
  WnoPdist,
  WPdist,
  Sdist
)

names(old_boundary_rasters) <- c(
  "Edist",
  "WnoPdist",
  "WPdist",
  "Sdist"
)

for (i in seq_along(old_boundary_rasters)) {
  
  if (!terra::compareGeom(
    old_boundary_rasters[[i]],
    template,
    stopOnError = FALSE
  )) {
    stop(
      "Boundary-distance geometry mismatch: ",
      names(old_boundary_rasters)[i]
    )
  }
}


# ------------------------------------------------------------
# 17. Select elevation and slope
# ------------------------------------------------------------

elevation <- Envrast[["elevation"]]
slope <- Envrast[["slope"]]

names(elevation) <- "elevation"
names(slope) <- "slope"


# ------------------------------------------------------------
# 18. Assemble final raster stack
# ------------------------------------------------------------

# Combine the seven projected annual EVI rasters.
# Each element of evi_projected is already a SpatRaster.

EVI_stack <- terra::rast(evi_projected)

names(EVI_stack) <- paste0(
  "EVI_",
  years
)

# Check the EVI stack.
cat("\nCOMBINED EVI RASTER STACK\n")
print(EVI_stack)

if (terra::nlyr(EVI_stack) != length(years)) {
  stop("The EVI stack does not contain exactly seven layers.")
}

# Combine all Model 5 raster components.
raster_components <- list(
  distRoads_projected,
  distRivers_projected,
  elevation,
  slope,
  Edist,
  WnoPdist,
  WPdist,
  Sdist,
  EVI_stack
)

# Check that all components are SpatRaster objects.
if (!all(vapply(
  raster_components,
  inherits,
  logical(1),
  what = "SpatRaster"
))) {
  stop("At least one raster component is not a SpatRaster.")
}

# Combine the raster components.
raster_stack_M5 <- terra::rast(
  raster_components
)

# Assign explicit layer names.
names(raster_stack_M5) <- c(
  "distRoads_both",
  "distRivers_12",
  "elevation",
  "slope",
  "Edist",
  "WnoPdist",
  "WPdist",
  "Sdist",
  paste0("EVI_", years)
)

# Check the resulting stack.
cat("\nFINAL MODEL 5 RASTER STACK\n")
print(raster_stack_M5)

cat("\nLayer names:\n")
print(names(raster_stack_M5))

cat("\nNumber of layers:\n")
print(terra::nlyr(raster_stack_M5))

if (terra::nlyr(raster_stack_M5) != 15) {
  stop("The final Model 5 raster stack does not contain 15 layers.")
}

# ------------------------------------------------------------
# 19. Final geometry checks
# ------------------------------------------------------------

cat("\nFINAL RASTER STACK\n")

print(raster_stack_M5)

cat("\nLayer names:\n")
print(names(raster_stack_M5))

cat("\nDimensions:\n")

print(
  c(
    rows = terra::nrow(raster_stack_M5),
    columns = terra::ncol(raster_stack_M5),
    layers = terra::nlyr(raster_stack_M5)
  )
)

# Every layer must match the reference grid.

for (i in seq_len(terra::nlyr(raster_stack_M5))) {
  
  if (!terra::compareGeom(
    raster_stack_M5[[i]],
    template,
    stopOnError = FALSE
  )) {
    stop(
      "Final stack contains a geometry mismatch in layer: ",
      names(raster_stack_M5)[i]
    )
  }
}

cat("\nAll final raster layers have identical geometry.\n")

# Confirm that the complete stack matches the reference grid.
if (!terra::compareGeom(
  raster_stack_M5,
  template,
  stopOnError = FALSE
)) {
  stop("The final Model 5 stack does not match the reference grid.")
}

# ------------------------------------------------------------
# 20. Inspect raster values
# ------------------------------------------------------------

cat("\nFINAL RASTER MINIMUM AND MAXIMUM\n")

print(
  terra::minmax(raster_stack_M5)
)

# Distance variables should now be in kilometres.
cat("\nNew road-distance range (km):\n")
print(
  terra::minmax(
    raster_stack_M5[["distRoads_both"]]
  )
)

cat("\nNew river-distance range (km):\n")
print(
  terra::minmax(
    raster_stack_M5[["distRivers_12"]]
  )
)


# ============================================================
# FIGURE: DISTANCE TO RIVERS, ROADS AND BOUNDARIES
# Six panels: 3 rows x 2 columns
# ============================================================

# Collect the six distance rasters in the required order.

distance_rasters <- list(
  distRivers_projected,
  distRoads_projected,
  Edist,
  WnoPdist,
  WPdist,
  Sdist
)

distance_titles <- c(
  "(a) Distance to rivers (km)",
  "(b) Distance to roads (km)",
  "(c) Distance to eastern boundary (km)",
  "(d) Distance to western boundary without private reserves (km)",
  "(e) Distance to western boundary with private reserves (km)",
  "(f) Distance to southern boundary (km)"
)

distance_letters <- c("(a)", "(b)", "(c)", "(d)", "(e)", "(f)")

# Check that all six rasters match the reference grid.

for (i in seq_along(distance_rasters)) {
  
  if (!terra::compareGeom(
    distance_rasters[[i]],
    template,
    stopOnError = FALSE
  )) {
    stop(
      "Distance raster does not match the reference grid: ",
      distance_titles[i]
    )
  }
  
}

# Save current graphical parameters.

old_par <- graphics::par(no.readonly = TRUE)

# Open PNG graphics device.

png(
  filename = "Figure_distance_rivers_roads_boundaries.png",
  width = 16,
  height = 20,
  units = "cm",
  res = 600
)

# Arrange plots in 3 rows and 2 columns.

par(
  mfrow = c(3, 2),
  mar = c(3, 3.5, 3.5, 5),
  oma = c(0, 0, 0, 0),
  mgp = c(2.2, 0.7, 0)
)

# Plot the six distance rasters.

for (i in seq_along(distance_rasters)) {
  
  plot(
    distance_rasters[[i]],
    colNA = "white",
    main = distance_letters[i]
  )
  
  plot(
    mask_area,
    add = TRUE,
    border = "black",
    lwd = 0.8
  )
  
}

# Close PNG device.

dev.off()

# Restore graphical parameters.

par(old_par)

cat(
  "\nSaved figure: ",
  "Figure_distance_rivers_roads_boundaries.png\n"
)

# ------------------------------------------------------------
# 21. Save final raster stack
# ------------------------------------------------------------

terra::writeRaster(
  raster_stack_M5,
  "raster_stack_Model5.tif",
  overwrite = TRUE
)

cat(
  "\nSaved raster stack: raster_stack_Model5.tif\n"
)



# ============================================================
# 22. PREPARE OBSERVED AND AVAILABLE LOCATIONS
# ============================================================

# ------------------------------------------------------------
# 22a. Load KNP boundary and white rhino carcass data
# ------------------------------------------------------------

Krugershape <- sf::st_read(
  "boundary_kruger_H7_south_geo.shp",
  quiet = TRUE
)

dead <- sf::st_read(
  "rhino_dead_geo_krugerSouth_2007_to_2017.shp",
  quiet = TRUE
)

# Retain white rhinos
dead_white <- dead %>%
  dplyr::filter(Species == "White")

# Correct YearDied where it is recorded as zero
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

# Retain 2011-2017
dead_white <- dead_white[
  dead_white$YearDied %in% years,
]

# Check carcass records by year
cat("\nOBSERVED WHITE RHINO DEATHS BY YEAR\n")
print(table(dead_white$YearDied))

if (nrow(dead_white) == 0) {
  stop("No white rhino carcass records found for 2011-2017.")
}



# Frequency of carcass records by method/status
histdead <- ggplot(dead_white, aes(x = Method)) +
  geom_bar() +
  xlab("Status") +
  ylab("Count") +
  labs(
    #    title = "Frequency of white rhino carcasses by status"
  ) +
  theme_classic()

print(histdead)

unique(dead_white$Method)

# Identify records where Year and YearDied differ
dead_white$Year <- as.numeric(as.character(dead_white$Year))
dead_white$YearDied <- as.numeric(as.character(dead_white$YearDied))

Differentyears <- dead_white %>%
  filter(
    !is.na(Year),
    !is.na(YearDied),
    Year != YearDied
  )

# Correct YearDied where it is recorded as zero
dw_df <- dead_white %>%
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

# ggsave(
#   filename = "Figure_carcass_status_year.png",
#   plot = histdead_combined,
#   width = 12.25,
#   height = 17.88,
#   units = "cm",
#   dpi = 600,
#   bg = "white"
# )


# ------------------------------------------------------------
# 22b. Transform spatial data to reference CRS
# ------------------------------------------------------------

Krugershape <- sf::st_transform(
  Krugershape,
  terra::crs(template)
)

dead_white <- sf::st_transform(
  dead_white,
  terra::crs(template)
)

# Check polygon validity
if (any(!sf::st_is_valid(Krugershape))) {
  Krugershape <- sf::st_make_valid(Krugershape)
}


# ------------------------------------------------------------
# 22c. Extract observed carcass coordinates
# ------------------------------------------------------------

dead_coords <- sf::st_coordinates(dead_white)

dw_s1 <- sf::st_drop_geometry(dead_white)

dw_s1$POINT_X <- dead_coords[, 1]
dw_s1$POINT_Y <- dead_coords[, 2]

# Add used and stratum identifiers
dw_s1$used <- 1L
dw_s1$stratum <- seq_len(nrow(dw_s1))

# Check observed locations
cat("\nNUMBER OF OBSERVED LOCATIONS\n")
print(nrow(dw_s1))


# ============================================================
# 23. GENERATE FIVE AVAILABLE LOCATIONS PER CARCASS
# ============================================================

knp_bbox <- sf::st_bbox(Krugershape)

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
  
  colnames(accepted) <- c(
    "POINT_X",
    "POINT_Y"
  )
  
  while (nrow(accepted) < n) {
    
    remaining <- n - nrow(accepted)
    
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
    
    candidates_sf <- sf::st_as_sf(
      candidates,
      coords = c("POINT_X", "POINT_Y"),
      crs = sf::st_crs(polygon)
    )
    
    inside <- lengths(
      sf::st_intersects(
        candidates_sf,
        polygon
      )
    ) > 0
    
    valid <- candidates[
      inside,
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

dw_s_a <- dplyr::bind_rows(pseudo_list)

# Combine observed and available locations
dw_st1 <- dplyr::bind_rows(
  dw_s1,
  dw_s_a
)

# Ensure appropriate data types
dw_st1$used <- as.integer(dw_st1$used)
dw_st1$stratum <- as.integer(dw_st1$stratum)

# Check sampling design
cat("\nSAMPLING DESIGN\n")
print(table(dw_st1$used))

cat("\nNUMBER OF LOCATIONS PER STRATUM\n")
print(table(table(dw_st1$stratum)))

# Expected: one observed and five available locations per stratum
if (
  nrow(dw_s_a) != nrow(dw_s1) * n.pseudo
) {
  stop("The number of generated available locations is incorrect.")
}


# ============================================================
# 24. EXTRACT RASTER VALUES AT ALL LOCATIONS
# ============================================================

# Convert sampling locations to sf
knpData_sf <- sf::st_as_sf(
  dw_st1,
  coords = c("POINT_X", "POINT_Y"),
  crs = sf::st_crs(Krugershape),
  remove = FALSE
)

# Convert to terra SpatVector
knpData_v <- terra::vect(knpData_sf)

# Extract all raster values
raster_values <- terra::extract(
  raster_stack_M5,
  knpData_v
)

# Remove ID column returned by extract()
raster_values <- raster_values[
  ,
  -1,
  drop = FALSE
]

# Combine extracted values with carcass and pseudo-location data
dw_stv1 <- dplyr::bind_cols(
  dw_st1,
  as.data.frame(raster_values)
)

cat("\nEXTRACTION COMPLETED\n")
cat("Number of extracted locations:", nrow(dw_stv1), "\n")

# Check extracted predictor names
cat("\nEXTRACTED RASTER VARIABLES\n")
print(names(raster_values))


# ============================================================
# 25. PREPARE ANNUAL EVI VARIABLE
# ============================================================

# Select the EVI corresponding to each observation's year
evi_columns <- paste0(
  "EVI_",
  years
)

dw_stv1 <- dw_stv1 %>%
  dplyr::mutate(
    EVI = dplyr::case_when(
      YearDied == 2011 ~ EVI_2011,
      YearDied == 2012 ~ EVI_2012,
      YearDied == 2013 ~ EVI_2013,
      YearDied == 2014 ~ EVI_2014,
      YearDied == 2015 ~ EVI_2015,
      YearDied == 2016 ~ EVI_2016,
      YearDied == 2017 ~ EVI_2017,
      TRUE ~ NA_real_
    ),
    Year = factor(
      YearDied,
      levels = years
    )
  )


# ============================================================
# 26. INSPECT EXTRACTED VALUES AND MISSING DATA
# ============================================================

model_variables <- c(
  "used",
  "stratum",
  "Year",
  "distRoads_both",
  "distRivers_12",
  "elevation",
  "slope",
  "Edist",
  "WnoPdist",
  "WPdist",
  "Sdist",
  "EVI"
)

# Check that all expected variables exist
missing_model_variables <- setdiff(
  model_variables,
  names(dw_stv1)
)

if (length(missing_model_variables) > 0) {
  stop(
    "Missing model variables: ",
    paste(missing_model_variables, collapse = ", ")
  )
}

# Missing values in all extracted variables
cat("\nMISSING VALUES IN EXTRACTED DATA\n")
print(
  colSums(
    is.na(
      dw_stv1[, c(model_variables, evi_columns)]
    )
  )
)

# Missing EVI values by year
cat("\nMISSING EVI VALUES BY YEAR\n")

print(
  dw_stv1 %>%
    dplyr::group_by(YearDied) %>%
    dplyr::summarise(
      N = dplyr::n(),
      Missing_EVI = sum(is.na(EVI)),
      Percentage = 100 * Missing_EVI / N,
      .groups = "drop"
    )
)



# ============================================================
# 27. CLEAN EXTRACTED DATA
# ============================================================

# Replace negative distance values with zero.
# Retain all observations, including those with fewer than
# five available locations.

distance_variables <- c(
  "distRoads_both",
  "distRivers_12",
  "Edist",
  "WnoPdist",
  "WPdist",
  "Sdist"
)

for (v in distance_variables) {
  
  dw_stv1[[v]][
    !is.na(dw_stv1[[v]]) &
      dw_stv1[[v]] < 0
  ] <- 0
  
}


# ============================================================
# 28. COUNT AVAILABLE LOCATIONS IN EVERY STRATUM
# ============================================================

# Count available locations before any observations
# are excluded due to missing predictor values.

strata_available <- dw_stv1 %>%
  dplyr::filter(used == 0) %>%
  dplyr::count(
    stratum,
    name = "n_available"
  )

strata_summary <- data.frame(
  stratum = sort(unique(dw_stv1$stratum))
) %>%
  dplyr::left_join(
    strata_available,
    by = "stratum"
  )

strata_summary$n_available[
  is.na(strata_summary$n_available)
] <- 0

cat("\n========================================\n")
cat("AVAILABLE LOCATIONS BEFORE FILTERING\n")
cat("========================================\n")

cat("\nNumber of strata:\n")
print(nrow(strata_summary))

cat("\nDistribution of available locations per stratum:\n")
print(table(strata_summary$n_available))

cat("\nStrata with fewer than five available locations:\n")
print(sum(strata_summary$n_available < 5))

cat("\nStrata with no available locations:\n")
print(sum(strata_summary$n_available == 0))


# Save the available-location summary.

# write.csv(
#   strata_summary,
#   "strata_available_locations_summary.csv",
#   row.names = FALSE
# )


# ============================================================
# 29. CREATE MODEL-READY DATASET
# ============================================================

# IMPORTANT:
# dw_stv1 remains the complete extracted dataset.
#
# dw_stv1_model is a separate dataset containing observations
# with complete and finite values for the selected predictors.
#
# Strata are NOT excluded because they have fewer than five
# available locations.

# Identify complete observations.

complete_rows <- complete.cases(
  dw_stv1[, model_variables, drop = FALSE]
)

# Identify numeric model variables.
# Year is a factor and is therefore excluded from is.finite().

numeric_variables <- model_variables[
  vapply(
    dw_stv1[, model_variables, drop = FALSE],
    is.numeric,
    logical(1)
  )
]

# Check that numeric variables contain finite values.

finite_rows <- rep(TRUE, nrow(dw_stv1))

for (v in numeric_variables) {
  
  finite_rows <- finite_rows &
    is.finite(dw_stv1[[v]])
  
}

# Create a separate model-ready dataset.
# Do not overwrite or remove observations from dw_stv1.

dw_stv1_model <- dw_stv1[
  complete_rows & finite_rows,
  ,
  drop = FALSE
]

cat("\n========================================\n")
cat("MODEL-READY DATASET\n")
cat("========================================\n")

cat("\nOriginal extracted observations:\n")
print(nrow(dw_stv1))

cat("\nObservations retained for modelling:\n")
print(nrow(dw_stv1_model))

cat("\nObservations excluded due to missing/non-finite values:\n")
print(nrow(dw_stv1) - nrow(dw_stv1_model))

cat("\nStrata in original extracted dataset:\n")
print(length(unique(dw_stv1$stratum)))

cat("\nStrata represented in model-ready dataset:\n")
print(length(unique(dw_stv1_model$stratum)))


# ============================================================
# 30. CHECK STRATA AFTER DATA FILTERING
# ============================================================

# Count used and available locations in the model-ready data.

model_strata_counts <- dw_stv1_model %>%
  dplyr::group_by(stratum) %>%
  dplyr::summarise(
    n_used = sum(used == 1),
    n_available = sum(used == 0),
    n_total = dplyr::n(),
    .groups = "drop"
  )

# Include every original stratum, even if no observations
# from that stratum remain in the model-ready dataset.

stratum_check <- data.frame(
  stratum = sort(unique(dw_stv1$stratum))
) %>%
  dplyr::left_join(
    model_strata_counts,
    by = "stratum"
  )

stratum_check$n_used[
  is.na(stratum_check$n_used)
] <- 0

stratum_check$n_available[
  is.na(stratum_check$n_available)
] <- 0

stratum_check$n_total[
  is.na(stratum_check$n_total)
] <- 0


cat("\n========================================\n")
cat("STRATUM CHECK AFTER DATA FILTERING\n")
cat("========================================\n")

cat("\nTotal original strata:\n")
print(nrow(stratum_check))

cat("\nDistribution of available locations per stratum:\n")
print(table(stratum_check$n_available))

cat("\nStrata with fewer than five available locations:\n")
print(sum(stratum_check$n_available < 5))

cat("\nStrata with no available locations:\n")
print(sum(stratum_check$n_available == 0))

cat("\nStrata with exactly one observed location:\n")
print(sum(stratum_check$n_used == 1))

cat("\nStrata with no observed location remaining:\n")
print(sum(stratum_check$n_used == 0))


# Identify strata with fewer than five available locations.
# These are reported, NOT removed.

strata_with_fewer_than_five <- stratum_check %>%
  dplyr::filter(n_available < 5)

# write.csv(
#   strata_with_fewer_than_five,
#   "strata_with_fewer_than_five_available_Model5.csv",
#   row.names = FALSE
# )

# Save the full stratum summary.

# write.csv(
#   stratum_check,
#   "strata_summary_Model5.csv",
#   row.names = FALSE
# )


# ============================================================
# 31. FINAL MODEL-READY DATASET SUMMARY
# ============================================================

cat("\n========================================\n")
cat("FINAL MODEL-READY DATASET\n")
cat("========================================\n")

cat("\nTotal observations:\n")
print(nrow(dw_stv1_model))

cat("\nUsed / available locations:\n")
print(table(dw_stv1_model$used))

cat("\nNumber of strata represented:\n")
print(length(unique(dw_stv1_model$stratum)))

cat("\nObservations per stratum:\n")
print(table(table(dw_stv1_model$stratum)))

cat("\nObserved deaths per year:\n")

print(
  table(
    dw_stv1_model$Year[
      dw_stv1_model$used == 1
    ]
  )
)

cat("\nAvailable locations per year:\n")

print(
  table(
    dw_stv1_model$Year[
      dw_stv1_model$used == 0
    ]
  )
)

cat("\nPredictor summaries:\n")

print(
  summary(
    dw_stv1_model[, model_variables, drop = FALSE]
  )
)


# ============================================================
# 32. SAVE FINAL PREPARATION OBJECTS
# ============================================================

# Save the complete raster stack.

terra::writeRaster(
  raster_stack_M5,
  "raster_stack_Model5.tif",
  overwrite = TRUE
)

# Save all extracted observations.
# This includes observations with missing predictor values.

# saveRDS(
#   dw_stv1,
#   "dw_stv1_Model5_all_extracted.rds"
# )
# 
# write.csv(
#   dw_stv1,
#   "dw_stv1_Model5_all_extracted.csv",
#   row.names = FALSE
# )

# Save the separate model-ready dataset.

# saveRDS(
#   dw_stv1_model,
#   "dw_stv1_Model5_model_ready.rds"
# )
# 
# write.csv(
#   dw_stv1_model,
#   "dw_stv1_Model5_model_ready.csv",
#   row.names = FALSE
# )


cat("\n========================================\n")
cat("DATA PREPARATION COMPLETED\n")
cat("========================================\n")

cat("\nSaved files:\n")
cat("- raster_stack_Model5.tif\n")
cat("- dw_stv1_Model5_all_extracted.rds\n")
cat("- dw_stv1_Model5_all_extracted.csv\n")
cat("- dw_stv1_Model5_model_ready.rds\n")
cat("- dw_stv1_Model5_model_ready.csv\n")
cat("- strata_available_locations_summary.csv\n")
cat("- strata_with_fewer_than_five_available_Model5.csv\n")
cat("- strata_summary_Model5.csv\n")
