# Data Preparation Script for SDM Analysis
# This script handles all data loading, cleaning, and preparation steps

# Source configuration
source("code/config.R")

# =============================================================================
# SPECIES OCCURRENCE DATA PREPARATION
# =============================================================================

# Loading and cleaning species occurrence data

# Load raw occurrence data
data_raw <- read_tsv(occ_data_file)

# Clean occurrence data using CoordinateCleaner pipeline
clean_occ_df <- data_raw |>
  as_tibble() |> # Change to a table for easier editing and reading
  cc_val() |> # Identify Invalid lat/lon Coordinates
  cc_equ() |> # Identify Records with Identical lat/lon
  cc_cap() |> # Identify Coordinates in Vicinity of Country Capitals (10km radius)
  cc_cen() |> # Identify Coordinates in Vicinity of Country and Province Centroids (1km)
  # cc_coun(iso3 = "USA") |> # Identify Coordinates Outside their Reported Country
  cc_gbif() |> # Identify Records erroneously Assigned to GBIF Headquarters
  cc_inst() |> # Identify Records in the Vicinity of Biodiversity Institutions (100m)
  cc_sea() |> # Identify Non-terrestrial Coordinates
  cc_zero() |> # Identify Zero Coordinates
  cc_outl() |> # Identify Geographic Outliers in Species Distributions
  cc_dupl() |> # Identify Duplicated Records
  filter(coordinateUncertaintyInMeters <= coord_uncertainty_threshold |
    is.na(coordinateUncertaintyInMeters)) |> # Filter out high uncertainty records
  dplyr::filter(basisOfRecord == "HUMAN_OBSERVATION")

# Verify only human observations remain
unique(clean_occ_df$basisOfRecord)

# Convert to spatial format
clean_occ_sf <- clean_occ_df |>
  st_as_sf(
    coords = c("decimalLongitude", "decimalLatitude"),
    crs = crs_epsg,
    remove = FALSE
  )

# Save cleaned occurrence data
write_sf(clean_occ_sf, sprintf("%s/intermediate/clean_occurrence_data.gpkg", results_dir), overwrite = TRUE)

# Occurrence data cleaned

# =============================================================================
# CREATE STUDY AREA MASK
# =============================================================================

# Creating study area mask

# Create a polygon around occurrence points with buffer
custom_mask <- clean_occ_sf$geometry |>
  st_union() |>
  st_convex_hull() |>
  st_transform(3310) |> # Convert to area-preserving projection for buffer
  st_buffer(buffer_distance) |> # Add buffer (50km default)
  st_make_valid() |>
  st_transform(crs(clean_occ_sf)) |>
  st_as_sf()

# Save mask
write_sf(custom_mask, sprintf("%s/intermediate/study_area_mask.gpkg", results_dir), overwrite = TRUE)

# Study area mask created

# =============================================================================
# ENVIRONMENTAL DATA PREPARATION
# =============================================================================

# Loading and preparing environmental data

# Load climate data
bioclim_global.stack <- list.files(climate_data_dir, full.names = TRUE) |>
  rast() # Stack all 19 layers of climate data

names(bioclim_global.stack)
bioclim_dic <- read_csv("~/Data/Dictionaries/bioclim_dictionary.csv")

# Extract bio numbers from original filenames using regex
bio_numbers <- str_extract(names(bioclim_global.stack), "bio_\\d+") |>
  str_replace("bio_", "bio")  # Remove underscore to match dictionary format

# Create a data frame with bio numbers
current_names <- data.frame(
  bio_number = bio_numbers,
  original_name = names(bioclim_global.stack)
)

# Left join with bioclim dictionary to get abbreviations
name_mapping <- current_names |>
  left_join(bioclim_dic, by = c("bio_number" = "BIO_ID"))

# Set proper names for climate variables using abbreviations
names(bioclim_global.stack) <- name_mapping$ABBR

# Crop and project climate data to study area
bio_data <- crop(bioclim_global.stack, custom_mask, mask = TRUE) |>
  project(crs_code)

  # Save climate data
  writeRaster(bio_data, sprintf("%s/intermediate/climate_data.tif", results_dir), overwrite = TRUE)

# Climate data prepared

# Load land cover data
land_data_raw <- terra::rast(landcover_file)

# Crop land cover data to study area and project
land_data_cropped <- crop(land_data_raw,
  custom_mask |>
    st_transform(crs(land_data_raw)),
  mask = TRUE
) |>
  # Project land cover data to match climate data
  project(y = bio_data, method = "mode")

# Save land cover data
writeRaster(land_data_cropped, sprintf("%s/intermediate/landcover_data.tif", results_dir), overwrite = TRUE)

# Define land cover levels
land_levels <- data.frame(
  ID = 0:19,
  Class_EN = c(
    NA,
    "Temperate or Subpolar Needleleaf Forest",
    "Subpolar Taiga Needleleaf Forest",
    "Tropical or Subtropical Broadleaf Evergreen Forest",
    "Tropical or Subtropical Broadleaf Deciduous Forest",
    "Temperate or Subpolar Broadleaf Deciduous Forest",
    "Mixed Forest",
    "Tropical or Subtropical Shrubland",
    "Temperate or Subpolar Shrubland",
    "Tropical or Subtropical Grassland",
    "Temperate or Subpolar Grassland",
    "Subpolar or Polar Shrubland-Lichen-Moss",
    "Subpolar or Polar Grassland-Lichen-Moss",
    "Subpolar or Polar Barren-Lichen-Moss",
    "Wetland",
    "Cropland",
    "Barren Lands",
    "Urban",
    "Water",
    "Snow and Ice"
  )
)

# Set land cover as factor with proper levels
land_data_raw <- as.factor(land_data_raw)
levels(land_data_raw) <- list(land_levels)



# Land cover data prepared

# =============================================================================
# COMBINE PREDICTOR VARIABLES
# =============================================================================

# Combining predictor variables

# Combine all environmental predictors
predictors <- c(land_data_cropped, bio_data)

# Save predictor stack
writeRaster(predictors, sprintf("%s/intermediate/predictor_stack.tif", results_dir), overwrite = TRUE)

# Verify predictor stack

# =============================================================================
# COLLINEARITY ANALYSIS
# =============================================================================

# Analyzing variable collinearity

# Pearson correlation analysis for numeric variables only
correlation_coef <- layerCor(bio_data, fun = "cor", na.rm = TRUE)

cor_coef <- correlation_coef[[1]] |>
  as.table() |>
  as.data.frame()

# Save correlation results
write.csv(cor_coef, sprintf("%s/intermediate/correlations.csv", results_dir), row.names = FALSE)

# Identify significant correlations
sig_cor <- cor_coef |>
  filter(Var1 != Var2, abs(Freq) > correlation_threshold & abs(Freq) < 1)

# Significant correlations identified

# Variables to potentially remove based on correlation
vars_to_remove <- caret::findCorrelation(correlation_coef$cor,
  cutoff = correlation_threshold,
  names = TRUE
)

# Variables recommended for removal identified

# VIF analysis
vif_results <- vif(x = bio_data)
write.csv(vif_results, sprintf("%s/intermediate/vif_results.csv", results_dir))

# High VIF variables
sig_vif <- vif_results |>
  filter(VIF > vif_threshold)

# High VIF variables identified

# =============================================================================
# Sampling bias raster
# =============================================================================
occ_thinned <- clean_occ_sf |>
  mutate(cell = cellFromXY(predictors, st_coordinates(clean_occ_sf))) |>
  group_by(cell) |>
  sample_n(1) |>
  ungroup()

coords <- st_coordinates(occ_thinned)
empty_rast <- predictors[[1]]

# Create bias raster using kernel density estimation
point_dens <- MASS::kde2d(coords[, 1], coords[, 2],
  n = c(ncol(empty_rast), nrow(empty_rast)),
  lims = ext(empty_rast) |> as.vector()
)
point_dens_df <- expand.grid(x = point_dens$x, y = point_dens$y, KEEP.OUT.ATTRS = FALSE)
point_dens_df$z <- as.vector(point_dens$z)

density_rast <- rast(point_dens_df, type = "xyz", crs = crs(predictors))

bias_rast <- density_rast |>
  resample(predictors[[1]], method = "bilinear") |>
  mask(predictors[[1]])

writeRaster(bias_rast, sprintf("%s/intermediate/bias_rast.tif", results_dir), overwrite = TRUE)
