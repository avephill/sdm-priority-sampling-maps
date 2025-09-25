# Data Preparation Script for SDM Analysis
# This script handles all data loading, cleaning, and preparation steps

# Source configuration
source("config.R")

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

# Extract points for plotting
points <- clean_occ_sf |> 
  select(decimalLongitude, decimalLatitude)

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

# Study area mask created

# =============================================================================
# ENVIRONMENTAL DATA PREPARATION
# =============================================================================

# Loading and preparing environmental data

# Load climate data
bioclim_global.stack <- list.files(climate_data_dir, full.names = TRUE) |> 
  rast() # Stack all 19 layers of climate data

# Set proper names for climate variables
names(bioclim_global.stack) <- c(
  "MAT", "MeanDiurnalRange", "Isothermality", "TempSeasonality",
  "MaxTempWarmestMonth", "MinTempColdestMonth", "TempAnnualRange",
  "MeanTempWettestQuarter", "MeanTempDriestQuarter", "MTWQ",
  "MTCQ", "MAP", "PrecipitationWettestMonth",
  "PrecipitationDriestMonth", "PrecipitationSeasonality",
  "PrecipitationWettestQuarter", "PrecipitationDriestQuarter",
  "PrecipitationWarmestQuarter", "PrecipitationColdestQuarter"
)

# Crop and project climate data to study area
bio_data <- crop(bioclim_global.stack, custom_mask, mask = TRUE) |>
  project(y = crs_code)

# Climate data prepared

# Load land cover data
land_data_raw <- terra::rast(landcover_file)

# Project land cover data to match climate data
land_data_raw <- land_data_raw |>
  project(y = bio_data, method = "mode")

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

# Crop land cover data to study area
land_data_cropped <- crop(land_data_raw, custom_mask, mask = TRUE)

# Land cover data prepared

# =============================================================================
# COMBINE PREDICTOR VARIABLES
# =============================================================================

# Combining predictor variables

# Combine all environmental predictors
predictors <- c(land_data_cropped, bio_data)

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
write.csv(cor_coef, file.path(data_dir, "correlations.csv"), row.names = FALSE)

# Identify significant correlations
sig_cor <- cor_coef |>
  filter(Var1 != Var2, abs(Freq) > correlation_threshold & abs(Freq) < 1)

# Significant correlations identified

# Variables to potentially remove based on correlation
vars_to_remove <- caret::findCorrelation(correlation_coef$cor, 
                                        cutoff = correlation_threshold, 
                                        names = TRUE)

# Variables recommended for removal identified

# VIF analysis
vif_results <- vif(x = bio_data)
write.csv(vif_results, file.path(data_dir, "vif_results.csv"))

# High VIF variables
sig_vif <- vif_results |>
  filter(VIF > vif_threshold)

# High VIF variables identified

# =============================================================================
# SAVE PREPARED DATA
# =============================================================================

# Saving prepared data

# Save cleaned occurrence data
saveRDS(clean_occ_sf, file.path(data_dir, "clean_occurrence_data.rds"))
write.csv(clean_occ_df, file.path(data_dir, "clean_occurrence_data.csv"), row.names = FALSE)

# Save predictor stack
writeRaster(predictors, file.path(data_dir, "predictor_stack.tif"), overwrite = TRUE)

# Save individual components
writeRaster(bio_data, file.path(data_dir, "climate_data.tif"), overwrite = TRUE)
writeRaster(land_data_cropped, file.path(data_dir, "landcover_data.tif"), overwrite = TRUE)

# Save mask
st_write(custom_mask, file.path(data_dir, "study_area_mask.gpkg"), delete_dsn = TRUE)

# Data preparation complete

# =============================================================================
# PRINT SUMMARY
# =============================================================================

# Data preparation summary complete
