# Project-Wide Data Preparation Script
# This script handles shared data preparation steps across all species

# Source configuration
source("code/config.R")

# =============================================================================
# SPECIES OCCURRENCE DATA PREPARATION
# =============================================================================

# I'm going to use duckdb here to do the major filtering of the candidate species
# into the california floristic province.

# Loading and cleaning species occurrence data

# Load raw occurrence data
gcon <- dbConnect(duckdb::duckdb("data/temp.duckdb"))
gcon |> dbExecute("
INSTALL spatial; LOAD spatial;
SET memory_limit = '300GB';
SET preserve_insertion_order = true;
SET threads TO 10;
")

# Attach the external GBIF database (read-only)
gcon |> dbExecute("ATTACH '~/Data/Occurrences/GBIF/gbif.duckdb' AS gbif_db (READ_ONLY)")

gcon |> dbExecute("CREATE OR REPLACE TABLE ca_flor AS
SELECT * FROM ST_READ('~/Data/Boundaries/Natural/CA_Floristic_Province/CA_floristic_province.gpkg')")

# Create spatial index on ca_flor geometry column
gcon |> dbExecute("CREATE INDEX ca_flor_geom_idx ON ca_flor USING RTREE (geom);")

# Check for spatial indices on relevant columns
cat("Checking spatial indices:\n")
cat("Tables: ca_flor\n")
gcon |>
  dbGetQuery("select * from duckdb_indexes;")

# Optimized spatial query using SPATIAL JOIN syntax
query <- glue::glue("
CREATE OR REPLACE TABLE ca_flor_gbif AS
SELECT g.*
FROM gbif_db.gbif g
JOIN ca_flor f ON ST_Intersects(g.geom, f.geom)
WHERE g.phylum = 'Tracheophyta'
")

gcon |> dbGetQuery(sprintf("EXPLAIN %s", query))
gcon |> dbExecute(query)


## See how many species are in the ca_flor_gbif table

gcon |>
  tbl("ca_flor_gbif") |>
  # filter(class %in% c("Pinopsida", "Magnoliopsida", "Liliopsida")) |>
  filter(class %in% c("Pinopsida")) |>
  group_by(species) |>
  summarise(n = n()) |>
  filter(n > 500) |>
  distinct(species) |>
  count()

gcon |>
  tbl("ca_flor_gbif") |>
  count(basisofrecord)

gcon |>
  tbl("gbif_db.gbif") |>
  distinct(stateprovince)

gcon |> dbListTables()
gcon |>
  tbl("gbif_db.join_lookup") |>
  colnames()

gcon |>
  tbl("gbif_db.gbif") |>
  filter(stateprovince == "California") |>
  count()

## Make a species total records table
gcon |> dbExecute("
CREATE OR REPLACE TABLE species_totals AS
SELECT species, COUNT(*) as species_total_records
FROM gbif_db.gbif g
INNER JOIN gbif_db.join_lookup j ON g.gbifid = j.gbifid
WHERE g.phylum = 'Tracheophyta'
GROUP BY species
ORDER BY species_total_records DESC
")

## All of California
query <- glue::glue("
CREATE OR REPLACE TABLE ca_gbif AS
SELECT g.*
FROM gbif_db.gbif g
-- This just gets points that are in California counties
INNER JOIN gbif_db.join_lookup j ON g.gbifid = j.gbifid
WHERE g.phylum = 'Tracheophyta'
")

gcon |> dbGetQuery(sprintf("EXPLAIN %s", query))
gcon |> dbExecute(query)

## Get species with most observations in California
## When genus_filter is set in config (e.g. "Astragalus"), restrict to that genus
species_pool <- gcon |> tbl("ca_gbif")
if (!is.null(genus_filter)) {
  species_pool <- species_pool |> filter(genus == .env$genus_filter)
}
species_with_ca_records <- species_pool |>
  left_join(gcon |> tbl("species_totals"), by = "species") |>
  group_by(species, species_total_records) |>
  summarise(species_ca_records = n()) |>
  mutate(prop_ca_records = species_ca_records / species_total_records) |>
  filter(
    prop_ca_records > .75, # more than x proportion of records are in California
    species_ca_records > 500 # more than y records are in California
  ) |>
  distinct(species) |>
  arrange(species) |>
  pull(species)

## Let's start with pinopsida
target_records_all <- gcon |>
  # tbl("ca_flor_gbif") |>
  tbl("ca_gbif") |>
  # filter(class %in% c("Pinopsida")) |>
  filter(species %in% species_with_ca_records) |>
  # Light filtering
  filter(
    coordinateuncertaintyinmeters <= coord_uncertainty_threshold |
      is.na(coordinateuncertaintyinmeters),
    basisofrecord %in% c("HUMAN_OBSERVATION", "OCCURRENCE", "LIVING_SPECIMEN", "PRESERVED_SPECIMEN"),
    year > 2000
  )

sample_size_species <- target_records_all |>
  group_by(species) |>
  summarise(n = n()) |>
  filter(n >= 500) |>
  distinct(species) |>
  pull(species)

target_records <- target_records_all |>
  # Filter species above given sample size
  filter(species %in% sample_size_species) |>
  collect()


# Clean occurrence data using CoordinateCleaner pipeline
clean_occ_df <- target_records |>
  select(gbifid:issue) |>
  mutate(decimalLongitude = decimallongitude, decimalLatitude = decimallatitude) |>
  # Flatten list columns into concatenated character strings
  # as_tibble() |> # Change to a table for easier editing and reading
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
  cc_dupl() # Identify Duplicated Records


# Verify only human observations remain
unique(clean_occ_df$basisofrecord)

# Convert to spatial format
clean_occ_sf <- clean_occ_df |>
  # Collapse list columns into concatenated character strings
  mutate(across(where(is.list), ~ map_chr(.x, ~ if (is.null(.x)) "" else paste(.x, collapse = "; ")))) |>
  st_as_sf(
    coords = c("decimalLongitude", "decimalLatitude"),
    crs = crs_epsg,
    sf_column_name = "geom"
  )


# Save cleaned occurrence data
write_sf(clean_occ_sf,
  sprintf("%s/intermediate/clean_occurrence_data.gpkg", results_dir),
  overwrite = TRUE
)

# Get species list from occurrence data
species_list <- clean_occ_sf$species |> unique()



# =============================================================================
# ENVIRONMENTAL DATA PREPARATION (PROJECT-WIDE)
# =============================================================================

# Loading and preparing environmental data for the entire project area
# project_mask <- st_read("data/CA_floristic_province.gpkg")

# state of CA
project_mask <- st_read("./data/USA/USA.shp") |>
  rename(geom = geometry) |>
  filter(NAME == "California") |>
  mutate(area = st_area(geom)) |>
  slice_max(area)

# Load climate data
bioclim_global.stack <- list.files(climate_data_dir, full.names = TRUE) |>
  rast() # Stack all 19 layers of climate data

names(bioclim_global.stack)
bioclim_dic <- read_csv("~/Data/Dictionaries/bioclim_dictionary.csv")

# Extract bio numbers from original filenames using regex
bio_numbers <- str_extract(names(bioclim_global.stack), "bio_\\d+") |>
  str_replace("bio_", "bio") # Remove underscore to match dictionary format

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

# Crop and project climate data to project area
bio_data_masked <- crop(bioclim_global.stack, project_mask, mask = TRUE) |>
  project(crs_code)

# Save climate data
writeRaster(bio_data_masked, sprintf("%s/intermediate/project_climate_data.tif", results_dir), overwrite = TRUE)
write_sf(project_mask, sprintf("%s/intermediate/project_mask.gpkg", results_dir), overwrite = TRUE)

# # Climate data prepared

# # Load land cover data
# land_data_raw <- terra::rast(landcover_file)

# # Crop land cover data to project area and project
# land_data_cropped <- crop(land_data_raw,
#   project_mask |>
#     st_transform(crs(land_data_raw)),
#   mask = TRUE
# ) |>
#   # Project land cover data to match climate data
#   project(y = bio_data, method = "mode")

# # Save land cover data
# writeRaster(land_data_cropped, sprintf("%s/intermediate/project_landcover_data.tif", results_dir), overwrite = TRUE)

# # Define land cover levels
# land_levels <- data.frame(
#   ID = 0:19,
#   Class_EN = c(
#     NA,
#     "Temperate or Subpolar Needleleaf Forest",
#     "Subpolar Taiga Needleleaf Forest",
#     "Tropical or Subtropical Broadleaf Evergreen Forest",
#     "Tropical or Subtropical Broadleaf Deciduous Forest",
#     "Temperate or Subpolar Broadleaf Deciduous Forest",
#     "Mixed Forest",
#     "Tropical or Subtropical Shrubland",
#     "Temperate or Subpolar Shrubland",
#     "Tropical or Subtropical Grassland",
#     "Temperate or Subpolar Grassland",
#     "Subpolar or Polar Shrubland-Lichen-Moss",
#     "Subpolar or Polar Grassland-Lichen-Moss",
#     "Subpolar or Polar Barren-Lichen-Moss",
#     "Wetland",
#     "Cropland",
#     "Barren Lands",
#     "Urban",
#     "Water",
#     "Snow and Ice"
#   )
# )

# # Set land cover as factor with proper levels
# land_data_cropped <- as.factor(land_data_cropped)
# levels(land_data_cropped) <- list(land_levels)

# Land cover data prepared

# =============================================================================
# COMBINE PREDICTOR VARIABLES (PROJECT-WIDE)
# =============================================================================

# Combining predictor variables for the entire project area

# # Combine all environmental predictors
# project_predictors <- c(land_data_cropped, bio_data)

# # Save project predictor stack
# writeRaster(project_predictors, sprintf("%s/intermediate/project_predictor_stack.tif", results_dir), overwrite = TRUE)

# Verify predictor stack

# =============================================================================
# COLLINEARITY ANALYSIS (PROJECT-WIDE)
# =============================================================================

# Analyzing variable collinearity across the project

# Pearson correlation analysis for numeric variables only
correlation_coef <- layerCor(bio_data_masked, fun = "cor", na.rm = TRUE)

# Convert to data frame for better plotting
cor_coef <- correlation_coef[[1]] |>
  as.table() |>
  as.data.frame()

# Create correlation matrix for plotting
cor_matrix <- correlation_coef[[1]]

# Method 1: Heatmap with ggplot2
library(corrplot)
library(RColorBrewer)

# Create correlation heatmap
corrplot(cor_matrix,
  method = "color",
  type = "lower",
  order = "hclust",
  tl.cex = 0.8,
  tl.col = "black",
  tl.srt = 45,
  col = colorRampPalette(c("blue", "white", "red"))(200),
  addCoef.col = "black",
  number.cex = 0.6,
  diag = FALSE
)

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

vars_to_remove

# Remove highly correlated variables from bio_data
bio_data_uncorr <- bio_data_masked[[!names(bio_data_masked) %in% vars_to_remove]]

bio_data_uncorr |>
  writeRaster(sprintf("%s/intermediate/project_climate_data_uncorr.tif", results_dir),
    overwrite = TRUE
  )

# Variables recommended for removal identified

# VIF analysis
vif_results <- vif(bio_data)
write.csv(vif_results, sprintf("%s/intermediate/vif_results.csv", results_dir))

# High VIF variables
sig_vif <- vif_results |>
  filter(VIF > vif_threshold)

# =============================================================================
# SAMPLING BIAS RASTER (PROJECT-WIDE)
# =============================================================================

clean_occ_sf <- st_read(sprintf("%s/intermediate/clean_occurrence_data.gpkg", results_dir))

# Create sampling bias raster using ALL species occurrences

# Thin occurrences to one per raster cell (across all species)
occ_thinned <- clean_occ_sf |>
  mutate(cell = cellFromXY(bio_data_masked, st_coordinates(clean_occ_sf))) |>
  group_by(cell) |>
  sample_n(1) |>
  ungroup()

coords <- st_coordinates(occ_thinned)
empty_rast <- bio_data_masked[[1]]

# Create bias raster using kernel density estimation
point_dens <- MASS::kde2d(coords[, 1], coords[, 2],
  n = c(ncol(empty_rast), nrow(empty_rast)),
  lims = ext(empty_rast) |> as.vector()
)
point_dens_df <- expand.grid(x = point_dens$x, y = point_dens$y, KEEP.OUT.ATTRS = FALSE)
point_dens_df$z <- as.vector(point_dens$z)

density_rast <- rast(point_dens_df, type = "xyz", crs = crs(bio_data_masked))

bias_rast <- density_rast |>
  resample(bio_data_masked[[1]], method = "bilinear") |>
    mask(bio_data_masked[[1]])

writeRaster(bias_rast, sprintf("%s/intermediate/project_bias_rast.tif", results_dir), overwrite = TRUE)

# Project-wide data preparation complete
