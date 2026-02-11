# Bootstrap Analysis Script
# This script handles bootstrapping, uncertainty analysis, and threshold determination

# Source configuration
source("code/config.R")

# Source shared bootstrap functions
source("code/03_bootstrap_analysis_functions.R")

# =============================================================================
# LOAD DATA
# =============================================================================

# Loading data for bootstrap analysis

# Load prepared data
# clean_occ_sf <- st_read(sprintf("%s/intermediate/clean_occurrence_data.gpkg", results_dir))
# predictor_path <- sprintf("%s/intermediate/climate_data_uncorr.tif", results_dir)
# predictors <- rast(predictor_path)

sdmcon <- dbConnect(duckdb::duckdb())

sdmcon |> dbExecute("
INSTALL spatial; LOAD spatial;
SET memory_limit = '100GB';
SET preserve_insertion_order = true;
SET threads TO 2;
")

sdmcon |> dbExecute(sprintf("
CREATE OR REPLACE TABLE occ_sf AS
SELECT * FROM ST_READ('%s/intermediate/clean_occurrence_data.gpkg')
", results_dir))

clean_occ_db <- sdmcon |> tbl("occ_sf")

# Data loaded successfully

# =============================================================================
# BOOTSTRAP FUNCTIONS NOW IN SHARED FILE
# =============================================================================
# Functions replicate_run() and bootstrap_sdm() are now in 03_bootstrap_analysis_functions.R



# =============================================================================
# RUN BOOTSTRAP ANALYSIS FOR MULTIPLE SPECIES
# =============================================================================

# Starting bootstrap analysis for multiple species

# Get species list from occurrence data
# species_to_bootstrap <- clean_occ_sf$species |> unique()
# species_to_bootstrap <- c("Abies concolor", "Pinus contorta", "Pinus jeffreyi")
# species_to_bootstrap <- c("Pinus jeffreyi")

# Get species list from occurrence data

species_to_bootstrap <- clean_occ_db |>
  distinct(species) |>
  arrange(species) |>
  pull(species) |>
  na.omit() |>
  as.character()
# species_to_model <- c("Abies concolor", "Pinus contorta", "Pinus jeffreyi")
safe_bootstrap_sdm <- safely(bootstrap_sdm)


# Run bootstrap analysis for each species
tic()
species_to_bootstrap |>
  map(function(species_name) {
    # browser()

    spec_occ_sf <- clean_occ_db |>
      filter(species == species_name) |>
      duckdbfs::to_sf(conn = sdmcon, crs = 4326)

    safe_bootstrap_sdm(
      species_name = species_name,
      clean_occ_sf = spec_occ_sf,
      results_dir = results_dir,
      n_bg_points = 5000, # n_bg_points,
      modelmethod = modelmethod,
      n_bootstrap = 100, # n_bootstrap,
      n_workers = 5
    ) # n_workers)
  })
toc()

# Bootstrap analysis complete for all species
