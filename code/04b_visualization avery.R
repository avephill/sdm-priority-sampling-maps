# Visualization and Plotting Script
# This script handles all visualization and plotting functions

# Source configuration
source("code/config.R")
library(tidyterra)

species_to_visualize <- c("Calocedrus decurrens", "Abies concolor")
clean_occ_sf <- read_sf(sprintf("%s/intermediate/clean_occurrence_data.gpkg", results_dir))

plot_mainprediction <- function(species_name, results_dir, clean_occ_sf) {
  # browser()
  species_results_dir <- sprintf("%s/species/%s", results_dir, gsub(" ", "_", species_name))
  main_pred <- rast(sprintf("%s/default_prediction.tif", species_results_dir))
  occ_sf <- clean_occ_sf |> filter(species == species_name)

  plot <- ggplot() +
    geom_spatraster(data = main_pred) +
    geom_sf(data = occ_sf, color = "white", size = 0.1) +
    theme_void()

  return(plot)
}

mainpred_plots <- species_to_visualize |>
  map(plot_mainprediction,
    results_dir = results_dir, clean_occ_sf = clean_occ_sf
  )  |> list_flatten()

mask <- st_read("data/CA_floristic_province.gpkg")
bias <- rast("results/2025-09-25_initial/intermediate/project_bias_rast.tif")
clim <- rast("results/2025-09-25_initial/intermediate/project_climate_data_uncorr.tif")
pred <- rast("results/2025-09-25_initial/species/Abies_concolor/default_prediction.tif")

ggplot() + geom_spatraster(data = pred) + 
geom_sf(data = mask, fill = NA, color = "green")

# Read bootstrap SD prediction files for all species
# Get all species directories
species_dirs <- list.dirs(sprintf("%s/species", results_dir), recursive = FALSE, full.names = FALSE)

# Function to check if bootstrap_100n_sd_prediction.tif exists for a species
check_bootstrap_sd_exists <- function(species_name) {
  bootstrap_file <- sprintf("%s/species/%s/bootstrapped/bootstrap_100n_sd_prediction.tif", 
                           results_dir, species_name)
  return(file.exists(bootstrap_file))
}

# Filter species that have the bootstrap SD file
species_with_bootstrap_sd <- species_dirs |> 
  keep(check_bootstrap_sd_exists)

# Create file paths for all species with bootstrap SD files
bootstrap_sd_files <- species_with_bootstrap_sd |> 
  map_chr(~ sprintf("%s/species/%s/bootstrapped/bootstrap_100n_sd_prediction.tif", 
                    results_dir, .x)) |> 
                    str_subset("Calochortus")

# Read all bootstrap SD files into a raster stack
# First, read one raster to get the template extent
template_raster <- rast(sprintf("%s/intermediate/project_climate_data_uncorr.tif", results_dir))

# Read all rasters and align them to the template extent
bootstrap_sd_rasters <- bootstrap_sd_files |> 
  map(~ rast(.x) |> extend(template_raster))

# Stack the aligned rasters
bootstrap_sd_stack <- rast(bootstrap_sd_rasters)

# Set names for the stack layers (species names)
names(bootstrap_sd_stack) <- species_with_bootstrap_sd

plot(bootstrap_sd_stack[[1:3]])
sum_sd <- app(bootstrap_sd_stack, sum, na.rm = TRUE)
plot(sum_sd)
mean_sd <- app(bootstrap_sd_stack, mean, na.rm = TRUE)
plot(mean_sd)

# FOr quercus
