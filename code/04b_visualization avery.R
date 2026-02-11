# Visualization and Plotting Script
# This script handles all visualization and plotting functions

# Source configuration
source("code/config.R")


# # species_to_visualize <- c("Calocedrus decurrens", "Abies concolor")
# # clean_occ_sf <- st_read(sprintf("%s/intermediate/clean_occurrence_data.gpkg", results_dir))

# plot_mainprediction <- function(species_name, results_dir, clean_occ_sf) {
#   # browser()
#   species_results_dir <- sprintf("%s/species/%s", results_dir, gsub(" ", "_", species_name))
#   main_pred <- rast(sprintf("%s/default_prediction.tif", species_results_dir))
#   occ_sf <- clean_occ_sf |> filter(species == species_name)

#   plot <- ggplot() +
#     geom_spatraster(data = main_pred) +
#     geom_sf(data = occ_sf, color = "white", size = 0.1) +
#     theme_void()

#   return(plot)
# }

# mainpred_plots <- species_to_visualize |>
#   map(plot_mainprediction,
#     results_dir = results_dir, clean_occ_sf = clean_occ_sf
#   ) |>
#   list_flatten()

# mask <- st_read("data/CA_floristic_province.gpkg")
# bias <- rast("results/2025-09-25_initial/intermediate/project_bias_rast.tif")
# clim <- rast("results/2025-09-25_initial/intermediate/project_climate_data_uncorr.tif")
# pred <- rast("results/2025-09-25_initial/species/Abies_concolor/default_prediction.tif")

# ggplot() +
#   geom_spatraster(data = pred) +
#   geom_sf(data = mask, fill = NA, color = "green")

#  ---------------------------------------
# Read bootstrap SD prediction files for all species
# Get all species directories
species_dirs <- list.dirs(sprintf("%s/species", results_dir), recursive = FALSE, full.names = FALSE)

# Function to check if bootstrap_100n_sd_prediction.tif exists for a species
check_bootstrap_sd_exists <- function(species_name) {
  bootstrap_file <- sprintf(
    "%s/species/%s/bootstrapped/bootstrap_100n_sd_prediction.tif",
    results_dir, species_name
  )
  return(file.exists(bootstrap_file))
}

# Filter species that have the bootstrap SD file
species_with_bootstrap_sd <- species_dirs |>
  keep(check_bootstrap_sd_exists)

# Create file paths for all species with bootstrap SD files
bootstrap_sd_files <- species_with_bootstrap_sd |>
  map_chr(~ sprintf(
    "%s/species/%s/bootstrapped/bootstrap_100n_sd_prediction.tif",
    results_dir, .x
  )) #|>
# str_subset("Calochortus")

# Read all bootstrap SD files into a raster stack
# First, read one raster to get the template extent
template_raster <- rast(sprintf("%s/intermediate/project_climate_data_uncorr.tif", results_dir))

# Get mean

# Read all rasters and align them to the template extent
rastdirs_to_plots <- function(rastdirs) {
  # Read all rasters and align them to the template extent
  bootstrap_sd_rasters <- rastdirs |>
    map(~ rast(.x) |> extend(template_raster))

  template_ca <- template_raster[[1]] |>
    mutate(CA = case_when(!is.na(PWeM) ~ 1, T ~ NA)) |>
    select(CA)

  bootstrap_sd_stack <- rast(bootstrap_sd_rasters)

  mean_sd <- bootstrap_sd_stack |>
    mutate(std = case_when(
      std > .2 ~ std,
      is.na(std) ~ NA,
      TRUE ~ 0
    )) |>
    app(sum, na.rm = TRUE) |>
      # This gives 0's for state of CA
      c(template_ca) |>
      mutate(sum = case_when(
        !is.na(sum) ~ sum,
        !is.na(CA) ~ 0,
        T ~ NA
      )) |>
      select(sum)


  plot <- ggplot() +
    geom_spatraster(data = mean_sd, na.rm = TRUE) +
    # scale_fill_continuous(type = "viridis", option = "plasma", na.value = "transparent") +
    scale_fill_gradient(low = "lightblue", high = "darkblue", na.value = "transparent") +
    theme_void() +
    labs(fill = "Cumulative Uncertainty")

  return(list(plot = plot, rast = mean_sd))
}

# CA wide ---------------------------------------

ca_results <- bootstrap_sd_files |> rastdirs_to_plots()
ca_results$plot
# FOr quercus

# Taxon specific ---------------------------------------
# get gbif taxon data
occ_sf_taxa <- st_read(sprintf("%s/intermediate/clean_occurrence_data.gpkg", results_dir),
  query = "SELECT DISTINCT class, family, genus, species FROM clean_occurrence_data"
)
occ_sf_taxa |>
  count(family) |>
  arrange(desc(n))

occ_sf_taxa |>
  count(genus) |>
  arrange(desc(n))




calplot <- bootstrap_sd_files |>
  str_subset("Calochortus") |>
  rastdirs_to_plots()
calplot$plot
queplot <- bootstrap_sd_files |>
  str_subset("Quercus") |>
  rastdirs_to_plots()

queplot$plot
calplot$plot + queplot$plot

targ_taxa <- st_read(sprintf("%s/intermediate/clean_occurrence_data.gpkg", results_dir),
  query = "SELECT * FROM clean_occurrence_data WHERE genus IN ('Calochortus', 'Quercus')"
)

# Bay Area ---------------------------------------
# targ_taxa |> count(genus)
bay_area <- st_read("./data/bay_area_boundary.gpkg")
# plot(bay_area)
bay_area_results <- ca_results$rast |> crop(bay_area, mask = TRUE)

# plot(bay_area_results)
bay_area_plot <- ggplot() +
  geom_spatraster(data = bay_area_results, na.rm = TRUE) +
  # scale_fill_continuous(type = "viridis", option = "plasma", na.value = "transparent") +
  scale_fill_gradient(low = "lightblue", high = "darkblue", na.value = "transparent") +
  theme_void() +
  labs(fill = "Cumulative Uncertainty")

  bay_area_plot

# Read in landcover
landownership <- st_read("data/landownership.gpkg") |> st_transform(crs_epsg)

sf_use_s2(FALSE)
landownership_bay <- landownership |>
  st_crop(bay_area) |>
  st_make_valid() |>
  st_intersection(bay_area)

landownership_bay |> count(OWN_LEVEL)

public_bay <- landownership_bay |> filter(OWN_LEVEL %in% c("City", "County", "Federal", "State"))

public_priority_vals <- bay_area_results |>
  extract(public_bay) |>
  group_by(ID) |>
  summarise(mean = mean(sum, na.rm = TRUE))
public_priority <- public_bay |> mutate(public_priority = public_priority_vals$mean)


pubpriority_plot <- ggplot() +
  geom_spatraster(data = bay_area_results, na.rm = TRUE, fill = NA) +
  geom_sf(data = public_priority, aes(fill = public_priority), color = NA) +
  # scale_fill_continuous(type = "viridis", option = "plasma", na.value = "transparent") +
  scale_fill_gradient(low = "lightblue", high = "darkblue", na.value = "transparent") +
  theme_void() +
  labs(fill = "Cumulative Uncertainty")

ggsave(sprintf("%s/validation/public_priority.png", results_dir), plot = pubpriority_plot, width = 8, height = 6)
ggsave(sprintf("%s/validation/bay_area_plot.png", results_dir), plot = bay_area_plot, width = 8, height = 6)

plot(public_bay)

public_priority |>
  slice_max(public_priority, n = 30) |>
  filter(OWN_GROUP == "Bureau of Land Management") |>
  ggplot() +
  geom_sf(aes(fill = public_priority), color = NA) #+
# geom_sf_label(aes(label = OWN_AGENCY))

library(mapgl)
public_priority |>
  filter(
    # OWN_GROUP == "Bureau of Land Management",
    SHAPE_Area > 10000
  ) |>
  slice_max(public_priority, n = 100) |>
  mapgl::maplibre_view(column = "OWN_GROUP")


# Montara GGNRA Rancho area ---------------------------------------
public_priority |>
  filter(OBJECTID == 41559) |>
  write_sf(sprintf("%s/intermediate/montara_ggnra_rancho.gpkg", results_dir))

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

sdmcon |> dbExecute(sprintf("
CREATE OR REPLACE TABLE montara AS
SELECT * FROM ST_READ('%s/intermediate/montara_ggnra_rancho.gpkg')
", results_dir))

sdmcon |> dbExecute("
CREATE OR REPLACE TABLE jointable AS
SELECT * FROM occ_sf o, montara m
WHERE ST_Intersects(o.geom, m.geom)
")

proper_species_list <- (species_with_bootstrap_sd |> str_replace_all("_", " "))

montara_obs <- sdmcon |>
  tbl("jointable") |>
  filter(species %in% proper_species_list) |>
  to_sf(conn = sdmcon, crs = 4326)

montara_obs |>
  count(species) |>
  arrange(desc(n))

ggplot(montara_obs) +
  geom_sf(aes(color = species))
