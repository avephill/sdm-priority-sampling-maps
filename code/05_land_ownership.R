# Land Ownership Analysis Script
# This script handles land ownership analysis and intersection with species distribution

# Source configuration
source("config.R")

# =============================================================================
# LOAD DATA
# =============================================================================

# Loading data for land ownership analysis

# Load prepared data
clean_occ_sf <- read_sf(sprintf("%s/intermediate/clean_occurrence_data.gpkg", results_dir))

# Get species list from occurrence data
species_to_analyze <- clean_occ_sf$species |> unique()
message("Running land ownership analysis for ", length(species_to_analyze), " species: ", paste(species_to_analyze, collapse = ", "))

# Load bootstrap results if available
if(file.exists(file.path(results_dir, "all_bootstrap_results.rds"))) {
  all_bootstrap_results <- readRDS(file.path(results_dir, "all_bootstrap_results.rds"))
  # Bootstrap results loaded
} else {
  message("Warning: Bootstrap results not found. Run 03_bootstrap_analysis.R first.")
}

# Data loaded successfully

# =============================================================================
# LAND OWNERSHIP DATA PREPARATION
# =============================================================================

# Loading and preparing land ownership data

# Load land ownership data
land_ownership <- st_read(landownership_file) |>
  mutate(Class = case_when(
    OWN_LEVEL %in% c("City", "County", "Federal", "State", "Tribal") ~ "Public",
    TRUE ~ "Private"
  )) |>
  rename('Ownership Level' = 'OWN_LEVEL') |>
  select('Ownership Level', Class, geom)

# Create simplified land class data
land_class <- land_ownership |>
  select(Class, geom)

# Transform to match analysis CRS
land_class <- st_transform(land_class, crs = crs_epsg)

# Land ownership data prepared
# Public land categories identified
# Private land categories identified

# =============================================================================
# CREATE HIGH PRIORITY SAMPLING AREAS
# =============================================================================

create_high_priority_areas <- function(mean_pred, sd_pred, threshold_value, high_variance_percentile) {
  
  # Creating high priority sampling areas
  
  # Calculate high variance threshold
  sd_values <- values(sd_pred)
  high_variance_threshold <- quantile(sd_values, high_variance_percentile, na.rm = TRUE)
  
  # Create masks
  presence_mask <- classify(mean_pred, 
                           rbind(c(-Inf, threshold_value, 0), 
                                c(threshold_value, Inf, 1)))
  variance_mask <- classify(sd_pred, 
                           rbind(c(-Inf, high_variance_threshold, 0), 
                                c(high_variance_threshold, Inf, 1)))
  combined_mask <- presence_mask * variance_mask
  
  # Convert to polygon
  combined_poly <- as.polygons(combined_mask, values = TRUE, dissolve = TRUE)
  combined_poly <- subset(combined_poly, combined_poly[[1]] == 1) |>
    st_as_sf()
  
  # High priority areas created
  
  return(combined_poly)
}

# =============================================================================
# LAND OWNERSHIP INTERSECTION ANALYSIS
# =============================================================================

analyze_land_ownership_intersection <- function(high_priority_areas, land_class, results_dir) {
  
  # Analyzing land ownership intersection
  
  # Check geometry validity
  if(!all(st_is_valid(land_class))) {
    # Warning: Invalid geometries in land_class, attempting to fix
    land_class <- st_make_valid(land_class)
  }
  
  if(!all(st_is_valid(high_priority_areas))) {
    # Warning: Invalid geometries in high_priority_areas, attempting to fix
    high_priority_areas <- st_make_valid(high_priority_areas)
  }
  
  # Check CRS compatibility
  if(!st_crs(land_class) == st_crs(high_priority_areas)) {
    # Warning: CRS mismatch, transforming land_class
    land_class <- st_transform(land_class, st_crs(high_priority_areas))
  }
  
  # Disable S2 for intersection (sometimes needed for complex geometries)
  sf_use_s2(FALSE)
  
  # Perform intersection
  intersection_ownership <- st_intersection(land_class, high_priority_areas)
  
  # Re-enable S2
  sf_use_s2(TRUE)
  
  # Transform to area-preserving projection for area calculations
  intersection_overlap_dist <- st_transform(intersection_ownership, 3310)
  
  # Calculate area in square kilometers
  intersection_overlap_dist$area_sqkm <- as.numeric(st_area(intersection_overlap_dist)) / 1e6
  
  # Summarize by ownership class
  summary <- intersection_overlap_dist |>
    group_by(Class) |>
    summarise(total_area_km2 = sum(area_sqkm, na.rm = TRUE),
              .groups = "drop")
  
  # Calculate percentages
  total_area <- sum(summary$total_area_km2)
  summary$percentage <- (summary$total_area_km2 / total_area) * 100
  
  # Transform back to original CRS
  intersection_final <- st_transform(intersection_overlap_dist, crs_epsg)
  
  # Land ownership intersection analysis complete
  
  return(list(
    intersection_data = intersection_final,
    summary = summary,
    total_area = total_area
  ))
}

# =============================================================================
# VISUALIZATION FUNCTIONS
# =============================================================================

# Function to create land ownership plot
plot_land_ownership <- function(land_class, results_dir) {
  
  # Creating land ownership plot
  
  ownership_plot <- ggplot() +
    geom_sf(data = land_class, aes(fill = Class)) +
    scale_fill_manual(values = c("Public" = public_color, "Private" = private_color),
                     name = "Land Ownership") +
    theme_minimal() +
    labs(title = "Land Ownership Distribution") +
    coord_sf()
  
  ggsave(file.path(results_dir, "land_ownership_map.png"),
         plot = ownership_plot, width = 8, height = 6)
  
  return(ownership_plot)
}

# Function to create intersection plot
plot_ownership_intersection <- function(intersection_data, predictors, results_dir) {
  
  # Creating ownership intersection plot
  
  # Get environmental background (MAT)
  env_df <- predictors[["MAT"]] |>
    as.data.frame(xy = TRUE) |>
    rename("env" = 3)
  
  # Create plot
  intersection_plot <- ggplot() +
    geom_raster(data = env_df, aes(x = x, y = y, fill = env)) +
    scale_fill_gradient(name = "Temperature", low = "black", high = "white") +
    ggnewscale::new_scale_fill() +
    geom_sf(data = intersection_data, aes(fill = Class, color = Class), 
            size = 0.01, alpha = 0.7) +
    scale_fill_viridis_d(name = "Land Ownership") +
    scale_color_viridis_d(guide = "none") +
    theme_minimal() +
    labs(title = paste("High Sampling Priority Regions for", species_list),
         subtitle = "Where variability is in the top 75% and species occurrence is expected",
         x = "", y = "") +
    coord_sf()
  
  ggsave(file.path(results_dir, "ownership_intersection.png"),
         plot = intersection_plot, width = 8, height = 6)
  
  return(intersection_plot)
}

# Function to create detailed intersection plot
plot_detailed_intersection <- function(intersection_data, results_dir) {
  
  # Creating detailed intersection plot
  
  detailed_plot <- plot(
    intersection_data["Class"],
    lwd = 0.2,
    border = "white",
    pal = viridis::viridis,
    main = "Species Overlap by Ownership Class"
  )
  
  return(detailed_plot)
}

# =============================================================================
# RUN LAND OWNERSHIP ANALYSIS FOR MULTIPLE SPECIES
# =============================================================================

# Starting land ownership analysis for multiple species

# Create basic land ownership plot (shared across species)
ownership_plot <- plot_land_ownership(land_class, results_dir)

# Initialize results storage
all_intersection_results <- list()

# Perform analysis for each species
for (species_name in species_to_analyze) {
  message("\n=== Land ownership analysis for species: ", species_name, " ===")
  
  # Get species-specific predictor path
  species_predictors <- rast(file.path(results_dir, gsub(" ", "_", species_name), "species_combined_predictors.tif"))
  
  # Check if bootstrap results exist for this species
  species_bootstrap_dir <- sprintf("%s/%s/bootstrapped", results_dir, gsub(" ", "_", species_name))
  mean_pred_file <- file.path(species_bootstrap_dir, sprintf("bootstrap_%dn_mean_prediction.tif", n_bootstrap))
  sd_pred_file <- file.path(species_bootstrap_dir, sprintf("bootstrap_%dn_sd_prediction.tif", n_bootstrap))
  
  if(file.exists(mean_pred_file) && file.exists(sd_pred_file)) {
    
    # Load bootstrap results for this species
    mean_pred <- rast(mean_pred_file)
    sd_pred <- rast(sd_pred_file)
    
    # Create high priority areas for this species
    high_priority_areas <- create_high_priority_areas(
      mean_pred, sd_pred, threshold_value = 0.5, high_variance_percentile
    )
    
    # Perform intersection analysis for this species
    intersection_results <- analyze_land_ownership_intersection(
      high_priority_areas, land_class, results_dir, species_name
    )
    
    # Store results
    all_intersection_results[[species_name]] <- intersection_results
    # Create intersection plots for this species
    intersection_plot <- plot_ownership_intersection(intersection_results$intersection_data, species_predictors, results_dir, species_name)
    detailed_plot <- plot_detailed_intersection(intersection_results$intersection_data, results_dir, species_name)
    message("Land ownership analysis complete for ", species_name)
    
  } else {
    message("Warning: Bootstrap results not available for ", species_name, ". Skipping intersection analysis.")
  }
}

# Land ownership analysis complete for all species

# =============================================================================
# SAVE RESULTS
# =============================================================================

# Saving land ownership analysis results for all species

# Save land ownership data (shared across species)
st_write(land_class, file.path(results_dir, "land_ownership.gpkg"), delete_dsn = TRUE)

# Save intersection results for all species
if(length(all_intersection_results) > 0) {
  saveRDS(all_intersection_results, file.path(results_dir, "all_intersection_results.rds"))
  
  # Create summary across all species
  all_summaries <- lapply(names(all_intersection_results), function(species_name) {
    summary_data <- all_intersection_results[[species_name]]$summary
    summary_data$species <- species_name
    return(summary_data)
  })
  
  combined_summary <- do.call(rbind, all_summaries)
  write.csv(combined_summary, file.path(results_dir, "all_species_ownership_summary.csv"), row.names = FALSE)
}

# Land ownership analysis complete for all species

# =============================================================================
# PRINT SUMMARY
# =============================================================================

# Land ownership analysis summary complete
