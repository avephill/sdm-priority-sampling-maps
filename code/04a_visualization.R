# Visualization and Plotting Script
# This script handles all visualization and plotting functions

# Source configuration
source("config.R")

# =============================================================================
# LOAD DATA
# =============================================================================

# Loading data for visualization

# Load prepared data
clean_occ_sf <- read_sf(sprintf("%s/intermediate/clean_occurrence_data.gpkg", results_dir))

# Get species list from occurrence data
species_to_visualize <- clean_occ_sf$species |> unique()

# Load USA shapefile for mapping
usa <- read_sf(usa_shapefile)

# Data loaded successfully

# =============================================================================
# BASIC VISUALIZATION FUNCTIONS
# =============================================================================

# Function to create basic occurrence map
plot_occurrence_map <- function(points, usa_shapefile, results_dir) {
  
  # Creating occurrence map
  
  usa <- read_sf(usa_shapefile)
  
  occ_plot <- ggplot() +
    geom_sf(data = usa, color = "black") +
    geom_sf(data = points, color = "red", size = 0.2) +
    theme_minimal() +
    labs(title = "Species Occurrence Points")
  
  ggsave(file.path(results_dir, "occurrence_map.png"),
         plot = occ_plot, width = 8, height = 6, dpi = 300)
  
  return(occ_plot)
}

# Function to create correlation heatmap
plot_correlation_heatmap <- function(results_dir) {
  
  # Creating correlation heatmap
  
  # Load correlation data
  cor_coef <- read.csv(file.path(data_dir, "correlations.csv"))
  
  # Create correlation plot
  ggcorrelation <- ggplot(cor_coef, aes(Var1, Var2, fill = Freq)) +
    geom_tile(color = "white") +
    scale_fill_gradient2(low = "red", high = "red", mid = "white", 
                        midpoint = 0, limit = c(-1, 1), space = "Lab",
                        name = "Pearson Correlation") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
    coord_fixed()
  
  ggsave(file.path(results_dir, "correlation_heatmap.png"), 
         plot = ggcorrelation, device = "png", width = 8, height = 6, dpi = 300)
  
  return(ggcorrelation)
}

# =============================================================================
# BOOTSTRAP VISUALIZATION FUNCTIONS
# =============================================================================

# Function to create mean prediction with points overlay
plot_mean_with_points <- function(results_dir) {
  
  # Creating mean prediction with points plot
  
  # Load mean and SD predictions
  mean_pred <- rast(file.path(results_dir, "mean_pred.tif"))
  sd_pred <- rast(file.path(results_dir, "sd_pred.tif"))
  
  # Convert to data frames
  mean_df <- as.data.frame(mean_pred, xy = TRUE, na.rm = TRUE)
  sd_df <- as.data.frame(sd_pred, xy = TRUE, na.rm = TRUE)
  names(sd_df)[3] <- "sd"
  
  # Join data frames
  combined_df <- left_join(mean_df, sd_df, by = c("x", "y"))
  colnames(combined_df) <- c("x", "y", "mean", "sd")
  
  # Create plot
  mean_pts_plot <- ggplot() +
    geom_raster(combined_df, mapping = aes(x = x, y = y, fill = mean)) +
    scale_fill_gradient(low = "orange", high = "blue", name = "Habitat Suitability") +
    new_scale_fill() +
    coord_fixed() +
    theme_void() +
    theme(legend.position = "right") +
    geom_point(data = points, mapping = aes(x = decimalLongitude, y = decimalLatitude), 
               color = 'black', size = 0.0001, alpha = 0.5)
  
  ggsave(file.path(results_dir, "mean_and_points.png"),
         plot = mean_pts_plot, width = 8, height = 6)
  
  return(mean_pts_plot)
}

# Function to create SD with threshold polygon overlay
plot_sd_with_polygon <- function(results_dir) {
  
  # Creating SD with polygon plot
  
  # Load data
  mean_pred <- rast(file.path(results_dir, "mean_pred.tif"))
  sd_pred <- rast(file.path(results_dir, "sd_pred.tif"))
  
  # Load threshold value
  threshold_value <- read.csv(file.path(results_dir, "threshold_value.csv"))$threshold_value
  
  # Create threshold polygon
  threshold_polygon <- classify(mean_pred, 
                               rbind(c(-Inf, threshold_value, 0), 
                                    c(threshold_value, Inf, 1)))
  
  poly <- as.polygons(threshold_polygon, values = TRUE, dissolve = TRUE)
  polygon <- subset(poly, poly[[1]] == 1) |>
    st_as_sf()
  
  # Convert SD to data frame
  sd_df <- as.data.frame(sd_pred, xy = TRUE, na.rm = TRUE)
  names(sd_df)[3] <- "std"
  
  # Create plot
  sd_polygon_plot <- ggplot() +
    geom_raster(data = sd_df, aes(x = x, y = y, fill = std)) +
    scale_fill_viridis_c(option = "viridis", name = "SD") +
    geom_sf(data = polygon, fill = "white", alpha = 0.25, color = "white", linewidth = 0.1) +
    theme_minimal() +
    labs(title = "Standard Deviation with Suitable Habitat Outline") +
    coord_sf()
  
  ggsave(file.path(results_dir, "sd_and_polygon.png"),
         plot = sd_polygon_plot, width = 8, height = 6)
  
  return(sd_polygon_plot)
}

# Function to create high variance intersection plot
plot_high_variance_intersection <- function(results_dir) {
  
  # Creating high variance intersection plot
  
  # Load data
  mean_pred <- rast(file.path(results_dir, "mean_pred.tif"))
  sd_pred <- rast(file.path(results_dir, "sd_pred.tif"))
  
  # Load threshold value
  threshold_value <- read.csv(file.path(results_dir, "threshold_value.csv"))$threshold_value
  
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
  
  # Get environmental background (MAT)
  env_df <- predictors[["MAT"]] |>
    as.data.frame(xy = TRUE) |>
    rename("env" = 3)
  
  # Create plot
  intersection_plot <- ggplot() +
    geom_raster(data = env_df, aes(x = x, y = y, fill = env)) +
    scale_fill_gradient(name = "Mean Average Temperature", low = "black", high = "white") +
    theme(panel.background = element_rect(fill = "white")) +
    geom_sf(data = combined_poly, fill = priority_color, alpha = 0.01, color = priority_border) +
    theme_minimal() +
    labs(title = "Areas with High Variance & Predicted Presence") +
    coord_sf()
  
  ggsave(file.path(results_dir, "sd_threshold_intersection.png"),
         plot = intersection_plot, width = 8, height = 6)
  
  return(intersection_plot)
}

# =============================================================================
# ADVANCED VISUALIZATION FUNCTIONS
# =============================================================================

# Function to create mean with SD transparency overlay
plot_mean_with_sd_transparency <- function(results_dir) {
  
  # Creating mean with SD transparency plot
  
  # Load data
  mean_pred <- rast(file.path(results_dir, "mean_pred.tif"))
  sd_pred <- rast(file.path(results_dir, "sd_pred.tif"))
  
  # Combine rasters
  combined_rast <- c(mean_pred, sd_pred)
  names(combined_rast) <- c("mean", "sd")
  
  # Convert to data frame
  df <- as.data.frame(combined_rast, xy = TRUE, na.rm = TRUE)
  
  # Create plot
  transparency_plot <- ggplot(df) +
    geom_raster(aes(x = x, y = y, fill = mean, alpha = 1 - sd)) +
    scale_fill_viridis_c(name = "Occurrence Probability") +
    scale_alpha(range = c(0.3, 1), guide = "none") +
    coord_equal() +
    theme_minimal() +
    labs(title = "Mean Occurrence with SD Transparency")
  
  ggsave(file.path(results_dir, "mean_with_sd_transparency.png"),
         plot = transparency_plot, width = 8, height = 6)
  
  return(transparency_plot)
}

# Function to create grayscale mean with colored SD overlay
plot_grayscale_mean_with_sd <- function(results_dir) {
  
  # Creating grayscale mean with SD overlay plot
  
  # Load data
  mean_pred <- rast(file.path(results_dir, "mean_pred.tif"))
  sd_pred <- rast(file.path(results_dir, "sd_pred.tif"))
  
  # Convert to data frames
  mean_df <- as.data.frame(mean_pred, xy = TRUE, na.rm = TRUE)
  sd_df <- as.data.frame(sd_pred, xy = TRUE, na.rm = TRUE)
  
  # Join data frames
  combined_df <- left_join(mean_df, sd_df, by = c("x", "y"))
  colnames(combined_df) <- c("x", "y", "mean", "sd")
  
  # Create plot
  grayscale_plot <- ggplot(combined_df, aes(x = x, y = y)) +
    geom_raster(aes(fill = mean)) +
    scale_fill_gradient(low = "black", high = "white", name = "Mean Prediction") +
    new_scale_fill() +
    geom_raster(aes(fill = sd), alpha = 0.6) +
    scale_fill_viridis_c(name = "SD of Prediction") +
    coord_fixed() +
    theme_void() +
    theme(legend.position = "right")
  
  ggsave(file.path(results_dir, "grayscale_mean_with_sd.png"),
         plot = grayscale_plot, width = 8, height = 6)
  
  return(grayscale_plot)
}

# =============================================================================
# BOOTSTRAP ANALYSIS VISUALIZATION
# =============================================================================

# Function for advanced bootstrap analysis (confidence intervals, etc.)
bootstrap_advanced_analysis <- function(results_dir) {
  
  # Performing advanced bootstrap analysis
  
  # Load bootstrap results
  bootstrap_results <- readRDS(file.path(results_dir, "bootstrap_results.rds"))
  
  # Get prediction paths
  predictions_path_list <- lapply(bootstrap_results, function(x) x$prediction_path)
  
  # Create raster stack
  pred_stack <- rast(lapply(predictions_path_list, function(x) rast(x)))
  
  analysis_dir <- file.path(results_dir, "analysis")
  dir.create(analysis_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Calculate confidence intervals
  ci_lower <- terra::app(pred_stack, function(x) quantile(x, probs = 0.025, na.rm = TRUE))
  ci_upper <- terra::app(pred_stack, function(x) quantile(x, probs = 0.975, na.rm = TRUE))
  
  # Calculate ensemble presence agreement
  binary_stack <- pred_stack > presence_threshold
  ensemble_agreement <- terra::app(binary_stack, mean, na.rm = TRUE)
  
  # Save rasters
  writeRaster(ci_lower, file.path(analysis_dir, "ci_lower_95.tif"), overwrite = TRUE)
  writeRaster(ci_upper, file.path(analysis_dir, "ci_upper_95.tif"), overwrite = TRUE)
  writeRaster(ensemble_agreement, file.path(analysis_dir, "ensemble_presence_agreement.tif"), overwrite = TRUE)
  
  # Create plots using tmap
  tmap_mode("plot")
  
  agreement_plot <- tm_shape(ensemble_agreement) +
    tm_raster(palette = "YlGnBu", title = "Ensemble Presence Agreement") +
    tm_layout(main.title = "Ensemble Presence Agreement")
  
  tmap_save(agreement_plot, file.path(analysis_dir, "ensemble_presence_agreement.png"), 
            width = 800, height = 600)
  
  # Advanced bootstrap analysis complete
  
  return(list(
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    ensemble_agreement = ensemble_agreement
  ))
}

# =============================================================================
# RUN ALL VISUALIZATIONS FOR MULTIPLE SPECIES
# =============================================================================

# Creating all visualizations for multiple species

# Basic visualizations (shared across species)
if(file.exists(sprintf("%s/intermediate/correlations.csv", results_dir))) {
  correlation_plot <- plot_correlation_heatmap(results_dir)
}

# Create visualizations for each species
for (species_name in species_to_visualize) {
  message("\n=== Creating visualizations for species: ", species_name, " ===")
  
  # Filter occurrence data for current species
  species_points <- clean_occ_sf |> 
    filter(species == species_name) |>
    select(decimalLongitude, decimalLatitude)
  
  # Create occurrence map for this species
  occurrence_plot <- plot_occurrence_map(species_points, usa_shapefile, results_dir)
  
  # Bootstrap visualizations (if bootstrap results exist for this species)
  species_bootstrap_dir <- sprintf("%s/%s/bootstrapped", results_dir, gsub(" ", "_", species_name))
  
  if(file.exists(file.path(species_bootstrap_dir, sprintf("bootstrap_%dn_mean_prediction.tif", n_bootstrap)))) {
    
    mean_points_plot <- plot_mean_with_points(results_dir, species_name)
    sd_polygon_plot <- plot_sd_with_polygon(results_dir, species_name)
    intersection_plot <- plot_high_variance_intersection(results_dir, species_name)
    transparency_plot <- plot_mean_with_sd_transparency(results_dir, species_name)
    grayscale_plot <- plot_grayscale_mean_with_sd(results_dir, species_name)
    
    # Advanced bootstrap analysis
    if (file.exists(file.path(results_dir, "all_bootstrap_results.rds"))) {
      advanced_analysis <- bootstrap_advanced_analysis(results_dir, species_name)
    }
  }
}

# All visualizations complete for all species

# =============================================================================
# PRINT SUMMARY
# =============================================================================

# Visualization summary complete
