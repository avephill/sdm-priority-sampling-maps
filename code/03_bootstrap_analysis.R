# Bootstrap Analysis Script
# This script handles bootstrapping, uncertainty analysis, and threshold determination

# Source configuration
source("config.R")

# =============================================================================
# LOAD DATA
# =============================================================================

# Loading data for bootstrap analysis

# Load prepared data
clean_occ_sf <- readRDS(file.path(data_dir, "clean_occurrence_data.rds"))
predictors <- rast(file.path(data_dir, "predictor_stack.tif"))

# Load SDM results if available
if(file.exists(file.path(results_dir, "sdm_results.rds"))) {
  sdm_results <- readRDS(file.path(results_dir, "sdm_results.rds"))
  # SDM results loaded
} else {
  # Warning: SDM results not found. Run 02_sdm_analysis.R first.
}

# Data loaded successfully

# =============================================================================
# BOOTSTRAP REPLICATE FUNCTION
# =============================================================================

replicate_run <- function(x, n_bootstrap, species_name, predictors, modelmethod, clean_occ_sf, bg_df) {
  
  predictors <- unwrap(predictors)
  
  message("replicate_run() for ", n_bootstrap, "iterations")
  
  # Bootstrap occurrence data
  occ_boot <- clean_occ_sf |> 
    mutate(cell = cellFromXY(predictors, st_coordinates(clean_occ_sf))) |>
    group_by(cell) |>
    sample_n(1, replace = TRUE) |>
    ungroup()
  
  # Combine occurrence and background points
  all_points <- occ_boot |>
    st_drop_geometry() |>
    dplyr::select(x = decimalLongitude, y = decimalLatitude) |>
    mutate(Y = 1) |>
    bind_rows(bg_df |> mutate(Y = 0))
  
  # Prepare SWD data
  sdm_data <- prepareSWD(
    species = species_name,
    p = all_points |> filter(Y == 1) |> dplyr::select(x, y),
    a = all_points |> filter(Y == 0) |> dplyr::select(x, y),
    env = predictors
  )
  
  # Prepare points for bootstrapping
  sdm_data_pts <- sdm_data@coords |> 
    cbind(
      sdm_data@coords,
      sdm_data@data,
      PA = sdm_data@pa
    ) |> 
    st_as_sf(coords = c("X", "Y"), crs = crs(clean_occ_sf), remove = FALSE)
  
  point_count <- nrow(as.data.frame(sdm_data_pts))
  
  # Bootstrap sample the data
  replicate_rows <- sdm_data_pts |>
    slice_sample(n = point_count, replace = TRUE) |>
    as.data.frame()
  
  # Create new SWD object
  replicate_SWD <- prepareSWD(
    species = species_name,
    p = replicate_rows |> 
      as.data.frame() |>
      filter(PA == 1) |>
      dplyr::select(X, Y) |>
      rename(x = X, y = Y),
    a = replicate_rows |> 
      as.data.frame() |>
      filter(PA == 0) |> 
      dplyr::select(X, Y) |>
      rename(x = X, y = Y),
    env = predictors
  )
  
  # Train model
  model <- SDMtune::train(method = modelmethod, data = replicate_SWD)
  
  return(model)
}

# =============================================================================
# ENHANCED BOOTSTRAP REPLICATE FUNCTION (WITH PREDICTIONS AND VI)
# =============================================================================

replicate_run_2 <- function(x, n_bootstrap, species_name, predictors, modelmethod, clean_occ_sf, bg_df, bootstrap_dir) {
  
  predictors <- unwrap(predictors)
  
  message("replicate_run_2() for ", n_bootstrap, "iterations")
  
  # Bootstrap occurrence data
  occ_boot <- clean_occ_sf |> 
    mutate(cell = cellFromXY(predictors, st_coordinates(clean_occ_sf))) |>
    group_by(cell) |>
    sample_n(1, replace = TRUE) |>
    ungroup()
  
  # Combine occurrence and background points
  all_points <- occ_boot |>
    st_drop_geometry() |>
    dplyr::select(x = decimalLongitude, y = decimalLatitude) |>
    mutate(Y = 1) |>
    bind_rows(bg_df |> mutate(Y = 0))
  
  # Prepare SWD data
  sdm_data <- prepareSWD(
    species = species_name,
    p = all_points |> filter(Y == 1) |> dplyr::select(x, y),
    a = all_points |> filter(Y == 0) |> dplyr::select(x, y),
    env = predictors
  )
  
  # Prepare points for bootstrapping
  sdm_data_pts <- sdm_data@coords |> 
    cbind(
      sdm_data@coords,
      sdm_data@data,
      PA = sdm_data@pa
    ) |> 
    st_as_sf(coords = c("X", "Y"), crs = crs(clean_occ_sf), remove = FALSE)
  
  point_count <- nrow(as.data.frame(sdm_data_pts))
  
  # Bootstrap sample the data
  replicate_rows <- sdm_data_pts |>
    slice_sample(n = point_count, replace = TRUE) |>
    as.data.frame()
  
  # Create new SWD object
  replicate_SWD <- prepareSWD(
    species = species_name,
    p = replicate_rows |> 
      as.data.frame() |>
      filter(PA == 1) |>
      dplyr::select(X, Y) |>
      rename(x = X, y = Y),
    a = replicate_rows |> 
      as.data.frame() |>
      filter(PA == 0) |> 
      dplyr::select(X, Y) |>
      rename(x = X, y = Y),
    env = predictors
  )
  
  # Train model
  model <- SDMtune::train(method = modelmethod, data = replicate_SWD)
  
  # Calculate variable importance
  varimp_rep <- varImp(model, permut = 5)
  
  # Make prediction
  prediction_rep <- predict(model, data = predictors, type = "cloglog")
  
  # Save prediction
  pred_path <- file.path(bootstrap_dir, paste0("prediction_", x, ".tif"))
  writeRaster(prediction_rep, pred_path, overwrite = TRUE)
  
  # Return results
  output_list <- list(
    varimp = varimp_rep, 
    prediction_path = pred_path, 
    model = model
  )
  
  return(output_list)
}

# =============================================================================
# BOOTSTRAP FUNCTION
# =============================================================================

bootstrap_sdm_2 <- function(
    species_name, clean_occ_sf, predictors, results_dir,
    n_bg_points = 10000, modelmethod = "Maxnet",
    n_bootstrap = 10) {
  
  message("\n--- Bootstrap Modeling: ", species_name, " ---")  
  bootstrap_dir <- file.path(results_dir, paste0("bootstrapped_", gsub(" ", "_", species_name)))
  dir.create(bootstrap_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Check CRS
  if (!terra::same.crs(predictors, st_as_sf(clean_occ_sf))) {
    stop("CRS mismatch between predictors and occurrences.")
  }
  
  ## Bias raster creation (same as in SDM training)
  message("\n--- Creating Bias Raster for: ", species_name, " ---")  
  occ_thinned <- clean_occ_sf |>  
    mutate(cell = cellFromXY(predictors, st_coordinates(clean_occ_sf))) |> 
    group_by(cell) |> 
    sample_n(1) |> 
    ungroup()
  
  coords <- st_coordinates(occ_thinned)
  empty_rast <- predictors[[1]]
  
  point_dens <- MASS::kde2d(
    coords[, 1], coords[, 2],
    n = c(ncol(empty_rast), nrow(empty_rast)),
    lims = ext(empty_rast) |> as.vector()
  )
  point_dens_df <- expand.grid(x = point_dens$x, y = point_dens$y, KEEP.OUT.ATTRS = FALSE)
  point_dens_df$z <- as.vector(point_dens$z)
  
  density_rast <- rast(point_dens_df, type = "xyz", crs = crs(predictors)) |>
    project(crs(predictors))
  bias_rast <- density_rast |> 
    resample(predictors, method = "bilinear") |>
    mask(predictors)
  
  ## Background points
  sampled_cells <- sample(
    x = which(!is.na(values(bias_rast))),
    size = n_bg_points,
    prob = values(bias_rast)[!is.na(values(bias_rast))],
    replace = TRUE
  )
  
  bg_df <- xyFromCell(predictors[[1]], sampled_cells) |>
    as_tibble() |>
    dplyr::select(x, y)
  
  ## Bootstrap loop
  print("Bootstrapping...")
  
  predictors <- wrap(predictors)
  
  plan(multisession, workers = n_workers)
  
  tic()
  
  model_list <- 1:n_bootstrap |>
    future_map(.f = replicate_run_2, 
               bootstrap_dir = bootstrap_dir,
               n_bootstrap = n_bootstrap, 
               species_name = species_name, 
               predictors = predictors, 
               modelmethod = modelmethod,
               clean_occ_sf = clean_occ_sf, 
               bg_df = bg_df, 
               .progress = TRUE, 
               .options = furrr_options(seed = TRUE))
  
  toc()
  
  plan(sequential)
  
  writeRaster(bias_rast[[1]], file.path(bootstrap_dir, "bias_raster.tif"), overwrite = TRUE)
  
  message("Finished bootstrapped modeling for ", species_name)
  
  return(model_list)
}

# =============================================================================
# BOOTSTRAP ANALYSIS FUNCTIONS
# =============================================================================

# Function to analyze bootstrap predictions
analyze_bootstrap_predictions <- function(model_list, results_dir) {
  
  # Analyzing bootstrap predictions
  
  # Extract prediction paths
  predictions_path_list <- lapply(model_list, function(x) x$prediction_path)
  
  # Number of successful bootstrap runs identified
  
  # Create raster stack from predictions
  raster_stack <- rast(lapply(predictions_path_list, function(x) rast(x)))
  
  # Calculate mean and standard deviation
  mean_pred <- mean(raster_stack)
  sd_pred <- stdev(raster_stack)
  
  # Save results
  writeRaster(mean_pred, file.path(results_dir, "mean_pred.tif"), overwrite = TRUE)
  writeRaster(sd_pred, file.path(results_dir, "sd_pred.tif"), overwrite = TRUE)
  
  # Bootstrap prediction analysis complete
  
  return(list(
    raster_stack = raster_stack,
    mean_prediction = mean_pred,
    sd_prediction = sd_pred
  ))
}

# Function to analyze variable importance across bootstrap runs
analyze_bootstrap_vi <- function(model_list, results_dir) {
  
  # Analyzing bootstrap variable importance
  
  # Extract variable importance data
  varimp_df <- do.call(rbind, lapply(seq_along(model_list), function(i) {
    df <- model_list[[i]]$varimp
    df$model_id <- i
    df
  }))
  
  # Summarize variable importance
  varimp_summary <- varimp_df |>
    group_by(Variable) |>
    summarise(
      mean_importance = mean(Permutation_importance, na.rm = TRUE),
      sd_importance = sd(Permutation_importance, na.rm = TRUE),
      .groups = "drop"
    ) |>
    arrange(desc(mean_importance))
  
  # Create variable importance plot
  vi_plot <- ggplot(varimp_df, 
         aes(x = forcats::fct_reorder(Variable, Permutation_importance, .desc = TRUE),
             y = Permutation_importance)) +
    geom_boxplot(fill = vi_color, alpha = 0.7) +
    labs(
      title = paste("Bootstrap Variable Importance:", species_list),
      x = "", 
      y = "Permutation Importance"
    ) +
    coord_flip() +
    theme_minimal() +
    theme(
      axis.text = element_text(size = 12),
      axis.title.y = element_blank(),
      axis.title.x = element_text(size = 16, face = "bold"),
      plot.title = element_text(size = 16, face = "bold")
    )
  
  # Save results
  write.csv(varimp_summary, file.path(results_dir, "bootstrap_var_imp_summary.csv"), row.names = FALSE)
  ggsave(file.path(results_dir, "bootstrap_varImp_boxplot.png"),
         plot = vi_plot, width = 8, height = 6)
  
  # Bootstrap variable importance analysis complete
  
  return(list(
    varimp_df = varimp_df,
    varimp_summary = varimp_summary,
    vi_plot = vi_plot
  ))
}

# =============================================================================
# THRESHOLD ANALYSIS FUNCTION
# =============================================================================

threshold_prep <- function(clean_occ_sf, modelmethod, predictors, species_name) {
  
  # Thin occurrence data
  occ_thinned <- clean_occ_sf |>  
    mutate(cell = cellFromXY(predictors, st_coordinates(clean_occ_sf))) |> 
    group_by(cell) |> 
    sample_n(1) |> 
    ungroup()
  
  coords <- st_coordinates(occ_thinned)
  empty_rast <- predictors[[1]]
  
  # Create bias raster
  point_dens <- MASS::kde2d(
    coords[, 1], coords[, 2],
    n = c(ncol(empty_rast), nrow(empty_rast)),
    lims = ext(empty_rast) |> as.vector()
  )
  point_dens_df <- expand.grid(x = point_dens$x, y = point_dens$y, KEEP.OUT.ATTRS = FALSE)
  point_dens_df$z <- as.vector(point_dens$z)
  
  density_rast <- rast(point_dens_df, type = "xyz", crs = crs(predictors)) |>
    project(crs(predictors))
  bias_rast <- density_rast |> 
    resample(predictors, method = "bilinear") |>
    mask(predictors)
  
  # Generate background points
  sampled_cells <- sample(
    x = which(!is.na(values(bias_rast))),
    size = n_bg_points,
    prob = values(bias_rast)[!is.na(values(bias_rast))],
    replace = TRUE
  )
  
  bg_df <- xyFromCell(predictors[[1]], sampled_cells) |>
    as_tibble() |>
    dplyr::select(x, y)
  
  # Bootstrap occurrence data
  occ_boot <- clean_occ_sf |> 
    mutate(cell = cellFromXY(predictors, st_coordinates(clean_occ_sf))) |>
    group_by(cell) |>
    sample_n(1, replace = TRUE) |>
    ungroup()
  
  # Combine points
  all_points <- occ_boot |>
    st_drop_geometry() |>
    dplyr::select(x = decimalLongitude, y = decimalLatitude) |>
    mutate(Y = 1) |>
    bind_rows(bg_df |> mutate(Y = 0))
  
  # Prepare SWD data
  sdm_data <- prepareSWD(
    species = species_name,
    p = all_points |> filter(Y == 1) |> dplyr::select(x, y),
    a = all_points |> filter(Y == 0) |> dplyr::select(x, y),
    env = predictors
  )
  
  # Prepare points
  sdm_data_pts <- sdm_data@coords |> 
    cbind(
      sdm_data@coords,
      sdm_data@data,
      PA = sdm_data@pa
    ) |> 
    st_as_sf(coords = c("X", "Y"), crs = crs(clean_occ_sf), remove = FALSE)
  
  point_count <- nrow(as.data.frame(sdm_data_pts))
  
  # Bootstrap sample
  replicate_rows <- sdm_data_pts |>
    slice_sample(n = point_count, replace = TRUE) |>
    as.data.frame()
  
  # Create SWD object
  replicate_SWD <- prepareSWD(
    species = species_name,
    p = replicate_rows |> 
      as.data.frame() |>
      filter(PA == 1) |>
      dplyr::select(X, Y) |>
      rename(x = X, y = Y),
    a = replicate_rows |> 
      as.data.frame() |>
      filter(PA == 0) |> 
      dplyr::select(X, Y) |>
      rename(x = X, y = Y),
    env = predictors
  )
  
  # Train model
  model <- SDMtune::train(method = modelmethod, data = replicate_SWD)
  
  # Make prediction
  threshold_prediction <- predict(model, data = predictors, type = "cloglog")
  
  threshold_data <- replicate_SWD
  threshold_model <- model
  
  threshold_list <- list(
    threshold_data = threshold_data, 
    threshold_model = threshold_model, 
    threshold_prediction = threshold_prediction
  )
  
  return(threshold_list)
}

# =============================================================================
# RUN BOOTSTRAP ANALYSIS
# =============================================================================

# Starting bootstrap analysis

# Run bootstrap
bootstrap_results <- bootstrap_sdm_2(
  species_name = species_list, 
  clean_occ_sf = clean_occ_sf, 
  predictors = predictors, 
  results_dir = results_dir,
  n_bg_points = n_bg_points, 
  modelmethod = modelmethod,
  n_bootstrap = n_bootstrap
)

# Bootstrap complete

# =============================================================================
# ANALYZE BOOTSTRAP RESULTS
# =============================================================================

# Analyzing bootstrap results

# Analyze predictions
prediction_analysis <- analyze_bootstrap_predictions(bootstrap_results, results_dir)

# Analyze variable importance
vi_analysis <- analyze_bootstrap_vi(bootstrap_results, results_dir)

# Bootstrap analysis complete

# =============================================================================
# THRESHOLD ANALYSIS
# =============================================================================

# Performing threshold analysis

# Prepare threshold data
threshold_info <- threshold_prep(
  clean_occ_sf = clean_occ_sf, 
  modelmethod = modelmethod, 
  predictors = predictors, 
  species_name = species_list
)

# Extract threshold components
threshold_data <- threshold_info$threshold_data
threshold_model <- threshold_info$threshold_model
threshold_prediction <- threshold_info$threshold_prediction

# Calculate threshold
threshold <- SDMtune::thresholds(
  model = threshold_model,
  type = "cloglog",
  test = threshold_data
)

threshold_value <- threshold$`Cloglog value`[threshold$Threshold == "Maximum test sensitivity plus specificity"]

# Threshold value calculated

# =============================================================================
# SAVE BOOTSTRAP RESULTS
# =============================================================================

# Saving bootstrap results

# Save all bootstrap results
saveRDS(bootstrap_results, file.path(results_dir, "bootstrap_results.rds"))
saveRDS(prediction_analysis, file.path(results_dir, "prediction_analysis.rds"))
saveRDS(vi_analysis, file.path(results_dir, "vi_analysis.rds"))
saveRDS(threshold_info, file.path(results_dir, "threshold_info.rds"))

# Save threshold value
write.csv(data.frame(threshold_value = threshold_value), 
          file.path(results_dir, "threshold_value.csv"), row.names = FALSE)

# Bootstrap analysis complete

# =============================================================================
# PRINT SUMMARY
# =============================================================================

# Bootstrap analysis summary complete
