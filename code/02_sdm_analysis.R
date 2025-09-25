# SDM Training and Evaluation Script
# This script handles SDM model training, evaluation, and basic analysis

# Source configuration
source("config.R")

# =============================================================================
# LOAD PREPARED DATA
# =============================================================================

# Loading prepared data

# Load cleaned occurrence data
clean_occ_sf <- readRDS(file.path(data_dir, "clean_occurrence_data.rds"))

# Load predictor stack
predictors <- rast(file.path(data_dir, "predictor_stack.tif"))

# Load study area mask
custom_mask <- st_read(file.path(data_dir, "study_area_mask.gpkg"))

# Data loaded successfully

# =============================================================================
# SDM TRAINING FUNCTION
# =============================================================================

train_sdm <- function(
    species_name, clean_occ_sf, predictors, results_dir,
    n_bg_points = 10000, n_folds = 5, modelmethod = "Maxnet") {
  
  message("\n--- Modeling: ", species_name, " ---") 
  species_dir <- file.path(results_dir, gsub(" ", "_", species_name))
  dir.create(species_dir, showWarnings = FALSE, recursive = TRUE)
  
  if (!terra::same.crs(predictors, st_as_sf(clean_occ_sf))) {
    stop("CRS mismatch between predictors and occurrences.")
  }
  
  message("\n--- Creating Bias Raster for: ", species_name, " ---") 
  
  # Thin occurrences to one per raster cell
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
  
  density_rast <- rast(point_dens_df, type = "xyz", crs = crs(predictors)) |>
    project(crs(predictors))
  
  bias_rast <- density_rast |>
    resample(predictors, method = "bilinear") |>
    mask(predictors)

  # Generate background points using bias raster
  bias_sampled_cells <- sample(
    x = which(!is.na(values(bias_rast))),
    size = n_bg_points,
    prob = values(bias_rast)[!is.na(values(bias_rast))]
  )

  # Get coordinates of background points
  bg_df <- xyFromCell(predictors[[1]], cell = bias_sampled_cells) |>
    as_tibble() |>
    dplyr::select(x, y)
    
  # Combine occurrences and background points
  all_points <- occ_thinned |>
    st_drop_geometry() |>
    dplyr::select(x = decimalLongitude, y = decimalLatitude) |> 
    mutate(Y = 1) |> 
    bind_rows(bg_df |> mutate(Y = 0))

  # Prepare SWD object for SDMtune
  sdm_data <- prepareSWD(
    species = species_name,
    p = all_points |> filter(Y == 1) |> dplyr::select(x, y), 
    a = all_points |> filter(Y == 0) |> dplyr::select(x, y), 
    env = predictors 
  )

  # Prepare points for spatial cross-validation
  sdm_data_pts <- sdm_data@coords |> 
    cbind(PA = sdm_data@pa) |> 
    st_as_sf(coords = c("X", "Y"), crs = crs(occ_thinned), remove = FALSE)

  # Handle categorical variables for cross-validation
  cat_layers <- which(sapply(1:nlyr(predictors), function(i) is.factor(predictors[[i]])))
  predictors_cv <- terra::subset(predictors, cat_layers, negate = TRUE)

  # Create spatial cross-validation folds
  cv_folds <- cv_spatial(
    x = sdm_data_pts,
    column = "PA",
    r = predictors_cv,
    k = n_folds,
    selection = "random",
    iteration = 50,
    progress = TRUE
  )
  
  # Train Maxnet model
  model <- SDMtune::train(method = modelmethod, data = sdm_data, folds = cv_folds) 

  # Make predictions
  prediction <- predict(model, data = predictors, type = "cloglog")

  # Calculate variable importance
  vi <- varImp(model, permut = 5)
  
  # Create variable importance plot
  varimp.plot <- ggplot(vi, mapping = aes(forcats::fct_reorder(Variable, Permutation_importance, .desc = T), Permutation_importance)) +
    geom_col(fill = vi_color) +
    labs(x = "", y = "Relative Variable Importance") +
    coord_flip() +
    theme_minimal() +
    theme(
      axis.text = element_text(size = 12),
      axis.title.x = element_text(size = 20, face = "bold")
    )
  
  # Create response curves for most important variables
  most_imp_vars <- vi |>
    slice_max(Permutation_importance, n = 4) |>
    pull(Variable)

  safe_response_curves <- safely(function(var) {
    plotResponse(model, var, type = "cloglog")
  })

  response_curves <- map(most_imp_vars, safe_response_curves)

  rc_plots <- response_curves |>
    map("result") |>
    compact() |>
    patchwork::wrap_plots()

  # Save outputs
  saveRDS(model, file = file.path(species_dir, "sdm_model.rds"))
  writeRaster(prediction, file.path(species_dir, "default_prediction.tif"), overwrite = TRUE)
  write.csv(vi, file.path(species_dir, "var_imp.csv"), row.names = FALSE)
  write.csv(sdm_data_pts, file.path(species_dir, "sdm_pts.csv"), row.names = FALSE)
  writeRaster(bias_rast[[1]], file.path(results_dir, "sampling_bias.tif"), overwrite = TRUE)
  
  ggsave(
    filename = file.path(results_dir, "varImpPlot.png"),
    plot = varimp.plot,
    width = 6, height = 5
  )
  
  ggsave(
    filename = file.path(results_dir, "responseCurves.png"),
    plot = rc_plots,
    width = 10, height = 8
  )
  
  message("Modeling complete for ", species_name)
  
  return(list(
    model = model,
    prediction = prediction,
    variable_importance = vi,
    bias_raster = bias_rast,
    sdm_data = sdm_data,
    sdm_data_pts = sdm_data_pts
  ))
}

# =============================================================================
# MODEL EVALUATION FUNCTION
# =============================================================================

evaluate_sdm <- function(modelname, environment, results_dir) {
  
  metrics_dir <- file.path(results_dir, "metrics")
  dir.create(metrics_dir, showWarnings = FALSE, recursive = TRUE)
  
  n_folds <- seq_along(modelname@models)
  
  message("-----Area Under the Curve (AUC)-----")
  auc <- auc(modelname)
  print(auc)
  
  message("-----True Skill Statistic (TSS)-----")
  tss <- tss(modelname)
  print(tss)
  
  message("-----Akaike Information Criterion (AIC), corrected for small samples-----")
  aic_list <- vector("list", length(n_folds))
  for (i in n_folds) {
    aic_list[[i]] <- aicc(modelname@models[[i]], env = environment)
    print(aic_list[[i]])
  }
  
  # Extract AUC and TSS values
  auc_val <- auc@auc
  tss_val <- tss@TSS
  
  metrics_df <- data.frame(
    Fold = n_folds,
    AUC = rep(auc_val, length(n_folds)),
    TSS = rep(tss_val, length(n_folds)),
    AICc = unlist(aic_list)
  )
  
  write.csv(metrics_df,
            file = file.path(metrics_dir, "model_evaluation_metrics.csv"),
            row.names = FALSE)

  message("-----Receiver Operating Characteristic (ROC) Curves-----")
  
  for (i in n_folds) {
    roc_graph <- plotROC(modelname@models[[i]])
    
    if ("gg" %in% class(roc_graph)) {
      roc_graph <- roc_graph + ggtitle(paste("ROC - Fold", i))
    }
    
    ggsave(
      filename = file.path(metrics_dir, paste0("ROC_Fold_", i, ".png")),
      plot = roc_graph,
      width = 6, height = 5, dpi = 300
    )
  }
  
  invisible(metrics_df)
}

# =============================================================================
# RUN SDM ANALYSIS
# =============================================================================

# Starting SDM training

# Train the model
sdm_results <- train_sdm(
  species_name = species_list,
  clean_occ_sf = clean_occ_sf, 
  predictors = predictors, 
  results_dir = results_dir,
  n_bg_points = n_bg_points, 
  n_folds = n_folds,
  modelmethod = modelmethod
)

# Extract results
species_model <- sdm_results$model
species_prediction <- sdm_results$prediction
species_vi <- sdm_results$variable_importance

# SDM training complete

# =============================================================================
# EVALUATE MODEL
# =============================================================================

# Evaluating model performance

# Evaluate the model
evaluation_metrics <- evaluate_sdm(
  modelname = species_model, 
  environment = predictors,
  results_dir = results_dir
)

# Model evaluation complete

# =============================================================================
# SAVE RESULTS
# =============================================================================

# Saving SDM results

# Save main results
saveRDS(sdm_results, file.path(results_dir, "sdm_results.rds"))

# Save individual components
saveRDS(species_model, file.path(results_dir, "final_model.rds"))
writeRaster(species_prediction, file.path(results_dir, "final_prediction.tif"), overwrite = TRUE)
write.csv(species_vi, file.path(results_dir, "variable_importance.csv"), row.names = FALSE)

# SDM analysis complete

# =============================================================================
# PRINT SUMMARY
# =============================================================================

# SDM analysis summary complete
