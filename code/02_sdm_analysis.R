# SDM Training and Evaluation Script
# This script handles SDM model training, evaluation, and basic analysis

# Source configuration
source("code/config.R")

# =============================================================================
# LOAD PREPARED DATA
# =============================================================================

# Loading prepared data

# Load cleaned occurrence data
# clean_occ_sf <- st_read(sprintf("%s/intermediate/clean_occurrence_data.gpkg", results_dir))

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
# SDM TRAINING FUNCTION
# =============================================================================

train_sdm <- function(
    species_name, clean_occ_sf, results_dir,
    n_bg_points = 10000, n_folds = 5, modelmethod = "Maxnet") {
  message("\n--- Modeling: ", species_name, " ---")
  # Create species-specific directory
  species_dir <- sprintf("%s/species/%s", results_dir, gsub(" ", "_", species_name))
  dir.create(species_dir, showWarnings = FALSE, recursive = TRUE)

  # Filter occurrence data for current species
  species_occ_sf <- clean_occ_sf |>
    filter(species == species_name)

  # browser()

  # =============================================================================
  # SPECIES-SPECIFIC STUDY AREA MASK
  # =============================================================================

  # Create a polygon around occurrence points for THIS SPECIES with buffer
  species_mask <- species_occ_sf$geom |>
    st_union() |>
    st_convex_hull() |>
    st_transform(3310) |> # Convert to area-preserving projection for buffer
    st_buffer(buffer_distance) |> # Add buffer (50km default)
    st_make_valid() |>
    st_transform(crs(species_occ_sf)) |>
    st_as_sf()

  # Save species-specific mask
  write_sf(species_mask, sprintf("%s/species_mask.gpkg", species_dir), overwrite = TRUE)

  # =============================================================================
  # SPECIES-SPECIFIC PREDICTOR CROPPING
  # =============================================================================

  # Load project-wide predictors and bias raster
  project_predictors <- rast(sprintf("%s/intermediate/project_climate_data_uncorr.tif", results_dir))
  project_bias_rast <- rast(sprintf("%s/intermediate/project_bias_rast.tif", results_dir))

  # Crop predictors to species-specific mask
  species_predictors <- crop(project_predictors, species_mask, mask = TRUE)
  species_bias_rast <- crop(project_bias_rast, species_mask, mask = TRUE)

  # Save species-specific files for bootstrap function
  writeRaster(species_predictors, sprintf("%s/species_predictors.tif", species_dir), overwrite = TRUE)
  writeRaster(species_bias_rast, sprintf("%s/species_bias_rast.tif", species_dir), overwrite = TRUE)

  message("\n--- Creating Background Points for: ", species_name, " ---")

  # Thin occurrences to one per raster cell
  occ_thinned <- species_occ_sf |>
    mutate(cell = cellFromXY(species_predictors, st_coordinates(species_occ_sf))) |>
    group_by(cell) |>
    sample_n(1) |>
    ungroup()

  coords <- st_coordinates(occ_thinned)

  species_bias_values <- values(species_bias_rast)[!is.na(values(species_bias_rast))]

  # Generate background points using species-specific bias raster
  bias_sampled_cells <- sample(
    x = which(!is.na(values(species_bias_rast))),
    size = n_bg_points,
    prob = species_bias_values
  )

  # Get coordinates of background points
  bg_df <- xyFromCell(species_predictors[[1]], cell = bias_sampled_cells) |>
    as_tibble() |>
    dplyr::select(x, y)

  # Combine occurrences and background points
  all_points <- occ_thinned |>
    st_drop_geometry() |>
    dplyr::select(x = decimallongitude, y = decimallatitude) |>
    mutate(Y = 1) |>
    bind_rows(bg_df |> mutate(Y = 0))

  # ggplot(all_points |> mutate(Y = as.factor(Y)) |>
  #   filter(Y == 1)) +
  #   geom_point(aes(x = x, y = y, color = Y))

  # Prepare SWD object for SDMtune
  sdm_data <- prepareSWD(
    species = species_name,
    p = all_points |> filter(Y == 1) |> dplyr::select(x, y),
    a = all_points |> filter(Y == 0) |> dplyr::select(x, y),
    env <- species_predictors
  )

  # Prepare points for spatial cross-validation
  sdm_data_pts <- sdm_data@coords |>
    cbind(PA = sdm_data@pa) |>
    st_as_sf(coords = c("X", "Y"), crs = crs(occ_thinned), remove = FALSE)

  # browser()
  # Handle categorical variables for cross-validation
  cat_layers <- which(sapply(1:nlyr(species_predictors), function(i) is.factor(species_predictors[[i]])))
  if (length(cat_layers) > 0) {
    predictors_cv <- terra::subset(species_predictors, cat_layers, negate = TRUE)
  } else {
    predictors_cv <- species_predictors
  }

  # Create spatial cross-validation folds
  cv_folds <- cv_spatial(
    x = sdm_data_pts,
    column = "PA",
    r = predictors_cv,
    k = n_folds,
    selection = "random",
    iteration = 50,
    progress = TRUE,
    plot = FALSE
  )

  # Train Maxnet model
  model <- SDMtune::train(method = modelmethod, data = sdm_data, folds = cv_folds)
  # browser()
  # Make predictions
  # prediction <- predict(model, data = species_predictors, type = "cloglog")

  pred_folds <- model@models |>
    map(function(model) {
      predict(model, data = species_predictors, type = "cloglog")
    }) |>
    rast()

  prediction <- mean(pred_folds)
  prediction_sd <- stdev(pred_folds)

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
  writeRaster(prediction_sd, file.path(species_dir, "default_prediction_sd.tif"), overwrite = TRUE)
  write.csv(vi, file.path(species_dir, "var_imp.csv"), row.names = FALSE)
  write.csv(sdm_data_pts, file.path(species_dir, "sdm_pts.csv"), row.names = FALSE)

  ggsave(
    filename = file.path(species_dir, "varImpPlot.png"),
    plot = varimp.plot,
    width = 6, height = 5
  )

  ggsave(
    filename = file.path(species_dir, "responseCurves.png"),
    plot = rc_plots,
    width = 10, height = 8
  )

  message("Modeling complete for ", species_name)

  # return(list(
  #   model = model,
  #   prediction = prediction,
  #   variable_importance = vi,
  #   bias_raster = species_bias_rast,
  #   sdm_data = sdm_data,
  #   sdm_data_pts = sdm_data_pts
  # ))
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
    row.names = FALSE
  )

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
# RUN SDM ANALYSIS FOR MULTIPLE SPECIES
# =============================================================================

# Starting SDM training for multiple species

# Get species list from occurrence data
species_to_model <- clean_occ_db |>
  distinct(species) |>
  arrange(species) |>
  pull(species) |>
  na.omit() |>
  as.character()

# species_to_model <- c("Abies concolor", "Pinus contorta", "Pinus jeffreyi")
safe_train_sdm <- safely(train_sdm)
# Train models for each species using map function
species_to_model |>
  map(function(species_name) {
    message("\n=== Processing species: ", species_name, " ===")

    # Train the model for this species with error handling
    spec_occ_sf <- clean_occ_db |>
      filter(species == species_name) |>
      duckdbfs::to_sf(conn = sdmcon, crs = 4326)

    result <- safe_train_sdm(
      species_name = species_name,
      clean_occ_sf = spec_occ_sf,
      results_dir = results_dir,
      n_bg_points = n_bg_points,
      n_folds = n_folds,
      modelmethod = modelmethod
    )
  })

# SDM training complete for all species

# =============================================================================
# EVALUATE Thresholds FOR ALL SPECIES
# =============================================================================

calc_threshold <- function(species_name, results_dir) {
  # browser()
  species_results_dir <- sprintf("%s/species/%s", results_dir, gsub(" ", "_", species_name))
  sdm <- readRDS(sprintf("%s/sdm_model.rds", species_results_dir))

  thresh.df <-
    map(
      sdm@models,
      function(mod) {
        SDMtune::thresholds(mod, type = "cloglog")
      }
    ) %>%
    bind_rows() %>%
    group_by(Threshold) %>%
    summarise_all("mean")

  write_csv(thresh.df, sprintf("%s/thresholds.csv", species_results_dir))
}

calc_threshold_safely <- safely(calc_threshold)

species_to_model |> map(calc_threshold_safely, results_dir = results_dir)

# =============================================================================
# EVALUATE MODELS FOR ALL SPECIES
# =============================================================================

# Evaluating model performance for all species

# Evaluate models for each species using map
all_evaluation_metrics <- names(all_sdm_results) |>
  map(function(species_name) {
    message("\n=== Evaluating model for species: ", species_name, " ===")

    species_model <- all_sdm_results[[species_name]]$model
    species_predictors <- rast(sprintf("%s/%s/species_predictors.tif", results_dir, gsub(" ", "_", species_name)))

    # Evaluate the model
    evaluate_sdm(
      modelname = species_model,
      environment = species_predictors,
      results_dir = results_dir
    )
  }) |>
  set_names(names(all_sdm_results))

# Model evaluation complete for all species

# =============================================================================
# SAVE RESULTS
# =============================================================================

# Saving SDM results for all species

# Save main results for all species
saveRDS(all_sdm_results, file.path(results_dir, "all_sdm_results.rds"))
saveRDS(all_evaluation_metrics, file.path(results_dir, "all_evaluation_metrics.rds"))

# Create summary of all species results
species_summary <- data.frame(
  species = names(all_sdm_results),
  n_occurrences = sapply(names(all_sdm_results), function(species) {
    nrow(clean_occ_sf |> filter(species == !!species))
  }),
  model_trained = TRUE,
  stringsAsFactors = FALSE
)

write.csv(species_summary, file.path(results_dir, "species_summary.csv"), row.names = FALSE)

# SDM analysis complete for all species

# =============================================================================
# PRINT SUMMARY
# =============================================================================

# SDM analysis summary complete
