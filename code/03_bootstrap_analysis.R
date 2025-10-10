# Bootstrap Analysis Script
# This script handles bootstrapping, uncertainty analysis, and threshold determination

# Source configuration
source("code/config.R")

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
# BOOTSTRAP REPLICATE FUNCTION (WITH PREDICTIONS AND VI)
# =============================================================================

replicate_run <- function(x, species_name, # predictors,
                          predictor_path,
                          modelmethod, all_points, bg_df, bootstrap_dir) {
  # Load required packages in worker process
  message("load libraries...")
  # library(terra)
  # library(SDMtune)
  # library(dplyr)
  # library(tidyterra)

  message("prep data...")
  # Load species-specific predictors
  predictors <- rast(predictor_path)

  # plot(predictors[[1:6]])


  presence_points <- all_points |> filter(Y == 1)

  # Prepare SWD data
  replicate_SWD <- prepareSWD(
    species = species_name,
    p = presence_points |>
      slice_sample(n = round(nrow(presence_points) * .7), replace = FALSE) |> # bootstrapping
      dplyr::select(x, y),
    a = all_points |> filter(Y == 0) |> dplyr::select(x, y),
    env = predictors
  )

  message("train model...")
  # Train model
  model <- SDMtune::train(
    method = modelmethod, data = replicate_SWD,
    iter = 250
  )

  # # Calculate variable importance
  # varimp_rep <- varImp(model, permut = 5)

  message("make prediction...")
  # Make prediction
  prediction_rep <- predict(model, data = predictors, type = "cloglog")

  # Save prediction
  pred_path <- file.path(bootstrap_dir, paste0("prediction_", x, ".tif"))
  writeRaster(prediction_rep, pred_path, overwrite = TRUE)

  # Return results
  # output_list <- list(
  #   # varimp = varimp_rep,
  #   prediction_path <- pred_path # ,
  #   # model = model
  #   # prediction = prediction_rep
  # )

  return(pred_path)
}

# =============================================================================
# BOOTSTRAP FUNCTION
# =============================================================================

bootstrap_sdm <- function(
    species_name, clean_occ_sf, results_dir,
    n_bg_points = 5000, modelmethod = "Maxnet",
    n_workers,
    n_bootstrap) {
  message("\n--- Bootstrap Modeling: ", species_name, " ---")
  bootstrap_dir <- sprintf("%s/species/%s/bootstrapped", results_dir, gsub(" ", "_", species_name))
  dir.create(bootstrap_dir, showWarnings = FALSE, recursive = TRUE)

  predictor_path <- sprintf("%s/species/%s/species_predictors.tif", results_dir, gsub(" ", "_", species_name))

  # Filter occurrence data for current species
  species_occ_sf <- clean_occ_sf |>
    filter(species == species_name)

  # browser()

  # Load species-specific predictors and bias raster
  species_predictors <- rast(predictor_path)
  species_bias_rast <- rast(sprintf("%s/species/%s/species_bias_rast.tif", results_dir, gsub(" ", "_", species_name)))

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

  all_points <- occ_thinned |>
    st_drop_geometry() |>
    dplyr::select(x = decimallongitude, y = decimallatitude) |>
    mutate(Y = 1) |>
    bind_rows(bg_df |> mutate(Y = 0))

  ## Bootstrap loop
  print("Bootstrapping...")

  # predictors <- wrap(predictors)
  # Set graphics options for parallel processing
  # options(future.globals.onReference = "ignore")

  # browser()

  # n_workers <- 5
  # n_bootstrap <- 10
  plan(multicore, workers = n_workers)
  # plan(sequential)

  tic()

  prediction_list <- # 1 |>
    1:n_bootstrap |>
    future_map(
      # map(
      .f = replicate_run,
      bootstrap_dir = bootstrap_dir,
      species_name = species_name,
      # predictors = predictors,
      predictor_path = predictor_path,
      modelmethod = modelmethod,
      all_points = all_points,
      bg_df = bg_df,
      .progress = TRUE,
      .options = furrr_options(seed = TRUE, packages = c("terra", "SDMtune", "dplyr"))
    )

  toc()

  # plan(sequential)
  # 77 sec
  # 61 sec after removing correlated variables (not as much as I hoped)

  # 145 sec, workers = 1, bootstraps = 10
  # 424 sec, workers = 10, bootstraps = 10
  # 300 sec, workers = 10, bootstraps = 10
  # 312 sec, workers = 2, bootstraps = 10
  # 70 sec, workers = 2, bootstraps = 10, multicore
  # 236 sec, workers = 4, bootstraps = 20, multicore
  # 162 sec, workers = 4, bootstraps = 12, multicore
  # 232 sec, workers = 2, bootstraps = 12, multicore
  # 199 sec, workers = 2, bootstraps = 12, multicore, writing to disk
  # 152 sec, workers = 2, bootstraps = 12, multicore, writing to disk, rast() not unwrap()
  # 100 sec, workers = 4, bootstraps = 12, multicore, writing to disk, rast() not unwrap()
  # 547 sec, workers = 5, bootstraps = 100, multicore, writing to disk, rast() not unwrap()
  # 547/100 # 5.47 sec per bootstrap
  # 100 / 12 # 8.33 sec per bootstrap
  # 303 sec, workers = 10, bootstraps = 100, multicore, writing to disk, rast() not unwrap()

  message("Calculating mean and sd of predictions...")

  bootstrap_pred_fps <- prediction_list |> unlist()
  stack <- rast(bootstrap_pred_fps)
  stack_mean <- mean(stack)
  stack_sd <- stdev(stack)

  writeRaster(stack_mean, file.path(bootstrap_dir, sprintf("bootstrap_%dn_mean_prediction.tif", n_bootstrap)), overwrite = TRUE)
  writeRaster(stack_sd, file.path(bootstrap_dir, sprintf("bootstrap_%dn_sd_prediction.tif", n_bootstrap)), overwrite = TRUE)

  file.remove(bootstrap_pred_fps)

  message("Finished bootstrapped modeling for ", species_name)

  # return(prediction_list)
  return()
}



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
