# Bootstrap Analysis Functions
# Shared functions for bootstrap analysis and uncertainty calculation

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
    env = predictors,
    verbose = FALSE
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
  n_bootstrap
) {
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

  plan(sequential)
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
# LIGHTWEIGHT BOOTSTRAP UNCERTAINTY CALCULATION FOR VALIDATION
# =============================================================================

calculate_validation_uncertainty <- function(current_occurrences, bg_points, predictors,
                                             species_name, n_bootstrap = 100, n_workers = 5,
                                             modelmethod = "Maxnet", validation_dir) {
  message("Calculating bootstrap uncertainty for ", nrow(current_occurrences), " occurrences...")

  # Create temporary directory for this iteration's bootstrap
  temp_bootstrap_dir <- file.path(validation_dir, "temp_bootstrap")
  dir.create(temp_bootstrap_dir, showWarnings = FALSE, recursive = TRUE)

  # Prepare all points (presence + background)
  presence_coords <- st_coordinates(current_occurrences) |>
    as_tibble() |>
    dplyr::select(x = X, y = Y) |>
    mutate(Y = 1)

  all_points <- presence_coords |>
    bind_rows(bg_points |> mutate(Y = 0))

  # Set up parallel processing
  # plan(multicore, workers = n_workers)
  if (modelmethod == "Maxent") {
    plan(multisession, workers = n_workers)
  } else {
    plan(multicore, workers = n_workers)
  }
  pred_wrap <- wrap(predictors)



  tic()

  # browser()

  # Run bootstrap replicates
  bootstrap_results <- 1:n_bootstrap |>
    future_map(
      .f = function(x) {
        # Load predictors in worker process
        predictors <- unwrap(pred_wrap)

        presence_points <- all_points |> filter(Y == 1)

        # Prepare SWD data with bootstrap sampling
        replicate_SWD <- prepareSWD(
          species = species_name,
          p = presence_points |>
            slice_sample(n = round(nrow(presence_points) * .7), replace = FALSE) |>
            dplyr::select(x, y),
          a = all_points |> filter(Y == 0) |> dplyr::select(x, y), #|> slice_sample(n = nrow(bg_points) * .7),
          env = predictors,
          verbose = FALSE
        )

        # Train model
        if (modelmethod == "Maxnet") {
          model <- SDMtune::train(method = modelmethod, data = replicate_SWD) # , fc = "lh")
        } else {
          model <- SDMtune::train(method = modelmethod, data = replicate_SWD)
        }

        # Calculate threshold
        threshold <- SDMtune::thresholds(model, type = "cloglog")

        # Make prediction
        prediction_rep <- predict(model, data = predictors, type = "cloglog")

        # Save prediction
        pred_path <- file.path(temp_bootstrap_dir, paste0("prediction_", x, ".tif"))
        writeRaster(prediction_rep, pred_path, overwrite = TRUE)

        return(list(pred_path = pred_path, threshold = threshold))
      },
      .progress = TRUE,
      .options = furrr_options(seed = TRUE, packages = c("terra", "SDMtune", "dplyr"))
    )

  toc()

  message("Calculating uncertainty from bootstrap predictions...")

  # browser()

  # Extract prediction paths and thresholds
  prediction_paths <- bootstrap_results |>
    map("pred_path") |>
    unlist()

  thresholds <- bootstrap_results |>
    map("threshold") |>
    bind_rows()

  mean_threshold <- thresholds |>
    filter(Threshold == "Maximum training sensitivity plus specificity") |>
    pull(`Cloglog value`) |>
    mean()

  # Calculate standard deviation of predictions
  stack <- rast(prediction_paths)
  sd_prediction <- stdev(stack)
  mean_prediction <- mean(stack)

  # hist(sd_prediction)

  # plot(mean_prediction |> filter(mean < mean_threshold))
  # plot(sd_prediction |> filter(std > 0))

  # Get only std dev from where mean_prediction is greater than mean_threshold
  # For testing uniform sampling, set priority_raster to NULL (same as random method)
  # priority_raster <- NULL
  # browser()
  # Uncomment below to test with actual uncertainty-based weights:
  priority_raster <- c(mean_prediction, sd_prediction) |>
    # mutate(priority = if_else(mean < mean_threshold, sqrt(std), std)) |>
    # mutate(priority = std + .01) |>
    # mutate(priority = (std)^2 + .01) |>
    # mutate(std_scaled = scales::rescale(std, to = c(1, 10))) |>
    # mutate(std_scaled = scales::rescale(sqrt(std), to = c(0, 10))) |>
    # mutate(mean_scaled = scales::rescale(sqrt(mean), to = c(0, 10))) |>
    # mutate(priority = std_scaled - (mean_scaled) + .01) |>
    # mutate(priority = std_scaled + mean_scaled +.01 ) |>
    # mutate(priority = (std_scaled) - (mean_scaled) + .01) |>
    mutate(priority = if_else(std > .05, std, .0001)) |> 
    mutate(priority = scales::rescale(priority, to = c(0.3, 0.9))) |>
    # mutate(priority = .5) |>
    select(priority)

  # plot(priority_raster)
  # ggplot() +
  #   geom_spatraster(data = priority_raster) +
  #   geom_sf(data = current_occurrences, size = .5, color = "white")

  # plot(priority_raster |> filter(priority >= 0.25))

  # plot(priority_raster)

  # browser()


  # Clean up temporary files
  file.remove(prediction_paths)
  unlink(temp_bootstrap_dir, recursive = TRUE)

  # uncertainty_path <- sprintf("%s/iteration_%d_sd_prediction.tif", validation_dir, iteration)
  # writeRaster(sd_prediction, uncertainty_path, overwrite = TRUE)

  message("Bootstrap uncertainty calculation complete")
  message("Mean threshold: ", round(mean_threshold, 4))

  return(list(priority_raster = priority_raster, mean_prediction = mean_prediction))
}
