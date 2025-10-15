# Bootstrap Sampling Prioritization Validation Script
# This script tests the efficacy of bootstrap-based sampling prioritization
# by comparing how quickly different sampling methods recover full-data model performance

# Source configuration
source("code/config.R")

# Source shared bootstrap functions
source("code/03_bootstrap_analysis_functions.R")

# =============================================================================
# CONFIGURATION PARAMETERS
# =============================================================================

# Adjustable parameters for validation
# (moved to function call at bottom)

# Validation output directory
validation_dir <- sprintf("%s/validation", results_dir)
dir.create(validation_dir, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# DATA LOADING FUNCTION
# =============================================================================

load_validation_data <- function(species_name, test_data_path, results_dir, seed = 123) {
  message("Loading validation data for ", species_name)
  # ()
  # Load existing SDM model
  model_path <- sprintf("%s/species/%s/sdm_model.rds", results_dir, gsub(" ", "_", species_name))
  model <- readRDS(model_path)

  # Load species predictors
  predictors_path <- sprintf("%s/species/%s/species_predictors.tif", results_dir, gsub(" ", "_", species_name))
  predictors <- rast(predictors_path)

  # browser()
  # Load species occurrence data
  species_occ_sf <- st_read(
    sprintf("%s/intermediate/clean_occurrence_data.gpkg", results_dir),
    query = sprintf(
      "SELECT * FROM clean_occurrence_data WHERE species = '%s'",
      species_name |> str_replace("_", " ")
    )
  )
  # species_occ_sf <- clean_occ_sf |> filter(species == species_name)

  # No thinning
  # occ_ready <- species_occ_sf

  # Thin occurrences to one per raster cell
  set.seed(seed)
  occ_ready <- species_occ_sf |>
    mutate(cell = cellFromXY(predictors, st_coordinates(species_occ_sf))) |>
    group_by(cell) |>
    sample_n(1) |>
    ungroup()

  # Load independent test data
  test_data <- st_read(test_data_path)


  # Load species mask (expert range map)
  mask_path <- sprintf("%s/species/%s/species_mask.gpkg", results_dir, gsub(" ", "_", species_name))
  expert_mask <- st_read(test_data_path)

  # Filter occurrences to only those within expert range mask
  # species_occ_sf <- species_occ_sf |> st_filter(expert_mask)

  message("Loaded ", nrow(occ_ready), " occurrences")

  return(list(
    model = model,
    occurrences = occ_ready,
    test_data = test_data,
    predictors = predictors,
    expert_mask = expert_mask
  ))
}

# =============================================================================
# TEST DATA PREPARATION FUNCTION
# =============================================================================

create_test_swd <- function(test_data, predictors, species_name, seed = 123) {
  message("Creating test SWD object")
  
  set.seed(seed)

  test_pres <- predictors[[1]] |>
    crop(test_data, mask = TRUE) |>
    as.points() |>
    slice_sample(n = 10000, replace = F) |>
    st_as_sf() |>
    st_coordinates()

  test_abs <- predictors[[1]] |>
    mask(test_data, inverse = TRUE) |>
    as.points() |>
    slice_sample(n = 20000, replace = F) |>
    st_as_sf() |>
    st_coordinates()

  test_swd <- prepareSWD(species = species_name, p = test_pres, a = test_abs, env = predictors, verbose = FALSE)

  return(test_swd)
}

# =============================================================================
# MODEL EVALUATION FUNCTIONS
# =============================================================================

calculate_mse <- function(model, predictors, test_swd) {
  # Make prediction raster
  # browser()
  pred_raster <- predict(model, data = predictors, type = "cloglog")

  # Extract predictions at test points using dplyr
  test_df <- test_swd@coords |>
    as_tibble() |>
    mutate(obs = test_swd@pa) %>%
    mutate(pred = terra::extract(pred_raster, select(., X, Y), ID = FALSE)[, 1])

  # Compute MSE
  mse <- test_df |>
    summarise(mse = mean((obs - pred)^2, na.rm = TRUE)) |>
    pull(mse)

  return(mse)
}

# =============================================================================
# BASELINE AUC CALCULATION
# =============================================================================

calculate_baseline_test_statistic <- function(model, test_data, predictors, species_name, seed = 123) {
  message("Calculating baseline test statistic from full-data model")

  test_swd <- create_test_swd(test_data, predictors, species_name, seed)
  baseline_test_statistic <- calculate_mse(model, predictors, test_swd)
  # baseline_test_statistic <- auc(model, test = test_swd)

  message("Baseline test statistic: ", round(baseline_test_statistic, 4))
  return(baseline_test_statistic)
}

# =============================================================================
# DATA-POOR SIMULATION FUNCTION
# =============================================================================

create_datapoor_sample <- function(occurrences, fraction, max_points = NA, seed = 123) {
  # if (!is.na(seed)) set.seed(seed)
  # ()

  # n_total <- nrow(occurrences)
  # n_sample <- max(1, round(n_total * fraction))

  # # Apply max_points limit if specified
  # if (!is.na(max_points)) {
  #   n_sample <- min(n_sample, max_points)
  # }

  # message(
  #   "Creating data-poor sample using spatial CV blocks: ", n_sample, " of ", n_total, " points (",
  #   round(fraction * 100, 1), "%)"
  # )

  # Create spatial CV blocks
  cv_blocks <- blockCV::cv_spatial(occurrences, k = 5, plot = FALSE)

  # Select by fold
  datapoor_sample <- occurrences[cv_blocks$folds_id %in% c(1, 2, 3, 4), ]

  # Select by block
  # tot_blocks <- nrow(cv_blocks$blocks)
  # sample_blocks_n <- 3 # round(tot_blocks * fraction, 0)

  # datapoor_sample <- occurrences |>
  #   st_intersection(cv_blocks$blocks |>
  #     slice_sample(n = sample_blocks_n)) |>
  #   select(-c(block_id, id, folds))

  if (nrow(datapoor_sample) > max_points) {
    datapoor_sample <- datapoor_sample |> slice_sample(n = max_points)
  }

  # message("Removed ", length(blocks_to_remove), " spatial blocks, keeping ", nrow(datapoor_sample), " points")

  return(datapoor_sample)
}


# =============================================================================
# DYNAMIC PRIORITY RASTER CALCULATION
# =============================================================================

calculate_priority_raster <- function(method, current_occurrences, bg_points, predictors,
                                      species_name, iteration, validation_dir, n_bootstrap = 100, n_workers = 5,
                                      model_method = "Maxnet") {
  message("Calculating priority raster for method: ", method, " at iteration: ", iteration)

  switch(method,
    "bootstrap_sd" = {
      # Calculate bootstrap uncertainty for current iteration
      bootstrap_result <- calculate_validation_uncertainty(
        current_occurrences = current_occurrences,
        bg_points = bg_points,
        predictors = predictors,
        species_name = species_name |> str_replace_all("_", " "),
        n_bootstrap = n_bootstrap,
        n_workers = n_workers,
        modelmethod = model_method,
        validation_dir = validation_dir
      )

      priority_raster <- bootstrap_result$priority_raster
      # plot(priority_raster)

      # Save uncertainty raster for this iteration (only if not NULL)
      if (!is.null(priority_raster)) {
        priority_path <- file.path(validation_dir, sprintf("iteration_%s_%d_priority.tif", method, iteration))
        writeRaster(priority_raster, priority_path, overwrite = TRUE)
      }

      prediction_path <- file.path(validation_dir, sprintf("iteration_%s_%d_prediction.tif", method, iteration))
      writeRaster(bootstrap_result$mean_prediction, prediction_path, overwrite = TRUE)

      return(priority_raster)
    },
    "random" = {
      # No priority raster needed for random sampling
      return(NULL)
    }
  )
}

# =============================================================================
# WEIGHTED POINT ADDITION FUNCTION
# =============================================================================

adaptive_sample_points <- function(current_occurrences, available_pool, priority_raster,
                                   expert_mask, n_points, bg_points, seed = 123) {
  # if (!is.na(seed)) set.seed(Sys.time())
  # Filter available pool to only points within expert mask
  available_within_mask <- available_pool #|> st_filter(expert_mask)

  if (nrow(available_within_mask) == 0) {
    message("No more points available within expert mask")
    return(list(occurrences = current_occurrences, pool = available_pool))
  }
  # browser()

  n_to_sample <- min(n_points, nrow(available_within_mask))
  available_vect <- vect(available_within_mask) |>
    mutate(pa = 1) |>
    st_as_sf() |>
    rename(geom = geometry)

  # Sample background points will ensure htat not every sample is positive
  samplebackground_multiplier <- 3

  available_vect_na <- available_vect |> mutate(across(gbifid:pa, ~NA))

  sample_background_sf <- 1:samplebackground_multiplier |>
    map_dfr(~available_vect_na)


  if (is.null(priority_raster)) {
    # Random spatial sampling using spatSample
    vect_to_sample <- available_vect |>
      bind_rows(sample_background_sf)

    sampled_points_vect <- vect_to_sample |>
      slice_sample(n = n_to_sample, replace = TRUE)
    sampled_points <- sampled_points_vect |>
      filter(pa == 1) |>
      select(-pa)
  } else {
    # Priority-weighted spatial sampling using spatSample on raster
    # Extract coordinates and sample from the priority raster directly
    # browser()

    sample_background_vect <- priority_raster |>
      crop(expert_mask, mask = TRUE) |>
      as.points() |>
      sample(size = samplebackground_multiplier * nrow(available_vect), replace = FALSE) |>
      mutate(pa = 0) |>
      st_as_sf() |>
      rename(geom = geometry)

    sample_background_wpriority <- sample_background_sf |>
      mutate(
        priority = sample_background_vect$priority,
        pa = sample_background_vect$pa,
        geom = sample_background_vect$geom
      )
    # This is redundant and the prob gets overwritten later for the background points
    # but it seems to be ok

    # sample_background_wpriority |> pull(priority) |> hist()

    vect_to_sample <- available_vect |>
      bind_rows(sample_background_wpriority)

    # vect_vect_to_sample <- vect(vect_to_sample)
    # Sys.sleep(2)
    # browser()
    priority_stars <- priority_raster |> st_as_stars()
    vect_to_sample$priority <- priority_stars |>
      st_extract(vect_to_sample) |>
      pull(priority)

    # So some values turn to NA because they are not in priority raster (not sure why)
    # so since all values are randomly sampled in the random method above, I just assign
    # NA -> the lowest value of probability. And trust that these points would be filtered out later
    vect_to_sample <- vect_to_sample |>
      mutate(priority = case_when(
        is.na(priority) ~ min(priority, na.rm = TRUE),
        TRUE ~ priority
      ))

    # vect_to_sample$prob |> hist()
    # vect_to_sample |> count(pa)
    # vect_to_sample |> filter(pa == 1) |> pull(priority) |> hist()
    # browser()

    # randomized
    sampled_points <- vect_to_sample |>
      slice_sample(
        n = n_to_sample,
        weight_by = priority,
        replace = TRUE
      ) |>
      filter(pa == 1) |>
      select(-pa, -priority)

    # highest priority
    # sampled_points <- vect_to_sample |>
    #   slice_max(
    #     n = n_to_sample,
    #     order_by = priority
    #   ) |>
    #   filter(pa == 1) |>
    #   # nrow() |>
    #   select(-pa, -priority)

    # Hybrid
    # sampled_points <- vect_to_sample |>
    #   filter(pa == 1) |> # this shouldn't stay
    #   slice_max(
    #     n = round(n_to_sample * 0.5, 0),
    #     order_by = priority
    #   ) |>
    #   bind_rows(vect_to_sample |>
    #     slice_sample(
    #       n = round(n_to_sample * 0.5, 0),
    #       replace = TRUE
    #     )) |>
    #   filter(pa == 1) |>
    #   # nrow() |>
    #   select(-pa, -priority)
  }
  # browser()

  # Add sampled points to current occurrences
  updated_occurrences <- rbind(
    current_occurrences,
    sampled_points |>
      mutate(iteration = max(current_occurrences$iteration) + 1, method = NA)
  )

  # Remove sampled points from available pool
  updated_pool <- available_pool |>
    anti_join(sampled_points |> st_drop_geometry(), by = c("decimallongitude", "decimallatitude"))

  message("Added ", n_to_sample, " points. Total points: ", nrow(updated_occurrences))

  return(list(occurrences = updated_occurrences, pool = updated_pool))
}

# Alternative method that uses spatsample
# adaptive_sample_points <- function(current_occurrences, available_pool, priority_raster,
#                                    expert_mask, n_points, seed = 123) {
#   set.seed(seed)

#   ()

#   # Filter available pool to only points within expert mask
#   available_within_mask <- priority_raster |> crop(expert_mask, mask = TRUE)

#   n_to_sample <- n_points

#   if (is.null(priority_raster)) {
#     # Random sampling using spatSample
#     sampled_points <- spatSample(vect(expert_mask), size = n_to_sample, method = "random")
#   } else {
#     # Priority-weighted sampling using spatSample with weights
#     sampled_points <- spatSample(available_within_mask,
#       size = n_to_sample,
#       method = "weights", as.points = TRUE
#     )
#   }

#   # Add sampled points to current occurrences
#   updated_occurrences <- rbind(current_occurrences, sampled_points)

#   message("Added ", n_to_sample, " points. Total points: ", nrow(updated_occurrences))

#   return(list(occurrences = updated_occurrences, pool = updated_pool))
# }

# =============================================================================
# ITERATIVE MODEL TRAINING FUNCTION
# =============================================================================

train_reduced_model <- function(occurrences, bg_points, predictors, species_name, test_swd, modelmethod = "Maxent", seed = 123) {
  # Create SWD object with current occurrence subset
  # browser()
  coords <- st_coordinates(occurrences)

  sdm_data <- prepareSWD(
    species = species_name,
    p = coords,
    a = bg_points,
    env = predictors,
    verbose = FALSE
  )
  # structure(model)
  # attributes(model@data)
  # browser()

  sdm_coords_sf <- sdm_data@coords |>
    cbind(pa = sdm_data@pa) |>
    st_as_sf(coords = c("X", "Y"), crs = crs(occurrences), remove = FALSE)

  set.seed(seed)

  cv_folds <- cv_spatial(
    x = sdm_coords_sf,
    column = "pa",
    r = predictors,
    k = 5,
    selection = "random",
    iteration = 50,
    progress = TRUE,
    plot = FALSE
  )

  # Train simplified Maxnet model (no CV folds for speed)
  if (modelmethod == "Maxnet") {
    model <- SDMtune::train(method = modelmethod, data = sdm_data, folds = cv_folds) # , fc = "lh")
  } else {
    model <- SDMtune::train(method = modelmethod, data = sdm_data, folds = cv_folds)
  }
  # dismo_mod <- SDMmodel2MaxEnt(model)
  # prediction <- predict(model, data = predictors, type = "cloglog")

  # test <- test_swd@coords |> cbind(pa = test_swd@pa) |> st_as_sf(coords = c("X", "Y"), crs = crs(occurrences), remove = FALSE)

  # ggplot() +
  #   geom_spatraster(data = prediction) +
  #   geom_sf(data = occurrences, color = "red") +
  #   geom_sf(data = test |> slice_sample(n = 1000) |>
  #   mutate(pa = as.factor(pa)),
  #    aes(color = pa))


  # Calculate test statistic using custom function
  model_test_statistic <- calculate_mse(model, predictors, test_swd)
  # model_test_statistic <- auc(model, test = test_swd)

  return(list(model = model, test_statistic = model_test_statistic))
}

# =============================================================================
# MAIN VALIDATION FUNCTION (OPTIMIZED FOR MULTIPLE METHODS)
# =============================================================================

validate_sampling_methods <- function(species_name, methods, initial_fraction,
                                      points_per_iteration, threshold, test_data_path,
                                      results_dir, max_points = NA, max_iterations = NA,
                                      n_bootstrap = 100, n_workers = 5, seed = 123,
                                      model_method = "Maxnet") {
  if (!is.na(seed)) set.seed(seed)
  message("\n=== Validating sampling methods for ", species_name, " ===")

  # SHARED DATA PREPARATION (done once for all methods)
  message("Loading shared data...")
  # browser()
  validation_data <- load_validation_data(species_name, test_data_path, results_dir, seed)

  message("Calculating baseline test statistic...")
  baseline_test_statistic <- calculate_baseline_test_statistic(
    validation_data$model,
    validation_data$test_data,
    validation_data$predictors,
    species_name,
    seed
  )

  message("Creating test SWD object...")
  test_swd <- create_test_swd(validation_data$test_data, validation_data$predictors, species_name, seed)

  message("Creating initial data-poor sample...")
  initial_sample <- create_datapoor_sample(validation_data$occurrences,
    initial_fraction,
    max_points,
    seed = seed
  ) |> mutate(
    iteration = 0,
    method = NA
  )

  message("Setting up available pool...")
  available_pool <- validation_data$occurrences |>
    anti_join(initial_sample |> st_drop_geometry(),
      by = c("decimallongitude", "decimallatitude")
    )

  message("Setting up background points...")
  n_bg_points <- 5000
  set.seed(seed)
  bg_coords <- xyFromCell(
    validation_data$predictors[[1]],
    sample(
      which(!is.na(values(validation_data$predictors[[1]]))),
      n_bg_points
    )
  )
  bg_points <- as.data.frame(bg_coords)

  # Initialize combined results tibble
  all_results <- tibble(
    iteration = integer(),
    n_points_hit = integer(),
    n_points_sampled = integer(),
    test_statistic = numeric(),
    method = character()
  )
  # For tracking occurrence additions
  all_occurrences <- initial_sample

  # LOOP OVER METHODS (only method-specific operations)
  for (method_name in methods) {
    message("\n--- Processing method: ", method_name, " ---")

    # Priority raster will be calculated dynamically at each iteration

    # Initialize method-specific state (reset for each method)
    current_occurrences <- initial_sample
    # current_pool <- available_pool
    current_pool <- validation_data$occurrences # removing pooling system
    iteration <- 0
    current_test_statistic <- 0

    # Method-specific results
    method_results <- tibble(
      iteration = integer(),
      n_points_hit = integer(),
      n_points_sampled = integer(),
      test_statistic = numeric(),
      method = character()
    )

    # FIRST ITERATION - Train model with initial sample only (no points added)
    iteration <- 0
    model_result <- train_reduced_model(
      current_occurrences, bg_points,
      validation_data$predictors, species_name, test_swd,
      modelmethod = model_method, seed = seed
    )

    current_test_statistic <- model_result$test_statistic

    # Store initial results
    method_results <- method_results |>
      add_row(
        iteration = iteration,
        n_points_hit = nrow(current_occurrences),
        n_points_sampled = nrow(current_occurrences),
        test_statistic = current_test_statistic,
        method = method_name
      )

    message(
      method_name, " - Iteration ", iteration, " (initial): ", nrow(current_occurrences),
      " points, test statistic = ", round(current_test_statistic, 4)
    )

    # MAIN LOOP - Add points and train models
    while (abs(current_test_statistic - baseline_test_statistic) > threshold && nrow(current_pool) > 0 &&
      (is.na(max_iterations) || iteration < max_iterations)) {
      method_index <- which(methods == method_name)
      # if (!is.na(seed)) set.seed(seed + iteration + method_index)
      iteration <- iteration + 1
      # browser()


      # Calculate priority raster for this iteration (method-specific)
      priority_raster <- calculate_priority_raster(
        method = method_name,
        current_occurrences = current_occurrences,
        bg_points = bg_points,
        predictors = validation_data$predictors,
        species_name = species_name,
        iteration = iteration,
        validation_dir = validation_dir,
        n_bootstrap = n_bootstrap,
        n_workers = n_workers,
        model_method = model_method
      )


      # Add weighted points from pool (method-specific)
      point_result <- adaptive_sample_points(current_occurrences, current_pool,
        priority_raster, validation_data$expert_mask,
        points_per_iteration,
        bg_points = bg_points,
        seed = seed + iteration
      )

      # browser()

      forvis <- current_occurrences |>
        bind_rows(point_result$occurrences |> mutate(iteration = iteration)) |>
        arrange(iteration)

      plot_gg <- ggplot() +
        geom_sf(data = forvis, aes(color = iteration)) +
        geom_sf(data = validation_data$expert_mask, fill = NA) +
        labs(title = paste(method_name, "Iteration", iteration))

      # browser()

      # print(plot_gg)

      current_occurrences <- point_result$occurrences
      # current_pool <- point_result$pool
      current_pool <- validation_data$occurrences # removing pooling system

      # Train model with current points
      model_result <- train_reduced_model(
        current_occurrences, bg_points,
        validation_data$predictors, species_name, test_swd,
        modelmethod = model_method, seed = seed
      )

      current_test_statistic <- model_result$test_statistic

      # Store method-specific results
      method_results <- method_results |>
        add_row(
          iteration = iteration,
          n_points_hit = nrow(current_occurrences),
          n_points_sampled = points_per_iteration + (method_results |>
            pull(n_points_sampled) |>
            max(na.rm = TRUE)),
          test_statistic = current_test_statistic,
          method = method_name
        )
      # browser()

      all_occurrences <- all_occurrences |>
        bind_rows(current_occurrences |>
          # slice_max(iteration) |>
          mutate(method = method_name)) |>
        distinct()

      message(
        method_name, " - Iteration ", iteration, ": ", nrow(current_occurrences),
        " points, test statistic = ", round(current_test_statistic, 4)
      )

      # Check if we've reached convergence
      if (abs(current_test_statistic - baseline_test_statistic) <= threshold) {
        message(method_name, sprintf(" converged! Test statistic within threshold of baseline: %s", baseline_test_statistic))
      }
    }

    # browser()

    # Check termination conditions
    if (nrow(current_pool) == 0) {
      message(method_name, " - Pool exhausted before convergence")
    } else if (!is.na(max_iterations) && iteration >= max_iterations) {
      message(method_name, " - Reached maximum iterations (", max_iterations, ") before convergence")
    }
    # browser()
    # Add method results to combined results
    all_results <- rbind(all_results, method_results)
  }
  plan(sequential)

  return(list(results = all_results, occurrences = all_occurrences))
}

# =============================================================================
# VISUALIZATION FUNCTION
# =============================================================================

plot_validation_results <- function(results_df, baseline_test_statistic, species_name, validation_dir) {
  p <- ggplot(results_df, aes(x = n_points_sampled, y = test_statistic, color = method)) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 2) +
    geom_hline(yintercept = baseline_test_statistic, linetype = "dashed", color = "black", linewidth = 1) +
    # geom_hline(yintercept = baseline_test_statistic + 0.1, linetype = "dotted", color = "red", size = 1) +
    labs(
      title = paste("Sampling Method Comparison:", species_name),
      subtitle = paste("Baseline test statistic:", round(baseline_test_statistic, 4)),
      x = "Number of Occurrence Points",
      y = "Test Statistic",
      color = "Sampling Method"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 14, face = "bold"),
      plot.subtitle = element_text(size = 12),
      legend.position = "bottom"
    )

  # Save plot
  plot_path <- sprintf(
    "%s/sampling_comparison_%s.pdf", validation_dir,
    gsub(" ", "_", species_name)
  )
  ggsave(plot_path, plot = p, width = 10, height = 6, dpi = 300)

  return(p)
}

# =============================================================================
# EXAMPLE USAGE
# =============================================================================

# Example usage for Quercus agrifolia (uncomment when test data is available)

# Set test data path (user must provide this)
# test_data_path <- "path/to/your/test_data.shp" # or .gpkg

# Run validation for different methods
methods <- c("bootstrap_sd", "random")
# methods <- c( "random")


# Use the optimized function that shares data across methods
tic()
all_results <- validate_sampling_methods(
  species_name = "Quercus_agrifolia",
  methods = methods,
  initial_fraction = .05, # fraction of cv blocks
  max_points = 400, # max initial points
  points_per_iteration = 100,
  threshold = .0025,
  test_data_path = "data/expert_maps/quercus_agrifolia_little.gpkg",
  results_dir = results_dir,
  max_iterations = 30,
  n_bootstrap = 50,
  n_workers = 10,
  seed = 132410,
  model_method = "Maxent"
)
toc()
# # Create comparison plot
baseline_test_statistic <- calculate_baseline_test_statistic(
  readRDS(sprintf("%s/species/%s/sdm_model.rds", results_dir, "Quercus_agrifolia")),
  st_read("data/expert_maps/quercus_agrifolia_little.gpkg"),
  rast(sprintf("%s/species/%s/species_predictors.tif", results_dir, "Quercus_agrifolia")),
  "Quercus_agrifolia",
  132410
)

plot_validation_results(all_results$results, baseline_test_statistic, "Quercus_agrifolia", validation_dir)
#
# # Save results
# write_csv(all_results, sprintf("%s/sampling_comparison_%s.csv", validation_dir,
#                                gsub(" ", "_", species_name)))


# dup_na <- all_results$occurrences |> filter(is.na(method))


# all_occ <- all_results$occurrences |>
#   filter(!is.na(method)) |>
#   rbind(
#     dup_na |> mutate(method = "random"),
#     dup_na |> mutate(method = "bootstrap_sd")
#   ) #|>
# # mutate(iteration = as.factor(iteration))
# library(gganimate)

# ani <- all_occ |>
#   ggplot() +
#   geom_sf(aes(color = iteration, group = iteration)) +
#   scale_color_viridis_c(option = "magma") +
#   facet_wrap(~method) +
#   theme_minimal() +
#   transition_time(iteration) +
#   shadow_mark(past = TRUE, future = FALSE, alpha = 0.3) +
#   ease_aes("linear")

# # Save animation
# anim_save(sprintf("%s/validation/sampling_progression.gif", results_dir),
#   fps = 8,
#   animation = ani,
#   width = 800, height = 600, renderer = gifski_renderer()
# )
