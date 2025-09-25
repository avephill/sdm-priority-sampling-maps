# Main Execution Script for SDM Priority Sampling Maps
# This script runs the complete analysis pipeline

# =============================================================================
# SETUP AND CONFIGURATION
# =============================================================================

# SDM Priority Sampling Maps Analysis - Starting pipeline

# Source configuration
source("config.R")

# =============================================================================
# ANALYSIS PIPELINE
# =============================================================================

# Step 1: Data Preparation
source("01_data_prep.R")
# Data preparation complete

# Step 2: SDM Training and Evaluation
source("02_sdm_analysis.R")
# SDM analysis complete

# Step 3: Bootstrap Analysis
source("03_bootstrap_analysis.R")
# Bootstrap analysis complete

# Step 4: Visualization
source("04_visualization.R")
# Visualization complete

# Step 5: Land Ownership Analysis
source("05_land_ownership.R")
# Land ownership analysis complete

# =============================================================================
# FINAL SUMMARY
# =============================================================================

# Analysis complete

# Output files created

# Data preparation outputs
if(file.exists(file.path(data_dir, "clean_occurrence_data.rds"))) {
  # Clean occurrence data
}
if(file.exists(file.path(data_dir, "predictor_stack.tif"))) {
  # Predictor stack
}
if(file.exists(file.path(data_dir, "correlations.csv"))) {
  # Correlation analysis
}

# SDM outputs
if(file.exists(file.path(results_dir, "final_model.rds"))) {
  # Final SDM model
}
if(file.exists(file.path(results_dir, "final_prediction.tif"))) {
  # Final prediction
}
if(file.exists(file.path(results_dir, "variable_importance.csv"))) {
  # Variable importance
}

# Bootstrap outputs
if(file.exists(file.path(results_dir, "mean_pred.tif"))) {
  # Bootstrap mean prediction
}
if(file.exists(file.path(results_dir, "sd_pred.tif"))) {
  # Bootstrap standard deviation
}
if(file.exists(file.path(results_dir, "bootstrap_var_imp_summary.csv"))) {
  # Bootstrap variable importance
}

# Visualization outputs
if(file.exists(file.path(results_dir, "occurrence_map.png"))) {
  # Occurrence map
}
if(file.exists(file.path(results_dir, "mean_and_points.png"))) {
  # Mean prediction with points
}
if(file.exists(file.path(results_dir, "sd_and_polygon.png"))) {
  # Standard deviation with polygon
}
if(file.exists(file.path(results_dir, "sd_threshold_intersection.png"))) {
  # High variance intersection
}

# Land ownership outputs
if(file.exists(file.path(results_dir, "land_ownership.gpkg"))) {
  # Land ownership data
}
if(file.exists(file.path(results_dir, "ownership_summary.csv"))) {
  # Ownership summary
}

# Analysis pipeline complete
