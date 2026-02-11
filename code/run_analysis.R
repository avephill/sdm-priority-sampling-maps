# Main Execution Script for SDM Priority Sampling Maps
# This script runs the complete analysis pipeline

# =============================================================================
# SETUP AND CONFIGURATION
# =============================================================================

# SDM Priority Sampling Maps Analysis - Starting pipeline

# Source configuration
source("config.R")

# =============================================================================
# ANALYSIS PIPELINE FOR MULTIPLE SPECIES
# =============================================================================

# Step 1: Project-wide Data Preparation
source("01_project_data_prep.R")
# Project-wide data preparation complete

# Step 2: SDM Training and Evaluation
source("02_sdm_analysis.R")
# SDM analysis complete

# Step 3: Bootstrap Analysis
source("03_bootstrap_analysis.R")
# Bootstrap analysis complete

# Step 4: Visualization
source("04a_visualization.R")
# Visualization complete

# Step 5: Land Ownership Analysis
source("05_land_ownership.R")
# Land ownership analysis complete

# =============================================================================
# FINAL SUMMARY FOR MULTIPLE SPECIES
# =============================================================================

# Analysis complete for multiple species

# Output files created for each species

# Data preparation outputs
if(file.exists(sprintf("%s/intermediate/clean_occurrence_data.gpkg", results_dir))) {
  # Clean occurrence data (multi-species)
}
if(file.exists(sprintf("%s/intermediate/predictor_stack.tif", results_dir))) {
  # Predictor stack
}
if(file.exists(sprintf("%s/intermediate/correlations.csv", results_dir))) {
  # Correlation analysis
}

# SDM outputs (per species)
if(file.exists(file.path(results_dir, "all_sdm_results.rds"))) {
  # All SDM models
}
if(file.exists(file.path(results_dir, "species_summary.csv"))) {
  # Species summary
}

# Bootstrap outputs (per species)
if(file.exists(file.path(results_dir, "all_bootstrap_results.rds"))) {
  # All bootstrap results
}
if(file.exists(file.path(results_dir, "bootstrap_summary.csv"))) {
  # Bootstrap summary
}

# Visualization outputs (per species)
# Each species will have its own occurrence maps and bootstrap visualizations

# Land ownership outputs
if(file.exists(file.path(results_dir, "land_ownership.gpkg"))) {
  # Land ownership data
}
if(file.exists(file.path(results_dir, "all_species_ownership_summary.csv"))) {
  # Combined ownership summary across all species
}

# Analysis pipeline complete for all species
