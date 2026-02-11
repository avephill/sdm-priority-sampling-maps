# Configuration file for SDM Priority Sampling Maps
# This file contains all the settings and parameters for the analysis

# Load required packages
library(tidyverse)
library(sf)
library(ggplot2)
library(ggnewscale)
library(viridis)
library(terra)
library(tidyterra)
library(CoordinateCleaner) # Occurrence data cleaning
library(SDMtune) # SDM workhorse package
library(furrr) # Parallel processing
library(blockCV) # For SDM Spatial cross-validation folds
# library(usdm)
library(maxnet)
# library(tmap)
# library(geodata)
library(spocc)
# library(plotROC)
library(dplyr)
library(patchwork)
library(tictoc)
library(duckdb)
library(duckdbfs)
library(stars)

# =============================================================================
# ANALYSIS SETTINGS
# =============================================================================

# Geometry type to use across all rasters
crs_epsg <- 4326 # Standard WGS84 settings
crs_code <- sprintf("epsg:%s", crs_epsg)

# Optional genus filter: restrict to one genus (e.g. "Astragalus") or NULL for no filter (main project)
genus_filter <- NULL
# genus_filter <- "Astragalus"

# Species to model - overwritten by 01_project_data_prep.R from occurrence data
# Can be a single species or multiple species (used only if 01 not run)
species_list <- c("Diplaucus aurentiacus")

# Number of background points
n_bg_points <- 10000

# Number of bootstrap iterations
n_bootstrap <- 1000

# Number of cross-validation folds
n_folds <- 5

# Model method
modelmethod <- "Maxnet"

# =============================================================================
# FILE PATHS - CHANGE THESE FOR YOUR PROJECT
# =============================================================================

# Results directory - outputs will be saved here
# Main project: e.g. "results/2025-10-08_most_ca_species"
# Astragalus run: e.g. "results/astragalus_ca"
results_dir <- "results/2025-10-08_most_ca_species"


# Data directory - intermediate data files will be saved here
data_dir <- "data"

# Species occurrence data file
occ_data_file <- "data/Diplacus_aurantiacus.csv"

# USA shapefile for mapping
usa_shapefile <- "data/USA"

# Climate data directory
climate_data_dir <- "data/wc2.1_30s"

# Land cover data file - NOTE: This file doesn't exist in the data directory yet
landcover_file <- "data/NA_NALCMS_landcover_2020v2_30m.tif"

# Land ownership data file
landownership_file <- "data/landownership.gpkg"

# =============================================================================
# CREATE DIRECTORIES
# =============================================================================

# Create directories if they don't exist
dir.create(sprintf("%s/intermediate", results_dir), recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# PARALLEL PROCESSING SETTINGS
# =============================================================================

# Number of workers for parallel processing
n_workers <- 5

# =============================================================================
# ANALYSIS PARAMETERS
# =============================================================================

# Buffer distance for mask creation (in meters)
buffer_distance <- 50000

# Coordinate uncertainty threshold (in meters)
coord_uncertainty_threshold <- 500

# Correlation threshold for variable removal
correlation_threshold <- 0.9

# VIF threshold for variable removal
vif_threshold <- 10

# High variance threshold percentile
high_variance_percentile <- 0.75

# Presence threshold for binary classification
presence_threshold <- 0.5

# =============================================================================
# COLOR PALETTES AND THEMES
# =============================================================================

# Variable importance plot colors
vi_color <- "#EDB183"

# Land ownership colors
public_color <- "forestgreen"
private_color <- "tan"

# High priority sampling color
priority_color <- "skyblue"
priority_border <- "blue"

# =============================================================================
# CONFIGURATION SUMMARY
# =============================================================================

# Configuration loaded successfully
