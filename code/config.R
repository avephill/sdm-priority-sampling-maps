# Configuration file for SDM Priority Sampling Maps
# This file contains all the settings and parameters for the analysis

# Load required packages
library(tidyverse)
library(sf)
library(ggplot2)
library(ggnewscale)
library(viridis)
library(terra)
library(CoordinateCleaner) # Occurrence data cleaning
library(SDMtune) # SDM workhorse package
library(furrr) # Parallel processing
library(blockCV) # For SDM Spatial cross-validation folds
library(usdm)
library(maxnet)
library(tmap)
library(geodata)
library(spocc)
library(plotROC)
library(dplyr)
library(patchwork)

# =============================================================================
# ANALYSIS SETTINGS
# =============================================================================

# Geometry type to use across all rasters
crs_epsg <- 4326 # Standard WGS84 settings
crs_code <- sprintf("epsg:%s", crs_epsg)

# Species to model - CHANGE THIS FOR YOUR SPECIES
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

# Results directory - CHANGE this to your desired output directory
results_dir <- "~/R/Results/Diplaucus/09Jul25"

# Data directory - CHANGE this to where you store your data
data_dir <- "~/R/Data/Diplaucus/09Jul25"

# Species occurrence data file - CHANGE to your file path
occ_data_file <- "~/R/Data/Diplacus_aurantiacus.csv"

# USA shapefile for mapping - CHANGE to your file path
usa_shapefile <- "~/R/Data/USA"

# Climate data directory - CHANGE to your file path
climate_data_dir <- "~/R/Data/wc2.1_30s"

# Land cover data file - CHANGE to your file path
landcover_file <- "~/R/Data/NA_NALCMS_landcover_2020v2_30m.tif"

# Land ownership data file - CHANGE to your file path
landownership_file <- "~/R/Data/landownership.gpkg"

# =============================================================================
# CREATE DIRECTORIES
# =============================================================================

# Create directories if they don't exist
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# PARALLEL PROCESSING SETTINGS
# =============================================================================

# Number of workers for parallel processing
n_workers <- 20

# =============================================================================
# ANALYSIS PARAMETERS
# =============================================================================

# Buffer distance for mask creation (in meters)
buffer_distance <- 50000

# Coordinate uncertainty threshold (in meters)
coord_uncertainty_threshold <- 500

# Correlation threshold for variable removal
correlation_threshold <- 0.95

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
