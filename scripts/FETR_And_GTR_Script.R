############################################################
# FETR & GTR Treetop Detection — Main Script
#
# This script detects individual treetops from a raster
# Canopy Height Model (CHM) using two methods:
#   - GTR  (Growing Tree Region)
#   - FETR (First Emerging Tree Region)
#
# INPUT:
#   A CHM raster (GeoTIFF), produced by subtracting the
#   Digital Terrain Model (DTM) from the Digital Surface
#   Model (DSM).
#
# OUTPUT:
#   Two GeoJSON files:
#   - FETR treetop points
#   - GTR  treetop points
#
# DEPENDENCIES:
#   TREETOPS_Original.R  — get_HB, get_MARKER, finalize_TREETOPS
#   FETR_GTR_Detection.R — get_GTR, get_CCC, extract_FETR_only,
#                           get_TREETOPS_optimized, get_FETR_tagged
############################################################


# ============================================================
# 1. SOURCE SCRIPTS
# ============================================================
# Update these paths to where you saved the files
source(r"(TREETOPS_Functions.R)")
source(r"(FETR_GTR_Detection.R)")

library(terra)
library(sf)


# ============================================================
# 2. USER-DEFINED PARAMETERS
# ============================================================

# --- Input ---
# Path to your CHM raster (GeoTIFF).
# CHM = DSM - DTM. Should already be smoothed (e.g. median filter).
chm_path <- r"(Path To CHM)"

# Coordinate reference system (EPSG code) of your CHM.
# Set this to match your data. Example: "EPSG:2157" for Irish TM.
chm_crs <- "EPSG:2157"

# --- Output ---
# Folder where the output GeoJSON files will be saved.
output_dir <- r"(Output Folder)"

# --- Detection parameters ---

# Minimum height (metres). Trees shorter than this are ignored.
# For railway risk assessment, 3 m is a sensible starting point.
min_H <- 3

# Level increment (metres). The vertical step size for slicing
# the CHM. Smaller values detect more detail but run slower.
# 0.3 m works well for 1 m resolution CHMs.
level_increment <- 0.3

# --- FETR deduplication ---

# Dedup distance (metres) for FETR points. Within this radius,
# only the tallest FETR point is kept. Set based on the smallest
# crown diameter you expect. Too small = duplicate detections
# on the same tree. Too large = merges adjacent small trees.
fetr_dedup_distance <- 1.5

# --- GTR finalization ---

# Distance (metres) for the GTR finalize filter. Within this
# radius, only the tallest GTR point is kept. Should reflect
# the average crown diameter in your area. Larger for broadleaves,
# smaller for conifers.
gtr_finalize_distance <- 3

# Minimum height for finalized GTR points. Same as min_H unless
# you want a different threshold for GTR specifically.
gtr_finalize_min_H <- 3

# Minimum height for finalized FETR points
fetr_finalize_min_H <- 3

# --- Parallel processing ---

# Whether to use parallel processing. Faster for large areas.
# FALSE = single-thread (simpler, good for debugging).
# TRUE  = multi-core tiled processing.
use_parallel <- TRUE

# Number of CPU cores to use (only applies if use_parallel = TRUE).
# Leave as NULL to auto-detect (uses all cores minus 1).
n_cores <- 2


# ============================================================
# 3. LOAD AND PREPARE CHM
# ============================================================

CHM <- terra::rast(chm_path)

# Rename the raster layer to "Z" so all downstream functions
# can reference height values consistently
names(CHM) <- "Z"

# Set negative values to 0 (below-ground artefacts)
CHM[CHM < 0] <- 0

# Set CRS
terra::crs(CHM) <- chm_crs

# Smooth filter using Median function on original CHM
chm_detection <- terra::focal(CHM, w = 3, fun = "median")

cat("CHM loaded\n")
cat("  Resolution:", terra::res(chm_detection), "m\n")
cat("  CRS:", chm_crs, "\n")
cat("  Height range:", round(min(terra::values(chm_detection), na.rm = TRUE), 2),
    "to", round(max(terra::values(chm_detection), na.rm = TRUE), 2), "m\n")


# ============================================================
# 4. RUN DETECTION
# ============================================================

fetr_result <- get_FETR_tagged(
  CHM_g           = chm_detection,
  min_H           = min_H,
  level_increment = level_increment,
  dedup_distance  = fetr_dedup_distance,
  use_parallel    = use_parallel,
  n_cores         = n_cores
)

# Extract FETR points
fetr_ttops <- fetr_result$fetr_points

# Extract GTR points and attach actual CHM height
gtr_ttops <- fetr_result$full_result$all_markers
if (!is.null(gtr_ttops) && nrow(gtr_ttops) > 0) {
  gtr_ttops$Z <- terra::extract(CHM, terra::vect(gtr_ttops))[[2]]
}

cat("\nDetection complete\n")
cat("  FETR points:", ifelse(is.null(fetr_ttops), 0, nrow(fetr_ttops)), "\n")
cat("  GTR points:",  ifelse(is.null(gtr_ttops),  0, nrow(gtr_ttops)),  "\n")


# ============================================================
# 5. APPLY FINALIZE FILTERS (OPTIONAL)
# ============================================================

# GTR finalization
if (!is.null(gtr_ttops) && nrow(gtr_ttops) > 0) {
  gtr_ttops <- finalize_TREETOPS(
    gtr_ttops,
    distance = gtr_finalize_distance,
    min_H    = gtr_finalize_min_H
  )
  cat("  GTR points after finalize:", nrow(gtr_ttops), "\n")
}

# ============================================================
# 6. EXPORT
# ============================================================

if (!is.null(fetr_ttops) && nrow(fetr_ttops) > 0) {
  sf::st_write(fetr_ttops,
               file.path(output_dir, "FETR_treetops.geojson"),
               delete_dsn = TRUE)
  cat("Saved: FETR_treetops.geojson\n")
}

if (!is.null(gtr_ttops) && nrow(gtr_ttops) > 0) {
  sf::st_write(gtr_ttops,
               file.path(output_dir, "GTR_treetops.geojson"),
               delete_dsn = TRUE)
  cat("Saved: GTR_treetops.geojson\n")
}

cat("\nDone. Output files saved to:", output_dir, "\n")
