############################################################
# FETR & GTR Treetop Detection
#
# Derived from the GTR algorithm (TREETOPS R package) by:
#   Diószegi, G., Molnár, V.É., Nagy, L.A. et al. (2024)
#   https://doi.org/10.1007/s40808-024-02060-w
#   https://github.com/DijoG/TREETOPS
#
# This script extends the original GTR logic with FETR
# (First Emerging Tree Region) detection. The get_GTR and
# get_CCC functions here supersede the originals in
# TREETOPS_Original.R — they preserve the full GTR path
# and add FETR extraction on top.
#
# DEPENDENCIES:
#   Source TREETOPS_Original.R before this file
#   (for get_HB, get_MARKER, finalize_TREETOPS).
#   Required packages: terra, sf, dplyr, data.table,
#                      future, future.apply, crayon, stringr
############################################################


# ===========================================================
# get_GTR() — Modified
# ===========================================================

get_GTR <- function(lmo_seg, new_tr) {

  for (i in 1:terra::nlyr(lmo_seg)) {

    cells_lmo = terra::cells(terra::ifel(lmo_seg[[i]] == 1, 1, NA))
    cell_n_lmo = if (is.list(cells_lmo)) {
      if (!is.null(cells_lmo$cell)) length(cells_lmo$cell) else 0
    } else {
      length(cells_lmo)
    }

    cells_newtr = terra::cells(new_tr)
    cell_n_lmo_newtr = if (is.list(cells_lmo) && is.list(cells_newtr)) {
      if (!is.null(cells_lmo$cell) && !is.null(cells_newtr$cell)) {
        sum(cells_lmo$cell %in% cells_newtr$cell)
      } else {
        0
      }
    } else if (!is.list(cells_lmo) && !is.list(cells_newtr)) {
      sum(cells_lmo %in% cells_newtr)
    } else {
      0
    }

    if (cell_n_lmo_newtr != cell_n_lmo & cell_n_lmo_newtr > 0) {
      lmo_seg[[i]] = terra::ifel(lmo_seg[[i]] == 1, 1, NA)   # GTR
    } else {
      lmo_seg[[i]] = terra::ifel(lmo_seg[[i]] == 1, 0, NA)   # FETR
    }
  }

  combined    = max(lmo_seg, na.rm = TRUE)
  gtr_raster  = terra::ifel(combined == 1, 1, NA)
  fetr_raster = terra::ifel(combined == 0, 1, NA)

  return(list(
    gtr_raster  = gtr_raster,
    fetr_raster = fetr_raster
  ))
}


# ===========================================================
# get_CCC() — Modified
#
# Extracts FETR treetops alongside GTR centroids.
# For each FETR patch, the highest CHM pixel is used as
# the treetop location (not the geometric centroid).
#
# Returns: list(GTR_marker, FETR_marker, GTR_ccomponent)
# ===========================================================

get_CCC <- function(level_raster, level_rasterMINone, level = NULL, CHM_g = NULL) {

  # First emerged tree region mask
  m = terra::mask(level_rasterMINone, level_raster, maskvalues = 1, updatevalue = 2)
  if (!1 %in% unique(terra::values(m))) {
    stop(stringr::str_c("\n meaning:\n There is no growing tree from ",
                        names(level_raster), " to ", names(level_rasterMINone),
                        "\n Increase level increment or tile size!\n"))
  }
  m = terra::ifel(m != 1, NA, m)

  # Clump labeling on lower level
  clumps_lmo     = terra::patches(level_rasterMINone, zeroAsNA = TRUE, allowGaps = FALSE)
  clumps_lmo_seg = terra::segregate(clumps_lmo)

  # Get GTR and FETR rasters
  gtr_out     = get_GTR(clumps_lmo_seg, m)
  gtr_raster  = gtr_out$gtr_raster
  fetr_raster = gtr_out$fetr_raster

  # GTR patches
  clumps_gtr    = terra::patches(terra::ifel(is.na(gtr_raster), NA, gtr_raster),
                                 zeroAsNA = TRUE, allowGaps = FALSE)
  patch_values  = terra::values(clumps_gtr)
  valid_patches = unique(patch_values)
  valid_patches = valid_patches[!is.na(valid_patches) & valid_patches != 0]

  if (length(valid_patches) == 0) {
    return(list(GTR_marker = NULL, FETR_marker = NULL, GTR_ccomponent = clumps_gtr))
  }

  # GTR centroids (geometric centroid of each GTR patch)
  out_l       = matrix(NA, nrow = length(valid_patches), ncol = 3)
  valid_count = 0
  for (i in seq_along(valid_patches)) {
    patch_cells = which(terra::values(clumps_gtr) == valid_patches[i])
    if (length(patch_cells) > 0) {
      valid_count = valid_count + 1
      coords      = terra::xyFromCell(clumps_gtr, patch_cells)
      cmean       = colMeans(coords)
      out_l[valid_count, 1] = cmean[[1]]
      out_l[valid_count, 2] = cmean[[2]]
      out_l[valid_count, 3] = as.double(level)
    }
  }

  if (valid_count == 0) {
    return(list(GTR_marker = NULL, FETR_marker = NULL, GTR_ccomponent = clumps_gtr))
  }

  out_l   = out_l[1:valid_count, , drop = FALSE]
  pts_gtr = terra::vect(cbind(out_l[, 1], out_l[, 2]), crs = terra::crs(level_raster))
  terra::values(pts_gtr) = out_l[, 3]
  pts_gtr = sf::st_as_sf(pts_gtr)
  names(pts_gtr)[1]      = "Z_level"
  pts_gtr$marker         = 1:nrow(pts_gtr)
  pts_gtr$detection_type = "GTR"

  # FETR treetops (highest CHM pixel per FETR patch)
  fetr_pts = NULL
  if (!all(is.na(terra::values(fetr_raster)))) {

    clumps_fetr    = terra::patches(fetr_raster, zeroAsNA = TRUE, allowGaps = FALSE)
    fetr_values    = terra::values(clumps_fetr)
    valid_fetr     = unique(fetr_values)
    valid_fetr     = valid_fetr[!is.na(valid_fetr) & valid_fetr != 0]

    if (length(valid_fetr) > 0) {

      out_f       = matrix(NA, nrow = length(valid_fetr), ncol = 3)
      fetr_count  = 0

      for (j in seq_along(valid_fetr)) {
        fetr_cells = which(terra::values(clumps_fetr) == valid_fetr[j])
        if (length(fetr_cells) > 0) {
          fetr_count = fetr_count + 1
          coords_f   = terra::xyFromCell(clumps_fetr, fetr_cells)
          chm_vals   = terra::values(CHM_g)[fetr_cells]
          max_idx    = which.max(chm_vals)
          out_f[fetr_count, 1] = coords_f[max_idx, 1]
          out_f[fetr_count, 2] = coords_f[max_idx, 2]
          out_f[fetr_count, 3] = as.double(level)
        }
      }

      if (fetr_count > 0) {
        out_f    = out_f[1:fetr_count, , drop = FALSE]
        pts_fetr = terra::vect(cbind(out_f[, 1], out_f[, 2]), crs = terra::crs(level_raster))
        terra::values(pts_fetr) = out_f[, 3]
        pts_fetr = sf::st_as_sf(pts_fetr)
        names(pts_fetr)[1]      = "Z_level"
        pts_fetr$marker         = 1:nrow(pts_fetr)
        pts_fetr$detection_type = "FETR"
        fetr_pts = pts_fetr
      }
    }
  }

  return(list(
    GTR_marker      = pts_gtr,
    FETR_marker     = fetr_pts,
    GTR_ccomponent  = clumps_gtr
  ))
}


# ===========================================================
# extract_FETR_only()
#
# Takes the raw output of get_TREETOPS_optimized() and
# returns a clean, filtered sf object of FETR-only points.
# Sorts by actual CHM height (Z), deduplicates within
# the specified distance, and applies height thresholds.
#
# Output columns: treeID, Z, Z_level, geometry
# ===========================================================

extract_FETR_only <- function(treetops_result,
                              CHM_g,
                              min_H,
                              max_H          = NULL,
                              dedup_distance) {

  if (!is.list(treetops_result) || is.null(treetops_result$fetr_only)) {
    stop("Input must be the list output of get_TREETOPS_optimized().")
  }

  fetr = treetops_result$fetr_only

  if (is.null(fetr) || nrow(fetr) == 0) {
    warning("No FETR points in result.")
    return(NULL)
  }

  # Ensure Z column is present
  if (!"Z" %in% names(fetr) || all(is.na(fetr$Z))) {
    cat(crayon::silver("_____ Extracting Z heights from CHM for FETR points...\n"))
    z_vals = terra::extract(CHM_g, terra::vect(fetr))
    fetr$Z = z_vals[[2]]
  }

  # Height filter
  max_H_val = ifelse(is.numeric(max_H), max_H, max(fetr$Z, na.rm = TRUE))
  fetr = fetr |>
    dplyr::filter(!is.na(Z)) |>
    dplyr::filter(Z >= min_H & Z <= max_H_val)

  if (nrow(fetr) == 0) {
    warning("No FETR points remain after height filtering.")
    return(NULL)
  }

  # Sort tallest first, then deduplicate
  fetr = fetr |> dplyr::arrange(dplyr::desc(Z))

  if (dedup_distance > 0 && nrow(fetr) > 1) {
    ter_fetr = terra::vect(fetr)
    near_ids = data.table::data.table(
      terra::nearby(ter_fetr, distance = dedup_distance)
    )
    if (nrow(near_ids) > 0) {
      fetr = fetr |> dplyr::slice(-unique(near_ids$to))
    }
  }

  # Assign clean treeIDs — final output columns
  fetr = fetr |>
    dplyr::mutate(treeID = 1:dplyr::n()) |>
    dplyr::select(treeID, Z, Z_level, geometry)

  cat(crayon::green("_____ FETR-only points after filtering:", nrow(fetr), "\n"))
  return(fetr)
}


# ===========================================================
# get_TREETOPS_parallel_FETR()
#
# Spatial-tiling parallel function. Splits the CHM into
# tiles, runs FETR+GTR detection on each tile in parallel,
# and combines results.
# ===========================================================

get_TREETOPS_parallel_FETR <- function(CHM_g, min_H,
                                       level_increment = 0.2,
                                       n_cores         = NULL,
                                       cores_tile      = 1) {

  if (!requireNamespace("future.apply", quietly = TRUE)) {
    stop("Please install future.apply: install.packages('future.apply')")
  }

  if (is.null(n_cores)) {
    n_cores = parallel::detectCores() - 1
  }

  total_tiles = n_cores * cores_tile

  cat(crayon::cyan("_____ Creating", total_tiles, "tiles (",
                   n_cores, "cores x", cores_tile, "tiles per core)\n"))

  # Write CHM to temp file to avoid serialisation issues
  temp_dir = tempdir()
  chm_file = file.path(temp_dir,
                       paste0("chm_fetr_", format(Sys.time(), "%H%M%S"), "_",
                              sample(1000:9999, 1), ".tif"))
  if (file.exists(chm_file)) file.remove(chm_file)
  terra::writeRaster(CHM_g, chm_file, overwrite = FALSE)

  # CHM dimensions for tiling
  nrows    = terra::nrow(CHM_g)
  ncols    = terra::ncol(CHM_g)
  xmin_val = terra::xmin(CHM_g)
  xmax_val = terra::xmax(CHM_g)
  ymin_val = terra::ymin(CHM_g)
  ymax_val = terra::ymax(CHM_g)
  xres_val = terra::xres(CHM_g)
  yres_val = terra::yres(CHM_g)
  crs_info = terra::crs(CHM_g)

  rows_per_tile = ceiling(nrows / total_tiles)

  future::plan(future::multisession, workers = n_cores)

  tile_results = future.apply::future_lapply(1:total_tiles, function(tile_idx) {

    tryCatch({
      start_row = (tile_idx - 1) * rows_per_tile + 1
      end_row   = min(tile_idx * rows_per_tile, nrows)

      if ((end_row - start_row) < 10) return(NULL)

      tile_ymax = ymax_val - (start_row - 1) * yres_val
      tile_ymin = ymax_val - end_row * yres_val
      tile_ext  = terra::ext(xmin_val, xmax_val, tile_ymin, tile_ymax)

      chm_loaded = terra::rast(chm_file)
      tile_CHM   = terra::crop(chm_loaded, tile_ext)

      if (all(is.na(terra::values(tile_CHM)))) return(NULL)

      # Run FETR+GTR detection on this tile
      height_bin  = get_HB(tile_CHM, level_increment, min_H)
      level_count = length(height_bin) - 2

      if (level_count < 1) return(NULL)

      LOUT     = list()
      FETR_OUT = list()

      for (ini in seq_len(level_count)) {
        iniplus = ini + 1

        level_first  = terra::ifel(tile_CHM >= height_bin[ini],         1, 0)
        level_second = terra::ifel(tile_CHM >= height_bin[iniplus],     1, 0)
        level_third  = terra::ifel(tile_CHM >= height_bin[iniplus + 1], 1, 0)

        ccc_result_second_third = tryCatch(
          get_CCC(level_second, level_third, height_bin[iniplus + 1], tile_CHM),
          error = function(e) list(GTR_marker = NULL, FETR_marker = NULL,
                                   GTR_ccomponent = NULL)
        )
        ccc_result_first_second = tryCatch(
          get_CCC(level_first, level_second, height_bin[iniplus], tile_CHM),
          error = function(e) list(GTR_marker = NULL, FETR_marker = NULL,
                                   GTR_ccomponent = NULL)
        )

        # GTR markers
        if (!is.null(ccc_result_second_third$GTR_ccomponent) &&
            !is.null(ccc_result_first_second$GTR_marker)) {
          marks = tryCatch(
            get_MARKER(tile_CHM,
                       ccc_result_second_third$GTR_ccomponent,
                       ccc_result_first_second$GTR_marker),
            error = function(e) NULL
          )
          if (!is.null(marks) && nrow(marks) > 0) {
            marks$detection_type = "GTR"
            gtr_z = terra::extract(tile_CHM, terra::vect(marks))
            marks$Z = gtr_z[[2]]
            LOUT[[ini]] = marks
          }
        }

        # FETR markers
        fetr_marks = ccc_result_first_second$FETR_marker
        if (!is.null(fetr_marks) && nrow(fetr_marks) > 0) {
          fetr_z = terra::extract(tile_CHM, terra::vect(fetr_marks))
          fetr_marks$Z = fetr_z[[2]]
          FETR_OUT[[ini]] = fetr_marks
        }

        rm(level_first, level_second, level_third,
           ccc_result_second_third, ccc_result_first_second)
        gc()
      }

      LOUT     = LOUT[!sapply(LOUT, is.null)]
      FETR_OUT = FETR_OUT[!sapply(FETR_OUT, is.null)]

      tile_gtr  = if (length(LOUT) > 0)     dplyr::bind_rows(LOUT)     else NULL
      tile_fetr = if (length(FETR_OUT) > 0)  dplyr::bind_rows(FETR_OUT) else NULL

      return(list(gtr = tile_gtr, fetr = tile_fetr))

    }, error = function(e) {
      return(NULL)
    })

  }, future.seed = TRUE)

  future::plan(future::sequential)
  unlink(chm_file)

  # Combine results from all tiles
  gtr_results  = list()
  fetr_results = list()

  for (i in seq_along(tile_results)) {
    if (!is.null(tile_results[[i]])) {
      if (!is.null(tile_results[[i]]$gtr) &&
          inherits(tile_results[[i]]$gtr, "sf") &&
          nrow(tile_results[[i]]$gtr) > 0) {
        gtr_results[[length(gtr_results) + 1]] = tile_results[[i]]$gtr
      }
      if (!is.null(tile_results[[i]]$fetr) &&
          inherits(tile_results[[i]]$fetr, "sf") &&
          nrow(tile_results[[i]]$fetr) > 0) {
        fetr_results[[length(fetr_results) + 1]] = tile_results[[i]]$fetr
      }
    }
  }

  all_markers = if (length(gtr_results) > 0)  dplyr::bind_rows(gtr_results)  else NULL
  fetr_only   = if (length(fetr_results) > 0)  dplyr::bind_rows(fetr_results) else NULL

  cat(crayon::silver("_____ Combined", length(tile_results), "tiles\n"))
  cat(crayon::green("_____ GTR markers  :",
                    ifelse(is.null(all_markers), 0, nrow(all_markers)), "\n"))
  cat(crayon::green("_____ FETR markers :",
                    ifelse(is.null(fetr_only), 0, nrow(fetr_only)), "\n"))

  return(list(all_markers = all_markers,
              fetr_only   = fetr_only))
}


# ===========================================================
# get_TREETOPS_optimized()
#
# Main detection function. Runs either parallel (tiled) or
# sequential processing. Returns both GTR and FETR points.
# ===========================================================

get_TREETOPS_optimized <- function(CHM_g, min_H,
                                   level_increment = 0.2,
                                   use_parallel    = FALSE,
                                   n_cores         = NULL,
                                   cores_tile      = 1) {

  # Parallel path
  if (use_parallel) {
    cat(crayon::cyan("_____ Using spatial-tiled FETR parallel processing\n"))
    return(get_TREETOPS_parallel_FETR(
      CHM_g           = CHM_g,
      min_H           = min_H,
      level_increment = level_increment,
      n_cores         = n_cores,
      cores_tile      = cores_tile
    ))
  }

  # Sequential path
  if (!terra::inMemory(CHM_g)) {
    CHM_g = terra::rast(CHM_g)
  }

  height_bin  = get_HB(CHM_g, level_increment, min_H)
  cat(crayon::cyan("_____ Processing height levels (FETR-tagged):\n"))

  LOUT     = list()
  FETR_OUT = list()
  level_count = length(height_bin) - 2

  for (ini in seq_len(level_count)) {
    iniplus = ini + 1
    cat(crayon::cyan("_____ Level", ini, "of", level_count,
                     "- Height:", height_bin[iniplus], "\r"))

    level_first  = terra::ifel(CHM_g >= height_bin[ini],         1, 0)
    level_second = terra::ifel(CHM_g >= height_bin[iniplus],     1, 0)
    level_third  = terra::ifel(CHM_g >= height_bin[iniplus + 1], 1, 0)

    ccc_result_second_third = get_CCC(level_second, level_third,  height_bin[iniplus + 1], CHM_g)
    ccc_result_first_second = get_CCC(level_first,  level_second, height_bin[iniplus],     CHM_g)

    # GTR markers
    if (!is.null(ccc_result_second_third$GTR_ccomponent) &&
        !is.null(ccc_result_first_second$GTR_marker)) {
      marks = get_MARKER(CHM_g,
                         ccc_result_second_third$GTR_ccomponent,
                         ccc_result_first_second$GTR_marker)
      if (!is.null(marks) && nrow(marks) > 0) {
        marks$detection_type = "GTR"
        gtr_z = terra::extract(CHM_g, terra::vect(marks))
        marks$Z = gtr_z[[2]]
        LOUT[[ini]] = marks
      }
    }

    # FETR markers
    fetr_marks = ccc_result_first_second$FETR_marker
    if (!is.null(fetr_marks) && nrow(fetr_marks) > 0) {
      fetr_z = terra::extract(CHM_g, terra::vect(fetr_marks))
      fetr_marks$Z = fetr_z[[2]]
      FETR_OUT[[ini]] = fetr_marks
    }

    rm(level_first, level_second, level_third,
       ccc_result_second_third, ccc_result_first_second)
    gc()
  }

  LOUT     = LOUT[!sapply(LOUT, is.null)]
  FETR_OUT = FETR_OUT[!sapply(FETR_OUT, is.null)]

  all_markers = if (length(LOUT) > 0) dplyr::bind_rows(LOUT) else NULL
  fetr_only   = if (length(FETR_OUT) > 0) dplyr::bind_rows(FETR_OUT) else NULL

  if (is.null(all_markers)) warning("No GTR treetops found.")
  if (is.null(fetr_only))   warning("No FETR points found.")

  cat(crayon::silver("\n_____ Done\n"))
  cat(crayon::green("_____ GTR markers  :",
                    ifelse(is.null(all_markers), 0, nrow(all_markers)), "\n"))
  cat(crayon::green("_____ FETR markers :",
                    ifelse(is.null(fetr_only), 0, nrow(fetr_only)), "\n"))

  return(list(all_markers = all_markers,
              fetr_only   = fetr_only))
}


# ===========================================================
# get_FETR_tagged()
#
# Convenience wrapper. Runs the full detection pipeline
# and returns cleaned FETR points alongside the full result.
#
# Returns:
#   $fetr_points  : sf — clean FETR-only treetop points
#   $full_result  : list — full output (GTR + FETR raw)
# ===========================================================

get_FETR_tagged <- function(CHM_g,
                            min_H,
                            level_increment,
                            max_H          = NULL,
                            dedup_distance,
                            use_parallel   = FALSE,
                            n_cores        = 4,
                            cores_tile     = 1) {

  cat(crayon::cyan("===== Running FETR & GTR Detection Pipeline =====\n"))

  # Stage 1: Run detection
  raw_result = get_TREETOPS_optimized(
    CHM_g           = CHM_g,
    min_H           = min_H,
    level_increment = level_increment,
    use_parallel    = use_parallel,
    n_cores         = n_cores,
    cores_tile      = cores_tile
  )

  # Stage 2: Extract and clean FETR-only points
  fetr_pts = extract_FETR_only(
    treetops_result = raw_result,
    CHM_g           = CHM_g,
    min_H           = min_H,
    max_H           = max_H,
    dedup_distance  = dedup_distance
  )

  cat(crayon::cyan("===== Pipeline Complete =====\n"))

  return(list(
    fetr_points = fetr_pts,
    full_result = raw_result
  ))
}
