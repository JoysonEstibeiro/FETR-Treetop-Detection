############################################################
# TREETOPS — Core Functions
#
# Base functions from the GTR algorithm (TREETOPS R package):
#   Diószegi, G., Molnár, V.É., Nagy, L.A. et al. (2024)
#   https://doi.org/10.1007/s40808-024-02060-w
#   https://github.com/DijoG/TREETOPS
#
# This file contains only the functions used by the
# FETR+GTR detection pipeline:
#   - get_HB           : height binning
#   - get_MARKER        : GTR three-layer validation
#   - finalize_TREETOPS : distance-based deduplication
#
# The modified get_GTR and get_CCC (with FETR support)
# live in FETR_GTR_Detection.R and supersede the originals.
############################################################


#' Get height bins
#'
#' Creates a descending sequence of height thresholds from CHM
#' max down to (min + min_H), stepping by level_increment.
#'
#' @param CHM_g SpatRaster, canopy height model
#' @param level_increment numeric, vertical step size in metres
#' @param min_H numeric, minimum tree height threshold
#' @return numeric vector of height bins (descending)
#' @export
get_HB <- function(CHM_g, level_increment, min_H) {
  return(seq(min(terra::values(CHM_g), na.rm = T) + min_H,
             max(terra::values(CHM_g), na.rm = T),
             level_increment) %>%
           round(2) %>%
           rev)
}


#' Get validated GTR markers (three-layer stability check)
#'
#' GTR centroids from one layer pair are checked against GTR
#' patches from the adjacent layer pair. Only centroids that
#' fall inside a confirmed growing patch are kept.
#'
#' @param CHM_g SpatRaster, canopy height model
#' @param GTR_ccomponent SpatRaster, GTR patches from layer2-layer3
#' @param GTR_marker sf, GTR marker points from layer1-layer2
#' @return sf object or NULL
#' @export
get_MARKER <- function(CHM_g, GTR_ccomponent, GTR_marker) {

  # Check for NULL inputs
  if (is.null(GTR_ccomponent) || is.null(GTR_marker) || nrow(GTR_marker) == 0) {
    return(NULL)
  }

  # Patches of second, marker of first
  marker = tryCatch({
    extract_result = terra::extract(GTR_ccomponent, GTR_marker)
    data.table::data.table(extract_result) %>%
      dplyr::rename(marker = ID) %>%
      dplyr::mutate_all(~replace(., is.nan(.), 0)) %>%
      dplyr::filter(patches != 0)
  }, error = function(e) {
    return(NULL)
  })

  if (is.null(marker) || nrow(marker) == 0) {
    return(NULL)
  }

  P_unique = marker$patches %>% unique

  # Treetops as markers
  TTL = list()
  for (i in seq_along(P_unique)) {

    # i-th patch
    patchi = tryCatch({
      patch_mask = terra::ifel(GTR_ccomponent == P_unique[i], 1, NA)
      terra::mask(CHM_g, patch_mask) %>%
        terra::trim()
    }, error = function(e) {
      NULL
    })

    if (is.null(patchi) || terra::ncell(patchi) == 0) {
      next
    }

    # i-th marker
    mark = marker %>%
      dplyr::filter(patches == P_unique[i]) %>%
      dplyr::select(marker) %>%
      dplyr::pull()

    mark_pts = GTR_marker %>%
      dplyr::filter(marker %in% mark)

    if (nrow(mark_pts) == 0) {
      next
    }

    # add Z (height) and treeID infos
    ttops = tryCatch({
      terra::extract(patchi, mark_pts)
    }, error = function(e) {
      NULL
    })

    if (is.null(ttops)) {
      next
    }

    ttops_Z = mark_pts %>%
      dplyr::mutate(Z = ttops$Z,
                    treeID = ttops$ID)

    TTL[[i]] = ttops_Z
  }

  if (length(TTL) == 0) {
    return(NULL)
  }

  return(dplyr::bind_rows(TTL))
}


#' Finalize treetops (distance-based deduplication)
#'
#' Sorts by Z (tallest first), removes shorter neighbours
#' within the specified distance, applies height filter,
#' adds Z_range column, and reassigns treeIDs.
#'
#' Used for both GTR and FETR finalization.
#'
#' @param sf_TREETOPS sf object with columns Z, Z_level, marker
#' @param distance numeric, dedup radius in metres
#' @param min_H numeric, minimum height threshold
#' @param max_H numeric or NULL, maximum height threshold
#' @return sf object
#' @export
finalize_TREETOPS <- function(sf_TREETOPS, distance, min_H, max_H = NULL) {

  sf_TREETOPS =
    sf_TREETOPS %>%
    dplyr::arrange(desc(Z), desc(Z_level)) %>%
    dplyr::mutate(treeID = 1:nrow(.))
  ter_TREETOPS = terra::vect(sf_TREETOPS)

  # Removing treetops falling in distance ~ radius (m)
  nearID = data.table::data.table(terra::nearby(ter_TREETOPS, distance = distance))

  # Filtering height
  max_H = ifelse(is.numeric(max_H), max_H, max(sf_TREETOPS$Z))
  TTout =
    sf_TREETOPS %>%
    dplyr::slice(-unique(nearID$to)) %>%
    dplyr::filter(Z >= min_H & Z <= max_H) %>%
    tibble::add_column(Z_range = stringr::str_c(as.character(min_H), " - ", as.character(max_H)), .before = "marker")

  return(TTout %>%
           dplyr::mutate(treeID = 1:nrow(.)))
}
