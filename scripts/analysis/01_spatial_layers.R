# =============================================================================
# 01_spatial_layers.R  —  Process the base spatial layers
# =============================================================================
# PURPOSE
#   Prepare every spatial layer the rest of the pipeline needs:
#   national/administrative boundaries, Canadian ecoregions (with ecozone
#   names), and a Natural Earth Canada boundary plus major lakes for mapping.
#
# INPUTS
#   Raw layers in data_raw/ (admin_boundaries/, ecoregions/, natural_earth/):
#     * GADM administrative boundaries (Canada, level 1)
#     * Canadian ecoregions + ecozone-name table (agr.gc.ca)
#     * Natural Earth Canada boundary + lakes
#   acquire/A01_spatial.R, called below, checks they are present (and fetches
#   them only if downloads are switched on).
#
# OUTPUTS (data_derived/spatial/)
#   canada_simple.gpkg          dissolved Canada boundary, simplified at a 1 km
#                               tolerance (WGS84); see 2a
#   ecoregions_processed.gpkg   Canadian ecoregions, reprojected to WGS84
#   ecozone_names.csv           ecozone ID -> English/French name lookup
#   lakes_canada_albers.gpkg    major lakes clipped to Canada (Albers)
#
# NOTE
#   Every step checks whether its output already exists and skips if so, so the
#   script is safe to re-run. Delete an output file to force it to regenerate.
#
# MANUSCRIPT ITEMS IT FEEDS
#   Every map (Figures 1, 3, 4, S1, S2, S4, S5) and every "inside Canada"
#   decision: the coordinate test in 04, the host-raster masks (07, 21),
#   Canada's climate space (20) and the Figure S5 point filter (25).
#
# RE-RUN WHEN
#   A boundary, ecoregion or Natural Earth input changes, or the
#   simplification tolerance changes: delete the output concerned. Then re-run
#   04 onward (the boundary affects which records count as in Canada).
# =============================================================================

source(here::here("scripts", "00_setup.R"))

# ---- Files this script writes -------------------------------------------------
# Listed so that run_all.R can delete them before rerunning this step when
# it is forced (ECM_FORCE; see run_all.R). Paths are relative to the project
# root. Nothing in data_raw/ is ever listed here.
OUTPUTS <- c(
  "data_derived/spatial/canada_simple.gpkg",
  "data_derived/spatial/ecoregions_processed.gpkg",
  "data_derived/spatial/ecozone_names.csv",
  "data_derived/spatial/lakes_canada_albers.gpkg"
)
library(terra)
library(sf)
library(rnaturalearth)
library(foreign)

options(timeout = max(6000, getOption("timeout")))
sf::sf_use_s2(FALSE)   # GADM polygons have minor topology GEOS tolerates but s2 rejects

spatial_dir <- here::here("data_derived", "spatial")
dir.create(spatial_dir, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# PART 1 — Make sure the raw spatial layers are present
# =============================================================================

# ---- Make sure the raw layers are in data_raw/ --------------------------------
# The downloads live in acquire/A01_spatial.R. With the archived raw files in
# place it downloads nothing.
source(here::here("scripts", "acquire", "A01_spatial.R"), local = TRUE)
acquire_spatial()
ecor_dir <- file.path(paths$data_raw, "ecoregions")

# =============================================================================
# PART 2 — Process layers into the derived forms the pipeline consumes
# =============================================================================

# ---- 2a. Simplify + dissolve the Canada boundary ----------------------------
# The detailed GADM provincial/territorial polygons (about 4 million vertices)
# are simplified, then dissolved into a single national outline, to keep file
# size and processing cost down.
#
# This outline is not only a basemap. It also decides what counts as "in
# Canada": it sets `coord_in_canada` in 04_combine_ecm_dataset.R, masks the
# host rasters (07, 21), defines Canada's climate space (20) and filters the
# GBIF specimens plotted in Figure S5 (25). So the simplification must be
# small. The tolerance is 1 km, applied in the equal-area Albers projection
# (`crs_albers`, units metres) so it is the same distance everywhere. That
# moves the outline by at most about 1 km, which the 2 km buffer used in 04
# absorbs.
SIMPLIFY_TOLERANCE_M <- 1000

if (!(file.exists(paths$canada_bound))) {
  canada_simple <- sf::st_read(paths$canada_bound_raw, quiet = TRUE) |>
    sf::st_transform(crs_albers) |>
    sf::st_simplify(dTolerance = SIMPLIFY_TOLERANCE_M, preserveTopology = TRUE) |>
    sf::st_make_valid() |>
    sf::st_union() |>
    sf::st_transform(4326)

  sf::st_write(sf::st_sf(geometry = canada_simple), paths$canada_bound,
               delete_dsn = TRUE, quiet = TRUE)
}

# ---- 2b. Ecoregions (reproject to WGS84) + ecozone name lookup --------------
if (!(file.exists(paths$ecoregions_processed))) {
  shp_files <- list.files(ecor_dir, pattern = "\\.shp$", recursive = TRUE, full.names = TRUE)
  if (length(shp_files) == 0) stop("Ecoregions shapefile not found. Re-run Part 1.")
  ecor_shp <- shp_files[1]

  # Read via sf to preserve French accents in region names
  ecoregions <- sf::st_read(ecor_shp, quiet = TRUE) |>
    sf::st_make_valid() |>
    sf::st_transform(4326)
  sf::st_write(ecoregions, paths$ecoregions_processed, delete_dsn = TRUE, quiet = TRUE)

  ecoz_dbf <- file.path(dirname(ecor_shp), "ecozone_names.dbf")
  if (file.exists(ecoz_dbf) && !file.exists(paths$ecozone_names)) {
    ecozone_names <- foreign::read.dbf(ecoz_dbf, as.is = TRUE)
    write.csv(ecozone_names, paths$ecozone_names, row.names = FALSE)
  }
}

# ---- 2c. Natural Earth lakes -> Albers, clipped to Canada -------------------
# The Natural Earth country outline is used only as the clipping mask here, so
# it is projected in memory and not written out.

if (!file.exists(paths$lakes_albers)) {
  canada_ne <- terra::vect(paths$ne_canada_raw)
  lakes_ne  <- terra::vect(paths$ne_lakes_raw)

  canada_albers_v <- terra::project(canada_ne, crs_albers)
  lakes_albers_v  <- terra::project(lakes_ne,  crs_albers)
  lakes_canada    <- terra::intersect(lakes_albers_v, canada_albers_v)

  terra::writeVector(lakes_canada, paths$lakes_albers, overwrite = TRUE)
}

