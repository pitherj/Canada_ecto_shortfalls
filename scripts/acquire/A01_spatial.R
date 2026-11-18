# =============================================================================
# A01_spatial.R  —  Acquire: base spatial layers
# =============================================================================
# PURPOSE
#   Defines acquire_spatial(), which makes sure the raw spatial layers are in
#   data_raw/. Sourcing this file runs nothing; the function is called by
#   analysis/01_spatial_layers.R before it processes the layers.
#
# WHAT THE FUNCTION DOES (Part 1 of the former 01_spatial_data.R, unchanged)
#   For each layer below, if its file is already in data_raw/ nothing is done.
#   If it is missing, it is downloaded only when downloads are switched on
#   (ECM_ALLOW_DOWNLOADS=true); otherwise the run stops and names the file.
#     * GADM administrative boundaries (Canada, level 1), version 4.1, via
#       {geodata} -> data_raw/admin_boundaries/canada_bound_raw.gpkg
#       The version is pinned: geodata::gadm() otherwise takes whatever is
#       current, and this outline decides which records count as inside Canada
#       (coord_in_canada). On 18 November 2026 a fresh GADM 4.1 download was
#       found identical to the archived file (same 13 units, attributes and all
#       4,023,434 vertices). GADM cannot be redistributed, so anyone re-running
#       the pipeline downloads it themselves; the pin makes that the same file.
#     * Canadian ecoregions + ecozone-name table (agr.gc.ca)
#       -> data_raw/ecoregions/
#     * Natural Earth Canada boundary + lakes via {rnaturalearth}
#       -> data_raw/natural_earth/
#       The Canada outline comes from the rnaturalearthdata package, whose
#       version renv.lock pins. The lakes layer is fetched from the Natural
#       Earth website, which offers no version choice; the download log
#       (data_raw/DOWNLOAD_LOG.csv) and CHECKSUMS.csv record what was fetched.
# =============================================================================

acquire_spatial <- function() {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R; audit F3).
  on.exit(record_downloads("A01 spatial layers (GADM 4.1, Natural Earth, ecoregions)", NA_character_), add = TRUE)
  # ---- 1a. Administrative boundaries (GADM level 1) ---------------------------
  admin_dir <- file.path(paths$data_raw, "admin_boundaries")
  dir.create(admin_dir, showWarnings = FALSE, recursive = TRUE)

  if (!file.exists(paths$canada_bound_raw)) {
    stop_if_offline("GADM level-1 boundaries for Canada", paths$canada_bound_raw,
                    "GADM, via geodata::gadm()")
    temp <- file.path(paths$checkpoints, "gadm_download")
    dir.create(temp, showWarnings = FALSE, recursive = TRUE)
    terra::writeVector(geodata::gadm("CAN", 1, path = temp, version = "4.1"), paths$canada_bound_raw, overwrite = TRUE)
  }

  # ---- 1b. Ecoregions + ecozone names (Canadian National Ecological Framework) -
  ecor_dir <- file.path(paths$data_raw, "ecoregions")
  dir.create(ecor_dir, showWarnings = FALSE, recursive = TRUE)

  if (!(length(list.files(ecor_dir, pattern = "\\.shp$", recursive = TRUE)) > 0)) {
    stop_if_offline("Canadian ecoregion shapefile and ecozone names", ecor_dir,
                    "https://sis.agr.gc.ca/cansis/nsdb/ecostrat/")
    zip_path <- file.path(paths$checkpoints, "ecoregions.zip")
    download.file("https://sis.agr.gc.ca/cansis/nsdb/ecostrat/region/ecoregion_shp.zip",
                  destfile = zip_path, mode = "wb")
    unzip(zip_path, exdir = ecor_dir, overwrite = TRUE)
    shp_files <- list.files(ecor_dir, pattern = "\\.shp$", recursive = TRUE, full.names = TRUE)
    if (length(shp_files) == 0) stop("No shapefile found after extracting ecoregions archive.")
    # small ecozone-name lookup table (DBF), same server
    ecoz_dbf <- file.path(dirname(shp_files[1]), "ecozone_names.dbf")
    if (!file.exists(ecoz_dbf))
      download.file("https://sis.agr.gc.ca/cansis/nsdb/ecostrat/zone/zn_names.dbf",
                    destfile = ecoz_dbf, mode = "wb")
  }

  # ---- 1c. Natural Earth Canada boundary + lakes ------------------------------
  ne_dir <- file.path(paths$data_raw, "natural_earth")
  dir.create(ne_dir, showWarnings = FALSE, recursive = TRUE)

  if (!(all(file.exists(paths$ne_canada_raw, paths$ne_lakes_raw)))) {
    stop_if_offline("Natural Earth Canada outline and lakes",
                    c(paths$ne_canada_raw, paths$ne_lakes_raw),
                    "Natural Earth, via rnaturalearth")
    canada_sf <- rnaturalearth::ne_countries(scale = "medium", country = "Canada", returnclass = "sf")
    terra::writeVector(terra::vect(canada_sf), paths$ne_canada_raw, overwrite = TRUE)
    lakes_sf <- rnaturalearth::ne_download(scale = "medium", type = "lakes",
                                           category = "physical", returnclass = "sf")
    terra::writeVector(terra::vect(lakes_sf), paths$ne_lakes_raw, overwrite = TRUE)
  }
}
