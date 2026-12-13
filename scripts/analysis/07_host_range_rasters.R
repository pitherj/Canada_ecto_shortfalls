# =============================================================================
# 07_host_range_rasters.R  —  Rasterize the BIEN2 host ranges
# =============================================================================
# PURPOSE
#   Load the BIEN2 range shapefiles of the native Canadian EcM host species,
#   keep those overlapping Canada, and rasterize them at 0.5 degrees: host
#   species richness per cell, and one presence layer per species.
#
#   Workflow: 1. load the host list (06); 2. load the range shapefiles;
#   3. keep ranges overlapping Canada; 4. rasterize (richness per cell, and a
#   per-species stack masked to the Canada boundary).
#
#   A host that absorbed synonyms (06, Step 4a) gets the ranges filed under all
#   of its names, joined into one.
#
# INPUTS
#   data_derived/ecm_native_canada_host_species.csv  (06)
#   data_raw/bien2_ranges/                            (A05)
#   paths$canada_bound                                (01)
#
# OUTPUTS
#   data_derived/checkpoints/bien2_ecm_host_ranges.gpkg  ranges overlapping Canada
#   data_derived/spatial/bien_host_richness_0.5deg.tif   host species richness
#   data_derived/spatial/bien_host_species_stack.tif     one binary layer per
#                                                        host species (named)
#
# MANUSCRIPT ITEMS IT FEEDS
#   Figure 4 and the Eltonian habitat results (via 21); the
#   geographic-possibility check (24).
#
# RE-RUN WHEN
#   The host list (06), the ranges (A05) or the Canada boundary (01) change.
#   Delete the checkpoint and rasters to rebuild. Runtime: ~1-5 min to load
#   shapefiles, ~5-20 min to rasterize.
# =============================================================================

source(here::here("scripts", "00_setup.R"))

# ---- Files this script writes -------------------------------------------------
# Listed so that run_all.R can delete them before rerunning this step when
# it is forced (ECM_FORCE; see run_all.R). Paths are relative to the project
# root. Nothing in data_raw/ is ever listed here.
OUTPUTS <- c(
  "data_derived/checkpoints/bien2_ecm_host_ranges.gpkg",
  "data_derived/spatial/bien_host_richness_0.5deg.tif",
  "data_derived/spatial/bien_host_species_stack.tif",
  "data_derived/values/host_ranges_values.csv"
)
library(sf)
library(terra)

sf::sf_use_s2(FALSE)  # Use GEOS rather than S2 for intersection operations

# ---- Make sure every host's BIEN2 range is in data_raw/ ----------------------
# The range downloads live in acquire/A05_bien2_ranges.R. With the archived
# shapefiles in place it downloads nothing and writes nothing.
source(here::here("scripts", "acquire", "A05_bien2_ranges.R"), local = TRUE)
acquire_bien2_ranges()

# ---- Step 1: Load host species list ------------------------------------------

if (!file.exists(paths$host_species)) {
  stop("Host species file not found: ", paths$host_species,
       "\nRun 06_native_host_list.R first.")
}
host_tbl        <- readr::read_csv(paths$host_species, show_col_types = FALSE)
range_names     <- host_range_names(host_tbl)  # one row per host and name

# ---- Step 2: Load BIEN2 range shapefiles (checkpointed) ---------------------

if (file.exists(paths$bien_ranges)) {
  ranges_canada <- sf::st_read(paths$bien_ranges, quiet = TRUE)
} else {

  if (!dir.exists(paths$bien2_ranges_dir)) {
    stop("BIEN2 ranges directory not found: ", paths$bien2_ranges_dir,
         "\nIt is filled by acquire/A05_bien2_ranges.R (downloads must be on).")
  }

  range_list <- lapply(seq_len(nrow(range_names)), function(i) {
    sp     <- range_names$species[i]             # the host species
    sp_us  <- gsub(" ", "_", range_names$name[i])  # the name its range is filed under
    sp_dir <- file.path(paths$bien2_ranges_dir, sp_us)
    shp    <- list.files(sp_dir, pattern = "\\.shp$", full.names = TRUE)
    if (length(shp) == 0) return(NULL)
    tryCatch(
      sf::st_read(shp[[1]], quiet = TRUE) |>
        sf::st_make_valid() |>
        sf::st_transform("EPSG:4326") |>
        dplyr::transmute(species = sp),   # retain only species + geometry
      error = function(e) {
        warning(sprintf("  Skipping %s: %s", sp_us, conditionMessage(e)))
        NULL
      }
    )
  })

  ranges_raw <- dplyr::bind_rows(Filter(Negate(is.null), range_list))

  # Join the ranges of hosts that have more than one (synonyms). The others are
  # passed through untouched.
  multi <- unique(ranges_raw$species[duplicated(ranges_raw$species)])
  joined <- lapply(multi, function(sp) {
    sf::st_sf(species = sp, geometry = sf::st_make_valid(
      sf::st_union(sf::st_geometry(ranges_raw)[ranges_raw$species == sp])))
  })
  if (length(multi)) {
    ranges_raw <- sf::st_set_geometry(ranges_raw, "geometry") |>
      dplyr::filter(!species %in% multi) |>
      dplyr::bind_rows(joined) |>
      dplyr::arrange(match(species, host_tbl$species))
  }

  # Filter ranges to those overlapping Canada
  canada_wgs84 <- sf::st_read(paths$canada_bound, quiet = TRUE) |>
    sf::st_transform(4326)

  ranges_canada <- sf::st_filter(ranges_raw, canada_wgs84)

  sf::st_write(ranges_canada, paths$bien_ranges,
               delete_dsn = TRUE, quiet = TRUE)
}

# ---- Spatial setup (unconditional) ------------------------------------------

canada_wgs84 <- sf::st_read(paths$canada_bound, quiet = TRUE) |>
  sf::st_transform(4326)

canada_bbox <- sf::st_bbox(canada_wgs84)

# 0.5° raster template covering Canada bounding box
rast_template <- terra::rast(
  xmin = floor(canada_bbox["xmin"]),
  xmax = ceiling(canada_bbox["xmax"]),
  ymin = floor(canada_bbox["ymin"]),
  ymax = ceiling(canada_bbox["ymax"]),
  resolution = 0.5,
  crs = "EPSG:4326"
)

# Canada mask raster (for masking output)
canada_vect <- terra::vect(canada_wgs84)

# Vectorise ranges once for rasterization
ranges_vect <- terra::vect(ranges_canada)

# ---- Step 4: Rasterize host species richness + per-species stack (checkpointed)

# Both outputs are always written together; require both to skip re-run.
if (file.exists(paths$bien_richness) && file.exists(paths$bien_species_stack)) {
  richness_raster <- terra::rast(paths$bien_richness)
  species_stack   <- terra::rast(paths$bien_species_stack)
} else {

  sp_list <- unique(ranges_canada$species)
  n_sp    <- length(sp_list)

  # Collect individual binary rasters in a list, then assemble stack once.
  # This avoids a running-sum pattern that discards per-species information.
  sp_layers <- vector("list", n_sp)

  for (i in seq_along(sp_list)) {
    sp_poly      <- ranges_vect[ranges_vect$species == sp_list[i], ]
    sp_rast      <- terra::rasterize(sp_poly, rast_template, field = 1)
    sp_layers[[i]] <- terra::ifel(is.na(sp_rast), 0L, 1L)
  }

  # Assemble stack; layer names = species names for downstream filtering.
  # Normalise to spaces ("Abies amabilis") to match host_tbl and all other
  # species lists in this project (BIEN range$species uses underscores).
  species_stack <- terra::rast(sp_layers)
  names(species_stack) <- gsub("_", " ", sp_list)

  # Mask outside Canada (sets all layers to NA for out-of-Canada cells)
  species_stack <- terra::mask(species_stack, canada_vect)

  # Richness = sum across layers (na.rm = FALSE → outside Canada stays NA)
  richness_raster <- terra::app(species_stack, fun = "sum", na.rm = FALSE)
  richness_raster <- terra::ifel(richness_raster == 0, NA, richness_raster)
  names(richness_raster) <- "host_richness"

  terra::writeRaster(richness_raster, paths$bien_richness,      overwrite = TRUE)
  terra::writeRaster(species_stack,   paths$bien_species_stack, overwrite = TRUE)

  # Summary
  rich_vals <- terra::values(richness_raster)
  rich_vals <- rich_vals[!is.na(rich_vals)]
}


# =============================================================================
# Values for the documents
# =============================================================================
# Host species with a BIEN2 range in the species stack (SM1), and those
# mapped in Figure 4, by growth form (caption).
# The manuscript and SM1 read these by key (see write_values() in 00_helpers.R);
# they compute nothing themselves.
dv_hs  <- readr::read_csv(paths$host_species, show_col_types = FALSE)
dv_stk <- terra::rast(paths$bien_species_stack)
dv_lay <- names(dv_stk)
# A range that overlaps Canada can still be too small to fill any 0.5-degree
# cell. Such a species has a layer in the stack, but the layer is empty, so it
# adds nothing to the rasters or the maps.
dv_cells <- terra::global(dv_stk, "sum", na.rm = TRUE)[, 1]
dv_empty <- is.na(dv_cells) | dv_cells == 0
# Host species with a BIEN2 range map on disk under any of their names.
dv_modelled <- range_names |>
  dplyr::filter(vapply(file.path(paths$bien2_ranges_dir, gsub(" ", "_", name)),
                       function(d) length(list.files(d, pattern = "\\.shp$")) > 0, logical(1))) |>
  dplyr::pull(species) |>
  unique()
write_values(dplyr::bind_rows(
  value_row("host_species_in_rasters", "Host species whose range occupies at least one 0.5-degree cell",
            sum(!dv_empty)),
  value_row("host_species_range_no_cell", "Host species with a range overlapping Canada that occupies no 0.5-degree cell",
            sum(dv_empty)),
  value_row("host_species_with_range", "Host species with a BIEN2 modelled range in the species stack",
            terra::nlyr(dv_stk)),
  value_row("host_species_without_range", "Host species without a BIEN2 modelled range in the species stack",
            nrow(dv_hs) - terra::nlyr(dv_stk)),
  value_row("host_species_no_bien2_model", "Of those without a range, host species with no BIEN2 model under any name",
            sum(!dv_hs$species %in% c(dv_lay, dv_modelled))),
  value_row("host_species_range_outside", "Of those without a range, host species whose BIEN2 range does not reach Canada",
            sum(dv_hs$species %in% setdiff(dv_modelled, dv_lay))),
  value_row("host_species_mapped_tree", "Tree host species mapped in Figure 4",
            sum(dv_hs$species[dv_hs$growth_form %in% "tree"] %in% dv_lay)),
  value_row("host_species_mapped_nontree", "Non-tree host species mapped in Figure 4",
            sum(dv_hs$species[!dv_hs$growth_form %in% "tree"] %in% dv_lay))
), "host_ranges")
