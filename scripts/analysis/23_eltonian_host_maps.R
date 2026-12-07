# =============================================================================
# 23_eltonian_host_maps.R  —  Eltonian shortfall: host-coverage rasters, Figure 4
# =============================================================================
# PURPOSE
#   Maps host–fungus knowledge onto geographic space (steps A5-A9 of the
#   former 18_eltonian.R): which parts of Canada hold EcM host habitat, and
#   what proportion of the host species present in each 0.5-degree grid cell
#   have EcM sequence data? The host species counted as "having data" are
#   exactly those flagged `matched` in the host-matching table built by
#   21_eltonian_canada.R, so the maps and the interaction analyses share one
#   definition of a documented host. (That is why this step follows 21 rather
#   than sitting beside 07_host_range_rasters.R.)
#
# INPUTS
#   data_derived/checkpoints/eltonian_canada_objects.rds (21);
#   paths$canada_bound (01); bien_host_richness_0.5deg.tif and
#   bien_host_species_stack.tif (07)
#
# OUTPUTS
#   data_derived/eltonian/eltonian_host_raster_summary.csv — 0.5-degree
#       grid-cell summary of host-habitat coverage (step A8)
#   data_derived/spatial/bien_host_data_richness_0.5deg.tif   — host spp. with EcM data
#   data_derived/spatial/bien_host_data_proportion_0.5deg.tif — proportion with EcM data
#   data_derived/values/host_maps_values.csv — values for the Figure 4 caption
#   figures/Figure-04_host_bivariate_map.png      (paths$fig_host_bivariate)      -- white bg, two panels, used in manuscript
#   figures/Figure-04_host_bivariate_map_grey.png (paths$fig_host_bivariate_grey) -- #F2F2F2 bg, all-hosts panel only, Figure 5 panel source
#
# MANUSCRIPT ITEMS IT FEEDS
#   Figure 4 (and its grey panel for Figure 5); the sensitivity check in 24.
#
# RE-RUN WHEN
#   21 is re-run, or the host rasters (07) or the Canada boundary (01) change.
# =============================================================================

source(here::here("scripts", "00_setup.R"))

# ---- Files this script writes -------------------------------------------------
# Listed so that run_all.R can delete them before rerunning this step when
# it is forced (ECM_FORCE; see run_all.R). Paths are relative to the project
# root. Nothing in data_raw/ is ever listed here.
OUTPUTS <- c(
  "data_derived/eltonian/eltonian_host_raster_summary.csv",
  "data_derived/spatial/bien_host_data_proportion_0.5deg.tif",
  "data_derived/spatial/bien_host_data_richness_0.5deg.tif",
  "data_derived/values/host_maps_values.csv",
  "figures/Figure-04_host_bivariate_map.jpg",
  "figures/Figure-04_host_bivariate_map.png",
  "figures/Figure-04_host_bivariate_map.tif",
  "figures/Figure-04_host_bivariate_map_grey.png"
)
library(data.table)
library(sf)
library(terra)
library(ggplot2)
library(tidyterra)
library(patchwork)

# The GADM-derived Canada polygon has minor topology issues that the S2
# spherical geometry engine rejects; switch sf to planar geometry for the
# spatial steps below.
sf::sf_use_s2(FALSE)

# Host-name cleaning is handled by the shared canonicalize_host() helper in
# 00_setup.R. GlobalFungi `dominant_plant_species` and `other_plant_species`
# values use underscores as token separators in some records, so we convert
# underscores to spaces before passing into canonicalize_host().
clean_host_name <- function(x) canonicalize_host(gsub("_", " ", x))

# ---- Objects built by 21_eltonian_canada.R ------------------------------------
# 21 saves the host list, the cleaned Canadian host records, the interaction
# pairs and its coverage statistics in one file; they are loaded here unchanged.
if (!file.exists(paths$eltonian_canada_objects))
  stop("Not found: ", paths$eltonian_canada_objects,
       "\n  Run analysis/21_eltonian_canada.R first.", call. = FALSE)
list2env(readRDS(paths$eltonian_canada_objects), envir = environment())

# ---- A5. Spatial prerequisites for the host-coverage rasters -----------------
# The 0.5-degree host-richness raster and the matching per-species binary stack
# are produced by 07_host_range_rasters.R. The Canada boundary is used both to
# convert host layers to a Canada-only extent and to draw the maps in Step A9.

canada_bound <- sf::st_read(paths$canada_bound, quiet = TRUE)

if (!file.exists(paths$bien_richness)) {
  stop("Host richness raster not found: ", paths$bien_richness,
       "\nRun 07_host_range_rasters.R first.")
}
richness_wgs84 <- terra::rast(paths$bien_richness)
names(richness_wgs84) <- "richness"

# ---- A6. Identify host species with EcM data in our dataset ------------------
# `host_long` (Step A2) is the host-matching table: one row per host string
# extracted from the EcM dataset, with `host_clean` canonicalized and `matched`
# flagging strings that resolve to a species on the BIEN-based Canadian EcM
# host list. The species that matched are exactly the host species for which we
# hold at least one EcM sequence record.

em_species_with_data <- unique(
  host_long$host_clean[host_long$matched & !is.na(host_long$host_clean)]
)


# ---- A7. Load species stack and derive all richness rasters ------------------
# The per-species binary stack (one layer per host species, named by species)
# is produced by 07_host_range_rasters.R alongside bien_host_richness_0.5deg.tif.
# The data-richness raster is derived by filtering layers + summing, with no
# range re-rasterization needed here.

if (!file.exists(paths$bien_species_stack)) {
  stop("Species stack not found: ", paths$bien_species_stack,
       "\nRun 07_host_range_rasters.R first.", call. = FALSE)
}

species_stack <- terra::rast(paths$bien_species_stack)
canada_vect   <- terra::vect(sf::st_transform(canada_bound, 4326))

# Normalise layer names: BIEN stores species with underscores ("Abies_amabilis")
# but all other species lists in this project use spaces ("Abies amabilis").
names(species_stack) <- gsub("_", " ", names(species_stack))

# Helper: sum selected layers; uses na.rm = FALSE so outside-Canada cells
# (all NA in the masked stack) remain NA rather than becoming 0.
# zero_to_na = TRUE matches the richness_wgs84 convention (no-habitat cells
# are NA); FALSE preserves 0 for data richness (0 = habitat exists, no data).
sum_species_layers <- function(stack, species_names, zero_to_na = FALSE) {
  idx <- which(names(stack) %in% species_names)
  if (length(idx) == 0L) {
    warning("No matching layers found in species stack for provided species names.")
    return(NULL)
  }
  r <- terra::app(stack[[idx]], fun = "sum", na.rm = FALSE)
  if (zero_to_na) r <- terra::ifel(r == 0, NA, r)
  r
}

# All-species data richness (hosts present in our EcM dataset)
data_richness_wgs84 <- sum_species_layers(
  species_stack, em_species_with_data, zero_to_na = FALSE
)
names(data_richness_wgs84) <- "data_richness"
terra::writeRaster(data_richness_wgs84, paths$bien_data_rich, overwrite = TRUE)

# ---- A8. Proportion raster and raster summary --------------------------------

proportion_wgs84 <- terra::clamp(
  data_richness_wgs84 / richness_wgs84,
  lower = 0, upper = 1
)
# Cells where richness is NA (outside Canada) remain NA
names(proportion_wgs84) <- "proportion"

terra::writeRaster(proportion_wgs84, paths$bien_proportion, overwrite = TRUE)

# Summary statistics
prop_vals <- terra::values(proportion_wgs84)
prop_vals <- prop_vals[!is.na(prop_vals)]

raster_summary <- tibble::tibble(
  metric = c(
    "Grid cells (0.5°) with EcM host habitat",
    "Cells with EcM host habitat but no sequence records",
    "Cells with EcM host habitat and >=1 sequence record",
    "Mean proportion of host spp. with sequence data (per cell)",
    "Median proportion of host spp. with sequence data (per cell)",
    "Max proportion of host spp. with sequence data (per cell)"
  ),
  value = c(
    length(prop_vals),
    sum(prop_vals == 0),
    sum(prop_vals > 0),
    round(mean(prop_vals), 3),
    round(median(prop_vals), 3),
    round(max(prop_vals), 3)
  )
)
readr::write_csv(raster_summary,
                 file.path(paths$out_eltonian, "eltonian_host_raster_summary.csv"))

# ---- A9. Bivariate maps (host richness x proportion with data) --------------
# Figure 4 has two panels, drawn the same way:
#   (a) higher-confidence host species only (host_confidence == "higher" in the
#       host list from 06; lower-confidence hosts are left out);
#   (b) all host species.
# Each 0.5-degree cell is classed on two axes, giving the 4 x 4 colour key:
#   - host richness: four classes at the quartiles of the mapped cells of BOTH
#     panels pooled (each cell counted once per panel), so that the two panels
#     share one set of classes and one legend;
#   - proportion of the cell's host species with root-derived EcM data: four
#     FIXED classes, 0-10%, 10-25%, 25-50% and 50-100%, the same in both panels.
#     Fixed classes keep the overall size of the shortfall visible (most cells
#     fall in the lowest two classes), which quantile classes would hide.
# (Chosen on 30 Nov 2026 after comparing trial versions; the previous figure
# was one all-hosts map with richness tertiles and proportion thirds.)

canada_albers <- sf::st_transform(canada_bound, crs_albers)

# Higher-confidence rasters, built from the same species stack as Step A7.
# zero_to_na = TRUE for richness follows the convention of richness_wgs84 (07):
# cells with no host habitat are NA. Data richness keeps 0 (habitat, no data).
host_list_tbl <- readr::read_csv(paths$host_species, show_col_types = FALSE)
hc_species    <- host_list_tbl$species[host_list_tbl$host_confidence == "higher"]
richness_hc_wgs84 <- sum_species_layers(species_stack, hc_species, zero_to_na = TRUE)
data_hc_wgs84     <- sum_species_layers(species_stack,
                                        intersect(em_species_with_data, hc_species),
                                        zero_to_na = FALSE)

# Number of host species with a mapped range in each panel (layers in the stack).
n_mapped_hc  <- sum(names(species_stack) %in% hc_species)
n_mapped_all <- sum(names(species_stack) %in% host_list_tbl$species)

# Colour key. Four corner colours from Joshua Stevens' blue-red bivariate
# scheme, chosen because they span a wide range of lightness, so that all 16
# classes stay distinguishable. Red and blue are placed so that the "hottest"
# colour marks the highest-priority cells (many host species, little data) and
# the "coolest" marks the lowest-priority cells (few host species, much data):
#   low richness, low proportion   #e8e8e8 (light grey)
#   high richness, low proportion  #c85a5a (red: highest priority)
#   low richness, high proportion  #64acbe (blue: lowest priority)
#   high richness, high proportion #574249 (dark brown-grey)
# (Red and blue swapped on 7 Dec 2026 at Jason's request.)
# The other 12 colours are blended evenly between the corners in CIE-Lab colour
# space (built so that equal numeric steps look roughly equally different).
# Names are "richness class-proportion class", e.g. "4-1".
n_cls <- 4
corner_lab <- colorspace::coords(as(colorspace::hex2RGB(
  c("#e8e8e8", "#c85a5a", "#64acbe", "#574249")), "LAB"))
bivar_colors <- unlist(lapply(1:n_cls, function(pc) {
  v <- (pc - 1) / (n_cls - 1)                       # position on proportion axis
  sapply(1:n_cls, function(rc) {
    u <- (rc - 1) / (n_cls - 1)                     # position on richness axis
    lab <- (1 - u) * (1 - v) * corner_lab[1, ] + u * (1 - v) * corner_lab[2, ] +
           (1 - u) * v       * corner_lab[3, ] + u * v       * corner_lab[4, ]
    colorspace::hex(colorspace::LAB(lab[1], lab[2], lab[3]), fixup = TRUE)
  }) |> stats::setNames(paste0(1:n_cls, "-", pc))
}))

# Fixed proportion classes (upper limits of the lower three). A value exactly
# on a limit goes in the lower class.
prop_limits <- c(0.10, 0.25, 0.50)

# prep_cells(): project one panel's rasters to the map projection, clip them to
# the Canada boundary, and return one row per mapped cell (richness > 0).
# The 0.5-deg BIEN grid carries cells outside Canada (ranges crossing into the
# contiguous US, and coarse cells straddling the border); this is a
# Canada-scoped figure, so those are masked out.
prep_cells <- function(richness_r, data_r) {
  prop_r <- terra::clamp(data_r / richness_r, lower = 0, upper = 1)
  rich_alb <- terra::project(richness_r, crs_albers, method = "near")
  data_alb <- terra::project(data_r,     crs_albers, method = "near")
  prop_alb <- terra::project(prop_r,     crs_albers, method = "bilinear")
  canada_v_b <- terra::vect(canada_albers)
  rich_alb   <- terra::mask(rich_alb, canada_v_b)
  data_alb   <- terra::mask(data_alb, canada_v_b)
  prop_alb   <- terra::mask(prop_alb, canada_v_b)
  as.data.frame(c(rich_alb, data_alb, prop_alb), xy = TRUE) |>
    stats::setNames(c("x", "y", "richness", "n_with_data", "proportion")) |>
    dplyr::filter(!is.na(richness), richness > 0) |>
    dplyr::mutate(proportion = dplyr::if_else(is.na(proportion), 0, proportion))
}

cells_hc  <- prep_cells(richness_hc_wgs84, data_hc_wgs84)
cells_all <- prep_cells(richness_wgs84,    data_richness_wgs84)

# Shared richness quartiles from the two panels pooled. The script stops if
# tied values make two limits equal, because the classes would then not be
# quartiles.
pooled_richness <- c(cells_hc$richness, cells_all$richness)
rich_q <- stats::quantile(pooled_richness, probs = (0:n_cls) / n_cls, names = FALSE)
if (any(duplicated(rich_q[2:n_cls])))
  stop("Tied richness quartiles: ", paste(rich_q, collapse = ", "), call. = FALSE)
rich_breaks <- c(-Inf, rich_q[2:n_cls], Inf)
prop_breaks <- c(-Inf, prop_limits, Inf)

rich_labels <- paste0(round(rich_q[1:n_cls]), "–", round(rich_q[2:(n_cls + 1)]))
prop_pct    <- round(100 * c(0, prop_limits, 1))
prop_labels <- paste0(prop_pct[1:n_cls], "–", prop_pct[2:(n_cls + 1)], "%")

# Legend: the 4 x 4 key, identical for both panels.
legend_df <- expand.grid(x = factor(1:n_cls), y = factor(1:n_cls)) |>
  dplyr::mutate(bi_class = paste0(as.integer(x), "-", as.integer(y)))
p_leg <- ggplot2::ggplot(legend_df, ggplot2::aes(x = x, y = y, fill = bi_class)) +
  ggplot2::geom_tile(colour = "white", linewidth = 1) +
  ggplot2::scale_fill_manual(values = bivar_colors, guide = "none") +
  ggplot2::scale_x_discrete(labels = rich_labels) +
  ggplot2::scale_y_discrete(labels = prop_labels) +
  ggplot2::labs(x = "Host richness", y = "Prop. with data") +
  ggplot2::coord_fixed() +
  ggplot2::theme_minimal(base_size = 8) +
  ggplot2::theme(panel.grid = ggplot2::element_blank(),
                 axis.text  = ggplot2::element_text(colour = "black"),
                 axis.title = ggplot2::element_text(colour = "black", size = 7))

# make_bivar_panel(): one map with the legend inset. bdf is a panel's cells
# from prep_cells(); bg sets the background colour (white for the manuscript,
# grey for the Figure 5 source version).
make_bivar_panel <- function(bdf, bg = "white") {
  bdf <- bdf |>
    dplyr::mutate(
      rich_class = as.integer(cut(richness,   breaks = rich_breaks, labels = 1:n_cls)),
      prop_class = as.integer(cut(proportion, breaks = prop_breaks, labels = 1:n_cls)),
      bi_class   = paste0(rich_class, "-", prop_class))
  ggplot2::ggplot() +
    ggplot2::geom_sf(data = canada_albers, fill = "grey95", colour = NA) +
    ggplot2::geom_raster(data = bdf, ggplot2::aes(x = x, y = y, fill = bi_class)) +
    ggplot2::geom_sf(data = canada_albers, fill = NA, colour = "grey40",
                     linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = bivar_colors, guide = "none") +
    ggplot2::coord_sf(crs = crs_albers) +
    ggplot2::theme_void() +
    ggplot2::theme(plot.background = ggplot2::element_rect(fill = bg, colour = NA)) +
    patchwork::inset_element(p_leg, left = 0.70, bottom = 0.58, right = 0.99, top = 0.90)
}

# Figure 4: the two panels stacked, (a) above (b), each labelled with its
# host set and the number of mapped host species.
fig4 <- patchwork::wrap_elements(make_bivar_panel(cells_hc)) /
  patchwork::wrap_elements(make_bivar_panel(cells_all)) +
  patchwork::plot_annotation(tag_levels = list(c(
    paste0("(a) Higher-confidence host species only (n = ", n_mapped_hc, " mapped)"),
    paste0("(b) All host species (n = ", n_mapped_all, " mapped)")))) &
  ggplot2::theme(plot.tag = ggplot2::element_text(size = 13, hjust = 0),
                 plot.tag.position = c(0.02, 0.98))

save_fig_formats(paths$fig_host_bivariate, fig4,
                 width = 10, height = 15, dpi = 300, bg = "white")

# Grey (#F2F2F2) version: source panel for the hand-assembled Figure 5
# schematic (see fig5_grey_bg in 00_setup.R); not used elsewhere. It is the
# all-hosts panel (b) alone, as a single map, with the same classes and key.
ggplot2::ggsave(paths$fig_host_bivariate_grey,
                make_bivar_panel(cells_all, bg = fig5_grey_bg),
                width = 10, height = 7.5, dpi = 300, bg = fig5_grey_bg)

# ---- Values for the documents ------------------------------------------------
# The Figure 4 caption reads these by key (see write_values() in 00_helpers.R).
prop_class_text <- paste0(paste(prop_labels[-n_cls], collapse = ", "), " and ",
                          prop_labels[n_cls])
write_values(dplyr::bind_rows(
  value_row("fig4_n_mapped_hc", "Figure 4a: higher-confidence host species with a mapped range",
            n_mapped_hc),
  value_row("fig4_n_mapped_all", "Figure 4b: all host species with a mapped range", n_mapped_all),
  value_row("fig4_prop_classes", "Figure 4: fixed proportion-with-data classes (for prose)",
            prop_class_text),
  value_row("fig4_rich_classes", "Figure 4: host richness classes, shared quartiles (for prose)",
            paste0(paste(rich_labels[-n_cls], collapse = ", "), " and ", rich_labels[n_cls]))
), "host_maps")
