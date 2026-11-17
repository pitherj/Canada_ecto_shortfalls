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
#   figures/Figure-04_host_bivariate_map.png      (paths$fig_host_bivariate)      -- white bg, used in manuscript
#   figures/Figure-04_host_bivariate_map_grey.png (paths$fig_host_bivariate_grey) -- #F2F2F2 bg, Figure 5 panel source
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

# Tree / non-tree host species subsets (used for bivariate maps)
em_canada_tree_species    <- host_tbl$species[host_tbl$growth_form %in% "tree"]
em_canada_nontree_species <- host_tbl$species[!host_tbl$growth_form %in% "tree"]
em_species_with_data_tree    <- em_species_with_data[em_species_with_data %in% em_canada_tree_species]
em_species_with_data_nontree <- em_species_with_data[em_species_with_data %in% em_canada_nontree_species]

# ---- A7. Load species stack and derive all richness rasters ------------------
# The per-species binary stack (one layer per host species, named by species)
# is produced by 07_host_range_rasters.R alongside bien_host_richness_0.5deg.tif.
# All subset richness rasters are derived by filtering layers + summing, with
# no range re-rasterization needed here.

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

# Tree-only richness (all tree host species)
richness_tree_wgs84 <- sum_species_layers(
  species_stack, em_canada_tree_species, zero_to_na = TRUE
)
names(richness_tree_wgs84) <- "richness"

# Tree-only data richness (tree host species in our EcM dataset)
data_richness_tree_wgs84 <- sum_species_layers(
  species_stack, em_species_with_data_tree, zero_to_na = FALSE
)
names(data_richness_tree_wgs84) <- "data_richness"

# Non-tree richness and data richness
richness_nontree_wgs84 <- sum_species_layers(
  species_stack, em_canada_nontree_species, zero_to_na = TRUE
)
names(richness_nontree_wgs84) <- "richness"

data_richness_nontree_wgs84 <- sum_species_layers(
  species_stack, em_species_with_data_nontree, zero_to_na = FALSE
)
names(data_richness_nontree_wgs84) <- "data_richness"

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

# ---- A9. Bivariate map (host richness x proportion with data) ----------------
# Two panels: (1) all EcM host species, (2) tree host species only.
# Breaks are computed independently for each panel so each uses its own tertiles.

canada_albers <- sf::st_transform(canada_bound, crs_albers)

bivar_colors <- c(
  "1-1" = "#e8e8e8", "2-1" = "#ace4e4", "3-1" = "#5ac8c8",
  "1-2" = "#dfb0d6", "2-2" = "#a5add3", "3-2" = "#5698b9",
  "1-3" = "#d272aa", "2-3" = "#ad6aad", "3-3" = "#7759a1"
)

# Helper: build one bivariate map panel + inset legend
# richness_r, data_r are WGS84 SpatRasters; title_label is a string; bg sets
# the panel/plot background colour (white for the manuscript version, grey
# for the Figure 5 schematic source version -- see build_bivariate_figure()).
make_bivar_panel <- function(richness_r, data_r, title_label, bg = "white") {

  prop_r <- terra::clamp(data_r / richness_r, lower = 0, upper = 1)
  names(prop_r) <- "proportion"

  rich_alb <- terra::project(richness_r, crs_albers, method = "near")
  data_alb <- terra::project(data_r,     crs_albers, method = "near")
  prop_alb <- terra::project(prop_r,     crs_albers, method = "bilinear")
  names(rich_alb) <- "richness"
  names(data_alb) <- "n_with_data"
  names(prop_alb) <- "proportion"

  # Clip to the Canada boundary (study-area restriction, not a projection fix).
  # The 0.5-deg BIEN host-richness grid carries ~565 richness > 0 cells outside
  # Canada (host ranges crossing into the contiguous US, plus half-cell straddle
  # of the coarse cells along the border). This is a Canada-scoped figure, so
  # those out-of-country cells are masked out.
  canada_v_b <- terra::vect(canada_albers)
  rich_alb   <- terra::mask(rich_alb, canada_v_b)
  data_alb   <- terra::mask(data_alb, canada_v_b)
  prop_alb   <- terra::mask(prop_alb, canada_v_b)

  # Breaks computed from this panel's values only
  rv <- terra::values(rich_alb)
  rv <- rv[!is.na(rv) & rv > 0]
  rich_breaks <- c(-Inf, stats::quantile(rv, probs = c(1/3, 2/3), names = FALSE), Inf)
  prop_breaks <- c(-Inf, 1/3, 2/3, Inf)

  bdf <- as.data.frame(c(rich_alb, data_alb, prop_alb), xy = TRUE) |>
    stats::setNames(c("x", "y", "richness", "n_with_data", "proportion")) |>
    dplyr::filter(!is.na(richness), richness > 0) |>
    dplyr::mutate(
      proportion = dplyr::if_else(is.na(proportion), 0, proportion),
      rich_class = as.integer(cut(richness,   breaks = rich_breaks, labels = 1:3)),
      prop_class = as.integer(cut(proportion, breaks = prop_breaks, labels = 1:3)),
      bi_class   = paste0(rich_class, "-", prop_class)
    )

  rich_q      <- round(stats::quantile(rv, probs = c(0, 1/3, 2/3, 1), names = FALSE))
  rich_labels <- paste0(rich_q[1:3], "\u2013", rich_q[2:4])
  prop_labels <- c("0\u201333%", "33\u201367%", "67\u2013100%")

  legend_df <- expand.grid(x = factor(1:3), y = factor(1:3)) |>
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

  p_map <- ggplot2::ggplot() +
    ggplot2::geom_sf(data = canada_albers, fill = "grey95", colour = NA) +
    ggplot2::geom_raster(data = bdf, ggplot2::aes(x = x, y = y, fill = bi_class)) +
    ggplot2::geom_sf(data = canada_albers, fill = NA, colour = "grey40",
                     linewidth = 0.3) +
    ggplot2::scale_fill_manual(values = bivar_colors, guide = "none") +
    ggplot2::coord_sf(crs = crs_albers) +
    ggplot2::labs(title = title_label) +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.title      = ggplot2::element_text(size = 10, face = "bold", hjust = 0.5),
      plot.background = ggplot2::element_rect(fill = bg, colour = NA)
    ) +
    patchwork::inset_element(p_leg,
                             left = 0.72, bottom = 0.62, right = 0.99, top = 0.87)
  p_map
}

# build_bivariate_figure(bg) assembles the two-panel (non-tree / tree)
# composite at the given background colour.
build_bivariate_figure <- function(bg) {
  p_all  <- make_bivar_panel(richness_nontree_wgs84, data_richness_nontree_wgs84,
                             "Non-tree EcM host species", bg = bg)
  p_tree <- make_bivar_panel(richness_tree_wgs84, data_richness_tree_wgs84,
                             "Tree EcM host species", bg = bg)

  (p_all / p_tree) +
    patchwork::plot_layout(ncol = 1) +
    patchwork::plot_annotation(
      theme = ggplot2::theme(plot.background = ggplot2::element_rect(fill = bg, colour = NA))
    )
}

save_fig_formats(paths$fig_host_bivariate, build_bivariate_figure("white"),
                 width = 10, height = 14, dpi = 300, bg = "white")

# Grey (#F2F2F2) version: source panel for the hand-assembled Figure 5
# schematic (see fig5_grey_bg in 00_setup.R); not used elsewhere.
ggplot2::ggsave(paths$fig_host_bivariate_grey, build_bivariate_figure(fig5_grey_bg),
                width = 10, height = 14, dpi = 300, bg = fig5_grey_bg)
