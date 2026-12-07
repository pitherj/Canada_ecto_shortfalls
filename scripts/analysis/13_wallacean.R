# =============================================================================
# 13_wallacean.R  —  Wallacean shortfall: geographic sampling coverage
# =============================================================================
# PURPOSE
#   How widely across Canada have EcM fungi been sampled, and from how many
#   locations is each taxon known? Few locations per taxon, and many taxa
#   known from a single location, indicate the Wallacean shortfall.
#   Run for three datasets, for comparison:
#     GlobalFungi  GlobalFungi records with coordinates inside Canada
#     GenBank      GenBank records with coordinates inside Canada
#                  (coord_in_canada == TRUE)
#     Combined     both, deduplicated on (sh_code, genus, species, lat, lon) so
#                  co-located records from the two sources count once
#   Also computes, for the GlobalFungi-only occupancy analyses, how many
#   30 arc-second grid cells worldwide each Canadian taxon occupies (Step 5).
#
# INPUTS
#   emf (04); the global GlobalFungi SH abundance matrix (~13 GB, data_raw);
#   paths$unite_taxonomy (02)
#
# OUTPUTS (data_derived/wallacean/)
#   wallacean_location_summary.csv     — unique location counts (3 datasets)
#   wallacean_sampling_intensity.csv   — locations-per-taxon stats (3 datasets)
#   wallacean_locs_per_sh.csv          — per-SH location counts (dataset col)
#   wallacean_locs_per_genus.csv       — per-genus location counts (dataset col)
#   wallacean_locs_per_species.csv     — per-species location counts (dataset col)
#   wallacean_global_gf_locs_per_species.csv — global GF grid-cell occupancy per
#                                       named species (30 arc-second cells), for
#                                       the GlobalFungi-only occupancy analyses
#                                       (Figure 2 and Table 3 of the manuscript)
#   wallacean_global_gf_locs_per_sh.csv — global GF grid-cell occupancy per SH
#                                       code (named + unnamed), for the same
#                                       analyses.
#
#   Both global-occupancy files are produced by a single Step 5, which reads
#   the full ~13 GB global SH abundance matrix once (not the smaller species
#   matrix) and is long-running — run separately on demand (same pattern as
#   the Table S1 global comparator stages). Species-level occupancy is
#   derived from our own UNITE SH-code taxonomy (paths$unite_taxonomy), not
#   from GlobalFungi's bundled species-level abundance matrix — see the Step 5
#   header comment below for why.
#
# MANUSCRIPT ITEMS IT FEEDS
#   Table 3, Figure 2, in-text Wallacean results. (The sampling maps come
#   from 20 and 25.)
#
# RE-RUN WHEN
#   The EcM dataset (04) changes.
# =============================================================================

source(here::here("scripts", "00_setup.R"))

# ---- Files this script writes -------------------------------------------------
# Listed so that run_all.R can delete them before rerunning this step when
# it is forced (ECM_FORCE; see run_all.R). Paths are relative to the project
# root. Nothing in data_raw/ is ever listed here.
OUTPUTS <- c(
  "data_derived/tables/table_2.csv",
  "data_derived/tables/table_3.csv",
  "data_derived/values/wallacean_values.csv",
  "data_derived/wallacean/wallacean_cells_per_sh.csv",
  "data_derived/wallacean/wallacean_cells_per_species.csv",
  "data_derived/wallacean/wallacean_global_gf_locs_per_sh.csv",
  "data_derived/wallacean/wallacean_global_gf_locs_per_species.csv",
  "data_derived/wallacean/wallacean_location_summary.csv",
  "data_derived/wallacean/wallacean_locs_per_genus.csv",
  "data_derived/wallacean/wallacean_locs_per_sh.csv",
  "data_derived/wallacean/wallacean_locs_per_species.csv",
  "data_derived/wallacean/wallacean_sampling_intensity.csv",
  "figures/Figure-02_wallacean_occupancy.jpg",
  "figures/Figure-02_wallacean_occupancy.png",
  "figures/Figure-02_wallacean_occupancy.tif"
)

# ---- 0. Build three analysis datasets ---------------------------------------

gf <- dplyr::filter(emf, source == "GlobalFungi", coord_in_canada == TRUE)

# GenBank: same filter — coord_in_canada == TRUE ensures coordinates were
# validated within the GADM Canada boundary at dataset assembly.
gb_geo <- dplyr::filter(emf, source == "GenBank", coord_in_canada == TRUE)

combined <- dplyr::bind_rows(
  dplyr::select(gf,     sh_code, genus, species, lat, lon),
  dplyr::select(gb_geo, sh_code, genus, species, lat, lon)
) |> dplyr::distinct()

n_gb_total     <- sum(emf$source == "GenBank")

datasets      <- list(GlobalFungi = gf, GenBank = gb_geo, Combined = combined)
dataset_names <- names(datasets)

# ---- 1. Unique sampling locations -------------------------------------------

location_summary <- dplyr::bind_rows(lapply(dataset_names, function(nm) {
  d <- datasets[[nm]]
  tibble::tibble(
    dataset  = nm,
    n_records_with_coords = nrow(d),
    n_unique_locations    = dplyr::n_distinct(d$lat, d$lon)
  )
}))

readr::write_csv(location_summary,
                 file.path(paths$out_wallacean, "wallacean_location_summary.csv"))

# ---- 2. Locations per taxon -------------------------------------------------

# Helper: distinct (taxon, lat, lon) → count of unique locations per taxon
count_locs_per_taxon <- function(df, taxon_col) {
  df |>
    dplyr::filter(!is.na(.data[[taxon_col]])) |>
    dplyr::distinct(.data[[taxon_col]], lat, lon) |>
    dplyr::count(.data[[taxon_col]], name = "n_locations") |>
    dplyr::arrange(dplyr::desc(n_locations))
}

summarise_locs <- function(df, level_name) {
  tibble::tibble(
    taxonomic_level     = level_name,
    n_taxa              = nrow(df),
    mean_locs           = round(mean(df$n_locations), 2),
    median_locs         = median(df$n_locations),
    max_locs            = max(df$n_locations),
    min_locs            = min(df$n_locations),
    n_single_location   = sum(df$n_locations == 1L),
    pct_single_location = round(100 * mean(df$n_locations == 1L), 1)
  )
}

all_sh      <- list()
all_genus   <- list()
all_species <- list()
intensity   <- list()

for (nm in dataset_names) {
  d  <- datasets[[nm]]
  sh <- count_locs_per_taxon(d, "sh_code")
  gn <- count_locs_per_taxon(d, "genus")
  sp <- count_locs_per_taxon(
    dplyr::filter(d, !is.na(species), !grepl("_sp$", species)), "species"
  )

  all_sh[[nm]]    <- dplyr::mutate(sh, dataset = nm)
  all_genus[[nm]] <- dplyr::mutate(gn, dataset = nm)
  all_species[[nm]] <- dplyr::mutate(sp, dataset = nm)

  intensity[[nm]] <- dplyr::bind_rows(
    summarise_locs(sh, "SH code"),
    summarise_locs(gn, "Genus"),
    summarise_locs(sp, "Species")
  ) |>
    dplyr::mutate(dataset = nm) |>
    dplyr::relocate(dataset)
}

locs_sh      <- dplyr::bind_rows(all_sh)
locs_genus   <- dplyr::bind_rows(all_genus)
locs_species <- dplyr::bind_rows(all_species)
sampling_intensity <- dplyr::bind_rows(intensity)

readr::write_csv(locs_sh,
                 file.path(paths$out_wallacean, "wallacean_locs_per_sh.csv"))
readr::write_csv(locs_genus,
                 file.path(paths$out_wallacean, "wallacean_locs_per_genus.csv"))
readr::write_csv(locs_species,
                 file.path(paths$out_wallacean, "wallacean_locs_per_species.csv"))
readr::write_csv(sampling_intensity,
                 file.path(paths$out_wallacean, "wallacean_sampling_intensity.csv"))

# ---- 2b. Occupied 30 arc-second cells per taxon in Canada (GlobalFungi) ------
# Occupancy at the same grain as the worldwide comparison (Step 5): distinct
# 30 arc-second grid cells (~1 km^2) per SH code and per named species. These
# counts feed Table 3, the "fewer than 30" sentence, the Abstract and Figure 2,
# so Canadian and worldwide occupancy are counted the same way. (The per-taxon
# location tables above still count distinct coordinates.)
gf_can <- emf |>
  dplyr::filter(source == "GlobalFungi", coord_in_canada == TRUE,
                !is.na(lat), !is.na(lon)) |>
  dplyr::mutate(grid_lat = snap_30arcsec(lat), grid_lon = snap_30arcsec(lon))

occ_sh_canada <- gf_can |>
  dplyr::distinct(sh_code, grid_lat, grid_lon) |>
  dplyr::count(sh_code, name = "n_canada")
occ_sp_canada <- gf_can |>
  dplyr::filter(!is.na(species), !grepl("_sp$", species)) |>
  dplyr::distinct(species, grid_lat, grid_lon) |>
  dplyr::count(species, name = "n_canada")

readr::write_csv(occ_sh_canada, file.path(paths$out_wallacean, "wallacean_cells_per_sh.csv"))
readr::write_csv(occ_sp_canada, file.path(paths$out_wallacean, "wallacean_cells_per_species.csv"))

# ---- 5. Global GF locations per Canadian SH code and named species ----------
#
# The named-species -> SH-code crosswalk is derived from our own pinned UNITE
# lookup table (`paths$unite_taxonomy`, Step 5b), not from GlobalFungi's
# bundled species columns, so that GlobalFungi and GenBank SH codes are
# interpreted against an identical reference — the same invariant every other
# taxonomy join in this pipeline relies on (see the SH-build-mismatch
# discussion in 02_globalfungi_canada.R).
#
# The SH-level matrix is then queried ONCE (Step 5c) for the union of:
#   (a) Canadian SH codes (Step 5a) — at least one georeferenced Canadian
#       record (combined GlobalFungi + GenBank); an SH code with none can
#       never contribute a non-zero count to a Canada-side location tally.
#   (b) every globally-known SH code carrying a named Canadian species'
#       UNITE epithet (Step 5b) — NOT restricted to SH codes actually
#       detected in Canada, because a species' global range can include
#       SH-code variants we never sampled here; restricting to Canada-
#       detected codes would understate global occupancy.
# Both outputs come from a single pass over the ~13 GB SH-level matrix.
#
# Outputs:
#   data_derived/wallacean/wallacean_global_gf_locs_per_species.csv
#     species       — UNITE species epithet (underscores, matching emf$species)
#     n_locs_global — distinct 30 arc-second grid cells (~1 km²) globally,
#                     unioned across all of that species' SH-code variants
#   data_derived/wallacean/wallacean_global_gf_locs_per_sh.csv
#     sh_code       — UNITE SH code (named + unnamed; e.g. "SH0969952.10FU")
#     n_locs_global — distinct 30 arc-second grid cells globally
#
# This step reads ~2,000-3,000 columns x ~hundreds of thousands of samples in
# the global SH matrix. fread must scan every byte of the ~13 GB file
# regardless of column selection, so this is long-running — guarded by the
# same sentinel-file pattern as every other expensive step in this pipeline,
# and intended to be run once, on demand, rather than as part of routine
# pipeline re-runs (consistent with the "run separately by the user" pattern
# already used for the Table S1 global comparator stages; see
# scripts/15_wallacean_global_comparator.R). Because both output files are
# produced from a single shared read, the sentinel guard regenerates both
# together if either is missing.

out_global_gf_sp <- file.path(paths$out_wallacean,
                               "wallacean_global_gf_locs_per_species.csv")
out_global_gf_sh <- file.path(paths$out_wallacean,
                               "wallacean_global_gf_locs_per_sh.csv")

if (!file.exists(out_global_gf_sp) || file.size(out_global_gf_sp) == 0L ||
    !file.exists(out_global_gf_sh) || file.size(out_global_gf_sh) == 0L) {

  # -- 5a. Per-SH-code population: Canadian SH codes (named + unnamed) with
  # >= 1 georeferenced Canadian record. See the header comment above for why
  # this population is restricted to coord_in_canada == TRUE.
  canada_sh <- emf |>
    dplyr::filter(!is.na(sh_code), coord_in_canada == TRUE) |>
    dplyr::distinct(sh_code) |>
    dplyr::pull(sh_code)

  # -- 5b. Per-species crosswalk: every named Canadian species mapped to ALL
  # globally-known SH codes carrying that UNITE species epithet, read from
  # our own UNITE lookup (built in 02_globalfungi_canada.R Step 1) rather than from GlobalFungi's
  # bundled species table. sh_code is unique per row in this lookup (one
  # representative sequence per SH), so this is a clean many-to-one join key.
  named_species <- emf |>
    dplyr::filter(!is.na(species), !grepl("_sp$", species)) |>
    dplyr::distinct(species) |>
    dplyr::pull(species)

  unite_lookup <- readr::read_csv(paths$unite_taxonomy, show_col_types = FALSE)
  species_sh_xwalk <- unite_lookup |>
    dplyr::filter(species %in% named_species) |>
    dplyr::distinct(species, sh_code)

  # -- 5c. Single column-selective read of the global SH abundance matrix ----
  target_sh <- union(canada_sh, species_sh_xwalk$sh_code)

  sh_header <- data.table::fread(
    paths$gf_sh_abundance, nrows = 0L, sep = "\t"
  )
  gf_sh_col_names <- names(sh_header)

  matched_sh   <- intersect(target_sh, gf_sh_col_names)
  unmatched_sh <- setdiff(target_sh, gf_sh_col_names)

  if (length(matched_sh) == 0L) {
    stop("No SH codes matched GF SH matrix column names — check sh_code formatting.")
  }

  # Read only the relevant columns from the ~13 GB SH abundance matrix, via the
  # awk-streaming helper in 00_setup.R (avoids fread()'s 2^31-byte string limit).
  sh_mat <- read_big_tsv_subset(paths$gf_sh_abundance, c("sample_ID", matched_sh))

  # Pivot to long; keep only presence rows.
  sh_long <- data.table::melt(
    sh_mat,
    id.vars         = "sample_ID",
    variable.name   = "sh_code",
    value.name      = "abundance",
    variable.factor = FALSE
  )
  sh_long <- sh_long[abundance > 0L, .(sample_ID, sh_code)]

  # Load GF metadata; apply the same quality filters used throughout.
  gf_meta_all <- data.table::fread(
    paths$gf_metadata,
    sep    = "\t",
    select = c("sample_ID", "latitude", "longitude",
               "barcoding_region", "manipulated", "sample_type")
  )
  gf_meta_filt <- gf_meta_all[
    barcoding_region %in% c("ITS2", "ITSboth") &
    manipulated == "NO" &
    sample_type %in% GF_SAMPLE_TYPES_KEPT &
    !is.na(latitude) & !is.na(longitude)
  ]

  # Join presence records to filtered metadata.
  sh_geo <- merge(
    sh_long, gf_meta_filt[, .(sample_ID, latitude, longitude)],
    by = "sample_ID", all = FALSE
  )

  # 30 arc-second grid cell key (~1 km²), via the shared snap_30arcsec()
  # helper from 00_setup.R — consistent with the grid used in the SI Rmd's
  # SDM sufficiency tables.
  sh_geo[, grid_key := paste(snap_30arcsec(latitude), snap_30arcsec(longitude))]

  # -- 5d. Per-SH-code output -------------------------------------------------
  global_locs_sh <- sh_geo[
    sh_code %in% canada_sh,
    .(n_locs_global = data.table::uniqueN(grid_key)),
    by = sh_code
  ]
  data.table::setorder(global_locs_sh, -n_locs_global)

  # Include Canadian SH codes with no match in the GF SH matrix, or matched
  # but with zero presence records after quality filtering (n_locs_global = 0).
  zero_sh <- tibble::tibble(
    sh_code       = setdiff(canada_sh, global_locs_sh$sh_code),
    n_locs_global = 0L
  )
  global_locs_sh_full <- dplyr::bind_rows(as.data.frame(global_locs_sh), zero_sh) |>
    dplyr::arrange(dplyr::desc(n_locs_global))

  readr::write_csv(global_locs_sh_full, out_global_gf_sh)

  # -- 5e. Per-species output -------------------------------------------------
  # Attach species labels via the crosswalk BEFORE de-duplicating grid cells,
  # so that two different SH-code variants of the same species detected at
  # the same physical location count as one location, not two. sh_code is
  # unique per row in species_sh_xwalk, so this is a many-to-one join (one
  # species label per presence record); no cartesian expansion risk.
  sp_geo <- merge(sh_geo, species_sh_xwalk, by = "sh_code", all = FALSE)
  global_locs_sp <- sp_geo[
    ,
    .(n_locs_global = data.table::uniqueN(grid_key)),
    by = species
  ]
  data.table::setorder(global_locs_sp, -n_locs_global)

  # Include named species with no matched SH code present in the GF SH
  # matrix, or matched but with zero presence records (n_locs_global = 0).
  zero_sp <- tibble::tibble(
    species       = setdiff(named_species, global_locs_sp$species),
    n_locs_global = 0L
  )
  global_locs_sp_full <- dplyr::bind_rows(as.data.frame(global_locs_sp), zero_sp) |>
    dplyr::arrange(dplyr::desc(n_locs_global))

  readr::write_csv(global_locs_sp_full, out_global_gf_sp)

}

# =============================================================================
# Figure 2 — grid-cell occupancy histograms (GlobalFungi only)
# =============================================================================
# Four panels: named species and SH codes, each at Canada and global scope.
# Occupancy = number of distinct 30 arc-second grid cells (~1 km^2) a taxon
# occupies. Requires the global occupancy CSVs written in Step 5 above.
# =============================================================================
# Redrawn on every run (it takes seconds), so it always matches the data.
if (file.exists(out_global_gf_sp) && file.exists(out_global_gf_sh)) {

  library(patchwork)   # provides the | and / plot-composition operators

  # Canada-scope occupancy: occ_sh_canada and occ_sp_canada (Step 2b)

  # Global-scope occupancy: pre-computed per taxon in Step 5
  global_sp <- readr::read_csv(out_global_gf_sp, show_col_types = FALSE)
  global_sh <- readr::read_csv(out_global_gf_sh, show_col_types = FALSE)

  occ_sp <- occ_sp_canada |>
    dplyr::left_join(global_sp, by = "species") |>
    dplyr::mutate(n_global = tidyr::replace_na(n_locs_global, 0L))
  occ_sh <- occ_sh_canada |>
    dplyr::left_join(global_sh, by = "sh_code") |>
    dplyr::mutate(n_global = tidyr::replace_na(n_locs_global, 0L))

  make_occ_hist <- function(values, xlab, ylab, title) {
    ggplot2::ggplot(tibble::tibble(v = values), ggplot2::aes(x = v)) +
      ggplot2::geom_histogram(bins = 40, fill = "#4393C3", colour = "white",
                              linewidth = 0.2) +
      ggplot2::labs(x = xlab, y = ylab, title = title) +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 12, face = "bold"),
                     panel.grid.minor = ggplot2::element_blank())
  }
  xlab_can  <- "No. 30 arc-second grid cells occupied in Canada"
  xlab_glob <- "No. 30 arc-second grid cells occupied globally"

  fig2 <- (make_occ_hist(occ_sp$n_canada, xlab_can,  "Number of species",  "(a) Named species — Canada") |
           make_occ_hist(occ_sh$n_canada, xlab_can,  "Number of SH codes", "(b) SH codes — Canada")) /
          (make_occ_hist(occ_sp$n_global, xlab_glob, "Number of species",  "(c) Named species — global") |
           make_occ_hist(occ_sh$n_global, xlab_glob, "Number of SH codes", "(d) SH codes — global"))

  save_fig_formats(paths$fig_wallacean_occ, fig2, width = 11, height = 8, dpi = 300)
}


# =============================================================================
# Values for the documents
# =============================================================================
# Sampling locations, the Abstract's sampling intensity, Table 2 and Table 3.
# The manuscript and SM1 read these by key (see write_values() in 00_helpers.R);
# they compute nothing themselves.
dv_wall_loc <- readr::read_csv(file.path(paths$out_wallacean, "wallacean_location_summary.csv"),
                               show_col_types = FALSE)
dv_wall <- readr::read_csv(file.path(paths$out_wallacean, "wallacean_sampling_intensity.csv"),
                           show_col_types = FALSE)
dv_loc <- function(ds, col = "n_unique_locations") dv_wall_loc[[col]][dv_wall_loc$dataset == ds][1]
dv_wv  <- function(ds, level, col) dv_wall[[col]][dv_wall$dataset == ds & dv_wall$taxonomic_level == level][1]

# Table 3: occupancy of GlobalFungi-only georeferenced Canadian taxa. For each
# taxonomic level, the quartiles of occupied 30-arc-second cells and the taxa
# with fewer than 30, within Canada and across the worldwide GlobalFungi v5
# dataset. Taxa absent from the global lookup are treated as < 30 (they occur
# only in Canadian records).
# Canadian occupancy is counted in 30 arc-second cells (Step 2b), the same
# grain as the worldwide counts, so a taxon can never occupy more cells in
# Canada than worldwide; the run stops if one does.
dv_occ <- function(can, glob, key) {
  gmap <- stats::setNames(glob$n_locs_global, glob[[key]])
  q    <- stats::quantile(can$n_canada, c(.25, .5, .75), names = FALSE)
  gl   <- dplyr::coalesce(unname(gmap[can[[key]]]), 0L)
  if (any(can$n_canada > gl))
    stop(sum(can$n_canada > gl), " taxa occupy more 30 arc-second cells in Canada than ",
         "worldwide (by ", key, "); the Canadian and worldwide counts must use the same grain.",
         call. = FALSE)
  tibble::tibble(n = nrow(can), q1 = q[1], med = q[2], q3 = q[3],
                 mx = max(can$n_canada), lt_can = sum(can$n_canada < 30),
                 lt_glob = sum(gl < 30))
}
dv_rd <- function(f) readr::read_csv(file.path(paths$out_wallacean, f), show_col_types = FALSE)
dv_occ_sh <- dv_occ(dv_rd("wallacean_cells_per_sh.csv"), dv_rd("wallacean_global_gf_locs_per_sh.csv"), "sh_code")
dv_occ_sp <- dv_occ(dv_rd("wallacean_cells_per_species.csv"), dv_rd("wallacean_global_gf_locs_per_species.csv"), "species")
dv_t3 <- dplyr::bind_rows(dplyr::mutate(dv_occ_sp, level = "species"),
                          dplyr::mutate(dv_occ_sh, level = "sh_code")) |>
  dplyr::mutate(pct_lt_can = 100 * lt_can / n, pct_lt_glob = 100 * lt_glob / n) |>
  dplyr::relocate(level)
write_table(dv_t3, "table_3")

# Table 2: the Canadian GenBank dataset
dv_linn <- readr::read_csv(file.path(paths$out_linnean, "linnean_summary.csv"), show_col_types = FALSE)
dv_lv <- function(m) dv_linn$value[dv_linn$metric == m][1]
dv_gb <- dplyr::filter(emf, source == "GenBank")
dv_named_ok <- function(x) !is.na(x) & x != "" & !grepl("_sp$", x)
write_table(tibble::tibble(
  row = c("records", "records_with_coordinates", "sh_codes", "sh_codes_named",
          "genera", "named_species", "locations"),
  value = c(dv_lv("GenBank: total EcM sequence records"),
            dv_loc("GenBank", "n_records_with_coords"),
            dv_lv("GenBank: unique SH codes (Canadian dataset)"),
            dv_lv("GenBank: SH codes with species-level UNITE name"),
            dplyr::n_distinct(dv_gb$genus[dv_gb$genus != "" & !is.na(dv_gb$genus)]),
            dplyr::n_distinct(dv_gb$species[dv_named_ok(dv_gb$species)]),
            dv_loc("GenBank"))), "table_2")

write_values(dplyr::bind_rows(
  value_row("locations_globalfungi", "Unique sampling locations: GlobalFungi", dv_loc("GlobalFungi")),
  value_row("locations_genbank", "Unique sampling locations: GenBank", dv_loc("GenBank")),
  value_row("locations_combined", "Unique sampling locations: combined", dv_loc("Combined")),
  value_row("wall_species_n", "GlobalFungi named species with georeferenced records",
            dv_wv("GlobalFungi", "Species", "n_taxa")),
  value_row("wall_species_median_locations", "Median sampling locations per GlobalFungi named species",
            dv_wv("GlobalFungi", "Species", "median_locs")),
  value_row("wall_species_median_cells",
            "Median 30 arc-second cells occupied in Canada per GlobalFungi named species", dv_occ_sp$med),
  value_row("occ_sp_n", "Table 3: GlobalFungi named species", dv_occ_sp$n),
  value_row("occ_sh_n", "Table 3: GlobalFungi SH codes", dv_occ_sh$n),
  value_row("occ_sh_lt30_canada", "SH codes in fewer than 30 cells in Canada", dv_occ_sh$lt_can),
  value_row("occ_sh_lt30_world", "SH codes in fewer than 30 cells worldwide", dv_occ_sh$lt_glob),
  value_row("occ_sh_lt30_canada_pct", "% of SH codes in fewer than 30 cells in Canada",
            100 * dv_occ_sh$lt_can / dv_occ_sh$n),
  value_row("occ_sh_lt30_world_pct", "% of SH codes in fewer than 30 cells worldwide",
            100 * dv_occ_sh$lt_glob / dv_occ_sh$n)
), "wallacean")
