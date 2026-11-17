# =============================================================================
# 26_sensitivity_read_threshold.R  —  How much do the headline numbers depend
#                                     on single-read GlobalFungi detections?
# =============================================================================
# PURPOSE
#   Every GlobalFungi detection in the dataset is one fungus (SH code) found
#   in one sample, with a read count (`abundance`). The main analyses count a
#   detection however few reads it has, so a fungus seen as a single read in a
#   single sample counts as fully as one seen thousands of times. A single read
#   can be a sequencing or bioinformatic artefact, so a reader may ask how much
#   the headline numbers rest on such detections.
#
#   This script recomputes the main headline numbers three times, keeping only
#   GlobalFungi detections with at least 1, 2 or 5 reads. A threshold of 1 is
#   the dataset as analysed, so those numbers must equal the ones reported in
#   the manuscript; the script stops if any does not. GenBank records are kept
#   at every threshold: each is one sequence, so a read threshold does not
#   apply to them.
#
#   Numbers recomputed (with the script that reports each in the manuscript):
#     Linnean (10): unique SH codes; SH codes with a species-level name, and
#       their share; unique named species; unique EcM genera.
#     Wallacean (13): GlobalFungi SH codes and named species with Canadian
#       coordinates; median 30 arc-second cells occupied in Canada per named
#       species; SH codes occupying fewer than 30 cells in Canada, and their
#       share. (The worldwide comparison in Table 3 is not recomputed: it comes
#       from a scan of the full 13 GB GlobalFungi matrix in 13.)
#     Eltonian (21): native host species named by root-derived evidence, and
#       host species without it, for all hosts and for higher-confidence hosts.
#
# INPUTS
#   emf (04, loaded by 00_setup.R)
#   data_derived/eltonian/eltonian_host_matching.csv (21; carries record_id and
#     abundance for each root-derived record)
#   data_derived/ecm_native_canada_host_species.csv (06)
#   data_derived/values/*.csv (10, 13, 21) — the published numbers that the
#     threshold-1 column must reproduce
#
# OUTPUTS
#   data_derived/tables/table_read_threshold.csv — one row per number, one
#     column per threshold (SM1 table)
#   data_derived/values/read_threshold_values.csv — the numbers the main-text
#     sentence quotes
#
# MANUSCRIPT ITEMS IT FEEDS
#   SM1 read-threshold table; one sentence in the main text (Part C, task C1).
#
# RE-RUN WHEN
#   04, 06, 10, 13 or 21 are re-run. Runtime: seconds.
# =============================================================================

source(here::here("scripts", "00_setup.R"))

# ---- Files this script writes -------------------------------------------------
# Listed so that run_all.R can delete them before rerunning this step when
# it is forced (ECM_FORCE; see run_all.R). Nothing in data_raw/ is listed.
OUTPUTS <- c(
  "data_derived/tables/table_read_threshold.csv",
  "data_derived/values/read_threshold_values.csv"
)

# The read thresholds compared. 1 = every detection (the analysis as reported).
THRESHOLDS <- c(1L, 2L, 5L)

# ---- Inputs --------------------------------------------------------------------
host_tbl <- readr::read_csv(paths$host_species, show_col_types = FALSE)
host_hc  <- host_tbl$species[host_tbl$host_confidence == "higher"]
host_matching <- readr::read_csv(paths$eltonian_host_matching, show_col_types = FALSE)

# A species-level fungal name: present and not an unresolved "_sp" entry.
is_named <- function(x) !is.na(x) & !grepl("_sp$", x)

# A species-level plant name: two words, the second not "sp." or similar, and
# the first not "unidentified". Same test as the Table S2 values block in 21.
is_species_level <- function(x) {
  toks <- strsplit(x, " ", fixed = TRUE)
  vapply(toks, function(p) length(p) == 2L &&
    !grepl("^(sp\\.?|spp\\.?|cf\\.?|aff\\.?|indet\\.?)$", p[2], ignore.case = TRUE) &&
    !grepl("^(unidentified|indet|unknown)$", p[1], ignore.case = TRUE), logical(1))
}

# ---- The numbers, for one threshold ----------------------------------------------
# keep_record() keeps every GenBank row (abundance is NA there) and the
# GlobalFungi rows with at least `t` reads. Each block below repeats the
# definition used by the script named, applied to the reduced data.
keep_record <- function(source, abundance, t) {
  source == "GenBank" | (!is.na(abundance) & abundance >= t)
}

headline_numbers <- function(t) {
  d <- dplyr::filter(emf, keep_record(source, abundance, t))

  # Linnean (10, Steps 1 and 4c)
  sh_total <- dplyr::n_distinct(d$sh_code, na.rm = TRUE)
  sh_named <- dplyr::n_distinct(d$sh_code[is_named(d$species) & !is.na(d$sh_code)])
  sp_named <- dplyr::n_distinct(d$species[is_named(d$species)])
  genera   <- dplyr::n_distinct(d$genus, na.rm = TRUE)

  # Wallacean (13, Step 2b): GlobalFungi records inside Canada, in 30
  # arc-second cells
  gf_can <- d |>
    dplyr::filter(source == "GlobalFungi", coord_in_canada == TRUE,
                  !is.na(lat), !is.na(lon)) |>
    dplyr::mutate(grid_lat = snap_30arcsec(lat), grid_lon = snap_30arcsec(lon))
  cells_sh <- gf_can |>
    dplyr::distinct(sh_code, grid_lat, grid_lon) |>
    dplyr::count(sh_code, name = "n_canada")
  cells_sp <- gf_can |>
    dplyr::filter(is_named(species)) |>
    dplyr::distinct(species, grid_lat, grid_lon) |>
    dplyr::count(species, name = "n_canada")

  # Eltonian (21, values block): host species named in a root-derived record
  root <- dplyr::filter(host_matching,
                        keep_record(ifelse(startsWith(record_id, "GB:"), "GenBank", "GlobalFungi"),
                                    abundance, t))
  root_names <- unique(root$host_clean[!is.na(root$host_clean)])
  root_names <- root_names[is_species_level(root_names)]
  hosts_root    <- length(intersect(host_tbl$species, root_names))
  hosts_root_hc <- length(intersect(host_hc, root_names))

  tibble::tribble(
    ~key,                        ~shortfall,  ~label,                                                        ~value,
    "gf_detections",             "Data",      "GlobalFungi detections (sample x SH code) kept",              sum(d$source == "GlobalFungi"),
    "sh_total",                  "Linnean",   "Unique SH codes",                                             sh_total,
    "sh_named",                  "Linnean",   "SH codes with a species-level name",                          sh_named,
    "sh_pct_named",              "Linnean",   "% of SH codes with a species-level name",                     100 * sh_named / sh_total,
    "sp_named",                  "Linnean",   "Unique named species",                                        sp_named,
    "ecm_genera",                "Linnean",   "Unique EcM genera",                                           genera,
    "occ_sh_n",                  "Wallacean", "GlobalFungi SH codes with Canadian coordinates",              nrow(cells_sh),
    "wall_species_n",            "Wallacean", "GlobalFungi named species with Canadian coordinates",         nrow(cells_sp),
    "wall_species_median_cells", "Wallacean", "Median 30 arc-second cells in Canada per named species",      stats::median(cells_sp$n_canada),
    "occ_sh_lt30_canada",        "Wallacean", "SH codes in fewer than 30 cells in Canada",                   sum(cells_sh$n_canada < 30),
    "occ_sh_lt30_canada_pct",    "Wallacean", "% of SH codes in fewer than 30 cells in Canada",              100 * mean(cells_sh$n_canada < 30),
    "host_names_matched_root",   "Eltonian",  "Native host species named by root-derived evidence",          hosts_root,
    "hosts_without_root_data",   "Eltonian",  "Native host species without root-derived evidence",           nrow(host_tbl) - hosts_root,
    "hosts_pct_without_root_data", "Eltonian", "% of native host species without root-derived evidence",     100 * (nrow(host_tbl) - hosts_root) / nrow(host_tbl),
    "hosts_without_root_data_hc", "Eltonian", "Higher-confidence host species without root-derived evidence", length(host_hc) - hosts_root_hc
  ) |>
    dplyr::mutate(threshold = t)
}

results <- purrr::map_dfr(THRESHOLDS, headline_numbers)

# ---- Check: the threshold-1 column reproduces the published numbers -------------
# Threshold 1 keeps every detection, so it is the analysis as reported. Each of
# its numbers is compared with the value the manuscript prints (same key in
# data_derived/values/). Any difference means this script's definitions have
# drifted from the main scripts', and the comparison would be meaningless.
published <- purrr::map_dfr(list.files(paths$values_dir, pattern = "_values\\.csv$",
                                       full.names = TRUE),
                            readr::read_csv, show_col_types = FALSE,
                            col_types = readr::cols(.default = "c"))
check <- results |>
  dplyr::filter(threshold == 1L, key != "gf_detections") |>
  dplyr::left_join(dplyr::select(published, key, published = value), by = "key")
mismatch <- check |>
  dplyr::filter(is.na(published) | abs(value - as.numeric(published)) > 1e-9)
if (nrow(mismatch) > 0L)
  stop("At threshold 1 these numbers differ from the published values:\n",
       paste0("  ", mismatch$key, ": ", mismatch$value, " vs ", mismatch$published,
              collapse = "\n"), call. = FALSE)

# ---- Outputs ---------------------------------------------------------------------
# SM1 table: one row per number, one column per threshold.
results |>
  dplyr::mutate(column = paste0("reads_ge_", threshold)) |>
  dplyr::select(key, shortfall, label, column, value) |>
  tidyr::pivot_wider(names_from = column, values_from = value) |>
  write_table("table_read_threshold")

# Values for the main-text sentence: every number at every threshold, keyed
# "rt<threshold>_<key>" (e.g. rt2_sh_total).
write_values(
  purrr::pmap_dfr(results, function(key, shortfall, label, value, threshold)
    value_row(paste0("rt", threshold, "_", key),
              paste0(label, " (GlobalFungi detections with >= ", threshold, " reads)"),
              value)),
  "read_threshold")
