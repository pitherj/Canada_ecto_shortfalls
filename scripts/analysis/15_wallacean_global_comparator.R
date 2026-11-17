# =============================================================================
# 15_wallacean_global_comparator.R  —  Global GlobalFungi comparator metrics
# =============================================================================
# PURPOSE
#   Summarize the whole of GlobalFungi v5 as a comparator for the Canadian
#   dataset in Table 1, using the same sample filters and EcM definition as
#   the Canadian data. Two independently guarded stages:
# Two independently-guarded stages, each following the per-step sentinel
# pattern used throughout this pipeline:
#
#   Stage 1 (cheap — header/taxonomy/metadata only; seconds):
#     - Total global GlobalFungi v5 samples (raw, all taxa)
#     - Global samples passing the same quality filters applied to the
#       Canadian dataset in 02_globalfungi_canada.R
#     - Global EcM SH codes / genera / named species detected as columns in
#       the abundance matrix. Identification logic is identical to
#       14_wallacean_density_map.R Step 1 (classify_ecm(): FungalTraits
#       genus or two-thirds family rule; the same exact-match-then-prefix rule
#       for matching SH codes to matrix column names).
#     - Global unique EcM sampling locations, derived from the existing
#       checkpoint data_derived/checkpoints/gf_global_ecm_sample_ids.csv
#       (produced by 14_wallacean_density_map.R).
#     Output: data_derived/checkpoints/gf_global_comparator_cheap.csv
#
#   Stage 2 (expensive — full 13 GB matrix scan via data.table::fread(select=...);
#   5-15+ minutes on a modern laptop, per the runtime note in
#   14_wallacean_density_map.R):
#     - Total global EcM detection records (sample x SH-code pairs with
#       abundance > 0), restricted to quality-filtered samples
#     - Total global EcM raw read abundance (sum of abundance values)
#     - Total global quality-filtered samples with >=1 EcM detection
#       (the global analogue of the Canadian "GlobalFungi samples,
#       quality-filtered, with EcM fungal records" count in Table S1;
#       derived from the same in-memory EcM-column matrix subset used for
#       the two metrics above, so no additional matrix read is required)
#
# INPUTS
#   paths$unite_taxonomy (02); paths$fungaltraits;
#   data_derived/checkpoints/gf_global_ecm_sample_ids.csv (14; run 14 first);
#   GlobalFungi v5 metadata and SH abundance matrix (data_raw)
#
# OUTPUTS
#   data_derived/checkpoints/gf_global_comparator_cheap.csv   (Stage 1)
#   data_derived/checkpoints/gf_global_comparator_volume.csv  (Stage 2)
#
# MANUSCRIPT ITEMS IT FEEDS
#   Table 1 (GlobalFungi-wide column), Table S1.
#
# RE-RUN WHEN
#   14 is re-run, or GlobalFungi, the UNITE build, FungalTraits, the EcM rules
#   or the sample filters change. Delete the stage's output to recompute.
#   Stage 1 can be rendered before the expensive Stage 2 has been run.
# =============================================================================

source(here::here("scripts", "00_setup.R"))

# ---- Files this script writes -------------------------------------------------
# Listed so that run_all.R can delete them before rerunning this step when
# it is forced (ECM_FORCE; see run_all.R). Paths are relative to the project
# root. Nothing in data_raw/ is ever listed here.
OUTPUTS <- c(
  "data_derived/checkpoints/gf_global_comparator_cheap.csv",
  "data_derived/checkpoints/gf_global_comparator_volume.csv",
  "data_derived/tables/table_1.csv",
  "data_derived/values/global_comparator_values.csv"
)
library(data.table)

out_cheap  <- paths$gf_global_comparator_cheap
out_volume <- paths$gf_global_comparator_volume

# A small helper used by both stages to identify which UNITE SH codes belong
# to EcM genera, and which of those are present as columns in the abundance
# matrix. Kept as a local function (not added to 00_setup.R) since it is
# only used by this script and 14_wallacean_density_map.R, which
# implements the same logic inline rather than via a shared helper.
identify_ecm_columns <- function() {
  unite_tax <- readr::read_csv(paths$unite_taxonomy, show_col_types = FALSE) |>
    dplyr::mutate(genus_clean = tolower(sub("^g__", "", genus)))

  # Same EcM definition as the Canadian dataset (classify_ecm(), 00_setup.R).
  ecm_ref <- ecm_reference()
  ecm_sh_codes <- unite_tax |>
    dplyr::filter(classify_ecm(genus, family, ecm_ref) %in% c("genus", "family")) |>
    dplyr::pull(sh_code) |>
    unique()

  gf_header_cols <- names(
    data.table::fread(paths$gf_sh_abundance, sep = "\t", quote = "", nrows = 0L)
  )
  gf_header_cols <- gf_header_cols[-1]  # drop sample_ID

  ecm_cols_present <- intersect(ecm_sh_codes, gf_header_cols)
  if (length(ecm_cols_present) < 0.1 * length(ecm_sh_codes)) {
    ecm_prefix   <- sub("\\.[0-9]+FU$", "", ecm_sh_codes)
    col_prefix   <- sub("\\.[0-9]+FU$", "", gf_header_cols)
    matched_idx  <- match(ecm_prefix, col_prefix)
    ecm_cols_present <- unique(gf_header_cols[matched_idx[!is.na(matched_idx)]])
  }

  list(unite_tax = unite_tax,
       ecm_cols_present = ecm_cols_present)
}

# A second helper: the quality-filtered global sample_ID set, using the same
# filters as 02_globalfungi_canada.R / 14_wallacean_density_map.R.
quality_filtered_sample_ids <- function() {
  gf_meta <- data.table::fread(
    paths$gf_metadata, sep = "\t", quote = "",
    select = c("sample_ID", "latitude", "longitude",
               "barcoding_region", "manipulated", "sample_type")
  )
  list(
    meta = gf_meta,
    filtered_ids = gf_meta[
      barcoding_region %in% c("ITS2", "ITSboth") &
      manipulated == "NO" &
      sample_type %in% GF_SAMPLE_TYPES_KEPT &
      !is.na(latitude) & !is.na(longitude) &
      latitude  >= -90  & latitude  <= 90 &
      longitude >= -180 & longitude <= 180,
      sample_ID
    ]
  )
}

# =============================================================================
# STAGE 1: cheap header / taxonomy / metadata-based metrics
# =============================================================================

if (!(file.exists(out_cheap))) {

  ecm <- identify_ecm_columns()

  ecm_tax <- dplyr::filter(ecm$unite_tax, sh_code %in% ecm$ecm_cols_present)
  n_ecm_sh_global    <- length(ecm$ecm_cols_present)
  # Genera: SHs with no genus label (e.g. "Boletaceae_gen_Incertae_sedis")
  # are not counted as genera.
  n_ecm_genus_global <- dplyr::n_distinct(ecm_tax$genus_clean[has_genus_label(ecm_tax$genus)])
  n_ecm_sp_global    <- dplyr::n_distinct(
    ecm_tax$species[!is.na(ecm_tax$species) & !grepl("_sp$", ecm_tax$species)]
  )

  filt <- quality_filtered_sample_ids()
  n_samples_global_raw      <- nrow(filt$meta)
  n_samples_global_filtered <- length(filt$filtered_ids)

  ecm_sample_ids_path <- paths$gf_global_ecm_sample_ids
  if (!file.exists(ecm_sample_ids_path)) {
    stop(
      "Prerequisite checkpoint missing: data_derived/checkpoints/gf_global_ecm_sample_ids.csv. ",
      "Run scripts/14_wallacean_density_map.R first."
    )
  }
  n_ecm_locs_global <- readr::read_csv(ecm_sample_ids_path, show_col_types = FALSE) |>
    dplyr::distinct(latitude, longitude) |>
    nrow()

  out <- tibble::tibble(
    metric = c(
      "GlobalFungi v5 samples worldwide (raw, all taxa)",
      "GlobalFungi v5 samples worldwide (quality-filtered, all taxa)",
      "EcM SH codes detected (GlobalFungi-wide, matrix presence)",
      "EcM genera detected (GlobalFungi-wide, matrix presence)",
      "EcM named species detected (GlobalFungi-wide, matrix presence)",
      "EcM unique sampling locations (GlobalFungi-wide)"
    ),
    value = c(
      n_samples_global_raw,
      n_samples_global_filtered,
      n_ecm_sh_global,
      n_ecm_genus_global,
      n_ecm_sp_global,
      n_ecm_locs_global
    )
  )
  readr::write_csv(out, out_cheap)
}

# =============================================================================
# STAGE 2: expensive full-matrix scan (global EcM detection volume)
# =============================================================================

if (!(file.exists(out_volume))) {

  ecm  <- identify_ecm_columns()
  filt <- quality_filtered_sample_ids()

  # We need three aggregates over the EcM columns of quality-filtered samples:
  #   (1) count of positive cells (detection records),
  #   (2) sum of all EcM read counts,
  #   (3) number of samples with >= 1 positive EcM cell.
  # Loading ~13,000 columns as a wide matrix overruns R's 2^31-byte string limit,
  # so we compute all three in a single awk streaming pass instead. awk reads the
  # quality-filtered sample IDs into a set, then for each matching row tallies the
  # EcM columns. Output: "records<TAB>reads<TAB>samples".
  gf_header_cols <- names(
    data.table::fread(paths$gf_sh_abundance, sep = "\t", quote = "", nrows = 0L)
  )
  scol    <- match("sample_ID", gf_header_cols)       # full-header column positions
  ecm_idx <- match(ecm$ecm_cols_present, gf_header_cols)
  id_file <- tempfile(fileext = ".txt")
  writeLines(filt$filtered_ids, id_file)
  on.exit(unlink(id_file), add = TRUE)
  awk_prog <- paste0(
    'BEGIN{FS="\\t"; n=split(cols,a,","); while((getline line < idfile)>0) keep[line]=1} ',
    'NR==1{next} ',
    '{ if($scol in keep){ any=0; ',
    '   for(i=1;i<=n;i++){ v=$(a[i])+0; if(v>0){ records++; reads+=v; any=1 } } ',
    '   if(any) samples++ } } ',
    'END{ printf "%d\\t%.0f\\t%d\\n", records, reads, samples }'
  )
  awk_cmd <- sprintf("awk -v scol=%d -v cols=%s -v idfile=%s %s %s",
                     scol, shQuote(paste(ecm_idx, collapse = ",")),
                     shQuote(id_file), shQuote(awk_prog),
                     shQuote(paths$gf_sh_abundance))
  agg <- system(awk_cmd, intern = TRUE)
  if (length(agg) == 0L) stop("awk EcM-volume scan of the GF SH abundance matrix failed.")
  agg_vals <- as.numeric(strsplit(agg[length(agg)], "\t")[[1]])
  n_ecm_records_global      <- agg_vals[1]
  n_ecm_reads_global        <- agg_vals[2]
  n_samples_with_ecm_global <- agg_vals[3]

  out <- tibble::tibble(
    metric = c(
      "EcM detection records (GlobalFungi-wide, quality-filtered samples)",
      "EcM total read abundance, Sigma reads (GlobalFungi-wide, quality-filtered samples)",
      "GlobalFungi v5 samples worldwide (quality-filtered, with EcM detection)"
    ),
    value = c(n_ecm_records_global, n_ecm_reads_global, n_samples_with_ecm_global)
  )
  readr::write_csv(out, out_volume)
}


# =============================================================================
# Values for the documents
# =============================================================================
# Table 1 (Canada and GlobalFungi-wide columns) and the worldwide SH count.
# The manuscript and SM1 read these by key (see write_values() in 00_helpers.R);
# they compute nothing themselves.
dv_gfw <- readr::read_csv(paths$gf_global_comparator_cheap, show_col_types = FALSE)
dv_gfv <- readr::read_csv(paths$gf_global_comparator_volume, show_col_types = FALSE)
dv_m <- function(df, m) {
  x <- df$value[df$metric == m]
  if (length(x) != 1L) stop("Metric not found exactly once: ", m, call. = FALSE)
  as.numeric(x)
}
dv_gf <- dplyr::filter(emf, source == "GlobalFungi")
dv_wall_loc <- readr::read_csv(file.path(paths$out_wallacean, "wallacean_location_summary.csv"),
                               show_col_types = FALSE)
dv_named_ok <- function(x) !is.na(x) & x != "" & !grepl("_sp$", x)
dv_can <- c(
  # guess_max = Inf, as in 02 and 12: some metadata columns are empty for the
  # first thousand rows, which makes readr guess their type wrongly.
  dplyr::n_distinct(readr::read_csv(paths$gf_meta_out, show_col_types = FALSE,
                                   guess_max = Inf)$sample_ID),
  dplyr::n_distinct(dv_gf$sample_ID),
  dv_wall_loc$n_unique_locations[dv_wall_loc$dataset == "GlobalFungi"],
  sum(dv_gf$abundance > 0, na.rm = TRUE),
  sum(dv_gf$abundance, na.rm = TRUE),
  dplyr::n_distinct(dv_gf$species[dv_named_ok(dv_gf$species)]),
  dplyr::n_distinct(dv_gf$genus[dv_gf$genus != "" & !is.na(dv_gf$genus)]),
  dplyr::n_distinct(dv_gf$sh_code[dv_gf$sh_code != "" & !is.na(dv_gf$sh_code)]))
dv_glob <- c(
  dv_m(dv_gfw, "GlobalFungi v5 samples worldwide (quality-filtered, all taxa)"),
  dv_m(dv_gfv, "GlobalFungi v5 samples worldwide (quality-filtered, with EcM detection)"),
  dv_m(dv_gfw, "EcM unique sampling locations (GlobalFungi-wide)"),
  dv_m(dv_gfv, "EcM detection records (GlobalFungi-wide, quality-filtered samples)"),
  dv_m(dv_gfv, "EcM total read abundance, Sigma reads (GlobalFungi-wide, quality-filtered samples)"),
  dv_m(dv_gfw, "EcM named species detected (GlobalFungi-wide, matrix presence)"),
  dv_m(dv_gfw, "EcM genera detected (GlobalFungi-wide, matrix presence)"),
  dv_m(dv_gfw, "EcM SH codes detected (GlobalFungi-wide, matrix presence)"))
write_table(tibble::tibble(
  row = c("samples_all_taxa", "samples_with_ecm", "locations", "detection_records",
          "read_abundance", "named_species", "genera", "sh_codes"),
  canada = dv_can, globalfungi_wide = dv_glob,
  pct_canada = 100 * dv_can / dv_glob), "table_1")
dv_linn <- readr::read_csv(file.path(paths$out_linnean, "linnean_summary.csv"), show_col_types = FALSE)
dv_sh_gf_can <- as.numeric(dv_linn$value[dv_linn$metric == "GlobalFungi: unique SH codes (Canadian dataset)"][1])
write_values(dplyr::bind_rows(
  value_row("sh_global", "EcM SH codes detected (GlobalFungi-wide, matrix presence)", dv_glob[8]),
  value_row("gf_sh_canada_pct_of_world", "Canadian GlobalFungi SH codes as % of GlobalFungi-wide EcM SH codes",
            100 * dv_sh_gf_can / dv_glob[8])
), "global_comparator")
