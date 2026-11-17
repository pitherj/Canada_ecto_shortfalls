# =============================================================================
# 02_globalfungi_canada.R  —  Canadian records from GlobalFungi v5
# =============================================================================
# PURPOSE
#   Extract the Canadian fungal records from GlobalFungi v5: samples from
#   Canada, sequenced for ITS2 (alone or with ITS1), not experimentally
#   manipulated, and from soil or root (the sample-type inclusion list). Each
#   record carries the SH code GlobalFungi assigned and its UNITE taxonomy.
#   Also tallies GlobalFungi's sample-type composition for the Methods.
#
# INPUTS (data_raw/; downloaded manually, no public API)
#   GlobalFungi v5 (https://globalfungi.com > Downloads):
#     GlobalFungi/GlobalFungi_5_sample_metadata.txt         (~75 MB)
#     GlobalFungi/GlobalFungi_5_SH_abundance_ITS1_ITS2.txt  (~13 GB)
#   UNITE general FASTA, _dev variant (https://unite.ut.ee/repository.php):
#     paths$unite_fasta, PINNED to the build GlobalFungi used. UNITE renumbers
#     and merges SH codes between builds, so another build silently breaks the
#     taxonomy join. Do not repin without re-validating coverage first (see
#     the gate at Step 4).
#
# OUTPUTS (data_derived/)
#   checkpoints/unite_sh_taxonomy.csv             SH code -> taxonomy lookup
#   checkpoints/globalfungi_canada_metadata.csv   Canadian sample metadata
#   checkpoints/globalfungi_canada_ids.txt        Canadian sample IDs (for awk)
#   checkpoints/globalfungi_canada_SH_abundance.txt  Canadian rows of the matrix
#   globalfungi_canada_long.csv                   one row per sample x SH code
#   globalfungi_sample_type_tally.csv             sample types, worldwide and
#                                                 Canada-wide (Step 2b)
#   globalfungi_canada_sample_type_filter.csv     Canadian samples per sample
#                                                 type, kept or dropped (Step 2)
#
# MANUSCRIPT ITEMS IT FEEDS
#   Every result built on the EcM dataset (via 04); the Methods sentences on
#   GlobalFungi's sample-type composition; Table 1 (GlobalFungi columns).
#
# RE-RUN WHEN
#   GlobalFungi or the pinned UNITE build changes, or the sample filters in
#   Step 2 change. Each step is skipped when its output exists: delete the
#   outputs of the step to rebuild (Step 2 needs gf_meta_out, gf_ids_out,
#   gf_sh_subset_out and gf_long_out deleted together). Then re-run 04 onward.
# =============================================================================

source(here::here("scripts", "00_setup.R"))

# ---- Files this script writes -------------------------------------------------
# Listed so that run_all.R can delete them before rerunning this step when
# it is forced (ECM_FORCE; see run_all.R). Paths are relative to the project
# root. Nothing in data_raw/ is ever listed here.
OUTPUTS <- c(
  "data_derived/checkpoints/globalfungi_canada_SH_abundance.txt",
  "data_derived/checkpoints/globalfungi_canada_ids.txt",
  "data_derived/checkpoints/globalfungi_canada_metadata.csv",
  "data_derived/checkpoints/globalfungi_sh_unmatched.csv",
  "data_derived/checkpoints/unite_sh_taxonomy.csv",
  "data_derived/globalfungi_canada_long.csv",
  "data_derived/globalfungi_canada_sample_type_filter.csv",
  "data_derived/globalfungi_sample_type_tally.csv",
  "data_derived/values/globalfungi_values.csv"
)
library(data.table)

# Maximum tolerated fraction of GlobalFungi SH codes left unmatched after the
# UNITE taxonomy join (Step 4 below). The pinned 2024-04-04 build leaves an
# irreducible residual of 0.93% (723 / 77,793 codes). This threshold sits just
# above that residual: it tolerates the expected gap, but trips if a future
# UNITE build (or other upstream change) introduces a large-scale mismatch,
# which manifests as the great majority of codes failing to join.
SH_MAX_UNMATCHED_FRAC <- 0.02

# ---- Step 0: Locate UNITE FASTA (pinned reference, not auto-detected) -------
#
# The UNITE build is pinned explicitly via paths$unite_fasta in
# 00_setup.R (currently 2024-04-04, _dev variant). Pinning matters because a
# newer UNITE build renumbers SH codes, which breaks the Step 4 taxonomy join.
# Repinning to a different build requires re-validating coverage at the Step 4
# gate below first.

unite_fasta_path <- paths$unite_fasta

if (!file.exists(unite_fasta_path)) {
  stop(
    "Pinned UNITE FASTA not found: ", unite_fasta_path, "\n",
    "Either restore this file to data_raw/UNITE/, or — if intentionally\n",
    "switching builds — update paths$unite_fasta (and\n",
    "paths$unite_fasta, which must match it) in 00_setup.R, then\n",
    "re-validate match coverage against GlobalFungi's SH codes before\n",
    "trusting the new build."
  )
}

# ---- Step 1: Parse UNITE FASTA headers → SH taxonomy lookup -----------------

if (!file.exists(paths$unite_taxonomy)) {

  headers_raw <- system(paste("grep '^>'", shQuote(unite_fasta_path)), intern = TRUE)
  headers_raw <- sub("^>", "", headers_raw)

  # Format: name|accession|SH_code|refs_type|taxonomy_string
  parts     <- strsplit(headers_raw, "|", fixed = TRUE)
  sh_code   <- vapply(parts, `[[`, character(1L), 3L)
  taxonomy  <- vapply(parts, function(x) x[length(x)], character(1L))

  pull_level <- function(tax, prefix) {
    has_match         <- grepl(prefix, tax, fixed = TRUE)
    result            <- rep(NA_character_, length(tax))
    result[has_match] <- sub(paste0(".*", prefix, "([^;|]*).*"), "\\1", tax[has_match])
    result
  }

  dt <- tibble::tibble(
    sh_code = sh_code,
    kingdom = pull_level(taxonomy, "k__"),
    phylum  = pull_level(taxonomy, "p__"),
    class   = pull_level(taxonomy, "c__"),
    order   = pull_level(taxonomy, "o__"),
    family  = pull_level(taxonomy, "f__"),
    genus   = pull_level(taxonomy, "g__"),
    species = pull_level(taxonomy, "s__")
  )

  sh_tax <- dplyr::distinct(dt, sh_code, kingdom, phylum, class, order, family, genus)

  # Species consensus: most common non-_sp name if it accounts for >= 50% of named seqs
  sh_species <- dt |>
    dplyr::group_by(sh_code) |>
    dplyr::summarise(
      species = {
        all_sp <- species[!is.na(species)]
        named  <- all_sp[!grepl("_sp$", all_sp, ignore.case = TRUE)]
        if (length(named) == 0L) {
          all_sp[1L]
        } else {
          tbl      <- sort(table(named), decreasing = TRUE)
          top_frac <- tbl[[1L]] / length(named)
          if (top_frac >= 0.5) names(tbl)[[1L]]
          else paste0(sub("_.*", "", names(tbl)[[1L]]), "_sp")
        }
      },
      .groups = "drop"
    )

  sh_lookup <- dplyr::left_join(sh_tax, sh_species, by = "sh_code")
  readr::write_csv(sh_lookup, paths$unite_taxonomy)

}

# ---- Step 2: Filter GlobalFungi metadata for Canada samples -----------------
# Keeps Canadian samples that carry an ITS2 read (ITS2 or ITSboth), were not
# experimentally manipulated, and come from a sample type on the inclusion list
# below. EcM fungi live in soil and in roots, so only those two sample types
# are kept. An inclusion list (rather than a list of types to drop) states
# exactly what was kept, and means a sample type added in a future GlobalFungi
# release is left out unless it is deliberately added here.
#
# So that a new or dropped sample type is never missed, this step also writes
# a table of every sample type among the Canadian samples that pass the other
# filters, with the number kept and dropped (paths$gf_sample_type_filter).
#
# NOTE: this step is skipped when paths$gf_meta_out already exists. After
# changing the filter, delete paths$gf_meta_out, paths$gf_ids_out,
# paths$gf_sh_subset_out and paths$gf_long_out so that Steps 2-4 rebuild.

# GF_SAMPLE_TYPES_KEPT ("soil", "root") is defined in 00_setup.R, so the
# global GlobalFungi comparisons (13, 14, 15) use the same list.

if (!file.exists(paths$gf_meta_out)) {

  meta <- data.table::fread(paths$gf_metadata, sep = "\t", quote = "")

  # Canadian samples passing every filter except the sample-type one.
  canada_candidates <- dplyr::filter(
    as.data.frame(meta),
    country          == "Canada",
    barcoding_region %in% c("ITS2", "ITSboth"),
    manipulated      == "NO"
  )

  canada_meta <- dplyr::filter(canada_candidates,
                               sample_type %in% GF_SAMPLE_TYPES_KEPT)

  sample_type_filter <- canada_candidates |>
    dplyr::count(sample_type, name = "n_samples") |>
    dplyr::mutate(kept = sample_type %in% GF_SAMPLE_TYPES_KEPT) |>
    dplyr::arrange(dplyr::desc(kept), dplyr::desc(n_samples))

  readr::write_csv(sample_type_filter, paths$gf_sample_type_filter)
  readr::write_csv(canada_meta, paths$gf_meta_out)
  writeLines(canada_meta$sample_ID, paths$gf_ids_out)

}

# ---- Step 2b: Sample-type composition of GlobalFungi v5 ---------------------
# The manuscript describes what GlobalFungi is made of ("soil and
# soil-derived substrates account for X% of its samples, roots for Y%"), and
# notes that thin root coverage in Canada is a Canadian sampling gap rather
# than a property of the database. This step computes those percentages from
# the raw metadata, so the manuscript reads them from a file.
#
# Two scopes are tallied and stacked in one long-format file:
#   scope = "worldwide"  every sample in the raw metadata file
#   scope = "canada"     every sample whose country is Canada. NOTE: this is a
#                        country filter ONLY -- deliberately NOT the fuller
#                        Canadian filter used in Step 2 above (which also
#                        requires an ITS2/ITSboth barcode, unmanipulated
#                        samples, and keeps soil and root samples only). The
#                        point of this tally is to describe the database as
#                        deposited, so the two scopes must be comparable to
#                        each other.
# A third scope -- Canadian samples that actually carry EcM taxa -- is tallied
# in 21_eltonian_canada.R (Step A2c), because it needs the assembled EcM dataset.
#
# Cheap: reads three columns of the ~78 MB metadata file, so it is not
# checkpoint-guarded against the file's own existence in the same way as the
# heavy steps; it simply re-runs if the output is absent.

if (!file.exists(paths$gf_sample_type_tally)) {

  meta_types <- data.table::fread(
    paths$gf_metadata, sep = "\t", quote = "",
    select = c("sample_ID", "country", "sample_type")
  ) |>
    as.data.frame()

  tally_one <- function(df, scope_label) {
    df |>
      dplyr::distinct(sample_ID, sample_type) |>
      dplyr::count(sample_type, name = "n_samples") |>
      dplyr::mutate(scope = scope_label,
                    pct   = round(100 * n_samples / sum(n_samples), 1)) |>
      dplyr::arrange(dplyr::desc(n_samples))
  }

  gf_sample_type_tally <- dplyr::bind_rows(
    tally_one(meta_types, "worldwide"),
    tally_one(dplyr::filter(meta_types, country == "Canada"), "canada")
  ) |>
    dplyr::select(scope, sample_type, n_samples, pct)

  readr::write_csv(gf_sample_type_tally, paths$gf_sample_type_tally)
  rm(meta_types)

}

# ---- Step 3: Extract Canada rows from 13 GB SH abundance matrix (awk) -------

if (!file.exists(paths$gf_sh_subset_out)) {

  # The shell creates the output file the instant the redirection is set up, so
  # writing straight to the checkpoint path means an awk that dies part-way
  # (disk full, interrupt, OOM) leaves a truncated file behind. The stop() below
  # halts THIS run, but the next run's if (!file.exists(...)) test would find
  # that partial file and accept it as a complete extraction. Writing to a
  # ".partial" sibling and renaming only on success removes that possibility.
  subset_partial <- paste0(paths$gf_sh_subset_out, ".partial")

  cmd <- paste(
    "awk -F'\\t'",
    "'NR==FNR{ids[$1]=1; next} FNR==1{print; next} $1 in ids {print}'",
    shQuote(paths$gf_ids_out),
    shQuote(paths$gf_sh_abundance),
    ">",
    shQuote(subset_partial)
  )

  ret <- system(cmd)
  if (ret != 0L)
    stop("awk extraction failed with exit code ", ret,
         ". Partial output left at ", subset_partial,
         " and NOT promoted to a checkpoint.")

  # Sanity-check the extraction before accepting it: one header row plus one row
  # per Canadian sample ID is what a complete run produces. A short file means
  # awk stopped early despite a zero exit status.
  n_ids  <- length(readLines(paths$gf_ids_out))
  n_rows <- as.integer(system(paste("wc -l <", shQuote(subset_partial)),
                              intern = TRUE)) - 1L
  if (n_rows < n_ids)
    stop(sprintf(
      paste0("GlobalFungi subset extraction is short: %s sample rows for %s ",
             "Canadian sample IDs.\n  Partial output left at %s and NOT ",
             "promoted to a checkpoint."),
      format(n_rows, big.mark = ","), format(n_ids, big.mark = ","),
      subset_partial))

  if (!file.rename(subset_partial, paths$gf_sh_subset_out))
    stop("Could not move ", subset_partial, " to ", paths$gf_sh_subset_out)

  sz <- round(file.info(paths$gf_sh_subset_out)$size / 1e6, 1)

} else {
  sz <- round(file.info(paths$gf_sh_subset_out)$size / 1e6, 1)
}

# ---- Step 4: Pivot to long format, join taxonomy + metadata -----------------

if (!file.exists(paths$gf_long_out)) {

  canada_sh <- data.table::fread(paths$gf_sh_subset_out, sep = "\t", quote = "")

  canada_long <- data.table::melt(
    canada_sh,
    id.vars         = "sample_ID",
    variable.name   = "sh_code",
    value.name      = "abundance",
    variable.factor = FALSE
  )
  canada_long <- dplyr::filter(canada_long, abundance > 0)

  sh_lookup   <- readr::read_csv(paths$unite_taxonomy, show_col_types = FALSE)
  canada_long <- dplyr::left_join(canada_long, sh_lookup, by = "sh_code")

  # ---- Coverage-check gate -------------------------------------------------
  # Fail fast rather than silently propagating NA taxonomy downstream: a UNITE
  # build mismatch can leave the great majority of rows unmatched with no error
  # raised. Reported at both the
  # row level (consistent with other diagnostics in this script) and the
  # unique-SH-code level for diagnosability; unmatched codes are persisted
  # to a checkpoint rather than just logged.
  unmatched_rows <- is.na(canada_long$kingdom)
  pct_unmatched  <- mean(unmatched_rows)
  unmatched_sh   <- unique(canada_long$sh_code[unmatched_rows])

  if (length(unmatched_sh) > 0L) {
    readr::write_csv(tibble::tibble(sh_code = unmatched_sh), paths$gf_sh_unmatched)
  }

  if (pct_unmatched > SH_MAX_UNMATCHED_FRAC) {
    stop(sprintf(
      paste0(
        "UNITE taxonomy join left %.2f%% of GlobalFungi rows unmatched ",
        "(threshold: %.2f%%). This usually means the pinned UNITE build ",
        "(paths$unite_fasta in 00_setup.R) no longer matches ",
        "the build GlobalFungi used to assign its SH codes. Re-validate ",
        "coverage before changing the pin, and ",
        "inspect %s for the unmatched codes."
      ),
      100 * pct_unmatched, 100 * SH_MAX_UNMATCHED_FRAC, paths$gf_sh_unmatched
    ))
  }

  # guess_max = Inf: some columns (e.g. organic_matter_content) are empty for
  # the first 1,000+ samples, so a type guessed from the first 1,000 rows fails.
  canada_meta <- readr::read_csv(paths$gf_meta_out, show_col_types = FALSE,
                                 guess_max = Inf)
  meta_cols <- c(
    "sample_ID", "latitude", "longitude", "country",
    "barcoding_region", "sample_type", "environment_type",
    "ecosystem_classification", "year_of_sampling_from",
    "dominant_plant_species", "other_plant_species",
    "paper_ID", "paper_title", "paper_authors", "paper_doi"
  )
  canada_long <- dplyr::left_join(
    as.data.frame(canada_long),
    dplyr::select(canada_meta, dplyr::any_of(meta_cols)),
    by = "sample_ID"
  )

  readr::write_csv(canada_long, paths$gf_long_out)

}


# =============================================================================
# Values for the documents
# =============================================================================
# GlobalFungi sample-type composition (Methods) and the sample-type filter
# (SM1), from the two tallies written above.
# The manuscript and SM1 read these by key (see write_values() in 00_helpers.R);
# they compute nothing themselves.
dv_gfst  <- readr::read_csv(paths$gf_sample_type_tally, show_col_types = FALSE)
dv_gfstf <- readr::read_csv(paths$gf_sample_type_filter, show_col_types = FALSE)
dv_meta  <- readr::read_csv(paths$gf_meta_out, show_col_types = FALSE, guess_max = Inf)
dv_pct <- function(scope, types)
  sum(dv_gfst$pct[dv_gfst$scope == scope & dv_gfst$sample_type %in% types])
write_values(dplyr::bind_rows(
  value_row("gf_samples_world", "GlobalFungi v5 samples worldwide (all sample types)",
            sum(dv_gfst$n_samples[dv_gfst$scope == "worldwide"])),
  value_row("gf_pct_soil_world",
            "% of GlobalFungi v5 samples worldwide that are soil, topsoil, rhizosphere soil, or root + rhizosphere soil",
            dv_pct("worldwide", c("soil", "topsoil", "rhizosphere soil", "root + rhizosphere soil"))),
  value_row("gf_pct_root_world", "% of GlobalFungi v5 samples worldwide that are root",
            dv_pct("worldwide", "root")),
  value_row("gf_pct_root_canada", "% of Canadian GlobalFungi v5 samples that are root",
            dv_pct("canada", "root")),
  value_row("gf_samples_dropped_sample_type",
            "Canadian GlobalFungi samples dropped by the soil-and-root sample-type filter",
            sum(dv_gfstf$n_samples[!dv_gfstf$kept])),
  value_row("gf_gsm_samples_canada",
            "Canadian GlobalFungi samples from the Global Soil Mycobiome consortium (paper_ID Tedersoo_2021_TJ)",
            sum(dv_meta$paper_ID == "Tedersoo_2021_TJ", na.rm = TRUE))
), "globalfungi")
