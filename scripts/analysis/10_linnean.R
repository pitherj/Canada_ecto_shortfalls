# =============================================================================
# 10_linnean.R  —  Linnean shortfall: taxonomic richness; Table S4
# =============================================================================
# PURPOSE
#   How many EcM fungal taxa are recorded in Canada, at each taxonomic level,
#   and how does this compare with the global inventory of known EcM genera?
#   Species-level assignment rates are reported per source (the proportion of
#   SH codes with a species-level UNITE name, for GlobalFungi and GenBank).
#   Also builds Table S4: EcM genera documented in Canada by GBIF specimens
#   but absent from our dataset, each checked by sequence matching (Step 6b).
#
#   Workflow: 1. richness counts (SH codes, genera, species, lineages);
#   2. GlobalFungi singleton SH codes; 3. observed genera vs the global EcM
#   genus inventory (FungalTraits); 4. species-level assignment rates;
#   5-6a. GBIF specimen records; 6b. Table S4 by sequence matching.
#
# INPUTS
#   emf (04); paths$fungaltraits; paths$van_galen_per_sample
#   data_raw/gbif/<key>.zip  GBIF occurrence download (preserved and living
#                            specimens, Canada, Kingdom Fungi)
#   NCBI GenBank via acquire/A10 (only for Table S4 candidate genera not yet
#   downloaded; ENTREZ_KEY in .Renviron); ITSx and vsearch on PATH
#
# OUTPUTS
#   data_raw/genbank_genus_queries/  GenBank ITS records of the Table S4
#       candidate genera (query log, records with location fields,
#       sequences); extended automatically for new genera
#   data_derived/checkpoints/gbif_ecm_canada_raw.csv  parsed GBIF records
#   data_derived/linnean/
#     linnean_summary.csv               richness and related metrics
#     linnean_genus_coverage.csv        FungalTraits EcM genera, observed or not
#     linnean_gbif_ecm_canada.csv       GBIF records of genera in our data
#     linnean_gbif_ecm_nosequence_canada.csv  GBIF records of Table S4
#                                       candidate genera
#     linnean_gbif_ecm_nosequence_confirmed_canada.csv  those confirmed to
#                                       lack Canadian ITS sequences (Figure S5)
#     linnean_table_s4.csv              one row per candidate genus (Table S4)
#     linnean_table_s4_sequence_matches.csv  one row per sequence checked
#
# MANUSCRIPT ITEMS IT FEEDS
#   Table 1, Table 2, Table S4, Figure S5 (via 25), in-text Linnean results.
#
# RE-RUN WHEN
#   The EcM dataset (04) changes. Table S4 downloads only genera not already
#   in data_raw/genbank_genus_queries/. Then re-run 25.
# =============================================================================

source(here::here("scripts", "00_setup.R"))

# ---- Files this script writes -------------------------------------------------
# Listed so that run_all.R can delete them before rerunning this step when
# it is forced (ECM_FORCE; see run_all.R). Paths are relative to the project
# root. Nothing in data_raw/ is ever listed here.
OUTPUTS <- c(
  "data_derived/checkpoints/gbif_ecm_canada_raw.csv",
  "data_derived/checkpoints/table_s4_input.fasta",
  "data_derived/checkpoints/table_s4_itsx.ITS2.fasta",
  "data_derived/checkpoints/table_s4_sh_assignment.rds",
  "data_derived/checkpoints/table_s4_itsx.chimeric.fasta",
  "data_derived/checkpoints/table_s4_itsx.full.fasta",
  "data_derived/checkpoints/table_s4_itsx.positions.txt",
  "data_derived/checkpoints/table_s4_itsx.problematic.txt",
  "data_derived/checkpoints/table_s4_itsx.summary.txt",
  "data_derived/checkpoints/table_s4_itsx_no_detections.fasta",
  "data_derived/checkpoints/table_s4_itsx_no_detections.txt",
  "data_derived/checkpoints/table_s4_vsearch_hits.txt",
  "data_derived/checkpoints/table_s4_vsearch_query.fasta",
  "data_derived/linnean/linnean_gbif_ecm_canada.csv",
  "data_derived/linnean/linnean_gbif_ecm_nosequence_canada.csv",
  "data_derived/linnean/linnean_gbif_ecm_nosequence_confirmed_canada.csv",
  "data_derived/linnean/linnean_genus_coverage.csv",
  "data_derived/linnean/linnean_summary.csv",
  "data_derived/linnean/linnean_table_s4.csv",
  "data_derived/linnean/linnean_table_s4_sequence_matches.csv",
  "data_derived/tables/table_s4.csv",
  "data_derived/values/linnean_values.csv"
)
library(rgbif)

gbif_ckpt <- file.path(paths$checkpoints, "gbif_ecm_canada_raw.csv")

# ---- Step 1: Taxonomic richness counts ---------------------------------------

n_sh      <- dplyr::n_distinct(emf$sh_code, na.rm = TRUE)  # na.rm: genus-resolved GenBank rows carry sh_code = NA
n_genus   <- dplyr::n_distinct(emf$genus, na.rm = TRUE)  # na.rm: records admitted by the family rule without a genus label have genus = NA (04)

# Named species only (UNITE species field; entries ending _sp are unresolved)
n_species <- dplyr::n_distinct(
  emf$species[!is.na(emf$species) & !grepl("_sp$", emf$species)]
)
# Genera that the named species belong to (fewer than n_genus, because some
# genera are represented only by SHs without a species name).
n_genus_named <- dplyr::n_distinct(
  emf$genus[!is.na(emf$species) & !grepl("_sp$", emf$species)], na.rm = TRUE
)
n_lineage <- dplyr::n_distinct(
  emf$ectomycorrhiza_lineage[!is.na(emf$ectomycorrhiza_lineage)]
)

# Coordinate-filtered equivalents (records validated within the Canada boundary)
emf_coords <- dplyr::filter(emf, coord_in_canada == TRUE)

n_sh_coords          <- dplyr::n_distinct(emf_coords$sh_code, na.rm = TRUE)
n_named_sh_coords    <- emf_coords |>
  dplyr::filter(!is.na(species), !grepl("_sp$", species)) |>
  dplyr::pull(sh_code) |>
  dplyr::n_distinct()
n_genus_coords       <- dplyr::n_distinct(emf_coords$genus, na.rm = TRUE)
n_species_coords     <- dplyr::n_distinct(
  emf_coords$species[!is.na(emf_coords$species) & !grepl("_sp$", emf_coords$species)]
)

# ---- Step 2: GlobalFungi singleton SH codes ----------------------------------

gf_all <- dplyr::filter(emf, source == "GlobalFungi")

sh_abundance <- gf_all |>
  dplyr::group_by(sh_code) |>
  dplyr::summarise(total_abundance = sum(abundance, na.rm = TRUE),
                   .groups = "drop")

singleton_sh     <- dplyr::filter(sh_abundance, total_abundance == 1L)$sh_code
n_sh_singletons  <- length(singleton_sh)
n_sh_gf_total    <- dplyr::n_distinct(gf_all$sh_code, na.rm = TRUE)
n_sh_nonsing     <- n_sh_gf_total - n_sh_singletons
pct_singletons   <- round(100 * n_sh_singletons / n_sh_gf_total, 1)

# ---- Step 3: Compare observed genera to global EcM inventory ----------------

ft <- readr::read_csv(paths$fungaltraits, show_col_types = FALSE) |>
  dplyr::rename_with(tolower)

global_ecm_genera <- ft |>
  dplyr::filter(primary_lifestyle == "ectomycorrhizal") |>
  dplyr::mutate(genus_lower = tolower(trimws(genus))) |>
  dplyr::distinct(genus_lower, .keep_all = TRUE)

n_global_ecm_genera <- nrow(global_ecm_genera)

our_genera_lower <- tolower(trimws(unique(emf$genus[!is.na(emf$genus)])))

genus_coverage <- global_ecm_genera |>
  dplyr::mutate(observed_in_canada = genus_lower %in% our_genera_lower) |>
  dplyr::select(genus, genus_lower, observed_in_canada,
                ectomycorrhiza_lineage_template,
                ectomycorrhiza_exploration_type_template)

n_observed_genera   <- sum(genus_coverage$observed_in_canada)
pct_observed_genera <- round(100 * n_observed_genera / n_global_ecm_genera, 1)

our_genera_not_in_ft <- our_genera_lower[
  !our_genera_lower %in% global_ecm_genera$genus_lower
]

readr::write_csv(genus_coverage,
                 file.path(paths$out_linnean, "linnean_genus_coverage.csv"))

# ---- Step 4: Species-level assignment rates by source -----------------------

# --- 4a. GlobalFungi: proportion of SH codes with species-level UNITE name ---
# A SH code has a species-level name when the 'species' field does NOT end in
# '_sp' (which indicates UNITE could not assign a species epithet).

gf_species_rate <- gf_all |>
  dplyr::group_by(sh_code) |>
  dplyr::summarise(
    has_species = any(!is.na(species) & !grepl("_sp$", species)),
    .groups = "drop"
  )

n_gf_sh_with_sp  <- sum(gf_species_rate$has_species)
n_gf_sh_total    <- nrow(gf_species_rate)
pct_gf_sp        <- round(100 * n_gf_sh_with_sp / n_gf_sh_total, 1)

# --- 4b. GenBank: total EcM sequence records ---------------------------------
# Every retained GenBank record cleared the 98.5% vsearch identity threshold by
# construction (see 03_genbank_sh_assignment.R), so no additional identity filter is applied
# here — we simply report the total record count. The `identity` column
# (vsearch alignment identity) is summarised below for reference only.

gb_all <- dplyr::filter(emf, source == "GenBank")
n_gb_total <- nrow(gb_all)

# Distribution of identity values (summary)

# GenBank SH codes with species-level UNITE name (analogous to GlobalFungi metric)
gb_sh_total      <- dplyr::n_distinct(gb_all$sh_code, na.rm = TRUE)
gb_sh_with_sp    <- gb_all |>
  dplyr::distinct(sh_code, species) |>
  dplyr::filter(!is.na(species), !grepl("_sp$", species, ignore.case = TRUE)) |>
  nrow()
pct_gb_sh_sp <- round(100 * gb_sh_with_sp / gb_sh_total, 1)

# --- 4b.5 Overlap of ALL SH codes (named + unnamed) between GF and GenBank ----
# Used to compute the dark fraction for source-exclusive and shared subsets
# (Table S4 in the SI). gf_all and gb_all are already defined above.
# Exclude NA sh_code (genus-resolved GenBank rows) so it is not counted as a
# spurious "GenBank-only" SH in the set operations below.
gf_all_sh <- unique(gf_all$sh_code[!is.na(gf_all$sh_code)])
gb_all_sh <- unique(gb_all$sh_code[!is.na(gb_all$sh_code)])
n_sh_all_shared  <- length(intersect(gf_all_sh, gb_all_sh))
n_sh_all_gf_only <- length(setdiff(gf_all_sh, gb_all_sh))
n_sh_all_gb_only <- length(setdiff(gb_all_sh, gf_all_sh))

# --- 4c. Overlap of named-species SH codes between GlobalFungi and GenBank ----
gf_sp_sh <- gf_all |>
  dplyr::distinct(sh_code, species) |>
  dplyr::filter(!is.na(species), !grepl("_sp$", species)) |>
  dplyr::pull(sh_code) |>
  unique()

gb_sp_sh <- gb_all |>
  dplyr::distinct(sh_code, species) |>
  dplyr::filter(!is.na(species), !grepl("_sp$", species, ignore.case = TRUE)) |>
  dplyr::pull(sh_code) |>
  unique()

n_sp_sh_shared  <- length(intersect(gf_sp_sh, gb_sp_sh))
n_sp_sh_gf_only <- length(setdiff(gf_sp_sh, gb_sp_sh))
n_sp_sh_gb_only <- length(setdiff(gb_sp_sh, gf_sp_sh))
n_sp_sh_total   <- n_sp_sh_shared + n_sp_sh_gf_only + n_sp_sh_gb_only

# --- 4d. Overlap of unique named species (epithet-level) between GF and GenBank ----
# Unique named species are the distinct UNITE species epithets carried by the
# named-species SH codes above. Multiple SH codes can share an epithet (see
# Table S2 caption), so these counts are lower than and not simply derivable
# from the SH-level counts in 4c.
gf_sp_names <- gf_all |>
  dplyr::filter(!is.na(species), !grepl("_sp$", species)) |>
  dplyr::pull(species) |>
  unique()

gb_sp_names <- gb_all |>
  dplyr::filter(!is.na(species), !grepl("_sp$", species, ignore.case = TRUE)) |>
  dplyr::pull(species) |>
  unique()

n_sp_shared   <- length(intersect(gf_sp_names, gb_sp_names))
n_sp_gf_only  <- length(setdiff(gf_sp_names, gb_sp_names))
n_sp_gb_only  <- length(setdiff(gb_sp_names, gf_sp_names))

# ---- Step 6: GBIF physical specimen records ----------------------------------
# Query GBIF for preserved/living fungal specimens in Canada, then filter to
# EcM genera using our observed genus list. Checkpointed to avoid re-querying.
#
# Prerequisites: GBIF credentials in environment variables:
#   gbif_user, gbif_pwd, gbif_email
# Set these with usethis::edit_r_environ() or Sys.setenv().

if (file.exists(gbif_ckpt)) {
  # na = "NA": only the literal "NA" written by write_csv() is missing. An empty
  # field stays an empty string, exactly as in the table imported from the ZIP,
  # so a run that reads this checkpoint writes the same files as one that
  # imports the ZIP.
  gbif_raw <- readr::read_csv(
    gbif_ckpt,
    na = "NA",
    show_col_types = FALSE,
    col_types = readr::cols(
      decimalLatitude  = readr::col_double(),
      decimalLongitude = readr::col_double(),
      .default         = readr::col_character()
    )
  )

} else if (file.exists(paths$gbif_zip)) {

  # A GBIF download ZIP is already provided in data_raw/gbif/. Import it directly
  # instead of submitting a fresh (slow, credential-gated) download.
  # occ_download_import(key, path) reads a local "<key>.zip" from `path`, where
  # the key is the file name without its extension.
  gbif_zip_dir  <- paths$gbif_dir
  gbif_zip_file <- paths$gbif_zip   # named in 00_paths.R, not "the first zip found"
  gbif_key      <- sub("\\.zip$", "", basename(gbif_zip_file))
  gbif_raw <- rgbif::occ_download_import(key = gbif_key, path = gbif_zip_dir) |>
    as.data.frame()
  readr::write_csv(gbif_raw, gbif_ckpt)

} else {

  source(here::here("scripts", "acquire", "A06_gbif_specimens.R"), local = TRUE)
  gbif_raw <- acquire_gbif_specimens(gbif_ckpt)
}

# ---- Step 6a: GBIF specimen records of EcM genera ----------------------------
# Species-level GBIF specimen records are split into two sets:
#   - records of genera present in our Canadian sequence dataset ("with
#     sequence data"; paths$gbif_ecm);
#   - records of EcM genera whose name does NOT appear in our dataset
#     (paths$gbif_ecm_nosequence). These genera are the Table S4 candidates.
# A GBIF genus counts as EcM only if FungalTraits lists it as EcM (the genus
# rule of classify_ecm() in 00_setup.R). The two-thirds family rule used for
# our sequence records is NOT applied to GBIF genera: a named specimen genus
# that FungalTraits does not list is usually either a synonym of a listed
# genus (e.g. Midotis for Wynnella) or not EcM at all (e.g. Galera, a
# saprotroph in Hymenogastraceae, a family that passes the rule). For a
# sequence with no genus label, by contrast, the family is the only
# information available.

if (!is.null(gbif_raw) && nrow(gbif_raw) > 0) {

  ref <- ecm_reference()
  our_genera_lower <- tolower(trimws(unique(emf$genus[!is.na(emf$genus)])))

  gbif_sp <- gbif_raw |>
    dplyr::filter(taxonRank == "SPECIES") |>
    dplyr::mutate(genus_lower = tolower(trimws(genus)),
                  ecm_basis   = classify_ecm(genus, family, ref))

  gbif_ecm <- dplyr::filter(gbif_sp, genus_lower %in% our_genera_lower)
  n_gbif_ecm         <- nrow(gbif_ecm)
  n_gbif_ecm_species <- dplyr::n_distinct(gbif_ecm$species)
  n_gbif_ecm_genera  <- dplyr::n_distinct(gbif_ecm$genus)
  readr::write_csv(gbif_ecm, paths$gbif_ecm)

  gbif_ecm_nosequence <- gbif_sp |>
    dplyr::filter(ecm_basis == "genus",
                  !genus_lower %in% our_genera_lower)
  n_gbif_ecm_nosequence         <- nrow(gbif_ecm_nosequence)
  n_gbif_ecm_nosequence_species <- dplyr::n_distinct(gbif_ecm_nosequence$species)
  n_gbif_ecm_nosequence_genera  <- dplyr::n_distinct(gbif_ecm_nosequence$genus)
  readr::write_csv(gbif_ecm_nosequence, paths$gbif_ecm_nosequence)

  candidate_genera <- sort(unique(gbif_ecm_nosequence$genus))

  # ---- Step 6b: Table S4 -- check each candidate genus by sequence ------------
  # A genus name can be missing from our data even though the fungus is there
  # under another name (a synonym, or a genus UNITE files differently). Names
  # cannot settle this automatically, so sequences do. For each candidate genus:
  #   1. Download its fungal ITS records from GenBank, worldwide ("Genus"
  #      [Organism] plus the ITS terms used in 03_genbank_sh_assignment.R), with each
  #      record's location field and coordinates. Only records added to
  #      GenBank on or before the date of our main GenBank download are used,
  #      so that every count describes GenBank as it stood when our dataset
  #      was built (the date is read from the main download's fetch log).
  #      Cached in
  #      paths$table_s4_genbank_dir; a genus not yet in the cache is downloaded
  #      automatically.
  #   2. Assign each sequence's ITS2 to a UNITE SH with the rule used for our
  #      own data (assign_its2_to_sh() in 00_setup.R: ITSx, vsearch at 98.5%).
  #   3. Sort the genus into the first category that applies:
  #      a. "In our data under another name": at least MIN_SEQS_IN_OUR_SHS of
  #         its sequences fall in SHs present in our Canadian dataset. Two, not
  #         one, so that a single misidentified GenBank record cannot decide it.
  #      b. "Canadian ITS sequences in GenBank, not in our dataset": at least one
  #         record passes the GenBank location rule of 04_combine_ecm_dataset.R
  #         (location field begins "Canada", or no field and coordinates
  #         inside Canada).
  #      c. "ITS sequences exist, none from Canada".
  #      d. "No ITS sequences found".
  # Categories b-d are the gaps listed in Table S4. Figure S5 plots c and d as
  # "without sequence data" (paths$gbif_ecm_nosequence_confirmed).

  MIN_SEQS_IN_OUR_SHS <- 2L
  # GenBank records downloaded per genus, at most. Candidate genera are absent
  # from our data and usually have few records; the cap only prevents a very
  # large genus from making the download impractical. Records longer than
  # MAX_ITS_LENGTH are whole genomes or scaffolds, not ITS deposits, and are
  # not downloaded.
  MAX_SEQS_PER_GENUS <- 1000L
  MAX_ITS_LENGTH     <- 5000L

  gdir     <- paths$table_s4_genbank_dir
  log_path <- file.path(gdir, "genus_query_log.csv")
  rec_path <- file.path(gdir, "genus_records.csv")
  seq_path <- file.path(gdir, "genus_sequences.fasta")
  dir.create(gdir, showWarnings = FALSE, recursive = TRUE)

  read_or_empty <- function(path, template) {
    if (file.exists(path))
      readr::read_csv(path, show_col_types = FALSE,
                      col_types = readr::cols(.default = "c"))
    else template
  }
  qlog <- read_or_empty(log_path, tibble::tibble(
    genus = character(0), query = character(0), query_translation = character(0),
    n_hits = character(0), n_downloaded = character(0), retrieved_on = character(0)))
  recs <- read_or_empty(rec_path, tibble::tibble(
    genus = character(0), uid = character(0), accession = character(0),
    slen = character(0), country = character(0), lat_lon = character(0)))

  # Download the records of any candidate genus not yet in the query log
  # (acquire/A10_genbank_genus_queries.R; nothing is downloaded when every
  # genus is already logged).
  # Cutoff date: the day our main GenBank download was made (its fetch log,
  # written by acquire/A02), in the YYYY/MM/DD form GenBank searches expect.
  gb_fetch_log <- readLines(paths$snap_gb_fetch_log, warn = FALSE)
  gb_cutoff_date <- as.Date(substr(sub("^\\s*Fetch timestamp\\s*:\\s*", "",
    grep("Fetch timestamp", gb_fetch_log, value = TRUE)[1]), 1, 10))
  if (is.na(gb_cutoff_date)) stop("Could not read the main GenBank download date from ",
                                  paths$snap_gb_fetch_log)
  gb_cutoff <- format(gb_cutoff_date, "%Y/%m/%d")

  source(here::here("scripts", "acquire", "A10_genbank_genus_queries.R"), local = TRUE)
  gq <- acquire_genus_queries(candidate_genera, qlog, recs, log_path, rec_path,
                              seq_path, MAX_SEQS_PER_GENUS, MAX_ITS_LENGTH,
                              cutoff = gb_cutoff)
  qlog <- gq$qlog
  recs <- gq$recs
  # Sequences of the candidate genera, labelled with short keys.
  seq_tbl <- read_fasta_tbl(seq_path) |>
    dplyr::transmute(accession = sub("\\s.*$", "", header), seq)
  cand_recs <- recs |>
    dplyr::filter(genus %in% candidate_genera) |>
    dplyr::inner_join(seq_tbl, by = "accession") |>
    dplyr::mutate(key = paste0("s", dplyr::row_number()))

  # ---- SH assignment, reused while its inputs are unchanged ------------------
  # ITSx and vsearch take 15-50 minutes here. Their result depends only on the
  # candidate sequences and the pinned UNITE reference file, so it is saved
  # together with a fingerprint (MD5 hash) of each. A later run reuses the
  # saved result only while both fingerprints match; any change to the
  # sequences or to UNITE recomputes it. Forcing step 10 (ECM_FORCE) deletes
  # the saved result as well.
  s4_cache <- file.path(paths$checkpoints, "table_s4_sh_assignment.rds")
  s4_input <- dplyr::select(cand_recs, key, seq)
  s4_tmp   <- tempfile(fileext = ".csv")
  readr::write_csv(s4_input, s4_tmp)
  s4_fingerprint <- c(sequences = unname(tools::md5sum(s4_tmp)),
                      unite     = unname(tools::md5sum(paths$unite_fasta)))
  unlink(s4_tmp)
  s4_saved <- if (file.exists(s4_cache)) readRDS(s4_cache) else NULL

  if (!is.null(s4_saved) && identical(s4_saved$fingerprint, s4_fingerprint)) {
    message("Table S4: candidate sequences and UNITE unchanged; ",
            "reusing the saved SH assignment.")
    sh_result <- s4_saved$sh_result
  } else {
    sh_result <- if (nrow(cand_recs) > 0L)
      assign_its2_to_sh(s4_input, file.path(paths$checkpoints, "table_s4")) else
      tibble::tibble(key = character(0), outcome = character(0),
                     sh_codes = character(0), best_identity = numeric(0))
    saveRDS(list(fingerprint = s4_fingerprint, sh_result = sh_result), s4_cache)
  }

  # SHs in our Canadian dataset, with the genus label each carries there.
  our_sh <- emf |>
    dplyr::filter(!is.na(sh_code)) |>
    dplyr::group_by(sh_code) |>
    dplyr::summarise(our_label = dplyr::first(dplyr::coalesce(genus, genus_label_unite)),
                     .groups = "drop")

  rec_ll <- dplyr::bind_rows(lapply(cand_recs$lat_lon, parse_gb_latlon))
  seq_matches <- cand_recs |>
    dplyr::select(-seq) |>
    dplyr::left_join(sh_result, by = "key") |>
    dplyr::mutate(
      lat = rec_ll$lat, lon = rec_ll$lon,
      canadian = grepl("^Canada", country) |
                 (is.na(country) & coords_in_canada(lat, lon) %in% TRUE),
      our_shs = vapply(strsplit(dplyr::coalesce(sh_codes, ""), "; "),
                       function(x) paste(intersect(x, our_sh$sh_code), collapse = "; "),
                       character(1)),
      in_our_shs = nzchar(our_shs),
      our_labels = vapply(strsplit(our_shs, "; "), function(x)
        paste(sort(unique(our_sh$our_label[our_sh$sh_code %in% x])), collapse = "; "),
        character(1))) |>
    dplyr::select(genus, accession, country, lat_lon, canadian, outcome,
                  sh_codes, best_identity, in_our_shs, our_shs, our_labels)
  readr::write_csv(seq_matches, paths$table_s4_sequences, na = "")

  category_levels <- c("In our data under another name",
                       "Canadian ITS sequences in GenBank, not in our dataset",
                       "ITS sequences exist, none from Canada",
                       "No ITS sequences found")

  per_genus <- seq_matches |>
    dplyr::group_by(genus) |>
    dplyr::summarise(
      n_sequences    = dplyr::n(),
      n_sh_assigned  = sum(outcome == "sh_assigned", na.rm = TRUE),
      n_in_our_shs   = sum(in_our_shs),
      n_canadian     = sum(canadian),
      our_labels     = paste(sort(unique(unlist(strsplit(our_labels[nzchar(our_labels)], "; ")))),
                             collapse = "; "),
      .groups = "drop")

  table_s4 <- gbif_ecm_nosequence |>
    dplyr::group_by(genus, family) |>
    dplyr::summarise(
      gbif_records = dplyr::n(),
      gbif_species = dplyr::n_distinct(species[!is.na(species) & species != ""]),
      ecm_basis    = dplyr::first(ecm_basis),
      .groups = "drop") |>
    dplyr::left_join(dplyr::select(qlog, genus, n_genbank_hits = n_hits,
                                   n_downloaded, retrieved_on), by = "genus") |>
    dplyr::left_join(per_genus, by = "genus") |>
    dplyr::mutate(
      dplyr::across(c(n_sequences, n_sh_assigned, n_in_our_shs, n_canadian),
                    ~ dplyr::coalesce(.x, 0L)),
      n_genbank_hits = as.integer(n_genbank_hits),
      category = dplyr::case_when(
        n_in_our_shs >= MIN_SEQS_IN_OUR_SHS ~ category_levels[1],
        n_canadian > 0                      ~ category_levels[2],
        n_sequences > 0                     ~ category_levels[3],
        TRUE                                ~ category_levels[4]),
      category = factor(category, levels = category_levels)) |>
    dplyr::arrange(category, dplyr::desc(gbif_records))
  readr::write_csv(table_s4, paths$table_s4, na = "")

  # GBIF records of genera confirmed to lack Canadian ITS sequences (c, d):
  # plotted as "without sequence data" in Figure S5 (25_sampling_maps.R).
  gbif_ecm_nosequence |>
    dplyr::filter(genus %in% table_s4$genus[table_s4$category %in% category_levels[3:4]]) |>
    readr::write_csv(paths$gbif_ecm_nosequence_confirmed)

  message("Table S4: ", length(candidate_genera), " candidate genera")
  print(dplyr::count(table_s4, category, name = "n_genera"))

} else {
  n_gbif_ecm                    <- NA_integer_
  n_gbif_ecm_species            <- NA_integer_
  n_gbif_ecm_genera             <- NA_integer_
  n_gbif_ecm_nosequence         <- NA_integer_
  n_gbif_ecm_nosequence_species <- NA_integer_
  n_gbif_ecm_nosequence_genera  <- NA_integer_
}

# ---- Step 7: Save summary table ----------------------------------------------

linnean_summary <- tibble::tibble(
  metric = c(
    "Unique UNITE v10 SH codes (combined dataset, all records)",
    "Unique UNITE v10 SH codes (records with coordinates only)",
    "Named-species SH codes (records with coordinates only)",
    "Unique EcM genera (combined dataset)",
    "Unique EcM genera (records with coordinates only)",
    "Unique named species (UNITE taxonomy, excl. _sp; combined dataset)",
    "Unique EcM genera of the named species (combined dataset)",
    "Unique named species (records with coordinates only)",
    "All SH codes: shared between GlobalFungi and GenBank",
    "All SH codes: GlobalFungi only (not in GenBank)",
    "All SH codes: GenBank only (not in GlobalFungi)",
    "Named-species SH codes: total unique across GF + GenBank (regardless of coords)",
    "Named-species SH codes: shared between GlobalFungi and GenBank",
    "Named-species SH codes: GlobalFungi only",
    "Named-species SH codes: GenBank only",
    "Unique named species: shared between GlobalFungi and GenBank",
    "Unique named species: GlobalFungi only",
    "Unique named species: GenBank only",
    "Unique EcM lineages observed in Canada (lineage definitions from FungalTraits)",
    "Known EcM genera globally (FungalTraits)",
    "FungalTraits EcM genera observed in Canada",
    "% of FungalTraits EcM genera observed in Canada",
    "Canadian EcM genera absent from FungalTraits EcM list",
    "GlobalFungi: unique SH codes (Canadian dataset)",
    "GlobalFungi: singleton SH codes (total abundance = 1 across Canadian samples)",
    "GlobalFungi: singleton SH codes (% of GF Canadian SHs)",
    "GlobalFungi: non-singleton SH codes",
    "GlobalFungi: SH codes with species-level UNITE name",
    "GlobalFungi: SH codes with species-level name (% of GF Canadian SHs)",
    "GenBank: total EcM sequence records",
    "GenBank: unique SH codes (Canadian dataset)",
    "GenBank: SH codes with species-level UNITE name",
    "GenBank: SH codes with species-level name (% of GenBank Canadian SHs)",
    "GBIF: physical EcM specimen records — genera WITH sequence data (Canada)",
    "GBIF: EcM species represented (genera with sequence data)",
    "GBIF: EcM genera represented (genera with sequence data)",
    "GBIF: physical EcM specimen records — genera WITHOUT sequence data (Canada)",
    "GBIF: EcM species represented (genera without sequence data)",
    "GBIF: EcM genera represented (genera without sequence data)"
  ),
  value = c(
    n_sh, n_sh_coords, n_named_sh_coords, n_genus, n_genus_coords, n_species, n_genus_named, n_species_coords,
    n_sh_all_shared, n_sh_all_gf_only, n_sh_all_gb_only,
    n_sp_sh_total, n_sp_sh_shared, n_sp_sh_gf_only, n_sp_sh_gb_only,
    n_sp_shared, n_sp_gf_only, n_sp_gb_only,
    n_lineage,
    n_global_ecm_genera, n_observed_genera, pct_observed_genera,
    length(our_genera_not_in_ft),
    n_sh_gf_total, n_sh_singletons, pct_singletons, n_sh_nonsing,
    n_gf_sh_with_sp, pct_gf_sp,
    n_gb_total,
    gb_sh_total, gb_sh_with_sp, pct_gb_sh_sp,
    n_gbif_ecm, n_gbif_ecm_species, n_gbif_ecm_genera,
    n_gbif_ecm_nosequence, n_gbif_ecm_nosequence_species, n_gbif_ecm_nosequence_genera
  )
)

readr::write_csv(linnean_summary,
                 file.path(paths$out_linnean, "linnean_summary.csv"))


# =============================================================================
# Values for the documents
# =============================================================================
# Linnean numbers used in the text, the van Galen comparison, and Table S4.
# The manuscript and SM1 read these by key (see write_values() in 00_helpers.R);
# they compute nothing themselves.
dv_linn <- readr::read_csv(file.path(paths$out_linnean, "linnean_summary.csv"),
                           show_col_types = FALSE)
dv_rows <- summary_value_rows(dv_linn, c(
    ecm_genera_absent_from_ft = "Canadian EcM genera absent from FungalTraits EcM list",
    ft_ecm_genera_in_canada = "FungalTraits EcM genera observed in Canada",
    gbif_genera_with_seq = "GBIF: EcM genera represented (genera with sequence data)",
    gbif_genera_without_seq = "GBIF: EcM genera represented (genera without sequence data)",
    gb_sh_named = "GenBank: SH codes with species-level UNITE name",
    gb_records = "GenBank: total EcM sequence records",
    gb_sh = "GenBank: unique SH codes (Canadian dataset)",
    gf_sh_canada = "GlobalFungi: unique SH codes (Canadian dataset)",
    ft_ecm_genera_global = "Known EcM genera globally (FungalTraits)",
    named_sh_gb_only = "Named-species SH codes: GenBank only",
    named_sh_gf_only = "Named-species SH codes: GlobalFungi only",
    named_sh_shared = "Named-species SH codes: shared between GlobalFungi and GenBank",
    sh_named = "Named-species SH codes: total unique across GF + GenBank (regardless of coords)",
    ecm_genera = "Unique EcM genera (combined dataset)",
    ecm_genera_named_species = "Unique EcM genera of the named species (combined dataset)",
    sh_total = "Unique UNITE v10 SH codes (combined dataset, all records)",
    sp_named = "Unique named species (UNITE taxonomy, excl. _sp; combined dataset)"
  ))
dv_v <- function(k) as.numeric(dv_rows$value[dv_rows$key == k])
# van Galen et al. (2025) per-sample dark fraction: Canadian forest + tundra
dv_vg <- readr::read_csv(paths$van_galen_per_sample, show_col_types = FALSE) |>
  dplyr::filter(Country == "Canada", Biome %in% c("forest", "tundra"))
# Table S4: genera checked by sequence, by category
dv_s4_all <- readr::read_csv(paths$table_s4, show_col_types = FALSE)
dv_s4_levels <- c("In our data under another name",
                  "Canadian ITS sequences in GenBank, not in our dataset",
                  "ITS sequences exist, none from Canada",
                  "No ITS sequences found")
dv_s4_cat <- table(factor(dv_s4_all$category, levels = dv_s4_levels))
dv_s4 <- dplyr::filter(dv_s4_all, category != dv_s4_levels[1])
# FungalTraits size, and the GBIF download (size before filtering, and its date,
# read from the time stamp of the file inside the archived zip)
dv_ft <- readr::read_csv(paths$fungaltraits, show_col_types = FALSE)
dv_gbif <- readr::read_csv(gbif_ckpt, na = "NA", show_col_types = FALSE,
  col_types = readr::cols(decimalLatitude = "d", decimalLongitude = "d", .default = "c"))
dv_zip_date <- as.Date(utils::unzip(paths$gbif_zip, list = TRUE)$Date[1])
# Table S4 download limits (set in Step 6b) and the largest candidate genus
dv_qlog <- readr::read_csv(file.path(paths$table_s4_genbank_dir, "genus_query_log.csv"),
                           show_col_types = FALSE, col_types = readr::cols(.default = "c"))
dv_hits <- as.integer(dv_qlog$n_hits[dv_qlog$genus %in% dv_s4_all$genus])
write_values(dplyr::bind_rows(
  dv_rows,
  value_row("ft_ecm_genera_pct_in_canada", "% of FungalTraits EcM genera observed in Canada",
            100 * dv_v("ft_ecm_genera_in_canada") / dv_v("ft_ecm_genera_global")),
  value_row("sh_unnamed", "SH codes without a UNITE species-level name",
            dv_v("sh_total") - dv_v("sh_named")),
  value_row("sh_pct_unnamed", "% of SH codes without a UNITE species-level name",
            100 * (dv_v("sh_total") - dv_v("sh_named")) / dv_v("sh_total")),
  value_row("sh_pct_named", "% of SH codes with a UNITE species-level name",
            100 * dv_v("sh_named") / dv_v("sh_total")),
  value_row("gbif_genera_total", "EcM genera represented in GBIF specimens (with + without sequence data)",
            dv_v("gbif_genera_with_seq") + dv_v("gbif_genera_without_seq")),
  value_row("vangalen_n", "van Galen et al. (2025) Canadian forest and tundra samples", nrow(dv_vg)),
  value_row("vangalen_pct", "Mean % of EcM OTUs unassigned in those samples (whole percent)",
            round(100 * mean(dv_vg$Prop_EcM_OTUs_unassigned))),
  value_row("ft_genera", "Genera in FungalTraits v1.2", dplyr::n_distinct(dv_ft$GENUS)),
  value_row("gbif_records", "GBIF download: occurrence records before filtering", nrow(dv_gbif)),
  value_row("gbif_datasets", "GBIF download: datasets contributing records", dplyr::n_distinct(dv_gbif$datasetKey)),
  value_row("gbif_retrieved", "GBIF download: date created", format_date(dv_zip_date)),
  value_row("s4_max_records", "Table S4: GenBank records downloaded per genus, at most", MAX_SEQS_PER_GENUS),
  value_row("s4_max_length", "Table S4: records longer than this many bases are not downloaded", MAX_ITS_LENGTH),
  value_row("s4_max_hits", "Table S4: GenBank ITS records of the largest candidate genus", max(dv_hits)),
  value_row("s4_n_capped", "Table S4: candidate genera with more GenBank records than the cap",
            sum(dv_hits > MAX_SEQS_PER_GENUS)),
  value_row("s4_n_checked", "Table S4: genera checked by sequence", nrow(dv_s4_all)),
  value_row("s4_n_other_name", "Table S4: genera in our data under another name", dv_s4_cat[[1]]),
  value_row("s4_n_canadian_not_ours", "Table S4: genera with Canadian ITS sequences in GenBank, not in our dataset", dv_s4_cat[[2]]),
  value_row("s4_n_elsewhere", "Table S4: genera with ITS sequences, none from Canada", dv_s4_cat[[3]]),
  value_row("s4_n_none", "Table S4: genera with no ITS sequences", dv_s4_cat[[4]]),
  value_row("s4_n_listed", "Table S4: genera listed", nrow(dv_s4)),
  value_row("s4_no_canadian_its", "Table S4: genera with no Canadian ITS sequence anywhere in GenBank",
            sum(dv_s4_all$category %in% c("ITS sequences exist, none from Canada", "No ITS sequences found"))),
  value_row("s4_retrieved", "Table S4: date the GenBank genus records were retrieved",
            format_date(max(dv_s4_all$retrieved_on, na.rm = TRUE))),
  value_row("s4_genbank_cutoff", "Table S4: GenBank records added on or before this date (date of the main GenBank download)",
            format_date(gb_cutoff_date))
), "linnean")
write_table(dplyr::select(dv_s4, genus, gbif_records, gbif_species, n_genbank_hits,
                          n_canadian, category), "table_s4")
