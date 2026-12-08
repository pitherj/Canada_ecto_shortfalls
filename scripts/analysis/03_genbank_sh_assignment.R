# =============================================================================
# 03_genbank_sh_assignment.R  —  GenBank records: ITS2 extraction and SH assignment
# =============================================================================
# PURPOSE
#   Take the fungal ITS records from GenBank that mention Canada (retrieved by
#   acquire/A02_genbank_canada.R, which this script calls first), extract the
#   ITS2 region with ITSx, and assign each ITS2 fragment to a UNITE SH with
#   vsearch at 98.5% identity. Ties are resolved in Step 6. Which records are
#   Canadian is decided later, in 04. Methods: SM1, "GenBank records".
#
# INPUTS
#   paths$unite_fasta, paths$unite_taxonomy  (pinned UNITE build; 02)
#   The raw GenBank snapshot in data_raw/snapshots/ (see acquire/A02)
#   On PATH: ITSx (>= 1.1) with its HMM profiles
#            (https://microbiology.se/software/itsx/); HMMER 3.x
#            (brew install hmmer / sudo apt install hmmer); vsearch
#            (brew install vsearch / sudo apt install vsearch)
#
# OUTPUTS
#   Intermediate files (data_derived/checkpoints/): ITSx and vsearch inputs
#     and outputs, genbank_ambiguous_species_excluded.csv (genus-ambiguous
#     ties), genbank_its1_resolution_crosstab.csv (reporting only)
#   data_derived/genbank_emf_canada_long.csv: the annotated table; carries
#     its_region and taxonomic_resolution, and rows with sh_code = NA where a
#     record is resolved only to genus. Two host columns: host_taxon_raw (from
#     the `host` qualifier, else parsed from isolation_source) and host_taxon
#     (canonicalized by canonicalize_host() in 00_helpers.R; used downstream).
#
# MANUSCRIPT ITEMS IT FEEDS
#   Every result built on the EcM dataset (via 04); Table 1 (GenBank columns).
#
# RE-RUN WHEN
#   The UNITE build is repinned (delete the ITSx/vsearch checkpoints and the
#   long table), or a fresh GenBank pull is wanted (make the snapshots
#   writable and delete them; the result will carry the new retrieval date).
#   Then re-run 04 onward.
#
# RETRIEVAL
#   The search, the downloads and their completeness checks (Steps 1-3b)
#   are in acquire/A02_genbank_canada.R. This script calls it first; with
#   complete snapshot files it downloads nothing.
#
# CONTENTS
#    1. Settings
#    2. Steps 1-3b  Make sure the raw GenBank snapshot is complete (acquire/A02)
#    3. Step 4      Extract ITS2 with ITSx
#    4. Step 4b     ITS2 minimum length; sanitize for vsearch
#    5. Step 5      UNITE SH assignment with vsearch (98.5%)
#    6. Step 6      Resolve ties, annotate hosts, save
# =============================================================================

source(here::here("scripts", "00_setup.R"))

# ---- Files this script writes -------------------------------------------------
# Listed so that run_all.R can delete them before rerunning this step when
# it is forced (ECM_FORCE; see run_all.R). Paths are relative to the project
# root. Nothing in data_raw/ is ever listed here.
OUTPUTS <- c(
  "data_derived/checkpoints/genbank_ambiguous_species_excluded.csv",
  "data_derived/checkpoints/genbank_its1_resolution_crosstab.csv",
  "data_derived/checkpoints/genbank_itsx.ITS1.fasta",
  "data_derived/checkpoints/genbank_itsx.ITS2.fasta",
  "data_derived/checkpoints/genbank_itsx.chimeric.fasta",
  "data_derived/checkpoints/genbank_itsx.full.fasta",
  "data_derived/checkpoints/genbank_itsx.positions.txt",
  "data_derived/checkpoints/genbank_itsx.problematic.txt",
  "data_derived/checkpoints/genbank_itsx.summary.txt",
  "data_derived/checkpoints/genbank_itsx_input.fasta",
  "data_derived/checkpoints/genbank_itsx_no_detections.fasta",
  "data_derived/checkpoints/genbank_itsx_no_detections.txt",
  "data_derived/checkpoints/genbank_vsearch_hits.txt",
  "data_derived/checkpoints/genbank_vsearch_query.fasta",
  "data_derived/genbank_emf_canada_long.csv",
  "data_derived/values/genbank_values.csv"
)

# UNITE FASTA: pinned reference, not auto-detected (see 00_paths.R). It must be
# the same file 02_globalfungi_canada.R uses, because SH numbering differs
# between builds.
unite_fasta_path <- paths$unite_fasta
if (!file.exists(unite_fasta_path)) {
  stop(
    "Pinned UNITE FASTA not found: ", unite_fasta_path, "\n",
    "Either restore this file to data_raw/UNITE/, or — if intentionally\n",
    "switching builds — update paths$unite_fasta (and\n",
    "paths$unite_fasta, which must match it) in 00_setup.R."
  )
}

# Minimum length (bp) an ITSx-extracted ITS2 fragment must reach to be used
# for SH assignment; shorter fragments are excluded before assignment.
ITS2_MIN_LENGTH <- 100L

# ITSx's HMMER backend errors on any single input sequence longer than
# ~100,000 bp. A handful of whole-genome/scaffold GenBank entries swept in by
# the loose text search exceed this, and are excluded before ITSx.
ITSX_MAX_INPUT_LENGTH <- 50000L

# Maximum fraction of vsearch hits allowed to remain unmatched after the UNITE
# taxonomy join (Step 6); the run stops if it is exceeded. vsearch assigns
# against the same pinned file, so any unmatched fraction means
# unite_sh_taxonomy.csv was built from a different file.
SH_MAX_UNMATCHED_FRAC <- 0.01

# Additional path variables
gb_fasta_path    <- paths$snap_gb_fasta     # raw snapshot
gb_meta_path     <- paths$snap_gb_meta      # raw snapshot
gb_itsx_prefix   <- file.path(paths$checkpoints, "genbank_itsx")
gb_itsx_its1     <- paste0(gb_itsx_prefix, ".ITS1.fasta")
gb_itsx_its2     <- paste0(gb_itsx_prefix, ".ITS2.fasta")
gb_vsearch_query <- file.path(paths$checkpoints, "genbank_vsearch_query.fasta")
gb_vsearch_path  <- file.path(paths$checkpoints, "genbank_vsearch_hits.txt")
gb_ambiguous_path <- file.path(paths$checkpoints, "genbank_ambiguous_species_excluded.csv")
gb_its1_diag_path <- file.path(paths$checkpoints, "genbank_its1_resolution_crosstab.csv")

# FASTA files are read with read_fasta_tbl(), the shared helper in 00_helpers.R.

# ---- Steps 1-3b: make sure the raw GenBank snapshot is complete --------------
# Retrieval (search, sequence and metadata download, completeness checks) lives
# in acquire/A02_genbank_canada.R. With complete snapshot files, as in the
# archived data, it downloads nothing and only checks them.
source(here::here("scripts", "acquire", "A02_genbank_canada.R"), local = TRUE)
acquire_genbank_canada()
# Loaded once, after reconciliation, so Step 6 always sees the complete table.
gb_meta <- readr::read_csv(gb_meta_path, show_col_types = FALSE)

# ---- Step 4: Extract the ITS2 region with ITSx ------------------------------
# ITSx (Fungi HMM profiles) detects and extracts the ITS2 sub-region. It is run
# once against the whole FASTA (faster than looping in R).

if (!file.exists(gb_itsx_its2) || !file.exists(gb_itsx_its1)) {

  itsx_bin <- Sys.which("ITSx")
  if (!nzchar(itsx_bin))
    stop("ITSx not found on PATH. ITSx requires HMMER 3.x.\n",
         "  Install HMMER:  brew install hmmer  (macOS)  or  sudo apt install hmmer  (Ubuntu)\n",
         "  Then download ITSx from https://microbiology.se/software/itsx/ and place the\n",
         "  'ITSx' script (and its bundled HMM-profile directory) on your PATH.")

  # Drop any input sequence longer than ITSX_MAX_INPUT_LENGTH before ITSx
  # (see the constant above).
  raw_seqs <- read_fasta_tbl(gb_fasta_path)
  itsx_input <- raw_seqs |> dplyr::filter(nchar(seq) <= ITSX_MAX_INPUT_LENGTH)
  itsx_input_path <- file.path(paths$checkpoints, "genbank_itsx_input.fasta")
  readr::write_lines(paste0(">", itsx_input$header, "\n", itsx_input$seq), itsx_input_path)

  # -t F           : restrict HMM profile search to the Fungi profile set.
  # --save_regions : write the extracted ITS1 and ITS2 fragments as separate
  #                  FASTA files. ITS1 is kept only for the `its_region`
  #                  provenance flag (Step 6) — it is NOT used for SH matching.
  # --cpu 4        : matches the --threads 4 used for vsearch below.
  cmd <- paste(
    shQuote(itsx_bin),
    "-i", shQuote(itsx_input_path),
    "-o", shQuote(gb_itsx_prefix),
    "-t F",
    "--save_regions ITS1,ITS2",
    "--cpu 4",
    "--graphical F",
    "--silent T"
  )
  ret <- system(cmd)
  if (ret != 0L) stop("ITSx failed with exit code ", ret)

}

# ---- Step 4b: Apply the ITS2 minimum-length floor and sanitize before vsearch
# Builds the vsearch query FASTA. Every eligible record is matched on its ITS2
# fragment alone, whether or not ITS1 was also detected.

if (!file.exists(gb_vsearch_query)) {

  its2_all   <- read_fasta_tbl(gb_itsx_its2)
  its2_pass  <- its2_all |>
    dplyr::filter(nchar(seq) >= ITS2_MIN_LENGTH)

  # Sanitize before writing: vsearch's FASTA reader accepts only standard
  # nucleotide/IUPAC codes and aborts the ENTIRE run (not just the offending
  # record) on any other character. A few raw GenBank deposits carry gap
  # characters ("-", likely alignment-derived consensus sequences), which
  # ITSx passes through unchanged. Any non-IUPAC character is replaced with
  # "N" rather than dropped, so sequence positions/length are preserved.
  its2_pass <- dplyr::mutate(its2_pass,
    seq = gsub("[^ACGTUNRYSWKMBDHV]", "N", toupper(seq))
  )

  readr::write_lines(paste0(">", its2_pass$header, "\n", its2_pass$seq), gb_vsearch_query)

}

# ---- Step 5: UNITE SH assignment via vsearch (98.5% identity) -------------
#
# --strand both                 : also search the reverse-complement strand.
# --maxaccepts 0 --maxrejects 0 : exhaustive search (vsearch's defaults stop
#                                 at the first hit clearing --id, which is not
#                                 always the best match).
# --top_hits_only               : report every reference tied for the best
#                                 identity (used by the Step 6 tie resolution).

if (!file.exists(gb_vsearch_path)) {

  vsearch_bin <- Sys.which("vsearch")
  if (!nzchar(vsearch_bin))
    stop("vsearch not found on PATH. Install: brew install vsearch (macOS) or",
         " sudo apt install vsearch (Ubuntu)")

  cmd <- paste(
    shQuote(vsearch_bin),
    "--usearch_global", shQuote(gb_vsearch_query),
    "--db",            shQuote(unite_fasta_path),
    "--id 0.985",
    "--strand both",
    "--maxaccepts 0",
    "--maxrejects 0",
    "--blast6out",     shQuote(gb_vsearch_path),
    "--top_hits_only",
    "--threads 4"
  )
  ret <- system(cmd)
  if (ret != 0L) stop("vsearch failed with exit code ", ret)

}

# ---- Step 6: Parse, resolve ties, filter, annotate and save -----------------

if (!file.exists(paths$gb_long_out)) {

  blast6_cols <- c("query_id", "target_id", "identity", "aln_length",
                   "mismatches", "gap_opens", "q_start", "q_end",
                   "s_start", "s_end", "evalue", "bitscore")
  hits <- readr::read_tsv(gb_vsearch_path, col_names = blast6_cols, show_col_types = FALSE)

  hits <- dplyr::mutate(hits,
    sh_code   = sub("^[^|]+\\|[^|]+\\|([^|]+)\\|.*", "\\1", target_id),
    # query_id looks like "ACCESSION.VERSION|F|ITS2" (ITSx's header suffix);
    # strip both the ITSx suffix and the GenBank version number.
    accession = sub("\\.\\d+\\|.*$", "", query_id)
  )

  sh_lookup <- readr::read_csv(paths$unite_taxonomy, show_col_types = FALSE)
  hits      <- dplyr::left_join(hits, sh_lookup, by = "sh_code")

  # ---- Coverage-check gate -------------------------------------------------
  # vsearch assigned these SH codes against the same pinned UNITE file that
  # unite_sh_taxonomy.csv was built from, so the join should be complete. A
  # non-trivial unmatched fraction means the two files differ (see 00_paths.R).
  pct_unmatched_gb <- mean(is.na(hits$kingdom))
  if (pct_unmatched_gb > SH_MAX_UNMATCHED_FRAC) {
    stop(sprintf(
      paste0(
        "GenBank vsearch hits joined to UNITE taxonomy with %.2f%% ",
        "unmatched (threshold: %.2f%%). This join should be ~100%% ",
        "matched by construction — check that paths$unite_fasta ",
        "and paths$unite_taxonomy (00_setup.R) are both built from the ",
        "same UNITE file."
      ),
      100 * pct_unmatched_gb, 100 * SH_MAX_UNMATCHED_FRAC
    ))
  }

  # Override species/genus with target_id-specific annotation
  parse_tax_field <- function(target_id, prefix) {
    has_match <- grepl(prefix, target_id, fixed = TRUE)
    result    <- rep(NA_character_, length(target_id))
    result[has_match] <- sub(paste0(".*", prefix, "([^;|]*).*"), "\\1",
                             target_id[has_match])
    result
  }
  hits <- hits |>
    dplyr::mutate(
      .sp  = parse_tax_field(target_id, "s__"),
      .gn  = parse_tax_field(target_id, "g__"),
      species = dplyr::if_else(!is.na(.sp) & nzchar(.sp), .sp, species),
      genus   = dplyr::if_else(!is.na(.gn) & nzchar(.gn), .gn, genus)
    ) |>
    dplyr::select(-.sp, -.gn)

  # ---- Species-level tie resolution, dark-taxon handling and genus fallback --
  # Several UNITE references can tie for the best identity for one query. Each
  # tied hit is reduced to a "tie identity":
  #   - named species (not ending in "_sp"): the species string;
  #   - "_sp" species: the SH code itself.
  # If all tied hits share one tie identity, the record is kept at SH level.
  # If they differ but share a genus, it is kept at genus level (sh_code and
  # species set to NA). Otherwise it is excluded and logged to
  # gb_ambiguous_path. taxonomic_resolution ("sh"/"genus") records which case
  # applies.
  tie_summary <- hits |>
    dplyr::mutate(
      is_dark      = grepl("_sp$", species) | is.na(species),
      tie_identity = dplyr::if_else(is_dark, sh_code, species)
    ) |>
    dplyr::group_by(query_id) |>
    dplyr::summarise(n_tied_hits          = dplyr::n(),
                      n_distinct_identity = dplyr::n_distinct(tie_identity),
                      n_distinct_genus    = dplyr::n_distinct(genus),
                      .groups = "drop")

  sh_resolved_ids    <- tie_summary$query_id[tie_summary$n_distinct_identity == 1L]
  genus_resolved_ids <- tie_summary$query_id[tie_summary$n_distinct_identity > 1L &
                                               tie_summary$n_distinct_genus == 1L]
  ambiguous_ids      <- tie_summary$query_id[tie_summary$n_distinct_genus > 1L]

  hits_ambiguous <- hits |> dplyr::filter(query_id %in% ambiguous_ids)
  readr::write_csv(hits_ambiguous, gb_ambiguous_path)

  # ---- Diagnostic: taxonomic_resolution by ITS1 presence ---------------------
  # Cross-tabulation of taxonomic_resolution (sh/genus/excluded) against whether
  # the accession also had a genuine ITS1 detection. Reporting only; no pipeline
  # behaviour depends on this file.
  its1_accessions <- unique(sub("\\.\\d+\\|.*$", "", read_fasta_tbl(gb_itsx_its1)$header))
  query_accession_lookup <- dplyr::distinct(hits, query_id, accession)
  resolution_diag <- query_accession_lookup |>
    dplyr::mutate(
      resolution = dplyr::case_when(
        query_id %in% sh_resolved_ids    ~ "sh",
        query_id %in% genus_resolved_ids ~ "genus",
        query_id %in% ambiguous_ids      ~ "excluded",
        TRUE ~ NA_character_
      ),
      had_its1 = accession %in% its1_accessions
    ) |>
    dplyr::count(had_its1, resolution, name = "n") |>
    dplyr::group_by(had_its1) |>
    dplyr::mutate(pct_within_its1_group = 100 * n / sum(n)) |>
    dplyr::ungroup()
  readr::write_csv(resolution_diag, gb_its1_diag_path)

  # SH-resolved: keep one representative row per query (lowest SH code, purely
  # for a deterministic pick; all rows in a group share identity and tie_identity).
  hits_sh <- hits |>
    dplyr::filter(query_id %in% sh_resolved_ids) |>
    dplyr::group_by(query_id) |>
    dplyr::slice_min(sh_code, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::mutate(taxonomic_resolution = "sh")

  # Genus-resolved: keep one representative row for traceability, but the SH-
  # and species-level calls are genuinely unresolved, so sh_code and species
  # are set to NA. genus is retained since every tied hit agreed on it.
  hits_genus <- hits |>
    dplyr::filter(query_id %in% genus_resolved_ids) |>
    dplyr::group_by(query_id) |>
    dplyr::slice_min(sh_code, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::mutate(sh_code = NA_character_, species = NA_character_,
                  taxonomic_resolution = "genus")

  hits <- dplyr::bind_rows(hits_sh, hits_genus)

  if (!exists("gb_meta")) gb_meta <- readr::read_csv(gb_meta_path, show_col_types = FALSE)
  hits <- dplyr::left_join(hits, gb_meta, by = "accession")

  # ITS-region provenance flag (ITS2 vs ITSboth): whether ITSx also found a
  # standalone ITS1 region in the same source sequence. Informational only.
  hits <- dplyr::mutate(hits,
    its_region = dplyr::if_else(accession %in% its1_accessions, "ITSboth", "ITS2")
  )

  # Whether each record is Canadian is decided in 04_combine_ecm_dataset.R,
  # which has both the record's location field (country_gb) and the
  # coordinate test against the Canada boundary.

  # Host taxon (structured field first, then regex on isolation_src).
  # The raw extracted value is preserved as `host_taxon_raw` for traceability;
  # `host_taxon` carries the canonicalized form used by all downstream scripts
  # (21_eltonian_canada.R, 20_hutchinsonian.R, 25_sampling_maps.R). See
  # canonicalize_host() in 00_helpers.R for the cleaning rules, and
  # genbank_host_raw() in 00_helpers.R for the parsing (shared with 22).
  hits <- dplyr::mutate(hits,
    host_taxon_raw = genbank_host_raw(host_gb, isolation_src),
    host_taxon = canonicalize_host(host_taxon_raw),
    source = "GenBank"
  )

  # NOTE: genbank_emf_canada_long.csv can contain rows with
  # sh_code = NA (genus-resolved rows). Any downstream code that groups, joins
  # or summarises by sh_code must handle NA explicitly — n_distinct(sh_code)
  # here uses na.rm = TRUE so the NA is not counted as its own "distinct SH".
  readr::write_csv(hits, paths$gb_long_out)
}


# =============================================================================
# Values for the documents
# =============================================================================
# The GenBank access date, read from the snapshot's own fetch log (the local
# time of the search, which the log records as Pacific time).
dv_log <- readLines(paths$snap_gb_fetch_log, warn = FALSE)
dv_ts  <- sub("^\\s*Fetch timestamp\\s*:\\s*", "", grep("Fetch timestamp", dv_log, value = TRUE)[1])
write_values(value_row("genbank_retrieved", "Date GenBank was searched and records retrieved (Pacific time)",
                       format_date(substr(dv_ts, 1, 10))), "genbank")

