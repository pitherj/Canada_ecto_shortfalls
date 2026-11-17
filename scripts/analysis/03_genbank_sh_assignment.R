# =============================================================================
# 03_genbank_sh_assignment.R  —  GenBank records: ITS2 extraction and SH assignment
# =============================================================================
# PURPOSE
#   Take the fungal ITS records from GenBank that mention Canada (retrieved by
#   acquire/A02_genbank_canada.R, which this script calls first), extract the
#   ITS2 region with ITSx (the GenBank-side match to GlobalFungi's ITS2
#   restriction), and assign each ITS2 fragment to a UNITE SH with vsearch at
#   98.5% identity (GlobalFungi's SH criterion). Ties are resolved with
#   dark-taxon awareness and a genus-level fallback (Step 6). Which records are
#   actually Canadian is decided later, in 04, from each record's own location
#   field and coordinates. Full rationale and citations: the GenBank methods in
#   SM1 (manuscript/supplemental_SM1.qmd).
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
#     (canonicalized by canonicalize_host() in 00_setup.R; used downstream).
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
#   The search, the downloads and their completeness checks (former Steps 1-3b)
#   are in acquire/A02_genbank_canada.R. This script calls it first; with
#   complete snapshot files it downloads nothing.
#
# CONTENTS
#    1. Settings
#    2. Local helper (FASTA reading)
#    3. Steps 1-3b  Make sure the raw GenBank snapshot is complete (acquire/A02)
#    4. Step 4      Extract ITS2 with ITSx
#    5. Step 4b     ITS2 minimum length; sanitize for vsearch
#    6. Step 5      UNITE SH assignment with vsearch (98.5%)
#    7. Step 6      Resolve ties, annotate hosts, save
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
  "data_derived/genbank_emf_canada_long.csv"
)

# UNITE FASTA: pinned reference, not auto-detected (see 00_setup.R). This MUST match
# paths$unite_fasta used by 02_globalfungi_canada.R —
# if the two roles pointed to different UNITE builds, combined "GF + GB"
# SH counts would be inflated by spurious cross-build mismatches, since SH
# numbering is not stable across builds.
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
# for SH assignment. ITSx occasionally calls a spuriously short "ITS2 region"
# (as short as a few bp) on low-quality input; matching such a fragment
# against UNITE at 98.5% would trivially tie with thousands of unrelated SH
# codes, so fragments below this floor are excluded before assignment.
ITS2_MIN_LENGTH <- 100L

# ITSx's HMMER backend errors on any single input sequence longer than
# ~100,000 bp. A handful of whole-genome/scaffold GenBank entries swept in by
# the loose text search exceed this, and are excluded before ITSx.
ITSX_MAX_INPUT_LENGTH <- 50000L

# Maximum tolerated fraction of vsearch hits left unmatched after the UNITE
# taxonomy join (Step 5 below). Unlike the GlobalFungi join in 02_globalfungi_canada.R
# (where SH
# codes are pre-assigned externally and a residual mismatch is expected and
# documented), GenBank's SH codes are assigned in-house via vsearch against
# this same file, so the join is self-consistent by construction and should
# be ~100% matched. Any non-trivial unmatched fraction here indicates a
# broken invariant (e.g. unite_fasta_genbank pointing to a different file
# than the one vsearch actually ran against) rather than an expected gap.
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

# ---- Small local helper: read a (possibly multi-line) FASTA into a tibble --
# ITSx and vsearch both consume/produce plain FASTA files. Base R has no
# built-in FASTA reader, and this project does not otherwise depend on a
# sequence-I/O package, so a small dependency-free helper is defined here.
# Returns one row per sequence: `header` (without the leading ">") and `seq`
# (concatenated across any wrapped lines).
read_fasta_tbl <- function(path) {
  lines <- readr::read_lines(path)
  is_header <- startsWith(lines, ">")
  header_idx <- which(is_header)
  if (length(header_idx) == 0L) {
    return(tibble::tibble(header = character(0), seq = character(0)))
  }
  seq_end <- c(header_idx[-1] - 1L, length(lines))
  tibble::tibble(
    header = sub("^>", "", lines[header_idx]),
    seq = purrr::map2_chr(header_idx + 1L, seq_end, function(s, e) {
      if (s > e) return("")
      paste0(lines[s:e], collapse = "")
    })
  )
}

# ---- Steps 1-3b: make sure the raw GenBank snapshot is complete --------------
# Retrieval (search, sequence and metadata download, completeness checks) lives
# in acquire/A02_genbank_canada.R. With complete snapshot files, as in the
# archived data, it downloads nothing and only checks them.
source(here::here("scripts", "acquire", "A02_genbank_canada.R"), local = TRUE)
acquire_genbank_canada()
# Loaded once, after reconciliation, so Step 6 always sees the complete table.
gb_meta <- readr::read_csv(gb_meta_path, show_col_types = FALSE)

# ---- Step 4: Extract the ITS2 region with ITSx ------------------------------
#
# GenBank sequences carry no marker-subregion metadata, so — unlike GlobalFungi,
# whose records are already restricted to the ITS2 (or ITSboth) barcoding
# region — the text search sweeps in ITS1-only, ITS2-only and full-ITS records
# together. A length-based proxy cannot reliably separate ITS1-only from ITS2
# sequences, because fungal ITS1 is itself commonly > 200 bp. ITSx
# (Bengtsson-Palme et al. 2013) is therefore used to detect and extract the ITS2
# sub-region directly (Fungi HMM profiles) — the GenBank-side analogue of
# GlobalFungi's ITS2/ITSboth restriction. ITSx is run once against the whole
# FASTA (faster than looping in R). See the GenBank methods in
# manuscript/supplemental_SM1.qmd ("GenBank records") for the full
# rationale and citations.

if (!file.exists(gb_itsx_its2) || !file.exists(gb_itsx_its1)) {

  itsx_bin <- Sys.which("ITSx")
  if (!nzchar(itsx_bin))
    stop("ITSx not found on PATH. ITSx requires HMMER 3.x.\n",
         "  Install HMMER:  brew install hmmer  (macOS)  or  sudo apt install hmmer  (Ubuntu)\n",
         "  Then download ITSx from https://microbiology.se/software/itsx/ and place the\n",
         "  'ITSx' script (and its bundled HMM-profile directory) on your PATH.")

  # Drop any input sequence longer than ITSX_MAX_INPUT_LENGTH before ITSx
  # (see the constant's comment above for why this is necessary and harmless).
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
# fragment ALONE, regardless of whether ITS1 was also detected. GlobalFungi
# classifies ITS1 and ITS2 as two separate, independently BLASTn-classified
# pools and never concatenates them (Vetrovsky et al. 2020), so ITS2 fragments
# are matched alone rather than concatenated with ITS1. Note that ITS1
# fragments are NOT independently classified here — a documented simplification
# relative to GlobalFungi (see the GenBank methods in
# manuscript/supplemental_SM1.qmd).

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
# Threshold matches GlobalFungi's documented SH-assignment criterion (BLASTn,
# >= 98.5% identity; globalfungi.com methods).
# --strand both                 : also search the reverse-complement strand;
#                                 a plus-strand-only search silently drops
#                                 queries whose true best match is on the
#                                 minus strand.
# --maxaccepts 0 --maxrejects 0 : exhaustive search — vsearch's defaults stop
#                                 at the first hit clearing --id, which is not
#                                 guaranteed to be the single best match.
#                                 Slower, but worth the one-off cost.
# --top_hits_only               : report every reference tied for the best
#                                 identity (enables the Step 6 tie resolution).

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
  # This join should be ~100% matched by construction: vsearch assigned
  # these SH codes against the same pinned UNITE file that
  # unite_sh_taxonomy.csv was built from. A non-trivial unmatched fraction
  # means that invariant is broken (e.g. the two path entries have drifted
  # apart, or unite_sh_taxonomy.csv is stale relative to the file vsearch
  # actually ran against) — see 00_setup.R.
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

  # ---- Species-level tie resolution, with dark-taxa fix and genus fallback --
  # Exhaustive search + --top_hits_only reports every UNITE reference tied for
  # the best identity for a query (several rows per query is common). Each tied
  # hit is reduced to a "tie identity" unit:
  #   - NAMED species (not ending in "_sp"): the species string. Two tied hits
  #     with the same species but different SH codes are NOT ambiguous
  #     (intraspecific ITS variation can split a species across SH clusters).
  #   - DARK ("_sp") species: the SH code itself, per UNITE's convention
  #     (Nilsson et al. 2019; Ryberg & Nilsson 2018) that dark-taxon identity is
  #     defined by SH cluster membership, not by the uninformative "_sp"
  #     placeholder — two tied "_sp" hits from different SH codes ARE different
  #     dark taxa and must not be collapsed together.
  # A record is retained at SH-level resolution if all tied hits share one tie
  # identity. If they disagree there but every tied hit shares a genus, the
  # record is retained at GENUS-only resolution (sh_code and species set to NA)
  # rather than dropped — "climb to the lowest unambiguous rank" (Heeger et al.
  # 2019). Records ambiguous even at genus level are excluded and logged to
  # gb_ambiguous_path. taxonomic_resolution ("sh"/"genus") records which case
  # applies. See the GenBank methods in
  # manuscript/supplemental_SM1.qmd for the full rationale.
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

  # ---- Diagnostic: does ITS2-only matching (discarding ITS1) cost resolution?
  # Reporting-only cross-tabulation of taxonomic_resolution (sh/genus/excluded)
  # against whether the accession also had a genuine ITS1 detection. If
  # genus/excluded rates are similar regardless of ITS1 presence, the ITS2-only
  # simplification is not measurably costing resolution; no pipeline behaviour
  # depends on this file.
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

  # ITS-region provenance flag, analogous to GlobalFungi's barcoding_region
  # (ITS2 vs ITSboth). Purely informational: every record is matched against
  # UNITE on its ITS2 fragment alone regardless of this flag (see Step 4b). It
  # records whether ITSx also found a genuine standalone ITS1 region in the
  # same source sequence.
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
  # canonicalize_host() in 00_setup.R for the cleaning rules.
  parse_host_from_text <- function(x) {
    pattern   <- "(?:of|on)\\s+([A-Z][a-z]+(?:\\s+[a-z]+)?)"
    has_match <- grepl(pattern, x, perl = TRUE)
    result    <- rep(NA_character_, length(x))
    result[has_match] <- sub(paste0(".*", pattern, ".*"), "\\1", x[has_match], perl = TRUE)
    result
  }
  hits <- dplyr::mutate(hits,
    host_taxon_raw = dplyr::coalesce(
      dplyr::if_else(!is.na(host_gb) & nzchar(trimws(host_gb)), trimws(host_gb), NA_character_),
      parse_host_from_text(isolation_src)
    ),
    host_taxon = canonicalize_host(host_taxon_raw),
    source = "GenBank"
  )

  # NOTE: genbank_emf_canada_long.csv can contain rows with
  # sh_code = NA (genus-resolved rows). Any downstream code that groups, joins
  # or summarises by sh_code must handle NA explicitly — n_distinct(sh_code)
  # here uses na.rm = TRUE so the NA is not counted as its own "distinct SH".
  readr::write_csv(hits, paths$gb_long_out)
}

