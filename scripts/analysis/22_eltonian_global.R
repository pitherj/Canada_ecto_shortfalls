# =============================================================================
# 22_eltonian_global.R  —  Eltonian shortfall: global host associations; summary
# =============================================================================
# PURPOSE
#   Global scope (Part B of the former 18_eltonian.R):
#   Q1: Among EcM host species native to Canada, how many have associated EcM
#       sequence records ANYWHERE in the world?
#   Q2: For each Canadian EcM host species, which and how many EcM fungal
#       species have been associated with it globally?
#   Q3: For each EcM fungal species found in Canada, which and how many EcM
#       host species has it been associated with globally?
#   Then Part C: assemble the Canadian and global interaction lists and write
#   eltonian_summary.csv, which reports both scopes.
#
#   Global data sources:
#     GlobalFungi: full sample metadata (78 MB) — host info from root samples
#                  full SH abundance matrix (13 GB) — fungal species per sample
#     GenBank:     global query for our EcM genera (no Canada filter)
#
#   Every association rests on root-derived evidence (see the ROOT-EVIDENCE
#   RULE in 21_eltonian_canada.R).
#
#   SAME RULES AS THE CANADIAN SCOPE (Part C, task C4). The global records are
#   held to the four rules 21 applies to the Canadian ones:
#     1. GlobalFungi root samples must carry an ITS2 read (barcoding region
#        ITS2 or ITSboth) and must not be experimentally manipulated (as in 02);
#     2. multi-plant host labels are split, every named plant kept as a
#        candidate host (GlobalFungi and GenBank alike);
#     3. misspelled host names are corrected by the same typo rule;
#     4. each record carries the single-candidate-host flag, and the global
#        numbers are reported for all evidence and for single-host evidence.
#   GenBank host names are read by genbank_host_raw() (00_helpers.R), the same
#   function 03 uses for the Canadian records.
#
# INPUTS
#   data_derived/checkpoints/eltonian_canada_objects.rds (21)
#   emf (04); GlobalFungi v5 metadata and SH abundance matrix (13 GB, data_raw)
#   Global GenBank records for our EcM genera: raw snapshots in
#   data_raw/snapshots/ (genbank_global_ecm_meta.csv,
#   genbank_global_ecm_genera_queried.csv); genera not yet queried are
#   fetched from NCBI by acquire/A09 (ENTREZ_KEY in .Renviron)
#
# OUTPUTS (data_derived/eltonian/)
#   eltonian_global_host_coverage.csv    — Q1: Canadian hosts with global data
#   eltonian_global_host_to_fungi.csv    — Q2: per-host EcM fungal associations
#   eltonian_global_fungi_to_hosts.csv   — Q3: per-fungal-species host associations
#   eltonian_global_gb_fungi_to_hosts.csv — Q3, GenBank scope
#   eltonian_global_host_typo_corrections.csv — global host names corrected to
#       a listed Canadian host by the typo rule (as in 21)
#   eltonian_sample_type_tally_global.csv — diagnostic sample_type composition
#       of EcM-positive global GF samples with a dominant_plant_species entry
#   eltonian_interactions.rds — assembled interaction objects
#   eltonian_summary.csv — the headline Eltonian numbers, both scopes
#
# MANUSCRIPT ITEMS IT FEEDS
#   In-text Eltonian results (Canadian and global); the sensitivity check in 24.
#
# RE-RUN WHEN
#   21 is re-run. The global GlobalFungi SH cache is rebuilt automatically when
#   the EcM SH codes change; the global GenBank snapshot is topped up for new
#   genera (downloads on only). Then re-run 24.
# =============================================================================

source(here::here("scripts", "00_setup.R"))

# ---- Files this script writes -------------------------------------------------
# Listed so that run_all.R can delete them before rerunning this step when
# it is forced (ECM_FORCE; see run_all.R). Paths are relative to the project
# root. Nothing in data_raw/ is ever listed here.
OUTPUTS <- c(
  "data_derived/checkpoints/gf_global_ecm_sh_subset.rds",
  "data_derived/checkpoints/gf_global_root_metadata.csv",
  "data_derived/eltonian/eltonian_global_fungi_to_hosts.csv",
  "data_derived/eltonian/eltonian_global_gb_fungi_to_hosts.csv",
  "data_derived/eltonian/eltonian_global_host_coverage.csv",
  "data_derived/eltonian/eltonian_global_host_to_fungi.csv",
  "data_derived/eltonian/eltonian_global_host_typo_corrections.csv",
  "data_derived/eltonian/eltonian_interactions.rds",
  "data_derived/eltonian/eltonian_sample_type_tally_global.csv",
  "data_derived/eltonian/eltonian_summary.csv",
  "data_derived/values/eltonian_values.csv"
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

# =============================================================================
# PART B: Global scope
# =============================================================================
# Paths to full GlobalFungi data (not just Canadian subset)
gf_meta_path <- paths$gf_metadata
gf_sh_path   <- paths$gf_sh_abundance

# Checkpoints for slow operations
global_meta_ckpt <- paths$gf_global_root_meta
global_sh_ckpt   <- paths$gf_global_sh_subset
global_gb_ckpt   <- paths$snap_gb_global_meta  # raw snapshot (data_raw/snapshots)

# ---- B1. GlobalFungi: global root-sample metadata ---------------------------
# Q1 (metadata-only approach): which Canadian host species appear as
# dominant_plant_species in root samples anywhere in the full GlobalFungi DB?

# The cache must hold the two columns rule 1 needs; an older cache without
# them is rebuilt (a cheap local read of the metadata file).
global_meta_cols <- c("sample_ID", "country", "sample_type", "barcoding_region",
                      "manipulated", "dominant_plant_species", "other_plant_species")
if (file.exists(global_meta_ckpt) &&
    !all(global_meta_cols %in% names(readr::read_csv(global_meta_ckpt, n_max = 0,
                                                       show_col_types = FALSE)))) {
  message("Part B1: global root-sample cache lacks barcoding_region/manipulated; rebuilding.")
  file.remove(global_meta_ckpt)
}

if (!file.exists(gf_meta_path)) {
  gf_global_root <- NULL
} else if (file.exists(global_meta_ckpt)) {
  gf_global_root <- readr::read_csv(global_meta_ckpt, show_col_types = FALSE)
} else {
  # Use data.table::fread for speed on large file
  gf_meta_all <- data.table::fread(
    gf_meta_path,
    sep            = "\t",
    quote          = "",
    select         = global_meta_cols,
    showProgress   = TRUE
  )

  # Filter to root samples only
  gf_global_root <- dplyr::filter(gf_meta_all, sample_type == "root")
  rm(gf_meta_all)

  readr::write_csv(gf_global_root, global_meta_ckpt)
}

# Rule 1: the same sample filter as the Canadian data (02): an ITS2 read, and
# no experimental manipulation. The cache keeps every root sample, so the
# numbers before and after the filter can both be reported.
if (!is.null(gf_global_root)) {
  n_gf_global_root_all <- dplyr::n_distinct(gf_global_root$sample_ID)
  gf_global_root <- dplyr::filter(gf_global_root,
                                  barcoding_region %in% c("ITS2", "ITSboth"),
                                  manipulated == "NO")
  n_gf_global_root_kept <- dplyr::n_distinct(gf_global_root$sample_ID)
} else {
  n_gf_global_root_all <- n_gf_global_root_kept <- NA_integer_
}

# ---- B2. Q1: Which Canadian host species have global GF root records? --------

if (!is.null(gf_global_root) && nrow(gf_global_root) > 0) {

  # Build the sample -> host lookup for every global root sample.
  #
  # Multi-host split (global branch). clean_host_name() keeps only a string's
  # first two tokens, so, as in the Canadian branch (Step A2b), the labels are
  # split on commas and semicolons first and every named plant is retained.
  # Both plant fields are stacked, then split, then canonicalized.
  #
  # Rule 4: n_hosts_in_record counts every candidate plant named for the
  # sample, both fields together, exactly as in 21 (Step A2).
  gf_global_n_hosts <- gf_global_root |>
    dplyr::mutate(n_hosts_in_record = n_listed(dominant_plant_species) +
                                      n_listed(other_plant_species)) |>
    dplyr::group_by(sample_ID) |>
    dplyr::summarise(n_hosts_in_record = max(n_hosts_in_record), .groups = "drop")

  gf_root_hosts <- dplyr::bind_rows(
    gf_global_root |>
      dplyr::filter(!is.na(dominant_plant_species)) |>
      dplyr::select(sample_ID, host_raw = dominant_plant_species),
    gf_global_root |>
      dplyr::filter(!is.na(other_plant_species)) |>
      dplyr::select(sample_ID, host_raw = other_plant_species)
  ) |>
    dplyr::mutate(host_items = strsplit(host_raw, "[,;]")) |>
    tidyr::unnest_longer(host_items, values_to = "host_item") |>
    dplyr::mutate(host_clean = clean_host_name(trimws(host_item))) |>
    dplyr::filter(!is.na(host_clean))

  # Rule 3: typo correction, as in 21 (host_typo_corrections(), 00_helpers.R).
  # Each name's correction depends only on that name and the host list, so the
  # GlobalFungi and GenBank names (B4) are checked separately and every
  # correction made is written out at the end of Part B, where it can be
  # checked. (When this rule was introduced the only global correction was
  # "Populus trembuloides" -> Populus tremuloides; no genuine non-Canadian
  # species was changed.)
  gf_global_typos <- host_typo_corrections(gf_root_hosts$host_clean, host_tbl$species)
  gf_root_hosts <- gf_root_hosts |>
    dplyr::mutate(host_clean = correct_host_typos(host_clean, gf_global_typos)) |>
    dplyr::distinct(sample_ID, host_clean) |>
    dplyr::left_join(gf_global_n_hosts, by = "sample_ID")

  # Every distinct host name appearing in a global root sample. Derived from
  # gf_root_hosts rather than rebuilt, so the two cannot disagree.
  global_hosts <- unique(gf_root_hosts$host_clean)

  # Match against our Canadian host list
  canada_hosts_with_global_gf <- intersect(host_tbl$species, global_hosts)
  n_canada_hosts_with_gf <- length(canada_hosts_with_global_gf)
  pct_with_gf <- round(100 * n_canada_hosts_with_gf / n_host_species, 1)

  # Filter to sample_IDs where host is a Canadian EcM host species
  gf_root_canadian_hosts <- dplyr::filter(gf_root_hosts,
                                           host_clean %in% host_tbl$species)

  # Save Q1 result
  q1_host_coverage <- data.frame(
    species         = host_tbl$species,
    has_global_gf   = host_tbl$species %in% canada_hosts_with_global_gf
  )
  readr::write_csv(q1_host_coverage,
                   file.path(paths$out_eltonian, "eltonian_global_host_coverage.csv"))

} else {
  gf_root_canadian_hosts <- NULL
  n_canada_hosts_with_gf <- NA_integer_
  pct_with_gf <- NA_real_
}

# ---- B3. Q2 and Q3: GlobalFungi SH abundance (global, 13 GB) ----------------
# This step requires reading the full 13 GB SH abundance matrix.
# Strategy: select only the SH code columns corresponding to our Canadian EcM
# taxa, filter to root samples, join with metadata for host info.
# This approach efficiently answers Q3 (Canadian EcM fungi → global hosts).
# Q2 (Canadian hosts → global EcM fungi) is derived from the same join.
#
# Memory note: loading just our EcM SH codes (a few hundred columns) from a
# very wide file is much more efficient than loading all 77k+ SH columns.

# Identify our Canadian EcM SH codes (from emf dataset). Computed BEFORE the
# cache is consulted, because it is the key the cache must be checked against.
our_sh_codes <- unique(emf$sh_code[!is.na(emf$sh_code)])

# ---- Staleness check on the cache ------------------------------------------
# This cache is keyed to the EcM SH codes. Checked only for existence, it
# would be reused however much the EcM dataset changed, and would then skew
# the global host-association counts. So it is checked against the current
# SH codes.
#
# Unlike the GenBank cache in Part B4, rebuilding this one costs nothing but
# time: it is a local scan of the GlobalFungi matrix, deterministic, and
# involves no external service whose contents could have moved on. So when it is
# stale it is simply rebuilt, rather than topped up.
gf_sh_cache_stale <- FALSE
if (file.exists(global_sh_ckpt)) {
  cached_sh <- unique(readRDS(global_sh_ckpt)$sh_code)
  # Codes in the cache that are no longer ours: the cache is out of date.
  # (The reverse — ours but absent from the cache — is expected and fine: a code
  # with no non-zero global abundance never appears in the melted result.)
  orphaned <- setdiff(cached_sh, our_sh_codes)
  if (length(orphaned) > 0L) {
    gf_sh_cache_stale <- TRUE
    message("Part B2: global SH subset cache is stale — it holds ",
            length(orphaned), " SH code(s) no longer in the EcM dataset. ",
            "Rebuilding from the GlobalFungi matrix.")
  }
}

if (!file.exists(gf_sh_path)) {
  gf_sh_ecm <- NULL

} else if (file.exists(global_sh_ckpt) && !gf_sh_cache_stale) {
  gf_sh_ecm <- readRDS(global_sh_ckpt)

} else {

  # Always check the file header first to find the intersection of our SH codes
  # with the file's columns. Our codes use a specific UNITE version suffix
  # (e.g., .10FU) which may differ from the version used in GlobalFungi.
  header_cols <- names(data.table::fread(gf_sh_path, sep = "\t", quote = "",
                                          nrows = 0L))
  present_sh <- intersect(our_sh_codes, header_cols)

  if (length(present_sh) == 0L) {
    # Version mismatch: strip version suffix and try prefix matching
    # e.g., "SH1052460.10FU" -> "SH1052460"
    our_sh_prefix   <- sub("\\.[0-9]+FU$", "", our_sh_codes)
    header_prefix   <- sub("\\.[0-9]+FU$", "", header_cols)
    matched_idx     <- match(our_sh_prefix, header_prefix)
    matched_header  <- header_cols[matched_idx[!is.na(matched_idx)]]
    present_sh      <- matched_header
  }

  if (length(present_sh) == 0L) {
    gf_sh_ecm_wide <- NULL
  } else {
    # awk-streaming subset helper (00_setup.R) avoids fread()'s 2^31-byte string
    # limit on the ~13 GB matrix.
    gf_sh_ecm_wide <- read_big_tsv_subset(gf_sh_path, c("sample_ID", present_sh))
  }

  # Melt to long format, filter to non-zero abundances
  gf_sh_ecm <- data.table::melt(
    gf_sh_ecm_wide,
    id.vars       = "sample_ID",
    variable.name = "sh_code",
    value.name    = "abundance",
    variable.factor = FALSE
  ) |>
    dplyr::filter(abundance > 0L) |>
    as.data.frame()
  rm(gf_sh_ecm_wide)

  write_checkpoint_atomically(global_sh_ckpt,
                              function(tmp) saveRDS(gf_sh_ecm, tmp))
}

# ---- B3b. Diagnostic: sample_type tally among EcM-positive global GF -------
#           samples with a dominant_plant_species entry
# Mirrors A2b above (Canadian scope), but for the global scope. The Canadian
# tally is implicitly EcM-only because it is built from `emf`, which is
# already filtered to ectomycorrhizal fungal records (FungalTraits
# primary_lifestyle == "ectomycorrhizal"; see emf_canada_em_only.csv). For
# the two tallies to be directly comparable, this global tally is restricted
# the same way: to global samples carrying >=1 non-zero detection of one of
# our Canadian EcM SH codes. `gf_sh_ecm` (built just above in Part B Step 3)
# already provides exactly that sample set, so this step reuses it rather
# than triggering a second full 13 GB matrix scan. Sample-type and
# dominant_plant_species values still require a fresh (cheap, ~78 MB) read
# of the metadata file, joined here on sample_ID.

global_sampletype_tally_out <- file.path(paths$out_eltonian,
                                         "eltonian_sample_type_tally_global.csv")

if (file.exists(global_sampletype_tally_out)) {
  sample_type_tally_global <- readr::read_csv(global_sampletype_tally_out,
                                              show_col_types = FALSE)
} else if (is.null(gf_sh_ecm) || !file.exists(gf_meta_path)) {
  sample_type_tally_global <- NULL
} else {
  ecm_positive_samples <- unique(gf_sh_ecm$sample_ID)

  gf_meta_minimal <- data.table::fread(
    gf_meta_path,
    sep    = "\t",
    quote  = "",
    select = c("sample_ID", "sample_type", "dominant_plant_species")
  )

  sample_type_tally_global <- gf_meta_minimal |>
    dplyr::filter(sample_ID %in% ecm_positive_samples,
                  !is.na(dominant_plant_species)) |>
    dplyr::distinct(sample_ID, sample_type) |>
    dplyr::count(sample_type, name = "n_samples") |>
    dplyr::arrange(dplyr::desc(n_samples))
  rm(gf_meta_minimal)

  readr::write_csv(sample_type_tally_global, global_sampletype_tally_out)
}

# Q2 and Q3 from GlobalFungi
if (!is.null(gf_sh_ecm) && !is.null(gf_root_canadian_hosts)) {

  # (sh_lookup already loaded in Part A — Step 3b)

  # Attach UNITE species to each SH code observation
  gf_sh_ecm_tax <- dplyr::left_join(gf_sh_ecm, sh_lookup, by = "sh_code") |>
    dplyr::mutate(
      fungal_species = dplyr::if_else(!is.na(species) & !grepl("_sp$", species),
                                       trimws(gsub("_", " ", species)),
                                       NA_character_)
    )

  # Q3: For each Canadian EcM fungal species, which hosts globally (root samples)?
  # NOTE on relationship = "many-to-many": sample_ID is legitimately duplicated
  # on both sides of every join below against gf_root_canadian_hosts.
  # gf_sh_ecm_tax / gf_sh_ecm have one row per (sample_ID, sh_code) with
  # non-zero abundance, so a sample with several co-occurring EcM fungi
  # contributes several rows. gf_root_canadian_hosts can also have >1 row per
  # sample_ID when both dominant_plant_species and other_plant_species
  # resolve to (different) Canadian EcM host species. Each join below
  # therefore enumerates every fungus x host pair co-occurring at a sample —
  # the intended co-occurrence design for this shortfall — and is always
  # followed immediately by distinct(), so the many-to-many expansion never
  # inflates a downstream count.
  q3 <- gf_sh_ecm_tax |>
    dplyr::filter(!is.na(fungal_species)) |>
    dplyr::inner_join(gf_root_canadian_hosts, by = "sample_ID",
                      relationship = "many-to-many") |>
    dplyr::distinct(fungal_species, host_clean) |>
    dplyr::rename(host_species = host_clean) |>
    dplyr::group_by(fungal_species) |>
    dplyr::summarise(
      n_host_species = dplyr::n_distinct(host_species),
      host_species   = paste(sort(unique(host_species)), collapse = "; "),
      .groups        = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(n_host_species))

  readr::write_csv(q3,
                   file.path(paths$out_eltonian, "eltonian_global_fungi_to_hosts.csv"))

  # Q2: For each Canadian host species, which EcM fungal species globally (root)?
  # many-to-many expected here too (see NOTE above Q3) — distinct() follows.
  q2 <- gf_sh_ecm_tax |>
    dplyr::filter(!is.na(fungal_species)) |>
    dplyr::inner_join(gf_root_canadian_hosts, by = "sample_ID",
                      relationship = "many-to-many") |>
    dplyr::distinct(host_clean, fungal_species) |>
    dplyr::rename(host_species = host_clean) |>
    dplyr::filter(host_species %in% host_tbl$species) |>
    dplyr::group_by(host_species) |>
    dplyr::summarise(
      n_ecm_species  = dplyr::n_distinct(fungal_species),
      ecm_species    = paste(sort(unique(fungal_species)), collapse = "; "),
      .groups        = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(n_ecm_species))

  readr::write_csv(q2,
                   file.path(paths$out_eltonian, "eltonian_global_host_to_fungi.csv"))

  # ---- Long-form pair data frames for the interactions Rds (Part C) ---------

  # Host → SH code (global, GF root samples, Canadian hosts only)
  # many-to-many expected here too (see NOTE above Q3) — distinct() follows.
  host_sh_global_gf <- gf_sh_ecm |>
    dplyr::inner_join(gf_root_canadian_hosts, by = "sample_ID",
                      relationship = "many-to-many") |>
    dplyr::filter(host_clean %in% host_tbl$species) |>
    dplyr::distinct(host_species = host_clean, sh_code)

  # Host → named EcM species (global, GF)
  # many-to-many expected here too (see NOTE above Q3) — distinct() follows.
  # Rule 4: single_host is TRUE if any supporting sample named only one
  # candidate plant (as for GenBank in B4 and for Canada in 21).
  host_species_global_gf <- gf_sh_ecm_tax |>
    dplyr::filter(!is.na(fungal_species)) |>
    dplyr::inner_join(gf_root_canadian_hosts, by = "sample_ID",
                      relationship = "many-to-many") |>
    dplyr::filter(host_clean %in% host_tbl$species) |>
    dplyr::group_by(host_species = host_clean, fungal_species) |>
    dplyr::summarise(single_host = any(n_hosts_in_record == 1L), .groups = "drop")

  # Host → genus (global, GF, derived from species)
  host_genus_global_gf <- host_species_global_gf |>
    dplyr::mutate(fungal_genus = sub(" .*", "", fungal_species)) |>
    dplyr::distinct(host_species, fungal_genus)

} else {
  q2 <- NULL
  q3 <- NULL
  host_sh_global_gf      <- NULL
  host_species_global_gf <- NULL
  host_genus_global_gf   <- NULL
}

# ---- B4. Global GenBank: EcM genera queried without Canada filter -----------
# For each of our EcM genera, query GenBank globally (no country constraint)
# and retrieve host_taxon metadata. This answers Q3 from the GenBank side
# (and partially Q1/Q2 by the host_taxon field).
#
# Each genus is searched separately and results are combined.
# The search mirrors 03_genbank_sh_assignment.R but removes AND "Canada"[Country].

# ---- Staleness check on the cache ------------------------------------------
# This cache is keyed to the EcM GENUS list, which comes from `emf`. Checked
# only for existence, it would leave genera added to the dataset with no
# global host associations and nothing to indicate it. The check below compares
# what the cache covers against the genera currently in the dataset, and queries
# only the difference.
our_genera_list <- sort(unique(trimws(emf$genus[!is.na(emf$genus)])))

gb_global_cached <- if (file.exists(global_gb_ckpt))
  readr::read_csv(global_gb_ckpt, show_col_types = FALSE) else NULL

# A genus with no GenBank records contributes no rows, so the cache's own
# genus_queried column cannot show that it was asked about. Without the sidecar
# below, such a genus would look "missing" and be re-queried on every single
# run, forever. The sidecar records what was ASKED; the cache records what came
# back. (If the sidecar is absent, fall back to the cache's own
# column, which is correct for every genus that returned at least one record.)
global_gb_queried_ckpt <- paths$snap_gb_global_queried  # raw snapshot
genera_asked <- if (file.exists(global_gb_queried_ckpt))
  readr::read_csv(global_gb_queried_ckpt, show_col_types = FALSE)$genus else
  character(0L)

genera_cached   <- union(
  if (is.null(gb_global_cached)) character(0L) else unique(gb_global_cached$genus_queried),
  genera_asked)
genera_to_query <- setdiff(our_genera_list, genera_cached)

if (!is.null(gb_global_cached) && length(genera_to_query) == 0L) {
  gb_global_meta <- gb_global_cached
} else {

  source(here::here("scripts", "acquire", "A09_genbank_global.R"), local = TRUE)
  gb_global_meta <- acquire_genbank_global(genera_to_query, genera_cached,
                                           gb_global_cached, global_gb_ckpt,
                                           global_gb_queried_ckpt)
}

# GenBank host names are read with genbank_host_raw() (00_helpers.R), the same
# function 03 uses for the Canadian records. Rule 2: a label naming several
# plants is split, one row per plant; rule 4: n_hosts_in_record counts the
# plants the record names; rule 3: typos are corrected, as for GlobalFungi.
if (nrow(gb_global_meta) > 0) {
  gb_global_meta <- gb_global_meta |>
    dplyr::mutate(gb_row            = dplyr::row_number(),
                  host_taxon_gb     = genbank_host_raw(host_gb, isolation_src),
                  n_hosts_in_record = n_listed(host_taxon_gb),
                  host_items        = strsplit(dplyr::coalesce(host_taxon_gb, ""), "[,;]")) |>
    tidyr::unnest_longer(host_items, values_to = "host_item", keep_empty = TRUE) |>
    dplyr::mutate(host_clean = clean_host_name(trimws(host_item)))
  gb_global_typos <- host_typo_corrections(gb_global_meta$host_clean, host_tbl$species)
  gb_global_meta <- dplyr::mutate(gb_global_meta,
                                  host_clean = correct_host_typos(host_clean, gb_global_typos))

  # Root-evidence rule, global scope. The Canadian GenBank
  # branch in Step A2 keeps only records whose isolation_source names root or
  # ectomycorrhizal material. The same test is applied here, for the same
  # reason and with the same keyword pattern. Without it the two scopes would
  # be defined differently from one another -- the Canadian figures strict and
  # the global ones mixed -- which is worse than applying no filter at all.
  gb_global_root <- gb_global_meta |>
    dplyr::filter(grepl(root_kw, isolation_src, ignore.case = TRUE))

  n_gb_global_with_host <- dplyr::n_distinct(gb_global_root$gb_row[!is.na(gb_global_root$host_clean)])

  # Q3 (GenBank): per fungal genus, which Canadian host species globally?
  gb_q3 <- gb_global_root |>
    dplyr::filter(!is.na(host_clean),
                  host_clean %in% host_tbl$species) |>
    dplyr::distinct(genus_queried, host_clean) |>
    dplyr::rename(fungal_genus = genus_queried, host_species = host_clean) |>
    dplyr::group_by(fungal_genus) |>
    dplyr::summarise(
      n_host_species_gb = dplyr::n_distinct(host_species),
      host_species_gb   = paste(sort(unique(host_species)), collapse = "; "),
      .groups           = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(n_host_species_gb))

  readr::write_csv(gb_q3,
                   file.path(paths$out_eltonian, "eltonian_global_gb_fungi_to_hosts.csv"))

  # Q1 (GenBank): which Canadian host species appear as hosts globally in GB?
  gb_q1_hosts <- unique(gb_global_root$host_clean[
    !is.na(gb_global_root$host_clean) &
      gb_global_root$host_clean %in% host_tbl$species
  ])

  # Long-form GenBank global pairs for the interactions Rds (Part C)
  # Host → genus (global, GenBank, from genus_queried field)
  host_genus_global_gb <- gb_global_root |>
    dplyr::filter(!is.na(host_clean), host_clean %in% host_tbl$species) |>
    dplyr::distinct(host_species = host_clean, fungal_genus = genus_queried)

  # Host → named EcM species (global, GenBank, from organism field)
  # The organism field is the submitter's own label, worldwide, so it includes
  # species not in our Canadian dataset and labels such as "Inocybe sp. 4".
  # Only records whose label is one of our Canadian named species are kept
  # (all_named_fungal_species, Part A), so that the global-scope counts below
  # describe the same species as the Canadian ones. The GlobalFungi pairs are
  # already restricted to Canadian SHs.
  host_species_global_gb <- gb_global_root |>
    dplyr::filter(!is.na(host_clean), host_clean %in% host_tbl$species,
                  !is.na(organism), nzchar(trimws(organism))) |>
    dplyr::mutate(fungal_species = trimws(organism)) |>
    dplyr::filter(fungal_species %in% all_named_fungal_species) |>
    # Rule 4: a pair rests on single-host evidence if any supporting record
    # named only one candidate plant (the same rule as pair_confidence in 21).
    dplyr::group_by(host_species = host_clean, fungal_species) |>
    dplyr::summarise(single_host = any(n_hosts_in_record == 1L), .groups = "drop")

} else {
  gb_q1_hosts            <- character(0L)
  gb_q3                  <- NULL
  host_genus_global_gb   <- NULL
  host_species_global_gb <- NULL
  gb_global_typos        <- NULL
}

# =============================================================================
# PART C: Assemble and save interaction list
# =============================================================================
# Stores 12 long-form pair data frames as a named list in one Rds file.
# Each element has two columns: focal taxon and partner taxon.
# "host_" prefix = host species as focal; reversed = fungal taxon as focal.
# Canada scope: interactions observed in our Canadian EMF dataset.
# Global scope: interactions from GF root samples + GenBank globally.
# =============================================================================

# ---------- Canada scope, host as focal --------------------------------------
host_sh_canada      <- sh_pairs             # cols: host_species, sh_code
host_genus_canada   <- genus_pairs          # cols: host_species, fungal_genus
host_species_canada <- species_pairs_canada # cols: host_species, fungal_species

# ---------- Canada scope, fungal taxon as focal (same rows, roles reversed) --
sh_host_canada      <- dplyr::select(host_sh_canada,      sh_code,       host_species)
genus_host_canada   <- dplyr::select(host_genus_canada,   fungal_genus,  host_species)
species_host_canada <- dplyr::select(host_species_canada, fungal_species, host_species)

# ---------- Global scope, host as focal — combine GF + GenBank ---------------
host_sh_global <- if (!is.null(host_sh_global_gf) && nrow(host_sh_global_gf) > 0) {
  host_sh_global_gf
} else {
  data.frame(host_species = character(0L), sh_code = character(0L))
}

# All evidence, and single-host evidence only (rule 4). The interaction list
# keeps its two-column form; the single-host pairs are used for the summary.
host_species_global_flag <- dplyr::bind_rows(host_species_global_gf,
                                             host_species_global_gb)
host_species_global <- host_species_global_flag |>
  dplyr::distinct(host_species, fungal_species)
species_host_global_single <- host_species_global_flag |>
  dplyr::filter(single_host) |>
  dplyr::distinct(fungal_species, host_species)

# Every global host-name typo correction made (rule 3), for checking.
dplyr::bind_rows(
  if (exists("gf_global_typos")) dplyr::mutate(gf_global_typos, source = "GlobalFungi"),
  if (!is.null(gb_global_typos)) dplyr::mutate(gb_global_typos, source = "GenBank")) |>
  dplyr::filter(status == "corrected") |>
  readr::write_csv(file.path(paths$out_eltonian, "eltonian_global_host_typo_corrections.csv"))

host_genus_global <- dplyr::bind_rows(
  host_genus_global_gf,
  host_genus_global_gb
) |> dplyr::distinct()

# ---------- Global scope, fungal taxon as focal (same rows, roles reversed) --
sh_host_global <- if (nrow(host_sh_global) > 0) {
  dplyr::select(host_sh_global, sh_code, host_species)
} else {
  data.frame(sh_code = character(0L), host_species = character(0L))
}

species_host_global <- if (nrow(host_species_global) > 0) {
  dplyr::select(host_species_global, fungal_species, host_species)
} else {
  data.frame(fungal_species = character(0L), host_species = character(0L))
}

genus_host_global <- if (nrow(host_genus_global) > 0) {
  dplyr::select(host_genus_global, fungal_genus, host_species)
} else {
  data.frame(fungal_genus = character(0L), host_species = character(0L))
}

# ---------- Assemble and save ------------------------------------------------
eltonian_interactions <- list(
  # Canada scope — host species as focal
  host_sh_canada      = host_sh_canada,
  host_species_canada = host_species_canada,
  host_genus_canada   = host_genus_canada,
  # Canada scope — fungal taxon as focal
  sh_host_canada      = sh_host_canada,
  species_host_canada = species_host_canada,
  genus_host_canada   = genus_host_canada,
  # Global scope — host species as focal (GF root + GenBank)
  host_sh_global      = host_sh_global,
  host_species_global = host_species_global,
  host_genus_global   = host_genus_global,
  # Global scope — fungal taxon as focal
  sh_host_global      = sh_host_global,
  species_host_global = species_host_global,
  genus_host_global   = genus_host_global
)

saveRDS(eltonian_interactions,
        file.path(paths$out_eltonian, "eltonian_interactions.rds"))

# =============================================================================
# Summary tables
# =============================================================================

# Mycobiont-focal association counts (named fungal species -> host species),
# for the Eltonian "mycobiont side" paragraph. Canada scope from the Canadian
# EMF dataset; global scope from GlobalFungi root samples + GenBank worldwide
# (species_host_canada / species_host_global are assembled in Part C).
myco_counts <- function(df) {
  if (is.null(df) || nrow(df) == 0L) return(c(n = 0L, mx = 0L))
  cts <- dplyr::count(df, fungal_species, name = "n")
  c(n = nrow(cts), mx = max(cts$n))
}
myco_can  <- myco_counts(species_host_canada)
myco_glob <- myco_counts(species_host_global)
myco_glob_single <- myco_counts(species_host_global_single)

eltonian_summary <- tibble::tibble(
  metric = c(
    # Sample-level host-information coverage (Eltonian intro paragraph)
    "GlobalFungi samples in Canada with >= 1 EcM fungal SH code detected",
    # Canadian-scope denominators and basic interaction counts
    "Canadian EcM host plant species (denominator: BIEN-based native list)",
    "Canadian EcM host genera (denominator: BIEN-based native list)",
    "Canadian host species with >= 1 observed EcM-fungus association in Canada (paired with fungal genus)",
    "Canadian host species with >= 1 observed EcM-fungus association in Canada (paired with fungal SH code)",
    "% of Canadian EcM host species with any documented fungal association in Canada (paired with fungal genus)",
    "% of Canadian EcM host species with any documented fungal association in Canada (paired with fungal SH code)",
    "Canadian EcM fungal genera with >= 1 documented host species in Canada",
    "Canadian EcM SH codes with >= 1 documented host species in Canada",
    "Potential host x EcM-genus interaction pairs (n_hosts × n_EcM_genera; full Canadian scope)",
    "Observed host x EcM-genus interaction pairs (Canadian scope)",
    "% of potential host x EcM-genus interaction pairs observed (Canadian scope)",
    "Mean EcM genera documented per Canadian host species (averaged over hosts with >= 1 association)",
    "Max EcM genera documented for any Canadian host species",
    "Mean Canadian host species per EcM genus (averaged over genera with >= 1 host)",
    "Max Canadian host species for any EcM genus",
    # Species-level interaction matrix: fill rate and occurrence support
    "Named EcM fungal species detected anywhere in the Canadian dataset (full column denominator)",
    "Full host x named-species matrix size (n_host_species x n_named_fungal_species)",
    "Filled cells in full host x named-species matrix (observed host-species x fungal-species pairs)",
    "Empty cells in full host x named-species matrix (no observed pair)",
    "% of full host x named-species matrix cells filled",
    "% of full host x named-species matrix cells empty",
    "Observed host x named-species pairs supported by exactly 1 occurrence (sample/record)",
    "% of observed host x named-species pairs supported by exactly 1 occurrence",
    # Genus-level interaction matrix: fill rate and occurrence support
    "EcM fungal genera detected anywhere in the Canadian dataset (full genus-matrix column denominator)",
    "Full host-genus x fungal-genus matrix size (n_host_genera x n_fungal_genera_total)",
    "Filled cells in full host-genus x fungal-genus matrix (observed host-genus x fungal-genus pairs)",
    "Empty cells in full host-genus x fungal-genus matrix (no observed pair)",
    "% of full host-genus x fungal-genus matrix cells filled",
    "% of full host-genus x fungal-genus matrix cells empty",
    "Observed host-genus x fungal-genus pairs supported by exactly 1 occurrence (sample/record)",
    "% of observed host-genus x fungal-genus pairs supported by exactly 1 occurrence",
    # Global-scope: how well are Canadian hosts and Canadian EcM fungi documented worldwide?
    "Canadian host species recorded as hosts in GlobalFungi root samples anywhere in the world",
    "% of Canadian host species with any global GlobalFungi root record",
    "Canadian host species recorded as hosts in GenBank EcM records anywhere in the world",
    "Canadian host species with documented global EcM-species associations (GlobalFungi root samples)",
    "Canadian EcM species with documented global host associations (GlobalFungi root samples)",
    # Mycobiont-focal: named fungal species with >= 1 documented host species, by scope
    "Named EcM fungal species with >= 1 documented host species (Canada scope)",
    "Max host species documented for any named EcM fungal species (Canada scope)",
    "Named EcM fungal species with >= 1 documented host species (global scope; GlobalFungi root + GenBank worldwide)",
    "Max host species documented for any named EcM fungal species (global scope)",
    "Named EcM fungal species with >= 1 documented host species (global scope; single-host evidence only)",
    "Max host species documented for any named EcM fungal species (global scope; single-host evidence only)",
    "GlobalFungi root samples worldwide (before the region and manipulation filter)",
    "GlobalFungi root samples worldwide used (ITS2 read, not manipulated)"
  ),
  value = c(
    n_gf_samples_total,
    n_host_species,
    n_host_genera,
    n_hosts_with_genus_data <- dplyr::n_distinct(genus_pairs$host_species),
    n_hosts_with_sh_data    <- dplyr::n_distinct(sh_pairs$host_species),
    round(100 * n_hosts_with_genus_data / n_host_species, 1),
    round(100 * n_hosts_with_sh_data    / n_host_species, 1),
    n_genera_with_host,
    n_sh_with_host,
    n_potential_genus,
    n_obs_genus_pairs,
    round(100 * n_obs_genus_pairs / n_potential_genus, 2),
    round(mean(genus_per_host$n_genera), 1),
    max(genus_per_host$n_genera),
    round(mean(host_per_genus$n_hosts), 1),
    max(host_per_genus$n_hosts),
    n_named_fungal_species,
    n_matrix_cells,
    n_cells_filled,
    n_cells_empty,
    pct_cells_filled,
    pct_cells_empty,
    n_pairs_singleton,
    pct_pairs_singleton,
    n_fungal_genera_total,
    n_matrix_cells_genus,
    n_cells_filled_genus,
    n_cells_empty_genus,
    pct_cells_filled_genus,
    pct_cells_empty_genus,
    n_pairs_singleton_genus,
    pct_pairs_singleton_genus,
    ifelse(!is.na(n_canada_hosts_with_gf), n_canada_hosts_with_gf, NA_real_),
    ifelse(!is.na(pct_with_gf), pct_with_gf, NA_real_),
    length(gb_q1_hosts),
    ifelse(!is.null(q2), nrow(q2), NA_real_),
    ifelse(!is.null(q3), nrow(q3), NA_real_),
    unname(myco_can["n"]),
    unname(myco_can["mx"]),
    unname(myco_glob["n"]),
    unname(myco_glob["mx"]),
    unname(myco_glob_single["n"]),
    unname(myco_glob_single["mx"]),
    n_gf_global_root_all,
    n_gf_global_root_kept
  )
)

readr::write_csv(eltonian_summary,
                 file.path(paths$out_eltonian, "eltonian_summary.csv"))


# =============================================================================
# Values for the documents
# =============================================================================
# Eltonian numbers used in the text, from eltonian_summary.csv, and the
# shares of named species lacking a documented host.
# The manuscript and SM1 read these by key (see write_values() in 00_helpers.R);
# they compute nothing themselves.
dv_rows <- summary_value_rows(
  readr::read_csv(file.path(paths$out_eltonian, "eltonian_summary.csv"), show_col_types = FALSE),
  c(
    elt_pct_empty_species = "% of full host x named-species matrix cells empty",
    elt_pct_empty_genus = "% of full host-genus x fungal-genus matrix cells empty",
    elt_pct_singleton_species = "% of observed host x named-species pairs supported by exactly 1 occurrence",
    elt_pct_singleton_genus = "% of observed host-genus x fungal-genus pairs supported by exactly 1 occurrence",
    elt_host_species = "Canadian EcM host plant species (denominator: BIEN-based native list)",
    elt_filled_species = "Filled cells in full host x named-species matrix (observed host-species x fungal-species pairs)",
    elt_filled_genus = "Filled cells in full host-genus x fungal-genus matrix (observed host-genus x fungal-genus pairs)",
    elt_cells_species = "Full host x named-species matrix size (n_host_species x n_named_fungal_species)",
    elt_cells_genus = "Full host-genus x fungal-genus matrix size (n_host_genera x n_fungal_genera_total)",
    myco_can_max = "Max host species documented for any named EcM fungal species (Canada scope)",
    myco_glob_max = "Max host species documented for any named EcM fungal species (global scope)",
    n_named_fungi = "Named EcM fungal species detected anywhere in the Canadian dataset (full column denominator)",
    myco_can_n = "Named EcM fungal species with >= 1 documented host species (Canada scope)",
    myco_glob_n = "Named EcM fungal species with >= 1 documented host species (global scope; GlobalFungi root + GenBank worldwide)",
    elt_singleton_species = "Observed host x named-species pairs supported by exactly 1 occurrence (sample/record)",
    elt_singleton_genus = "Observed host-genus x fungal-genus pairs supported by exactly 1 occurrence (sample/record)",
    myco_glob_n_single = "Named EcM fungal species with >= 1 documented host species (global scope; single-host evidence only)",
    myco_glob_max_single = "Max host species documented for any named EcM fungal species (global scope; single-host evidence only)",
    gf_global_root_all = "GlobalFungi root samples worldwide (before the region and manipulation filter)",
    gf_global_root_used = "GlobalFungi root samples worldwide used (ITS2 read, not manipulated)"
  ))
dv_v <- function(k) as.numeric(dv_rows$value[dv_rows$key == k])
dv_linn <- readr::read_csv(file.path(paths$out_linnean, "linnean_summary.csv"), show_col_types = FALSE)
dv_sp_named <- as.numeric(dv_linn$value[dv_linn$metric ==
  "Unique named species (UNITE taxonomy, excl. _sp; combined dataset)"][1])
write_values(dplyr::bind_rows(
  dv_rows,
  value_row("myco_can_lacking", "Named EcM species without a documented host (Canada scope)",
            dv_v("n_named_fungi") - dv_v("myco_can_n")),
  value_row("myco_glob_lacking", "Named EcM species without a documented host (global scope)",
            dv_v("n_named_fungi") - dv_v("myco_glob_n")),
  value_row("myco_can_pct_lacking", "% of named EcM species without a documented host (Canada scope)",
            100 * (dv_v("n_named_fungi") - dv_v("myco_can_n")) / dv_v("n_named_fungi")),
  value_row("myco_glob_pct_lacking", "% of named EcM species without a documented host (global scope)",
            100 * (dv_v("n_named_fungi") - dv_v("myco_glob_n")) / dv_v("n_named_fungi")),
  value_row("myco_glob_lacking_single",
            "Named EcM species without a documented host (global scope; single-host evidence only)",
            dv_v("n_named_fungi") - dv_v("myco_glob_n_single")),
  value_row("myco_glob_pct_lacking_single",
            "% of named EcM species without a documented host (global scope; single-host evidence only)",
            100 * (dv_v("n_named_fungi") - dv_v("myco_glob_n_single")) / dv_v("n_named_fungi")),
  value_row("host_unresolved_pct",
            "% of named EcM species (Linnean count) without a documented Canadian host (Abstract)",
            100 * (1 - dv_v("myco_can_n") / dv_sp_named))
), "eltonian")
