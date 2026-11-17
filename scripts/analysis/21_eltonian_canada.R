# =============================================================================
# 21_eltonian_canada.R  —  Eltonian shortfall: host-fungus interactions in Canada
# =============================================================================
# PURPOSE
#   What proportion of potential EcM host–fungus interactions in Canada have
#   been observed in our dataset?
#   Host species: BIEN-based native Canadian EcM hosts (06_native_host_list.R)
#   Fungal taxa:  EcM sequences from GenBank and GlobalFungi in our dataset
#
#   This is Part A (steps A1-A4) of the former 18_eltonian.R. Its Part B
#   (global scope) and Part C (assembly) are now 22_eltonian_global.R, and its
#   steps A5-A9 (host-coverage rasters and Figure 4) are 23_eltonian_host_maps.R.
#   The objects those two need are saved at the end of this script.
#
#   Every association rests on root-derived evidence (ROOT-EVIDENCE RULE).
#
# INPUTS
#   emf (04); data_derived/ecm_native_canada_host_species.csv (06);
#   paths$unite_taxonomy (02)
#
# OUTPUTS (data_derived/eltonian/ unless shown)
#   eltonian_host_list.csv
#   eltonian_host_matching.csv — the ANALYSIS table: one
#       row per (record x named plant), root-derived evidence only; record_id
#       ("GF:<sample>" or "GB:<accession>") and abundance (GlobalFungi reads;
#       NA for GenBank) let every pair be traced to its records
#   eltonian_host_names_metadata.csv — the DESCRIPTIVE
#       inventory: the same rows without the root-evidence restriction, plus a
#       `root_evidence` flag. Backs the host-name quality tables (S2, S3)
#   eltonian_host_names_unmatched.csv — every cleaned Canadian host name not
#       in the host list, with its count, and the automatic typo correction
#       made, if any (see A2b)
#   eltonian_matrix_genus.csv, eltonian_matrix_sh.csv,
#   eltonian_matrix_species.csv — host x fungal-taxon binary matrices,
#       trimmed to taxa with >= 1 observed pair
#   eltonian_species_occurrence_counts.csv — per host-species x
#       named-fungal-species pair, count of supporting samples/records
#   eltonian_matrix_genus_genus.csv — host-genus x fungal-genus matrix
#   eltonian_genus_occurrence_counts.csv — per host-genus x fungal-genus pair,
#       count of supporting samples/records
#   eltonian_pair_confidence.csv — observed pairs resting on single-plant
#       ("unambiguous") versus multi-plant ("ambiguous") samples
#   eltonian_sensitivity_confidence.csv — the headline Canadian numbers
#       recomputed from unambiguous evidence only
#   eltonian_sample_type_tally_canada.csv, eltonian_sample_type_tally_canada_all.csv
#       — diagnostic sample_type composition of EcM-positive Canadian GF samples
#   eltonian_genbank_tissue_tally_canada.csv — diagnostic tissue-type
#       composition of Canadian GenBank EcM records with host information
#   data_derived/checkpoints/eltonian_canada_objects.rds — hand-over to 22, 23
#
# MANUSCRIPT ITEMS IT FEEDS
#   Tables S2 and S3, in-text Canadian Eltonian results (through 22, which
#   writes eltonian_summary.csv), and the sensitivity check in 24.
#
# RE-RUN WHEN
#   The EcM dataset (04) or the host list (06) change. Then re-run 22 onward.
#
# ROOT-EVIDENCE RULE
# IMPORTANT NOTE on the root-evidence rule:
#   Every fungus-host association reported by this script rests on root-derived
#   evidence, by two different mechanisms:
#     GlobalFungi — samples have a 'dominant_plant_species' field recording
#       which plant species dominates the sample site. This can only be
#       interpreted as the likely mycorrhizal host when sample_type == "root"
#       (i.e. a direct root sample rather than bulk soil or another substrate).
#       The same logic applies to 'other_plant_species'.
#     GenBank — there is no controlled sample-type field, so we require the
#       free-text isolation_source to name root or ectomycorrhizal material
#       (keyword rule root_kw, Step A2-0). Records from soil, rhizosphere,
#       non-root tissue, a habitat description, or a blank field are excluded
#       from all association analyses; they remain in the taxonomic and
#       geographic assessments carried out by the other scripts.
#   This constraint is applied throughout both Part A and Part B. Multi-plant
#   host labels are split so every named plant is a candidate host (Step A2b).
#   History: repro/CHANGELOG.md.
#
# CONTENTS
#   A1    host species list            A3-A3d  interaction matrices, fill,
#   A2    host strings; tissue rules           confidence, sensitivity
#   A2b   split multi-plant labels;    A4      coverage statistics
#         correct host-name typos      Hand-over to 22 and 23
#   A2c-d sample-type and tissue tallies (diagnostics)
# =============================================================================

source(here::here("scripts", "00_setup.R"))

# ---- Files this script writes -------------------------------------------------
# Listed so that run_all.R can delete them before rerunning this step when
# it is forced (ECM_FORCE; see run_all.R). Paths are relative to the project
# root. Nothing in data_raw/ is ever listed here.
OUTPUTS <- c(
  "data_derived/checkpoints/eltonian_canada_objects.rds",
  "data_derived/eltonian/eltonian_genbank_tissue_tally_canada.csv",
  "data_derived/eltonian/eltonian_genus_occurrence_counts.csv",
  "data_derived/eltonian/eltonian_host_list.csv",
  "data_derived/eltonian/eltonian_host_matching.csv",
  "data_derived/eltonian/eltonian_host_names_metadata.csv",
  "data_derived/eltonian/eltonian_host_names_unmatched.csv",
  "data_derived/eltonian/eltonian_matrix_genus.csv",
  "data_derived/eltonian/eltonian_matrix_genus_genus.csv",
  "data_derived/eltonian/eltonian_matrix_sh.csv",
  "data_derived/eltonian/eltonian_matrix_species.csv",
  "data_derived/eltonian/eltonian_pair_confidence.csv",
  "data_derived/eltonian/eltonian_sample_type_tally_canada.csv",
  "data_derived/eltonian/eltonian_sample_type_tally_canada_all.csv",
  "data_derived/eltonian/eltonian_sensitivity_confidence.csv",
  "data_derived/eltonian/eltonian_species_occurrence_counts.csv",
  "data_derived/tables/table_s2.csv",
  "data_derived/tables/table_s3.csv",
  "data_derived/values/eltonian_canada_values.csv"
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

# =============================================================================
# PART A: Canadian scope
# =============================================================================

# ---- A1. Load Canadian EcM host species list ---------------------------------

if (!file.exists(paths$host_species)) {
  stop("Host species file not found: ", paths$host_species,
       "\nRun 06_native_host_list.R first.")
}
host_tbl <- readr::read_csv(paths$host_species, show_col_types = FALSE)
n_host_species <- nrow(host_tbl)
n_host_genera  <- dplyr::n_distinct(sub("^(\\S+).*", "\\1", host_tbl$species))
readr::write_csv(host_tbl, file.path(paths$out_eltonian, "eltonian_host_list.csv"))

# ---- A2. Extract and clean host strings from EMF dataset (Canadian records) --
# IMPORTANT: dominant_plant_species and other_plant_species are only reliable
# host indicators for root samples (sample_type == "root"). For soil and other
# sample types these fields record the dominant plant at the site but do NOT
# imply a direct mycorrhizal association.
#
# Root-evidence rule. A GenBank record contributes a host association only if
# its free-text isolation_source names root or ectomycorrhizal material, using
# the SAME keyword rule as the tissue tally in Step A2c below. GlobalFungi host
# links are root-samples-only, so both databases are held to one evidential
# standard. This matters because both branches feed `host_long`, and
# `matched_interactions` (Step A3) is the sole ancestor of every downstream
# host-association statistic. A fungus sequenced from soil beside a tree is
# not evidence that the tree was its partner.

# ---- A2-0. Tissue keyword rules (shared by Step A2 and the tally in A2c) -----
# Defined here, ABOVE their first use, so the host-record restriction in A2 and
# the descriptive tally in A2c can never drift apart. Word boundaries (\\b) are
# used where a bare substring would produce false positives -- most importantly
# "stem", which is a substring of "root system" (184 records).
#
#   root_kw   root / ectomycorrhizal material
#   soil_kw   soil, rhizosphere, or forest-floor duff
#   tiss_kw   plainly non-root fungal or plant tissue (sporocarps, leaves,
#             needles, bark, stems, algal thallus)
root_kw <- "root|mycorrhiz|\\becm\\b"
soil_kw <- "soil|rhizosphere|\\bduff\\b"
tiss_kw <- paste0("basidiocarp|sporocarp|\\bleaf\\b|\\bleaves\\b|\\bneedle",
                  "s?\\b|\\bbark\\b|\\bstem\\b|thallus|macroalga")

# How many plant names does a free-text label contain? Labels separate plants
# with commas or semicolons. A missing label contributes no candidate plants.
n_listed <- function(x) {
  ifelse(is.na(x), 0L, lengths(strsplit(x, "[,;]")))
}

# Root samples only for GlobalFungi dominant/other plant species fields.
# n_hosts_in_record counts ALL candidate plants named for the sample, i.e. the
# dominant_plant_species and other_plant_species fields added together. It is
# the sample-level count, not the per-field count, and it is what the
# confidence flag below keys on -- see the note in Step A2b.
emf_gf_root <- dplyr::filter(emf,
                               source == "GlobalFungi",
                               sample_type == "root") |>
  dplyr::mutate(n_hosts_in_record = n_listed(dominant_plant_species) +
                                    n_listed(other_plant_species),
                # record_id identifies the source record so every host-fungus
                # pair can be traced back to it (Part C, task C6): the
                # GlobalFungi sample, or the GenBank accession below. abundance
                # is the SH's read count in that sample.
                record_id = paste0("GF:", sample_ID))

# host_long_all is the FULL inventory of host strings carried by the metadata:
# every GlobalFungi root-sample plant field, and every GenBank host field
# whatever the tissue. It is kept because the paper asks two different
# questions of these strings:
#
#   * The host-NAME inventory -- how many distinct plant names appear at all,
#     and how many are ornamentals, misspellings, or otherwise unusable -- is a
#     statement about metadata quality, and should see every recorded name.
#     Supplemental Tables S2 and S3 are built from this.
#   * The host-ASSOCIATION analysis is a statement about evidence, and takes
#     only root-derived records (the `root_evidence` flag below).
#
# Building one table and filtering it guarantees the two can never drift apart.
host_long_all <- dplyr::bind_rows(

  # dominant_plant_species: root samples only
  emf_gf_root |>
    dplyr::filter(!is.na(dominant_plant_species)) |>
    dplyr::select(record_id, abundance, sh_code, genus, species, n_hosts_in_record,
                  dominant_plant_species) |>
    dplyr::rename(host_raw = dominant_plant_species) |>
    dplyr::mutate(host_field = "dominant_plant_species",
                  root_evidence = TRUE),

  # other_plant_species: root samples only
  emf_gf_root |>
    dplyr::filter(!is.na(other_plant_species)) |>
    dplyr::select(record_id, abundance, sh_code, genus, species, n_hosts_in_record,
                  other_plant_species) |>
    dplyr::rename(host_raw = other_plant_species) |>
    dplyr::mutate(host_field = "other_plant_species",
                  root_evidence = TRUE),

  # host_taxon: the GenBank host field, for every record that has one. The
  # root-evidence test is RECORDED here rather than applied here, so that the
  # descriptive inventory keeps the full set (see the note above). Only records
  # whose isolation_source names root or ectomycorrhizal material carry
  # root_evidence = TRUE and so reach the association analyses; the rest (soil,
  # rhizosphere, habitat descriptions, non-root tissue, or a blank field) are
  # excluded from every host-association result, though they remain in the
  # taxonomic and geographic assessments elsewhere in the paper.
  # A GenBank record has only one host field, so its candidate-plant count is
  # simply the number of names in that field (almost always exactly one).
  emf |>
    dplyr::filter(source == "GenBank", !is.na(host_taxon)) |>
    dplyr::mutate(n_hosts_in_record = n_listed(host_taxon),
                  root_evidence = grepl(root_kw, isolation_src,
                                        ignore.case = TRUE),
                  # A GenBank record is one sequence, so it has no read count:
                  # abundance is NA (not applicable), not zero.
                  record_id = paste0("GB:", accession)) |>
    dplyr::select(record_id, abundance, sh_code, genus, species, n_hosts_in_record,
                  root_evidence, host_taxon) |>
    dplyr::rename(host_raw = host_taxon) |>
    dplyr::mutate(host_field = "host_taxon")
)

# ---- A2b. Split multi-species host labels; correct host-name typos ----------
# Some metadata fields name several plants for a single sample, e.g.
# "Picea mariana, Picea glauca, Pinus banksiana". canonicalize_host() keeps only
# the first two words of a string, so without splitting, every plant after the
# first would be lost (e.g. Picea glauca, named in 36 of the 44 Canadian root
# samples, would be captured from none of them).
#
# We split each label on commas and semicolons and treat every named plant
# as its own candidate host. Because a fungus found in a sample that listed
# eight plants is much weaker evidence than one found where only a single plant
# was named, we record how many plants were named and derive a confidence
# label. Nothing is discarded; the weaker records are flagged so they can be
# reported separately or excluded in a sensitivity check.
#
#   host_items / host_item  the individual plant names cut out of host_raw
#   host_rank               position within this field's label (1 = first)
#   n_hosts_in_field        how many plants THIS field named
#   n_hosts_in_record       how many candidate plants the whole source record
#                           named (see below)
#   pair_confidence         "unambiguous" if the source record named exactly
#                           one candidate plant, "ambiguous" if several
#
# WHY THE CONFIDENCE FLAG USES n_hosts_in_record, NOT n_hosts_in_field.
# A GlobalFungi root sample carries two host fields. Reading them separately
# would call a sample "unambiguous" whenever dominant_plant_species named a
# single plant -- even when other_plant_species listed seven more at the same
# sample. That is exactly the ambiguity the flag exists to record, so the count
# is taken over the whole record. In this dataset 8 of the 44 Canadian root
# samples name a single plant; 31 name eight and 5 name eleven.
#
# RECOVERING THE PRE-REVISION BEHAVIOUR: filter(host_rank == 1 &
# n_hosts_in_field == 1) on host_long returns exactly the rows the script
# produced before the splitting step was added.

host_long_all <- host_long_all |>
  dplyr::mutate(
    host_items       = strsplit(host_raw, "[,;]"),
    n_hosts_in_field = lengths(host_items)
  ) |>
  tidyr::unnest_longer(host_items,
                       values_to  = "host_item",
                       indices_to = "host_rank") |>
  dplyr::mutate(host_item = trimws(host_item)) |>
  dplyr::filter(nzchar(host_item))

# Misspelled host names. Each cleaned name that is not in the host list is
# checked by host_typo_corrections() (00_setup.R): it is corrected only when
# its epithet is within two letters of exactly one listed congener. Every
# unmatched name, corrected or not, is written with its record count to
# eltonian_host_names_unmatched.csv, so new misspellings can be seen at each
# update. Applied to the Canadian records only: in the global branch (B2) a
# real non-Canadian species could lie within two letters of a Canadian
# congener, and correcting it would be wrong.
host_long_all <- dplyr::mutate(host_long_all, host_clean = clean_host_name(host_item))
host_typos <- host_typo_corrections(host_long_all$host_clean, host_tbl$species)
host_typos |>
  dplyr::left_join(dplyr::count(host_long_all, host_name = host_clean, name = "n_host_items"),
                   by = "host_name") |>
  dplyr::arrange(status, dplyr::desc(n_host_items)) |>
  readr::write_csv(file.path(paths$out_eltonian, "eltonian_host_names_unmatched.csv"))

host_long_all <- host_long_all |>
  dplyr::mutate(
    host_clean      = correct_host_typos(host_clean, host_typos),
    host_genus     = sub("^(\\S+).*", "\\1", host_clean),
    matched         = host_clean %in% host_tbl$species,
    match_genus     = host_genus %in% sub("^(\\S+).*", "\\1", host_tbl$species),
    pair_confidence = dplyr::if_else(n_hosts_in_record == 1L,
                                     "unambiguous", "ambiguous")
  )

# The descriptive inventory: every host name the metadata carries, with the
# root_evidence flag showing which ones reach the association analyses.
# Supplemental Tables S2 and S3 are built from this file.
readr::write_csv(host_long_all,
                 file.path(paths$out_eltonian,
                           "eltonian_host_names_metadata.csv"))

# The analysis table: root-derived evidence only. Everything downstream of this
# point uses host_long, so the root-evidence rule applies to every reported
# association statistic, map, and matrix.
host_long <- dplyr::filter(host_long_all, root_evidence)

n_matched       <- sum(host_long$matched,     na.rm = TRUE)
n_genus_matched <- sum(host_long$match_genus, na.rm = TRUE)

readr::write_csv(host_long,
                 file.path(paths$out_eltonian, "eltonian_host_matching.csv"))

# ---- A2c. Diagnostic: sample_type tally among Canadian GF samples with a -----
#           dominant_plant_species entry
# This does NOT change the root-only filtering used above (A2) or anywhere
# else in the script -- it is purely descriptive, to quantify how much
# dominant_plant_species data exist for sample types other than "root" (e.g.
# soil) that are excluded from host matching because, per the note at the top
# of this script, dominant_plant_species/other_plant_species are only
# interpretable as a likely host for direct root samples.
#
# Counted at the distinct-sample level (sample_ID), not row level, because
# `emf` carries one row per (sample x SH code): a sample with several
# co-occurring EcM detections would otherwise be tallied once per detection.

# Denominator for the diagnostic tally and for the host-information-coverage
# statistic reported in the manuscript (Eltonian intro paragraph): all
# distinct Canadian GlobalFungi samples with >= 1 EcM fungal SH code detected
# (i.e. every sample_type, not just those with dominant_plant_species filled
# in -- that restriction is applied below).
n_gf_samples_total <- emf |>
  dplyr::filter(source == "GlobalFungi") |>
  dplyr::distinct(sample_ID) |>
  nrow()

sample_type_tally_canada <- emf |>
  dplyr::filter(source == "GlobalFungi", !is.na(dominant_plant_species)) |>
  dplyr::distinct(sample_ID, sample_type) |>
  dplyr::count(sample_type, name = "n_samples") |>
  dplyr::arrange(dplyr::desc(n_samples))

readr::write_csv(sample_type_tally_canada,
                 file.path(paths$out_eltonian, "eltonian_sample_type_tally_canada.csv"))

# Companion tally over ALL EcM-positive Canadian GlobalFungi samples, i.e.
# without the "has a dominant_plant_species entry" restriction applied above.
# It lets the manuscript state what proportion of the Canadian EcM-bearing
# samples are root samples, against the worldwide GlobalFungi figure (tallied
# in 02_globalfungi_canada.R): thin root coverage is a Canadian sampling gap rather
# than a property of the database.
sample_type_tally_canada_all <- emf |>
  dplyr::filter(source == "GlobalFungi") |>
  dplyr::distinct(sample_ID, sample_type) |>
  dplyr::count(sample_type, name = "n_samples") |>
  dplyr::mutate(pct = round(100 * n_samples / sum(n_samples), 1)) |>
  dplyr::arrange(dplyr::desc(n_samples))

readr::write_csv(sample_type_tally_canada_all,
                 file.path(paths$out_eltonian,
                           "eltonian_sample_type_tally_canada_all.csv"))

# ---- A2d. Diagnostic: tissue-type tally among Canadian GenBank records with -
#           host information (host_taxon)
# Mirrors A2c above, but for GenBank. Unlike GlobalFungi, GenBank has no
# controlled-vocabulary sample_type field -- the closest analogue is the
# free-text 'isolation_src' field (NCBI /isolation_source qualifier), which is
# heterogeneous (65 distinct strings in this dataset, e.g. "root system",
# "ectomycorrhiza", "soil adjacent to Pinus albicaulis", "40 year-old
# Douglas-fir stand").
#
# This tally is not purely descriptive: Step
# A2 applies exactly the same root_kw test to decide which GenBank records may
# contribute a host association. The categories below therefore also document
# what was kept and what was excluded. Records counted under "Root /
# ectomycorrhizal tissue" and "Root and soil both mentioned" are the ones
# retained (they match root_kw); the other three categories are excluded.
#
# Tissue categories are assigned by keyword search (case-insensitive) on
# isolation_src, in this priority order:
#   Root / ectomycorrhizal tissue  - matches root_kw and no soil keyword
#   Root and soil both mentioned   - matches BOTH root_kw and soil_kw (e.g.
#                                     "mycorrhizal root tips of Pinus
#                                     albicaulis ... and soil adjacent to
#                                     Pinus albicaulis"). Not a mixed
#                                     sample: in this dataset all such
#                                     strings describe root material collected
#                                     from a site where soil was also sampled,
#                                     so they are treated as root evidence.
#   Soil / rhizosphere / duff      - matches soil_kw, no root keyword
#   Non-root tissue                - plainly non-root fungal or plant tissue
#                                     (sporocarp, leaf, needle, bark, stem,
#                                     algal thallus); matches tiss_kw only
#   Habitat description only       - text present but naming no material at
#                                     all (stand age, forest type, locality),
#                                     so the tissue sampled is unknown rather
#                                     than known to be non-root
#   Not recorded                   - isolation_src missing entirely
#
# Counted at the record level (one row = one GenBank accession; confirmed
# 1:1 in this dataset, unlike the long-format GF rows in A2c).

genbank_canada <- dplyr::filter(emf, source == "GenBank")
n_gb_total <- nrow(genbank_canada)

genbank_with_host <- dplyr::filter(genbank_canada, !is.na(host_taxon))
n_gb_with_host <- nrow(genbank_with_host)

genbank_tissue <- genbank_with_host |>
  dplyr::mutate(
    has_root   = grepl(root_kw, isolation_src, ignore.case = TRUE),
    has_soil   = grepl(soil_kw, isolation_src, ignore.case = TRUE),
    has_tissue = grepl(tiss_kw, isolation_src, ignore.case = TRUE),
    tissue_category = dplyr::case_when(
      is.na(isolation_src)        ~ "Not recorded",
      has_root & has_soil         ~ "Root and soil both mentioned",
      has_root                    ~ "Root / ectomycorrhizal tissue",
      has_soil                    ~ "Soil / rhizosphere / duff",
      has_tissue                  ~ "Non-root tissue",
      TRUE                        ~ "Habitat description only"
    )
  )

# Three roll-up rows are appended so the manuscript can quote the grouped
# figures without re-deriving them from the six categories:
#   "Root-derived (retained ...)"  = the records that pass the root_kw test in
#                                    Step A2 and so contribute host associations
#   "Tissue provenance unknown"    = blank field + habitat-only descriptions;
#                                    these say nothing about the material
#   "Demonstrably non-root"        = soil / rhizosphere / duff + non-root tissue
# The second and third are the correction to the submitted text, which lumped
# them together as "likely derived from samples other than ectomycorrhiza or
# host roots" -- a claim the habitat-only strings do not support.
.tcat <- function(...) sum(genbank_tissue$tissue_category %in% c(...))

genbank_tissue_tally_canada <- dplyr::bind_rows(
  tibble::tibble(category = "Total EcM fungal records",      n = n_gb_total),
  tibble::tibble(category = "Records with host information", n = n_gb_with_host),
  genbank_tissue |>
    dplyr::count(tissue_category, name = "n") |>
    dplyr::rename(category = tissue_category) |>
    dplyr::arrange(dplyr::desc(n)),
  tibble::tibble(
    category = c("Root-derived (retained for host associations)",
                 "Tissue provenance unknown (blank or habitat only)",
                 "Demonstrably non-root (soil, rhizosphere, duff, other tissue)"),
    n = c(.tcat("Root / ectomycorrhizal tissue", "Root and soil both mentioned"),
          .tcat("Not recorded", "Habitat description only"),
          .tcat("Soil / rhizosphere / duff", "Non-root tissue")))
)

readr::write_csv(genbank_tissue_tally_canada,
                 file.path(paths$out_eltonian, "eltonian_genbank_tissue_tally_canada.csv"))

# ---- A3. Build interaction matrices ------------------------------------------

matched_interactions <- dplyr::filter(host_long, matched)

genus_pairs <- matched_interactions |>
  dplyr::filter(!is.na(genus)) |>  # na.rm: records admitted by the family rule without a genus label have genus = NA (04)
  dplyr::distinct(host_clean, genus) |>
  dplyr::rename(host_species = host_clean, fungal_genus = genus)

genus_matrix <- genus_pairs |>
  dplyr::mutate(present = 1L) |>
  tidyr::pivot_wider(id_cols = host_species, names_from = fungal_genus,
                     values_from = present, values_fill = 0L)
readr::write_csv(genus_matrix,
                 file.path(paths$out_eltonian, "eltonian_matrix_genus.csv"))

# A given host x fungus pair may be supported by several records of differing
# quality (see the confidence flag added in Step A2b). We take the best
# available evidence: if ANY supporting record came from a sample naming a
# single plant, the pair is "unambiguous"; if the pair rests entirely on
# samples that named several candidate plants, it is "ambiguous".
sh_pairs <- matched_interactions |>
  dplyr::filter(!is.na(sh_code)) |>   # genus-resolved GenBank rows carry sh_code = NA
  dplyr::group_by(host_species = host_clean, sh_code) |>
  dplyr::summarise(
    pair_confidence = dplyr::if_else(any(pair_confidence == "unambiguous"),
                                     "unambiguous", "ambiguous"),
    .groups = "drop"
  )

sh_matrix <- sh_pairs |>
  dplyr::mutate(present = 1L) |>
  tidyr::pivot_wider(id_cols = host_species, names_from = sh_code,
                     values_from = present, values_fill = 0L)
readr::write_csv(sh_matrix,
                 file.path(paths$out_eltonian, "eltonian_matrix_sh.csv"))

# ---- A3b. Species-level Canada pairs ----------------------------------------
# Join sh_pairs with UNITE taxonomy to resolve SH codes → named species
sh_lookup <- readr::read_csv(paths$unite_taxonomy, show_col_types = FALSE)
species_pairs_canada <- sh_pairs |>
  dplyr::left_join(
    sh_lookup |> dplyr::select(sh_code, species),
    by = "sh_code"
  ) |>
  dplyr::mutate(
    fungal_species = dplyr::if_else(
      !is.na(species) & !grepl("_sp$", species),
      trimws(gsub("_", " ", species)),
      NA_character_
    )
  ) |>
  dplyr::filter(!is.na(fungal_species)) |>
  # Same best-available-evidence rule as sh_pairs above, applied one level up:
  # several SH codes can resolve to the same named species, so a host x species
  # pair is unambiguous if any of its supporting SH-level pairs was.
  dplyr::group_by(host_species, fungal_species) |>
  dplyr::summarise(
    pair_confidence = dplyr::if_else(any(pair_confidence == "unambiguous"),
                                     "unambiguous", "ambiguous"),
    .groups = "drop"
  )

# ---- A3c. Species-level matrix, fill statistics, and occurrence counts -------
# Trimmed host x named-EcM-species matrix, following the same convention as
# eltonian_matrix_genus.csv / eltonian_matrix_sh.csv above: rows and columns
# only for taxa with >= 1 observed pair, NOT the full host x species
# denominator. We report the full 147 x 1079 grid as a numeric fill statistic
# below rather than materializing it as a mostly-empty CSV.

species_matrix <- species_pairs_canada |>
  dplyr::mutate(present = 1L) |>
  tidyr::pivot_wider(id_cols = host_species, names_from = fungal_species,
                     values_from = present, values_fill = 0L)
readr::write_csv(species_matrix,
                 file.path(paths$out_eltonian, "eltonian_matrix_species.csv"))

# Full-matrix fill statistics. Unlike the matrix CSV above (trimmed to taxa
# with data), the fill rate is calculated against the FULL potential host x
# named-fungal-species grid: all BIEN-based Canadian EcM host species
# (n_host_species) x all named EcM fungal species detected anywhere in the
# Canadian dataset (species not ending "_sp" in `emf$species`), regardless of
# whether a given fungal species has any host information at all.
all_named_fungal_species <- emf |>
  dplyr::filter(!is.na(species), !grepl("_sp$", species)) |>
  dplyr::mutate(fungal_species = trimws(gsub("_", " ", species))) |>
  dplyr::distinct(fungal_species) |>
  dplyr::pull(fungal_species)
n_named_fungal_species <- length(all_named_fungal_species)

n_matrix_cells   <- n_host_species * n_named_fungal_species
n_cells_filled   <- nrow(species_pairs_canada)
n_cells_empty    <- n_matrix_cells - n_cells_filled
pct_cells_filled <- round(100 * n_cells_filled / n_matrix_cells, 3)
pct_cells_empty  <- round(100 * n_cells_empty  / n_matrix_cells, 3)

# Per-pair occurrence counts: how many supporting samples/records (rows of
# matched_interactions, i.e. distinct GlobalFungi sample x SH-detection rows
# or GenBank accession rows) underlie each observed host-species x
# fungal-species pair. Built from matched_interactions directly -- NOT from
# the already-deduplicated sh_pairs / species_pairs_canada -- so occurrence
# multiplicity is preserved. Uses the same sh_code -> fungal_species
# resolution (via sh_lookup) as species_pairs_canada above, for consistency.
species_occurrence_counts <- matched_interactions |>
  dplyr::select(-species) |>
  dplyr::left_join(sh_lookup |> dplyr::select(sh_code, species), by = "sh_code") |>
  dplyr::mutate(
    fungal_species = dplyr::if_else(
      !is.na(species) & !grepl("_sp$", species),
      trimws(gsub("_", " ", species)),
      NA_character_
    )
  ) |>
  dplyr::filter(!is.na(fungal_species)) |>
  dplyr::rename(host_species = host_clean) |>
  # Alongside the occurrence count we carry the confidence flag,
  # applying the same best-available-evidence rule used for sh_pairs and
  # species_pairs_canada. n_records_unambiguous records how many of the
  # supporting records came from a single-host sample, so a reader can see how
  # thin the evidence is for a pair that is flagged unambiguous on one record.
  dplyr::group_by(host_species, fungal_species) |>
  dplyr::summarise(
    # An occurrence is a distinct source record (Part C, task C6). Counting
    # table rows instead would count one sample several times when several
    # of its SH codes resolve to the same named species, or when both of its
    # plant fields name the same plant.
    n_occurrences        = dplyr::n_distinct(record_id),
    n_records_unambiguous = dplyr::n_distinct(record_id[pair_confidence == "unambiguous"]),
    pair_confidence      = dplyr::if_else(n_records_unambiguous > 0L,
                                          "unambiguous", "ambiguous"),
    .groups = "drop"
  ) |>
  dplyr::arrange(dplyr::desc(n_occurrences))

# Sanity check: this should resolve to exactly the same set of distinct pairs
# as species_pairs_canada (same sh_code -> fungal_species join, same source
# rows collapsed to the same keys). A mismatch would indicate the two code
# paths have diverged.
if (nrow(species_occurrence_counts) != nrow(species_pairs_canada)) {
  warning(sprintf(
    paste("species_occurrence_counts (%d pairs) does not match",
          "species_pairs_canada (%d pairs) -- check join logic."),
    nrow(species_occurrence_counts), nrow(species_pairs_canada)))
}

readr::write_csv(species_occurrence_counts,
                 file.path(paths$out_eltonian, "eltonian_species_occurrence_counts.csv"))

n_pairs_total       <- nrow(species_occurrence_counts)
n_pairs_singleton   <- sum(species_occurrence_counts$n_occurrences == 1L)
pct_pairs_singleton <- round(100 * n_pairs_singleton / n_pairs_total, 1)

# ---- A3c-bis. Confidence composition of the Canadian pair set ---------------
# Reported in the manuscript so readers can see how much of the fungus-host
# evidence rests on samples where several candidate plants were listed. Both
# pair sets are tallied: the SH-code-level set (the finest fungal resolution)
# and the named-species-level set (the one whose fill rate the manuscript
# reports as the headline interaction matrix).
pair_conf_tally <- dplyr::bind_rows(
  sh_pairs |>
    dplyr::count(pair_confidence, name = "n_pairs") |>
    dplyr::mutate(pair_set = "host x SH code"),
  species_occurrence_counts |>
    dplyr::count(pair_confidence, name = "n_pairs") |>
    dplyr::mutate(pair_set = "host x named fungal species")
) |>
  dplyr::group_by(pair_set) |>
  dplyr::mutate(pct = round(100 * n_pairs / sum(n_pairs), 1)) |>
  dplyr::ungroup() |>
  dplyr::select(pair_set, pair_confidence, n_pairs, pct)

readr::write_csv(pair_conf_tally,
                 file.path(paths$out_eltonian, "eltonian_pair_confidence.csv"))

# ---- A3c-ter. Sensitivity analysis: unambiguous evidence only ---------------
# Reviewers will reasonably ask what happens if the associations that rest
# entirely on multi-plant samples are simply dropped. This block recomputes the
# headline Canadian numbers from single-host records only. It writes its own
# small CSV and changes nothing above: the reported analysis remains the full
# set, with this as the stated sensitivity check.
#
# "Unambiguous" here means the source record named exactly one candidate plant:
# every retained GenBank root record, plus the 8 Canadian GlobalFungi root
# samples whose two plant fields between them name a single species.
sens_interactions <- matched_interactions |>
  dplyr::filter(n_hosts_in_record == 1L)

sens_species_pairs <- sens_interactions |>
  dplyr::filter(!is.na(sh_code)) |>
  dplyr::select(-species) |>
  dplyr::left_join(sh_lookup |> dplyr::select(sh_code, species), by = "sh_code") |>
  dplyr::mutate(
    fungal_species = dplyr::if_else(
      !is.na(species) & !grepl("_sp$", species),
      trimws(gsub("_", " ", species)), NA_character_)
  ) |>
  dplyr::filter(!is.na(fungal_species)) |>
  dplyr::distinct(host_species = host_clean, fungal_species)

n_hosts_sens   <- dplyr::n_distinct(sens_interactions$host_clean)
n_myco_sens    <- dplyr::n_distinct(sens_species_pairs$fungal_species)
n_pairs_sens   <- nrow(sens_species_pairs)

eltonian_sensitivity <- tibble::tibble(
  metric = c(
    "Canadian host species with >= 1 documented association (all evidence)",
    "Canadian host species with >= 1 documented association (unambiguous evidence only)",
    "Eltonian host shortfall, hosts lacking any association (all evidence)",
    "Eltonian host shortfall, hosts lacking any association (unambiguous evidence only)",
    "Named EcM fungal species with >= 1 documented host (all evidence)",
    "Named EcM fungal species with >= 1 documented host (unambiguous evidence only)",
    "Host x named-species pairs (all evidence)",
    "Host x named-species pairs (unambiguous evidence only)"
  ),
  value = c(
    dplyr::n_distinct(matched_interactions$host_clean),
    n_hosts_sens,
    n_host_species - dplyr::n_distinct(matched_interactions$host_clean),
    n_host_species - n_hosts_sens,
    dplyr::n_distinct(species_pairs_canada$fungal_species),
    n_myco_sens,
    n_pairs_total,
    n_pairs_sens
  )
)

readr::write_csv(eltonian_sensitivity,
                 file.path(paths$out_eltonian, "eltonian_sensitivity_confidence.csv"))

# ---- A3d. Genus-level matrix, fill statistics, and occurrence counts --------
# Genus x genus analogue of the host x named-species block above (A3c).
# Both axes are collapsed to genus: the host axis from host_clean (species)
# to host_genus, the fungal axis is already genus-resolution (emf$genus).
# Uses matched_interactions (i.e. the SAME species-exact host match, `matched`,
# used to build genus_pairs/sh_pairs/species_pairs_canada above) collapsed to
# host_genus -- NOT the looser `match_genus` flag in host_long -- so the
# matching criterion stays consistent across the SH-, species-, and
# genus-resolution blocks. The looser match_genus criterion would give
# slightly different counts -- 12 host genera x 69 fungal genera, 263 filled
# cells -- because it admits host records whose species name did not resolve to
# the BIEN list but whose genus did; we use the stricter `matched` criterion
# here instead.
#
# As with the species-level matrix, the saved CSV is trimmed to taxa with
# >= 1 observed pair; the full-grid fill rate is reported as a numeric
# statistic in eltonian_summary.csv rather than materialized as a mostly-
# empty CSV.

genus_genus_pairs_canada <- matched_interactions |>
  dplyr::distinct(host_genus, genus) |>
  dplyr::rename(fungal_genus = genus)

genus_genus_matrix <- genus_genus_pairs_canada |>
  dplyr::mutate(present = 1L) |>
  tidyr::pivot_wider(id_cols = host_genus, names_from = fungal_genus,
                     values_from = present, values_fill = 0L)
readr::write_csv(genus_genus_matrix,
                 file.path(paths$out_eltonian, "eltonian_matrix_genus_genus.csv"))

# Full-matrix fill statistics, against the FULL potential host-genus x
# fungal-genus grid: all BIEN-based Canadian EcM host genera (n_host_genera)
# x all EcM fungal genera detected anywhere in the Canadian dataset
# (n_fungal_genera_total), regardless of whether a given fungal genus has
# any host information at all.
n_fungal_genera_total <- dplyr::n_distinct(emf$genus, na.rm = TRUE)

n_matrix_cells_genus   <- n_host_genera * n_fungal_genera_total
n_cells_filled_genus   <- nrow(genus_genus_pairs_canada)
n_cells_empty_genus    <- n_matrix_cells_genus - n_cells_filled_genus
pct_cells_filled_genus <- round(100 * n_cells_filled_genus / n_matrix_cells_genus, 2)
pct_cells_empty_genus  <- round(100 * n_cells_empty_genus  / n_matrix_cells_genus, 2)

# Per-pair occurrence counts: how many supporting samples/records underlie
# each observed host-genus x fungal-genus pair. Built from matched_interactions
# directly (preserves occurrence multiplicity), mirroring
# eltonian_species_occurrence_counts.csv above.
genus_occurrence_counts <- matched_interactions |>
  # One occurrence = one distinct source record (see the species-level note).
  dplyr::group_by(host_genus, genus) |>
  dplyr::summarise(n_occurrences = dplyr::n_distinct(record_id), .groups = "drop") |>
  dplyr::rename(fungal_genus = genus) |>
  dplyr::arrange(dplyr::desc(n_occurrences))

readr::write_csv(genus_occurrence_counts,
                 file.path(paths$out_eltonian, "eltonian_genus_occurrence_counts.csv"))

n_pairs_total_genus       <- nrow(genus_occurrence_counts)
n_pairs_singleton_genus   <- sum(genus_occurrence_counts$n_occurrences == 1L)
pct_pairs_singleton_genus <- round(100 * n_pairs_singleton_genus / n_pairs_total_genus, 1)

# ---- A4. Canadian-scope coverage statistics ----------------------------------

n_obs_genus_pairs       <- nrow(genus_pairs)
n_hosts_with_genus_data <- dplyr::n_distinct(genus_pairs$host_species)
n_hosts_with_sh_data    <- dplyr::n_distinct(sh_pairs$host_species)
n_genera_with_host      <- dplyr::n_distinct(genus_pairs$fungal_genus)
n_sh_with_host          <- dplyr::n_distinct(sh_pairs$sh_code, na.rm = TRUE)
n_potential_genus       <- n_host_species * dplyr::n_distinct(emf$genus, na.rm = TRUE)
genus_per_host          <- dplyr::count(genus_pairs, host_species, name = "n_genera")
host_per_genus          <- dplyr::count(genus_pairs, fungal_genus, name = "n_hosts")

# =============================================================================
# Hand-over to 22 and 23
# =============================================================================
# The global analysis (22_eltonian_global.R) and the host maps
# (23_eltonian_host_maps.R) continue from the objects built above. They were
# one script until November 2026. Rather than rebuild these objects, this
# script saves them, unchanged, in one file that 22 and 23 load first. Saving
# an R object and reading it back returns exactly the same object.
ELTONIAN_HANDOVER <- c(
  "host_long",
  "host_tbl",
  "all_named_fungal_species",
  "n_host_species",
  "root_kw",
  "sh_lookup",
  "genus_pairs",
  "genus_per_host",
  "host_per_genus",
  "n_cells_empty",
  "n_cells_empty_genus",
  "n_cells_filled",
  "n_cells_filled_genus",
  "n_fungal_genera_total",
  "n_genera_with_host",
  "n_gf_samples_total",
  "n_host_genera",
  "n_hosts_with_genus_data",
  "n_hosts_with_sh_data",
  "n_matrix_cells",
  "n_matrix_cells_genus",
  "n_named_fungal_species",
  "n_obs_genus_pairs",
  "n_pairs_singleton",
  "n_pairs_singleton_genus",
  "n_potential_genus",
  "n_sh_with_host",
  "pct_cells_empty",
  "pct_cells_empty_genus",
  "pct_cells_filled",
  "pct_cells_filled_genus",
  "pct_pairs_singleton",
  "pct_pairs_singleton_genus",
  "sh_pairs",
  "species_pairs_canada"
)
saveRDS(mget(ELTONIAN_HANDOVER), paths$eltonian_canada_objects)


# =============================================================================
# Values for the documents
# =============================================================================
# Eltonian (Canada): sample provenance, GenBank tissue tallies, pair
# confidence and sensitivity, host-name counts, and Tables S2 and S3.
# The manuscript and SM1 read these by key (see write_values() in 00_helpers.R);
# they compute nothing themselves.
dv_rd <- function(f) readr::read_csv(file.path(paths$out_eltonian, f), show_col_types = FALSE)
dv_gf_samp  <- dplyr::n_distinct(dplyr::filter(emf, source == "GlobalFungi")$sample_ID)
dv_st       <- dv_rd("eltonian_sample_type_tally_canada.csv")
dv_gf_host  <- sum(dv_st$n_samples)
dv_soil     <- dv_st$n_samples[dv_st$sample_type == "soil"][1]
dv_root     <- dv_st$n_samples[dv_st$sample_type == "root"][1]
dv_root_det <- nrow(dplyr::filter(emf, source == "GlobalFungi", sample_type == "root"))
dv_gbt <- dv_rd("eltonian_genbank_tissue_tally_canada.csv")
dv_gbv <- function(cat) { x <- dv_gbt$n[dv_gbt$category == cat]; if (length(x)) x[1] else NA_real_ }
dv_gb_total   <- dv_gbv("Total EcM fungal records")
dv_gb_host    <- dv_gbv("Records with host information")
dv_gb_root    <- dv_gbv("Root-derived (retained for host associations)")
dv_gb_unknown <- dv_gbv("Tissue provenance unknown (blank or habitat only)")
dv_gb_nonroot <- dv_gbv("Demonstrably non-root (soil, rhizosphere, duff, other tissue)")
dv_pc <- dv_rd("eltonian_pair_confidence.csv")
dv_pcv <- function(conf, col = "n_pairs")
  dv_pc[[col]][dv_pc$pair_set == "host x named fungal species" & dv_pc$pair_confidence == conf][1]
dv_sens <- summary_value_rows(dv_rd("eltonian_sensitivity_confidence.csv"), c(
  sens_hosts = "Canadian host species with >= 1 documented association (unambiguous evidence only)",
  sens_hosts_short = "Eltonian host shortfall, hosts lacking any association (unambiguous evidence only)"))
dv_st_all <- dv_rd("eltonian_sample_type_tally_canada_all.csv")

# Host names in the metadata versus the native host list. A host name is a
# species-level identification only if it has exactly two words and is not an
# sp./cf./aff. epithet or an "unidentified" genus word.
dv_is_sp <- function(x) {
  toks <- strsplit(x, " ", fixed = TRUE)
  vapply(toks, function(p) length(p) == 2L &&
    !grepl("^(sp\\.?|spp\\.?|cf\\.?|aff\\.?|indet\\.?)$", p[2], ignore.case = TRUE) &&
    !grepl("^(unidentified|indet|unknown)$", p[1], ignore.case = TRUE), logical(1))
}
# Every host name the metadata carries, whatever the tissue (metadata quality;
# Tables S2 and S3), and the root-derived analysis table (evidence).
dv_hn <- dv_rd("eltonian_host_names_metadata.csv")
dv_hm <- readr::read_csv(paths$eltonian_host_matching, show_col_types = FALSE)
dv_hs <- readr::read_csv(paths$host_species, show_col_types = FALSE)
dv_recorded <- { r <- sort(unique(dv_hn$host_clean)); r[dv_is_sp(r)] }
dv_root_rec <- { r <- sort(unique(dv_hm$host_clean)); r[dv_is_sp(r)] }
dv_matched_root <- length(intersect(dv_hs$species, dv_root_rec))
# Table S2: native host species named in the metadata, and whether any
# root-derived record names them. Table S3: names not on the native list.
# "Root-derived evidence" uses the same definition as the manuscript's count
# (host_names_matched_root): the species-level names in the root-only analysis
# table (eltonian_host_matching.csv), so the two can never disagree.
dv_root_names <- dv_root_rec
dv_s2 <- sort(intersect(dv_hs$species, dv_recorded))
dv_s3 <- sort(setdiff(dv_recorded, dv_hs$species))
# Table S2 is the full native host list (Reviewer 1 asked to see it): every
# host species, with its growth form, the FungalRoot route by which it
# qualified, whether it has a BIEN2 modelled range in the species stack, and
# whether it is named in any record, and in a root-derived record.
dv_stack_species <- names(terra::rast(paths$bien_species_stack))
dv_s2_full <- dv_hs |>
  dplyr::arrange(species) |>
  dplyr::transmute(host_species    = species,
                   growth_form,
                   evidence_source,
                   host_confidence,
                   has_bien2_range = species %in% dv_stack_species,
                   named_in_any_record = species %in% dv_recorded,
                   named_in_root_record = species %in% dv_root_names)
write_table(dv_s2_full, "table_s2")

# Host-side results for the higher-confidence hosts only (Part C, task C2).
# 06 marks a host "lower" confidence when it qualified only through a
# FungalRoot occurrence record and FungalRoot classes its genus as something
# other than EcM or EcM-AM. The same results are reported here with those
# hosts left out, so a reader can see how much they matter: the number of
# hosts lacking root-derived evidence, and the share of the full host x
# named-fungal-species matrix that is empty.
dv_hc <- dv_hs$species[dv_hs$host_confidence == "higher"]
dv_hc_root <- length(intersect(dv_hc, dv_root_rec))
dv_hc_filled <- sum(species_pairs_canada$host_species %in% dv_hc)
dv_hc_cells  <- length(dv_hc) * n_named_fungal_species
write_table(tibble::tibble(host_name = dv_s3), "table_s3")

write_values(dplyr::bind_rows(
  value_row("gf_samples_ecm", "Canadian GlobalFungi samples with >= 1 EcM SH", dv_gf_samp),
  value_row("gf_samples_host", "Canadian GlobalFungi EcM samples with a dominant plant recorded", dv_gf_host),
  value_row("gf_samples_no_host", "Canadian GlobalFungi EcM samples without a dominant plant recorded",
            dv_gf_samp - dv_gf_host),
  value_row("gf_samples_no_host_pct", "% of Canadian GlobalFungi EcM samples without a dominant plant recorded",
            100 * (dv_gf_samp - dv_gf_host) / dv_gf_samp),
  value_row("gf_host_samples_soil", "Of those with a plant recorded: soil samples", dv_soil),
  value_row("gf_host_samples_root", "Of those with a plant recorded: root samples", dv_root),
  value_row("gf_host_samples_soil_root", "Of those with a plant recorded: soil + root samples", dv_soil + dv_root),
  value_row("gf_host_samples_pct_soil", "% soil among soil + root samples with a plant recorded",
            100 * dv_soil / (dv_soil + dv_root)),
  value_row("gf_host_samples_pct_root", "% root among soil + root samples with a plant recorded",
            100 * dv_root / (dv_soil + dv_root)),
  value_row("gf_root_detections", "SH-code detections contributed by Canadian GlobalFungi root samples", dv_root_det),
  value_row("gf_pct_root_canada_ecm", "% root among Canadian GlobalFungi samples with EcM taxa",
            dv_st_all$pct[dv_st_all$sample_type == "root"][1]),
  value_row("gb_records_ecm", "Canadian GenBank EcM fungal records", dv_gb_total),
  value_row("gb_records_host", "Canadian GenBank EcM records with host information", dv_gb_host),
  value_row("gb_records_no_host", "Canadian GenBank EcM records without host information", dv_gb_total - dv_gb_host),
  value_row("gb_pct_no_host", "% of Canadian GenBank EcM records without host information",
            100 * (dv_gb_total - dv_gb_host) / dv_gb_total),
  value_row("gb_tissue_not_recorded", "GenBank records with host information: tissue not recorded",
            dv_gbv("Not recorded")),
  value_row("gb_tissue_habitat_only", "GenBank records with host information: habitat description only",
            dv_gbv("Habitat description only")),
  value_row("gb_tissue_root", "GenBank records with host information: root-derived", dv_gb_root),
  value_row("gb_tissue_unknown", "GenBank records with host information: tissue provenance unknown", dv_gb_unknown),
  value_row("gb_tissue_nonroot", "GenBank records with host information: demonstrably non-root", dv_gb_nonroot),
  value_row("gb_host_not_root", "GenBank records with host information that are not root-derived",
            dv_gb_host - dv_gb_root),
  value_row("gb_tissue_root_pct", "% root-derived among GenBank records with host information",
            100 * dv_gb_root / dv_gb_host),
  value_row("gb_tissue_unknown_pct", "% tissue unknown among GenBank records with host information",
            100 * dv_gb_unknown / dv_gb_host),
  value_row("gb_tissue_nonroot_pct", "% demonstrably non-root among GenBank records with host information",
            100 * dv_gb_nonroot / dv_gb_host),
  value_row("pairs_unambiguous", "Host x named-species pairs resting on single-plant evidence", dv_pcv("unambiguous")),
  value_row("pairs_ambiguous", "Host x named-species pairs resting on multi-plant evidence only", dv_pcv("ambiguous")),
  value_row("pairs_unambiguous_pct", "% of host x named-species pairs resting on single-plant evidence",
            dv_pcv("unambiguous", col = "pct")),
  dv_sens,
  value_row("host_names_species_level", "Species-level host names in the Canadian metadata", length(dv_recorded)),
  value_row("host_names_matched", "Of those, names on the native EcM host list",
            length(intersect(dv_hs$species, dv_recorded))),
  value_row("host_names_unmatched", "Of those, names not on the native EcM host list",
            length(setdiff(dv_recorded, dv_hs$species))),
  value_row("host_names_matched_root", "Native host species named by root-derived evidence", dv_matched_root),
  value_row("hosts_without_root_data", "Native host species without root-derived evidence",
            nrow(dv_hs) - dv_matched_root),
  value_row("hosts_pct_without_root_data", "% of native host species without root-derived evidence",
            100 * (nrow(dv_hs) - dv_matched_root) / nrow(dv_hs)),
  value_row("host_species_hc", "Higher-confidence native host species", length(dv_hc)),
  value_row("hosts_without_root_data_hc",
            "Higher-confidence native host species without root-derived evidence",
            length(dv_hc) - dv_hc_root),
  value_row("hosts_pct_without_root_data_hc",
            "% of higher-confidence native host species without root-derived evidence",
            100 * (length(dv_hc) - dv_hc_root) / length(dv_hc)),
  value_row("elt_pct_empty_species_hc",
            "% of host x named-species matrix cells empty (higher-confidence hosts only)",
            100 * (dv_hc_cells - dv_hc_filled) / dv_hc_cells),
  value_row("s2_n", "Table S2: native host species named in the metadata", length(dv_s2)),
  value_row("s2_n_hosts", "Table S2: native host species listed (the full host list)", nrow(dv_s2_full)),
  value_row("s2_n_with_range", "Table S2: host species with a BIEN2 modelled range in the species stack",
            sum(dv_s2_full$has_bien2_range)),
  value_row("s2_n_root", "Table S2: of those, named by a root-derived record", sum(dv_s2 %in% dv_root_names)),
  value_row("s2_n_not_root", "Table S2: of those, not named by a root-derived record", sum(!dv_s2 %in% dv_root_names)),
  value_row("s3_n", "Table S3: species-level host names not on the native list", length(dv_s3))
), "eltonian_canada")
