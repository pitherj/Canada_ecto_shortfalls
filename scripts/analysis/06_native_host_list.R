# =============================================================================
# 06_native_host_list.R  —  Native Canadian EcM host plant species
# =============================================================================
# PURPOSE
#   List the plant species that are (a) EcM hosts according to FungalRoot, by
#   either of two routes (HOST DETERMINATION below), (b) native to Canada
#   according to the Native Species Resolver (NSR), and (c) recorded in
#   Canada by BIEN. No growth-form restriction: herbs count as fully as trees.
#   Each species also gets a growth form (tree, shrub, herb...) as descriptive
#   metadata, from BIEN traits, then GIFT, then the congener mode; species
#   none of these resolves are "unknown" (Steps 5-7c). This list is the denominator of possible
#   host interactions in the Eltonian analysis.
#
# INPUTS
#   data_derived/clean_fungalroot_species.csv          species route (05)
#   data_derived/clean_fungalroot_genera_table_s2.csv  genus route (05)
#   data_derived/fungalroot_genus_calls_all.csv        every Table S2 genus call (05)
#   data_raw/snapshots/host_names_vascan.csv           VASCAN names (A04; raw snapshot)
#   BIEN (BIEN::BIEN_list_country(), BIEN_trait_traitbyspecies()), NSR
#   (NSR::NSR_simple(), 500 species per request), GIFT (GIFT::GIFT_traits(),
#   trait 1.2.1): queried on a first run only; results are raw snapshots
#
# OUTPUTS
#   Raw snapshots (data_raw/snapshots/; written once, then only read):
#   bien_nsr_native_species.csv     — EVERY BIEN Canada species queried, with
#                                      the NSR native_status returned for it
#                                      (expensive; independent of FungalRoot).
#                                      Natives are derived on read. A file in the
#                                      older natives-only format is still
#                                      accepted, with a warning.
#   bien_ecm_growthforms.csv        — growth form trait data from BIEN
#   bien_ecm_growthforms_queried.csv — the species actually SENT to BIEN for the
#                                      file above. BIEN returns nothing for a
#                                      species it has no data on, so this is the
#                                      only way to tell "no data" from "never
#                                      asked" or "batch lost".
#   gift_growthforms.csv            — growth form trait data from GIFT
#                                     (used only for species lacking BIEN data)
#   data_derived/ecm_native_canada_host_species.csv
#     Columns: species, evidence_source
#     ("occurrence" | "table_s2" | "both"), genus_call_table_s2 (Table S2's
#     call for the genus, NA if unlisted), host_confidence ("higher" |
#     "lower"; Step 4b), synonyms_merged (names merged into this one as VASCAN
#     synonyms, Step 4a; NA if none), growth_form, growth_form_source
#     ("bien" | "gift" | "congener" | "none" — which stage of the Step 5-7c
#     chain supplied the growth form; "none" means growth_form is "unknown")
#
# MANUSCRIPT ITEMS IT FEEDS
#   The Eltonian denominator (number of native host species), Figure 4,
#   Tables S2 and S3, the host rasters (A05, 07).
#
# RE-RUN WHEN
#   05 outputs change (Step 4 is always recomputed), or a fresh BIEN/NSR/GIFT
#   query is wanted (make the snapshot writable and delete it). Then re-run
#   A05 onward.
#
# WORKFLOW
# Workflow:
#   1.  Load the FungalRoot species-level table (occurrence route) AND the
#       Table S2 genus-level table (genus route) — see NOTE
#   2.  Query BIEN for all plant species with distributions in Canada
#   3.  Filter to native Canadian species using NSR (batched, 500 spp/request)
#   3b. Remove named hybrids (is_hybrid_name() in 00_helpers.R)
#   4a. Merge host names VASCAN treats as one species (after selection, Step 4)
#   4.  Select hosts: native species satisfying the species rule directly,
#       OR whose genus qualifies under the Table S2 genus rule (always
#       recomputed fresh — see NOTE)
#   4b. Flag host_confidence (occurrence-only hosts in non-EcM genera = lower)
#   5.  Retrieve growth forms from BIEN trait database
#   6.  Join growth forms to host species table
#   7a. Impute missing growth_form from GIFT trait 1.2.1
#   7b. Congener-modal fallback for any growth_form still missing
#   7c. Record any growth_form still missing after 7a/7b as "unknown"
#
# HOST DETERMINATION
#
# NOTE on EcM-host determination:
# Host status is derived from TWO independent routes, combined with OR:
#   (a) SPECIES ROUTE: data_derived/clean_fungalroot_species.csv (produced by
#       05_fungalroot_hosts.R from GBIF DwC-A occurrence-level "Mycorrhiza
#       type" records). A species qualifies directly if FungalRoot carries
#       >=1 unambiguous EcM-positive occurrence record for it (see
#       EM_POSITIVE_LABELS in 05_fungalroot_hosts.R).
#   (b) GENUS ROUTE: data_derived/clean_fungalroot_genera_table_s2.csv
#       (produced by 05_fungalroot_hosts.R from FungalRoot's own published
#       Supplementary Table S2 genus-level recommendation). A species
#       qualifies if its genus is in this table (called "EcM" or "EcM-AM"),
#       even if that species has no occurrence-level record of its own.
# A native Canadian species is selected into this script's output if EITHER
# route applies. `evidence_source` records which route(s) actually applied
# ("occurrence", "table_s2", or "both").
#
# DOWNLOAD COMPLETENESS (Steps 3, 5, 7a)
#   A failed batch would cost ~500 species (NSR) or ~200 species (BIEN), and
#   because these steps are checkpointed the loss would be permanent. So they
#   retry a failed batch, stop the script if records are still missing
#   afterwards, and write each checkpoint only once its check has passed. See
#   fetch_with_retry(), assert_fetch_complete() and
#   write_checkpoint_atomically() in 00_setup.R; history in repro/CHANGELOG.md.
#
# RUNTIME (first run)
#   - Step 2 (BIEN_list_country) ~5 min
#   - Step 3 (NSR batched)       ~5–15 min (depends on server)
#   - Step 4 (FungalRoot select) seconds — always recomputed, not checkpointed
#   - Step 5 (BIEN traits)       ~10–30 min
#   Steps 2-3 and 5 write raw snapshots (see OUTPUTS).
# =============================================================================

source(here::here("scripts", "00_setup.R"))

# ---- Files this script writes -------------------------------------------------
# Listed so that run_all.R can delete them before rerunning this step when
# it is forced (ECM_FORCE; see run_all.R). Paths are relative to the project
# root. Nothing in data_raw/ is ever listed here.
OUTPUTS <- c(
  "data_derived/ecm_native_canada_host_species.csv",
  "data_derived/values/host_list_values.csv"
)
library(sf)

sf::sf_use_s2(FALSE)

# Note: an earlier copy of clean_host_name() lived here but was never called;
# host-name cleaning is now centralized in canonicalize_host() (00_setup.R).

native_ckpt     <- paths$snap_bien_native  # raw snapshot (data_raw/snapshots)
growthform_ckpt <- paths$snap_bien_growth  # raw snapshot
gift_gf_ckpt    <- paths$snap_gift_growth  # raw snapshot
# Companion to growthform_ckpt: the list of species actually SENT to BIEN. BIEN
# returns nothing for a species it has no trait data for, so without this the
# checkpoint cannot distinguish "no data" from "never asked" (or "batch lost").
growthform_queried_ckpt <- paths$snap_bien_growth_queried  # raw snapshot

# ---- Step 1: FungalRoot species table (occurrence route) + Table S2 genus
#              table (genus route) ---------------------------------------

ft_species <- readr::read_csv(paths$fungalroot_sp, show_col_types = FALSE)
demonstrated_species <- sort(unique(ft_species$UpdatedPlantBinomial))

ft_genera <- readr::read_csv(paths$fungalroot_genera, show_col_types = FALSE)
genus_qualifying_s2 <- sort(unique(ft_genera$Genus))

# ---- Steps 2-3: BIEN query + NSR native filter (expensive; checkpointed) ----
# Only the BIEN/NSR native-flora universe is checkpointed here. It is
# independent of FungalRoot, so it does not need to be recomputed just
# because 05_fungalroot_hosts.R's outputs change.

if (file.exists(native_ckpt)) {

  native_ckpt_tbl <- readr::read_csv(native_ckpt, show_col_types = FALSE)

  if ("native_status" %in% names(native_ckpt_tbl)) {
    # Current format: EVERY species queried, with the status NSR returned. This
    # is self-describing — the file itself records what was asked for, so its
    # completeness can be checked later.
    native_species <- native_ckpt_tbl$species[
      !is.na(native_ckpt_tbl$native_status) & native_ckpt_tbl$native_status == "N"
    ]
  } else {
    # Older format: natives ONLY, with no record of which species
    # were queried. It is therefore impossible to tell from the file whether an
    # NSR batch failed and its ~500 species were silently dropped. The file is
    # still usable, so the pipeline is not blocked, but the limitation must not
    # pass unremarked.
    native_species <- native_ckpt_tbl$species
    warning(
      "bien_nsr_native_species.csv is in the legacy natives-only format.\n",
      "  It records ", length(native_species), " native species but NOT which ",
      "species were queried, so\n",
      "  it cannot be checked for the silent batch loss described in ",
      "repro/genbank_fetch_gap_prefix_state.md.\n",
      "  To rebuild it with completeness checking (NSR query, ~5-15 min):\n",
      "    make data_raw/snapshots/ writable, then ",
      "file.remove(paths$snap_bien_native)\n",
      "  Note that rebuilding re-queries NSR today and may change the host ",
      "list.", call. = FALSE
    )
  }

} else {

  source(here::here("scripts", "acquire", "A04_native_hosts.R"), local = TRUE)
  native_status_tbl <- acquire_native_status(native_ckpt)

  native_species <- native_status_tbl$species[
    !is.na(native_status_tbl$native_status) & native_status_tbl$native_status == "N"
  ]
}

# ---- Step 3b: Remove hybrids from the native flora ---------------------------
# A named hybrid (e.g. "Betula x sargentii") is a cross between two species, not
# a species, and the same hybrid can appear under two spellings ("Betula
# xsargentii"), counting twice. Hybrids are therefore removed before hosts are
# selected (Part C, task C2). The test is is_hybrid_name() in 00_helpers.R,
# which explains the rule. The numbers removed are saved as values below.
native_is_hybrid <- is_hybrid_name(native_species)
native_hybrids   <- native_species[native_is_hybrid]
native_species   <- native_species[!native_is_hybrid]

# ---- Step 4: Select EcM hosts — species rule OR Table S2 genus rule --------
# Always recomputed fresh (cheap; no API calls) so the selection reflects
# whatever clean_fungalroot_species.csv and clean_fungalroot_genera_table_s2.csv
# currently contain, even when native_ckpt above is loaded from an old cache.

native_genus <- sub(" .*", "", native_species)

species_via_occurrence <- intersect(native_species, demonstrated_species)
species_via_genus      <- native_species[native_genus %in% genus_qualifying_s2]

em_canada_species <- sort(union(species_via_occurrence, species_via_genus))

# How many hybrids would have been hosts had they been kept (same two routes).
hybrid_hosts_dropped <- sort(union(
  intersect(native_hybrids, demonstrated_species),
  native_hybrids[sub(" .*", "", native_hybrids) %in% genus_qualifying_s2]))

# Spelling duplicates: two names that become identical once spaces and case
# are ignored would be one species counted twice. With hybrids removed none
# are expected; if a future download brings one, the run stops so it can be
# examined rather than counted twice.
spelling_key <- tolower(gsub("\\s+", "", em_canada_species))
if (anyDuplicated(spelling_key))
  stop("Host names that differ only in spacing or case: ",
       paste(em_canada_species[spelling_key %in% spelling_key[duplicated(spelling_key)]],
             collapse = ", "))

# ---- Step 4a: Merge names that VASCAN treats as one species -----------------
# The same plant can reach the list under two names, e.g. Helianthemum
# canadense and Crocanthemum canadense, because BIEN and NSR accept both. Each
# host name is looked up in VASCAN (the Database of Vascular Plants of Canada,
# the checklist NSR itself uses for Canadian native status); the lookup is a
# raw snapshot (acquire_vascan_names(), A04). Rule:
#   - a name VASCAN resolves unambiguously (one match, one accepted name) takes
#     that accepted species (genus and epithet; a subspecies counts as its
#     species); a name VASCAN does not hold, or resolves ambiguously, keeps
#     its own name;
#   - host names that resolve to the same accepted species are merged into
#     one: the one that IS the accepted name is kept (or, if none is, the
#     first alphabetically), and the others are recorded in synonyms_merged.
# Names are never renamed to a species that is not already on the list, so a
# plain name change (e.g. Kobresia myosuroides -> Carex myosuroides) does not
# alter which FungalRoot route a species qualifies by. Part F (follow-up to
# Part C, task C2) of the November 2026 audit.
vascan_ckpt <- paths$snap_host_vascan
vascan <- if (file.exists(vascan_ckpt)) readr::read_csv(vascan_ckpt, show_col_types = FALSE) else NULL
if (is.null(vascan) || length(setdiff(em_canada_species, vascan$searched_name))) {
  # Missing snapshot, or host names it has never seen: look them all up again
  # (downloads must be on; otherwise stop_if_offline() stops the run).
  source(here::here("scripts", "acquire", "A04_native_hosts.R"), local = TRUE)
  vascan <- acquire_vascan_names(em_canada_species, vascan_ckpt)
}
vascan_accepted <- vascan |>
  dplyr::filter(searched_name %in% em_canada_species) |>
  dplyr::group_by(searched_name) |>
  dplyr::summarise(
    unambiguous = dplyr::n() == 1L & !is.na(status[1]),
    accepted    = sub("^(\\S+\\s+\\S+).*$", "\\1", accepted_name[1]),
    .groups = "drop") |>
  dplyr::mutate(accepted = dplyr::if_else(unambiguous, accepted, searched_name))
host_synonyms <- vascan_accepted |>
  dplyr::group_by(accepted) |>
  dplyr::filter(dplyr::n() > 1L) |>
  dplyr::mutate(keep = if (any(searched_name == accepted[1])) accepted[1] else
                  sort(searched_name)[1]) |>
  dplyr::ungroup() |>
  dplyr::filter(searched_name != keep) |>
  dplyr::select(kept = keep, merged = searched_name)
# A kept name inherits the FungalRoot evidence of the names merged into it.
species_via_occurrence <- union(species_via_occurrence,
  host_synonyms$kept[host_synonyms$merged %in% species_via_occurrence])
species_via_genus <- union(species_via_genus,
  host_synonyms$kept[host_synonyms$merged %in% species_via_genus])
em_canada_species <- setdiff(em_canada_species, host_synonyms$merged)

evidence_lookup <- data.frame(species = em_canada_species) |>
  dplyr::mutate(
    via_occurrence = species %in% species_via_occurrence,
    via_genus      = species %in% species_via_genus,
    evidence_source = dplyr::case_when(
      via_occurrence & via_genus ~ "both",
      via_occurrence             ~ "occurrence",
      TRUE                       ~ "table_s2"
    )
  ) |>
  dplyr::select(species, evidence_source)

# ---- Step 4b: Host confidence -----------------------------------------------
# host_confidence is "lower" for a species that entered the list ONLY through a
# FungalRoot occurrence record (evidence_source "occurrence") while FungalRoot's
# own genus table (Table S2) classes its genus as something other than EcM or
# EcM-AM (e.g. AM, ErM, NM-AM). Every other species is "higher". The genus call
# is kept in genus_call_table_s2 (NA if Table S2 does not list the genus; such
# a genus is not "classed as something other", so its species stay "higher").
# Results that use the host list are reported for all hosts and for the
# higher-confidence hosts (21, 22; Part C, task C2).
genus_calls_all <- readr::read_csv(paths$fungalroot_genus_all, show_col_types = FALSE)
evidence_lookup <- evidence_lookup |>
  dplyr::mutate(Genus = sub(" .*", "", species)) |>
  dplyr::left_join(genus_calls_all, by = "Genus") |>
  dplyr::rename(genus_call_table_s2 = mycorrhizal_type) |>
  dplyr::mutate(host_confidence = dplyr::if_else(
    evidence_source == "occurrence" & !is.na(genus_call_table_s2) &
      !genus_call_table_s2 %in% c("EcM", "EcM-AM"),
    "lower", "higher")) |>
  dplyr::select(species, evidence_source, genus_call_table_s2, host_confidence)

# ---- Step 5: BIEN growth form trait data ------------------------------------
# BIEN_trait_traitbyspecies() returns one row per trait record; multiple
# values may exist per species. We retain the modal value per species.

if (file.exists(growthform_ckpt)) {

  growthforms_raw <- readr::read_csv(growthform_ckpt, show_col_types = FALSE)

  # Unlike NSR, BIEN returns 0..n trait rows per species — a species with no
  # trait data simply contributes nothing. "Rows returned" is therefore NOT a
  # completeness test, and the checkpoint alone cannot say which species were
  # asked about. That is what the companion "queried" file records. Its absence
  # means this checkpoint predates completeness tracking.
  if (file.exists(growthform_queried_ckpt)) {
    queried_before <- readr::read_csv(growthform_queried_ckpt,
                                      show_col_types = FALSE)$species
    not_yet_queried <- setdiff(em_canada_species, queried_before)
    if (length(not_yet_queried) > 0L)
      warning(
        length(not_yet_queried), " host species have never been queried for ",
        "BIEN growth form\n  (the host list has grown since this checkpoint ",
        "was built). Delete\n  ", basename(growthform_ckpt), " and ",
        basename(growthform_queried_ckpt), " to refresh it.", call. = FALSE)
  } else {
    warning(
      basename(growthform_ckpt), " predates completeness tracking: there is no ",
      "record of which\n  species were queried, so a silently dropped BIEN ",
      "batch (~200 species losing their\n  growth form) cannot be ruled out. ",
      "Growth form is descriptive metadata only and\n  has documented ",
      "fallbacks (Steps 7a-7c), so this is not fatal. To rebuild with ",
      "checking:\n    make data_raw/snapshots/ writable, then ",
      "file.remove(paths$snap_bien_growth)", call. = FALSE)
  }

} else {

  source(here::here("scripts", "acquire", "A04_native_hosts.R"), local = TRUE)
  growthforms_raw <- acquire_bien_growthforms(em_canada_species, growthform_ckpt,
                                             growthform_queried_ckpt)
}

# ---- Step 6: Summarise to one growth form per species -----------------------
# Use the most commonly reported trait value. When two or more values are
# equally common (a tie, e.g. one "herb" and one "shrub" record), BIEN does not
# decide the growth form: the species is marked as tied and settled in Step 7b2.

gf_counts <- growthforms_raw |>
  dplyr::count(scrubbed_species_binomial, trait_value) |>
  dplyr::group_by(scrubbed_species_binomial) |>
  dplyr::mutate(bien_tie = sum(n == max(n)) > 1L) |>
  dplyr::ungroup()
bien_tied_species <- unique(gf_counts$scrubbed_species_binomial[gf_counts$bien_tie])

ecm_species_with_growthform <- gf_counts |>
  dplyr::filter(!bien_tie) |>
  dplyr::group_by(scrubbed_species_binomial) |>
  dplyr::slice_max(n, n = 1L, with_ties = FALSE) |>
  dplyr::ungroup() |>
  dplyr::select(species = scrubbed_species_binomial, growth_form = trait_value)

# ---- Step 7: Join to host species table -------------------------------------
# Every species here met the species rule OR the Table S2 genus rule (Step 4);
# evidence_source (from Step 4) records which route(s) applied.

host_species_table <- data.frame(species = em_canada_species) |>
  dplyr::left_join(evidence_lookup, by = "species") |>
  dplyr::left_join(ecm_species_with_growthform, by = "species") |>
  # growth_form_source records WHICH of the three stages below supplied the
  # growth form, so the provenance of every value is auditable downstream.
  dplyr::mutate(growth_form_source = dplyr::if_else(is.na(growth_form),
                                                    NA_character_, "bien"),
                bien_tie = species %in% bien_tied_species)

# ---- Step 7a: Impute missing growth_form from GIFT trait 1.2.1 --------------
# BIEN traits did not cover all species. GIFT (trait_ID 1.2.1 = plant growth
# form) is used as a second source for remaining NAs. Checkpointed.

n_na_gf <- sum(is.na(host_species_table$growth_form))
if (n_na_gf > 0L) {

  if (file.exists(gift_gf_ckpt)) {
    gift_gf <- readr::read_csv(gift_gf_ckpt, show_col_types = FALSE)
  } else {
    source(here::here("scripts", "acquire", "A04_native_hosts.R"), local = TRUE)
    gift_gf <- acquire_gift_growthforms(gift_gf_ckpt)
  }

  if (!is.null(gift_gf) && nrow(gift_gf) > 0L) {
    host_species_table <- host_species_table |>
      dplyr::left_join(gift_gf, by = "species") |>
      dplyr::mutate(
        growth_form_source = dplyr::if_else(
          is.na(growth_form) & !bien_tie & !is.na(growth_form_gift), "gift", growth_form_source),
        growth_form = dplyr::if_else(is.na(growth_form) & !bien_tie, growth_form_gift, growth_form)
      ) |>
      dplyr::select(-growth_form_gift)

  }
}

# ---- Step 7b: Congener modal fallback for remaining NA growth_form ----------
# For any species still lacking a growth form, adopt the most common growth
# form among other species of the same genus already in the table.

n_na_gf_remaining <- sum(is.na(host_species_table$growth_form))
if (n_na_gf_remaining > 0L) {

  genus_modal_gf <- host_species_table |>
    dplyr::filter(!is.na(growth_form)) |>
    dplyr::mutate(genus = sub(" .*", "", species)) |>
    dplyr::count(genus, growth_form) |>
    dplyr::group_by(genus) |>
    dplyr::slice_max(n, n = 1L, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::select(genus, growth_form_genus = growth_form)

  host_species_table <- host_species_table |>
    dplyr::mutate(genus = sub(" .*", "", species)) |>
    dplyr::left_join(genus_modal_gf, by = "genus") |>
    dplyr::mutate(
      growth_form_source = dplyr::if_else(
        is.na(growth_form) & !bien_tie & !is.na(growth_form_genus), "congener", growth_form_source),
      growth_form = dplyr::if_else(is.na(growth_form) & !bien_tie, growth_form_genus, growth_form)
    ) |>
    dplyr::select(-genus, -growth_form_genus)

}

# ---- Step 7b2: Settle BIEN ties: congeners first, then GIFT -----------------
# A species whose BIEN records are tied (Step 6) takes the most common growth
# form among the other, untied species of its genus in the table; if it has no
# such congeners, or they are themselves tied, it takes its GIFT growth form;
# failing both it is recorded as "unknown" (Step 7c). Labels are compared after
# merging "herb*"/"forb" into "herb" and "tree*" into "tree" (see Step 7d).
# Congeners come first because GIFT alone gets several of these species wrong
# (e.g. Salix bebbiana and S. planifolia, shrubs that GIFT calls trees).
norm_gf <- function(x) dplyr::case_when(x %in% c("herb*", "forb") ~ "herb",
                                        x == "tree*" ~ "tree", TRUE ~ x)
if (any(host_species_table$bien_tie)) {
  tie_congener <- host_species_table |>
    dplyr::filter(!bien_tie, !is.na(growth_form)) |>
    dplyr::mutate(genus = sub(" .*", "", species), gf = norm_gf(growth_form)) |>
    dplyr::count(genus, gf) |>
    dplyr::group_by(genus) |>
    dplyr::filter(n == max(n)) |>
    dplyr::filter(dplyr::n() == 1L) |>          # a tie among congeners decides nothing
    dplyr::ungroup() |>
    dplyr::select(genus, growth_form_congener = gf)
  tie_gift <- if (exists("gift_gf") && !is.null(gift_gf))
    dplyr::transmute(gift_gf, species, growth_form_gift_tie = norm_gf(growth_form_gift)) else
    tibble::tibble(species = character(0), growth_form_gift_tie = character(0))
  host_species_table <- host_species_table |>
    dplyr::mutate(genus = sub(" .*", "", species)) |>
    dplyr::left_join(tie_congener, by = "genus") |>
    dplyr::left_join(tie_gift, by = "species") |>
    dplyr::mutate(
      growth_form_source = dplyr::case_when(
        bien_tie & !is.na(growth_form_congener) ~ "congener",
        bien_tie & !is.na(growth_form_gift_tie) ~ "gift",
        TRUE ~ growth_form_source),
      growth_form = dplyr::case_when(
        bien_tie & !is.na(growth_form_congener) ~ growth_form_congener,
        bien_tie & !is.na(growth_form_gift_tie) ~ growth_form_gift_tie,
        TRUE ~ growth_form)) |>
    dplyr::select(-genus, -growth_form_congener, -growth_form_gift_tie)
}

# ---- Step 7c: Species no source resolves -----------------------------------
# A species for which BIEN, GIFT and the congener fallback all give no growth
# form is recorded as "unknown", with growth_form_source "none". Growth form
# is descriptive only: it sets the tree / non-tree split, and an "unknown"
# species counts as non-tree there.
unresolved_gf <- is.na(host_species_table$growth_form)
host_species_table$growth_form[unresolved_gf]        <- "unknown"
host_species_table$growth_form_source[unresolved_gf] <- "none"

# ---- Step 7d: One label for herbaceous plants ---------------------------------
# BIEN records herbaceous growth forms under three labels: "herb", "herb*" and
# "forb" (BIEN does not document what the asterisk marks). They are reported as
# one category, "herb". The label as received is kept in growth_form_raw, so
# nothing is lost. This is done after Steps 7a-7c, so the GIFT and congener
# fill-ins work from exactly the labels they always have.
host_species_table <- host_species_table |>
  dplyr::mutate(growth_form_raw = growth_form,
                growth_form = dplyr::if_else(growth_form %in% c("herb*", "forb"),
                                             "herb", growth_form))

# ---- Step 7e: Record the merged synonyms -------------------------------------
host_species_table <- host_species_table |>
  dplyr::left_join(host_synonyms |>
                     dplyr::group_by(species = kept) |>
                     dplyr::summarise(synonyms_merged = paste(sort(merged), collapse = "; "),
                                      .groups = "drop"),
                   by = "species")

# ---- Step 8: Save -----------------------------------------------------------

readr::write_csv(host_species_table, paths$host_species)


# =============================================================================
# Values for the documents
# =============================================================================
# Native host list: size, growth forms, and where each growth form came from.
# The manuscript and SM1 read these by key (see write_values() in 00_helpers.R);
# they compute nothing themselves.
dv_hs <- readr::read_csv(paths$host_species, show_col_types = FALSE)
dv_gfsrc <- if ("growth_form_source" %in% names(dv_hs)) table(dv_hs$growth_form_source) else NULL
# Absence of a source means zero species came from it.
dv_gfn <- function(k) if (!is.null(dv_gfsrc) && k %in% names(dv_gfsrc)) as.integer(dv_gfsrc[[k]]) else 0L
dv_tree  <- sum(dv_hs$growth_form == "tree",  na.rm = TRUE)
# What excluding the dual-positive label "EcM,AM" costs (SM1, SM2 row E4):
# native species whose only EcM evidence in FungalRoot is that label, and how
# many of them the host list does not already include through the genus route.
# Names are matched exactly (they were never sent to the GBIF name backbone,
# which is queried only for species that qualify), so this is an estimate.
dv_raw <- readr::read_csv(file.path(paths$checkpoints, "fungalroot_species_raw.csv"),
                          show_col_types = FALSE) |>
  dplyr::mutate(binomial = sub("^(\\S+\\s+\\S+).*$", "\\1", trimws(PlantBinomial))) |>
  dplyr::filter(grepl("^\\S+\\s+\\S+$", binomial))
dv_dual_only <- setdiff(unique(dv_raw$binomial[dv_raw$MycorrhizalType %in% "EcM,AM"]),
                        unique(dv_raw$binomial[dv_raw$MycorrhizalType %in%
                          c("EcM", "EcM, no AM colonization", "ErM,EcM")]))
dv_dual_native <- intersect(dv_dual_only, native_species)
dv_dual_added  <- setdiff(dv_dual_native, dv_hs$species)
dv_dual_genera <- sort(table(sub(" .*", "", dv_dual_added)), decreasing = TRUE)
dv_dual_genera <- names(dv_dual_genera)[order(-as.integer(dv_dual_genera), names(dv_dual_genera))]
dv_dual_list   <- paste0("*", dv_dual_genera, "*")
dv_dual_list   <- if (length(dv_dual_list) > 1)
  paste0(paste(dv_dual_list[-length(dv_dual_list)], collapse = ", "), " and ",
         dv_dual_list[length(dv_dual_list)]) else dv_dual_list
dv_shrub <- sum(dv_hs$growth_form == "shrub", na.rm = TRUE)
# Helper: write a vector of names as italic prose ("*A*, *B* and *C*").
dv_italic_list <- function(x) {
  x <- paste0("*", x, "*")
  if (length(x) > 1)
    paste0(paste(x[-length(x)], collapse = ", "), " and ", x[length(x)]) else x
}

# What excluding the label "EcM, AM undetermined" costs (SM1, SM2 row E3).
# This mirrors the "EcM,AM" block above. A species counts as having the label
# as its "only EcM evidence" if it carries that label and no unambiguous EcM
# label. Worldwide, species whose genus already qualifies through Table S2
# (the genus route) are set aside, leaving the species the label alone would
# admit; how many of those are in genera Table S2 calls "AM" is also counted.
# Among native Canadian plants: how many have the label as their only EcM
# evidence, how many of those are not already hosts, and how many of those
# are in genera Table S2 classes as other than EcM or EcM-AM (the rule that
# makes a host "lower confidence", row E13). Names are matched exactly, as for
# "EcM,AM" above.
dv_undet_only <- setdiff(unique(dv_raw$binomial[dv_raw$MycorrhizalType %in% "EcM, AM undetermined"]),
                         unique(dv_raw$binomial[dv_raw$MycorrhizalType %in%
                           c("EcM", "EcM, no AM colonization", "ErM,EcM")]))
dv_undet_world <- dv_undet_only[!sub(" .*", "", dv_undet_only) %in% genus_qualifying_s2]
dv_genus_call  <- function(sp) genus_calls_all$mycorrhizal_type[
  match(sub(" .*", "", sp), genus_calls_all$Genus)]
dv_undet_world_am <- sum(dv_genus_call(dv_undet_world) %in% "AM")
dv_undet_native <- intersect(dv_undet_only, native_species)
dv_undet_added  <- sort(setdiff(dv_undet_native, dv_hs$species))
dv_undet_call   <- dv_genus_call(dv_undet_added)
dv_undet_nonecm <- sum(!is.na(dv_undet_call) & !dv_undet_call %in% c("EcM", "EcM-AM"))

# Lower-confidence hosts in genera Table S2 calls ericoid mycorrhizal ("ErM";
# SM1). A single EcM record for such a species is doubtful evidence.
dv_low_erm <- dv_hs |>
  dplyr::filter(host_confidence == "lower", genus_call_table_s2 %in% "ErM")
dv_low_erm_genera <- dv_low_erm |>
  dplyr::count(genus = sub(" .*", "", species)) |>
  dplyr::arrange(dplyr::desc(n), genus) |>
  dplyr::pull(genus)
# The three genera with the most lower-confidence host species (ties broken
# alphabetically), written as italic prose for the main text's examples.
dv_low_gen <- dv_hs |>
  dplyr::filter(host_confidence == "lower") |>
  dplyr::count(genus = sub(" .*", "", species)) |>
  dplyr::arrange(dplyr::desc(n), genus) |>
  dplyr::slice_head(n = 3) |>
  dplyr::pull(genus)
dv_low_gen <- paste0("*", dv_low_gen, "*")
dv_low_gen <- paste0(paste(dv_low_gen[-length(dv_low_gen)], collapse = ", "), " and ",
                     dv_low_gen[length(dv_low_gen)])
write_values(dplyr::bind_rows(
  value_row("host_species", "Native Canadian EcM host species", nrow(dv_hs)),
  value_row("native_hybrids_dropped", "Native Canadian plant names removed as hybrids",
            length(native_hybrids)),
  value_row("host_hybrids_dropped", "Hybrids that would otherwise have been hosts",
            length(hybrid_hosts_dropped)),
  value_row("host_synonyms_merged", "Host names merged into another as VASCAN synonyms",
            nrow(host_synonyms)),
  value_row("host_species_higher_conf", "Native host species: higher confidence",
            sum(dv_hs$host_confidence == "higher")),
  value_row("host_species_lower_conf", "Native host species: lower confidence",
            sum(dv_hs$host_confidence == "lower")),
  value_row("host_lower_conf_genera_top3",
            "The three genera with the most lower-confidence host species (italic, for prose)",
            dv_low_gen),
  value_row("host_species_occurrence_only", "Native host species qualifying only by an occurrence record",
            sum(dv_hs$evidence_source == "occurrence")),
  value_row("host_species_tree", "Native host species: trees", dv_tree),
  value_row("host_species_shrub", "Native host species: shrubs", dv_shrub),
  value_row("host_species_herb", "Native host species: herbaceous",
            sum(dv_hs$growth_form == "herb", na.rm = TRUE)),
  value_row("growth_form_from_bien", "Host species whose growth form came from BIEN", dv_gfn("bien")),
  value_row("growth_form_from_gift", "Host species whose growth form came from GIFT", dv_gfn("gift")),
  value_row("growth_form_from_congener", "Host species whose growth form came from congeners", dv_gfn("congener")),
  value_row("growth_form_from_none", "Host species no source resolved", dv_gfn("none")),
  value_row("growth_form_bien_ties", "Host species whose BIEN growth-form records are tied",
            sum(dv_hs$bien_tie)),
  value_row("dual_only_native", "Native species whose only FungalRoot EcM evidence is EcM,AM",
            length(dv_dual_native)),
  value_row("dual_added", "Of those, species not already hosts through the genus route",
            length(dv_dual_added)),
  value_row("dual_added_genera", "Genera of those species", length(dv_dual_genera)),
  value_row("dual_added_genera_list", "Those genera, most species first (italic, for prose)",
            dv_dual_list),
  value_row("undet_only_world",
            "Species worldwide whose only FungalRoot EcM evidence is 'EcM, AM undetermined', genus not qualifying through Table S2",
            length(dv_undet_world)),
  value_row("undet_only_world_am", "Of those, species in genera Table S2 calls AM", dv_undet_world_am),
  value_row("undet_only_native", "Native species whose only FungalRoot EcM evidence is 'EcM, AM undetermined'",
            length(dv_undet_native)),
  value_row("undet_added", "Of those, species not already hosts through the genus route",
            length(dv_undet_added)),
  value_row("undet_added_nonecm_genus",
            "Of those, species in genera Table S2 classes as other than EcM or EcM-AM", dv_undet_nonecm),
  value_row("undet_added_list", "Those species, alphabetical (italic, for prose)",
            dv_italic_list(dv_undet_added)),
  value_row("host_lower_conf_erm", "Lower-confidence host species in genera Table S2 calls ErM",
            nrow(dv_low_erm)),
  value_row("host_lower_conf_erm_genera_list",
            "Genera of those species, most species first (italic, for prose)",
            dv_italic_list(dv_low_erm_genera))
), "host_list")
