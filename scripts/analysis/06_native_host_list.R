# =============================================================================
# 06_native_host_list.R  —  Native Canadian EcM host plant species
# =============================================================================
# PURPOSE
#   List the plant species that are (a) EcM hosts according to FungalRoot, by
#   either of two routes (05), (b) native to Canada according to the Native
#   Species Resolver (NSR), and (c) recorded in Canada by BIEN. Each species
#   also gets a growth form (tree, shrub, herb...), from BIEN traits, then
#   GIFT, then the congener mode; species none of these resolves are
#   "unknown" (Steps 5-7c). The list is the host denominator of the Eltonian
#   analysis. Methods: SM1, "Native Canadian EcM host species".
#
# INPUTS
#   data_derived/clean_fungalroot_species.csv          species route (05)
#   data_derived/clean_fungalroot_genera_table_s2.csv  genus route (05)
#   data_derived/fungalroot_genus_calls_all.csv        every Table S2 genus call (05)
#   data_raw/snapshots/host_names_vascan.csv           VASCAN names (A04; raw snapshot)
#   data_raw/snapshots/host_native_status_vascan.csv   VASCAN native status (A04; raw snapshot)
#   data_raw/DOWNLOAD_LOG.csv                          VASCAN version and lookup date (values only)
#   BIEN (BIEN::BIEN_list_country(), BIEN_trait_traitbyspecies()), NSR
#   (NSR::NSR_simple(), 500 species per request), GIFT (GIFT::GIFT_traits(),
#   trait 1.2.1): queried on a first run only; results are raw snapshots
#
# OUTPUTS
#   Raw snapshots (data_raw/snapshots/; written once, then only read):
#   bien_nsr_native_species.csv     — every BIEN Canada species queried, with
#                                      the NSR native_status returned for it.
#                                      Natives are derived on read. A file in the
#                                      older natives-only format is still
#                                      accepted, with a warning.
#   bien_ecm_growthforms.csv        — growth form trait data from BIEN
#   bien_ecm_growthforms_queried.csv — the species sent to BIEN for the file
#                                      above (BIEN returns nothing for a species
#                                      it has no data on)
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
#   1.  Load the FungalRoot species-level table (occurrence route) and the
#       Table S2 genus-level table (genus route)
#   2.  Query BIEN for all plant species with distributions in Canada
#   3.  Filter to native Canadian species using NSR (batched, 500 spp/request)
#   3b. Remove named hybrids (is_hybrid_name() in 00_helpers.R)
#   4.  Select hosts: native species satisfying the species rule directly,
#       OR whose genus qualifies under the Table S2 genus rule (always
#       recomputed)
#   4a. Merge host names VASCAN treats as one species
#   4a2. Drop hosts that VASCAN says are not native to Canada
#   4b. Flag host_confidence
#   5.  Retrieve growth forms from BIEN trait database
#   6.  One growth form per species (modal value; ties flagged)
#   7.  Join growth forms to host species table
#   7a. Impute missing growth_form from GIFT trait 1.2.1
#   7b. Congener-modal fallback for any growth_form still missing
#   7b2. Settle BIEN ties
#   7c. Record any growth_form still missing as "unknown"
#   7d. Merge herbaceous labels into "herb"
#
# HOST DETERMINATION
#   A native species is selected if its own FungalRoot occurrence record
#   qualifies (clean_fungalroot_species.csv) OR its genus is in
#   clean_fungalroot_genera_table_s2.csv. `evidence_source` records which
#   route(s) applied ("occurrence", "table_s2", or "both").
#
# DOWNLOAD COMPLETENESS (Steps 3, 5, 7a)
#   These steps retry a failed batch, stop the script if records are still
#   missing afterwards, and write each checkpoint only once its check has
#   passed. See fetch_with_retry(), assert_fetch_complete() and
#   write_checkpoint_atomically() in 00_helpers.R.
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


native_ckpt     <- paths$snap_bien_native  # raw snapshot (data_raw/snapshots)
growthform_ckpt <- paths$snap_bien_growth  # raw snapshot
gift_gf_ckpt    <- paths$snap_gift_growth  # raw snapshot
# Companion to growthform_ckpt: the list of species sent to BIEN, so that
# "no data" can be told apart from "never asked".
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

  # The file lists EVERY species queried, with the status NSR returned, so
  # its completeness can be checked later. Natives have native_status "N".
  native_ckpt_tbl <- readr::read_csv(native_ckpt, show_col_types = FALSE)
  native_species <- native_ckpt_tbl$species[
    !is.na(native_ckpt_tbl$native_status) & native_ckpt_tbl$native_status == "N"
  ]

} else {

  source(here::here("scripts", "acquire", "A04_native_hosts.R"), local = TRUE)
  native_status_tbl <- acquire_native_status(native_ckpt)

  native_species <- native_status_tbl$species[
    !is.na(native_status_tbl$native_status) & native_status_tbl$native_status == "N"
  ]
}

# ---- Step 3b: Remove hybrids from the native flora ---------------------------
# Named hybrids are removed before hosts are selected (is_hybrid_name() in
# 00_helpers.R). The numbers removed are saved as values below.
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

# Spelling duplicates: the run stops if two names become identical once spaces
# and case are ignored.
spelling_key <- tolower(gsub("\\s+", "", em_canada_species))
if (anyDuplicated(spelling_key))
  stop("Host names that differ only in spacing or case: ",
       paste(em_canada_species[spelling_key %in% spelling_key[duplicated(spelling_key)]],
             collapse = ", "))

# ---- Step 4a: Merge names that VASCAN treats as one species -----------------
# Each host name is looked up in VASCAN (raw snapshot; acquire_vascan_names(),
# A04). Rule:
#   - a name VASCAN settles takes that accepted species (genus and epithet; a
#     subspecies counts as its species). It is settled by a single entry of
#     that name or, if there is none, by subspecies and varieties that all
#     belong to one species (vascan_accepted_species(), 00_helpers.R). Any
#     other name keeps its own name;
#   - host names that resolve to the same accepted species are merged into
#     one: the one that is the accepted name is kept (or, if none is, the
#     first alphabetically), and the others are recorded in synonyms_merged.
# Names are never renamed to a species that is not already on the list.
vascan_ckpt <- paths$snap_host_vascan
vascan <- if (file.exists(vascan_ckpt)) readr::read_csv(vascan_ckpt, show_col_types = FALSE) else NULL
if (is.null(vascan) || !"match_type" %in% names(vascan) ||
    length(setdiff(em_canada_species, vascan$searched_name))) {
  # Missing snapshot, one made before subspecies were searched (no match_type
  # column), or host names it has never seen: look them all up again
  # (downloads must be on; otherwise stop_if_offline() stops the run).
  source(here::here("scripts", "acquire", "A04_native_hosts.R"), local = TRUE)
  vascan <- acquire_vascan_names(em_canada_species, vascan_ckpt)
}
vascan_accepted <- vascan |>
  dplyr::filter(searched_name %in% em_canada_species) |>
  vascan_accepted_species() |>
  dplyr::mutate(accepted = dplyr::coalesce(accepted, searched_name))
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

# ---- Step 4a2: Check native status against VASCAN ---------------------------
# NSR combines several checklists and can call a species native on the strength
# of one of them: it called Larix kaempferi (Japanese larch) native to Canada
# from the USDA list alone, while VASCAN lists it as introduced. VASCAN is the
# authority on the Canadian flora, so its province-by-province record
# (acquire_vascan_status(), A04) overrules NSR, but only when VASCAN gives a
# definite reason. A host is dropped if VASCAN
#   - lists it as native in no province or territory, and
#   - lists it somewhere as introduced, or as excluded for one of the reasons in
#     VASCAN_DEFINITE_REASONS, and
#   - lists it nowhere as absent, the status VASCAN gives plants that are not
#     (or no longer) found there. Such a plant may be a native that Canada has
#     lost, e.g. Cercis canadensis, so NSR's call stands.
# NSR's call also stands where VASCAN excludes a species without a reason (e.g.
# Dryas octopetala), says the matter is "Not determined" (e.g. Salix lutea), or
# gives a remark not listed here; where it does not settle the name; and where it
# gives no locality. Only Canadian localities count: VASCAN also covers Greenland
# and Saint Pierre and Miquelon.
VASCAN_DEFINITE_REASONS <- c("cultivated only", "not documented", "misidentification",
                             "old report, not established")
status_ckpt <- paths$snap_host_status_vascan
vascan_status <- if (file.exists(status_ckpt)) readr::read_csv(status_ckpt, show_col_types = FALSE) else NULL
vascan_settled <- vascan_accepted_species(vascan) |> dplyr::filter(!is.na(accepted))
if (is.null(vascan_status) ||
    !identical(unique(vascan_status$vascan_version), unique(vascan$vascan_version)) ||
    length(setdiff(vascan_settled$searched_name, vascan_status$searched_name))) {
  # Missing snapshot, one from another VASCAN version, or new host names.
  source(here::here("scripts", "acquire", "A04_native_hosts.R"), local = TRUE)
  vascan_status <- acquire_vascan_status(vascan, status_ckpt)
}
hosts_not_native <- vascan_status |>
  dplyr::filter(searched_name %in% em_canada_species, country == "CA") |>
  dplyr::group_by(searched_name) |>
  dplyr::summarise(
    native   = any(establishment %in% "native"),
    absent   = any(status %in% "absent"),
    rejected = any(establishment %in% "introduced" |
                     (status %in% "excluded" & tolower(remarks) %in% VASCAN_DEFINITE_REASONS)),
    .groups  = "drop") |>
  dplyr::filter(!native, !absent, rejected) |>
  dplyr::pull(searched_name)
em_canada_species <- setdiff(em_canada_species, hosts_not_native)
native_species    <- setdiff(native_species, hosts_not_native)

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
# host_confidence is "lower" for a species that entered the list only through a
# FungalRoot occurrence record (evidence_source "occurrence") while Table S2
# classes its genus as something other than EcM or EcM-AM. Every other species
# is "higher", including those whose genus Table S2 does not list. The genus
# call is kept in genus_call_table_s2 (NA if Table S2 does not list the genus).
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

  # BIEN returns 0..n trait rows per species, so the companion "queried" file
  # records which species were asked about.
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
# form is recorded as "unknown", with growth_form_source "none".
unresolved_gf <- is.na(host_species_table$growth_form)
host_species_table$growth_form[unresolved_gf]        <- "unknown"
host_species_table$growth_form_source[unresolved_gf] <- "none"

# ---- Step 7d: One label for herbaceous plants ---------------------------------
# "herb", "herb*" and "forb" are reported as one category, "herb". The label
# as received is kept in growth_form_raw. Done after Steps 7a-7c, so those
# steps use the labels as received.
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
dv_dual_added  <- setdiff(dv_dual_native, host_range_names(dv_hs)$name)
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

# What excluding the label "EcM, AM undetermined" costs (SM1, SM2 row E3),
# computed as for "EcM,AM" above: species carrying that label and no
# unambiguous EcM label, worldwide (excluding genera that qualify through
# Table S2, and counting those in genera Table S2 calls "AM") and among native
# Canadian plants (not already hosts; in genera Table S2 classes as other than
# EcM or EcM-AM). Names are matched exactly.
dv_undet_only <- setdiff(unique(dv_raw$binomial[dv_raw$MycorrhizalType %in% "EcM, AM undetermined"]),
                         unique(dv_raw$binomial[dv_raw$MycorrhizalType %in%
                           c("EcM", "EcM, no AM colonization", "ErM,EcM")]))
dv_undet_world <- dv_undet_only[!sub(" .*", "", dv_undet_only) %in% genus_qualifying_s2]
dv_genus_call  <- function(sp) genus_calls_all$mycorrhizal_type[
  match(sub(" .*", "", sp), genus_calls_all$Genus)]
dv_undet_world_am <- sum(dv_genus_call(dv_undet_world) %in% "AM")
dv_undet_native <- intersect(dv_undet_only, native_species)
# "Already hosts" includes names merged into a host (e.g. Alnus viridis).
dv_undet_added  <- sort(setdiff(dv_undet_native, host_range_names(dv_hs)$name))
dv_undet_call   <- dv_genus_call(dv_undet_added)
dv_undet_nonecm <- sum(!is.na(dv_undet_call) & !dv_undet_call %in% c("EcM", "EcM-AM"))

# Lower-confidence hosts in genera Table S2 calls ericoid mycorrhizal ("ErM").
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
# The VASCAN checklist version, its publication date, and the date the host
# names were looked up. All three come from the download-log row that A04
# wrote when it saved the current VASCAN snapshot (record_downloads() puts the
# version in the log's `source` column). Two checks stop the run rather than
# print a wrong value: the row's checksum must match the snapshot as it is now
# (so the row describes this file, not an earlier one), and the row must name
# a version (the snapshot made from VASCAN's own website, before 7 December
# 2026, did not).
dv_vlog <- readr::read_csv(file.path(paths$data_raw, "DOWNLOAD_LOG.csv"), show_col_types = FALSE,
                           col_types = readr::cols(.default = "c")) |>
  dplyr::filter(file == "snapshots/host_names_vascan.csv") |>
  dplyr::slice_tail(n = 1)
if (nrow(dv_vlog) != 1L ||
    dv_vlog$sha256 != digest::digest(vascan_ckpt, algo = "sha256", file = TRUE))
  stop("No DOWNLOAD_LOG.csv row describes the current VASCAN snapshot; ",
       "rebuild it with acquire_vascan_names() (A04).", call. = FALSE)
dv_vver <- regmatches(dv_vlog$source, regexec(
  "VASCAN v([0-9.]+) on GBIF \\(CC0\\), published ([0-9-]{10})", dv_vlog$source))[[1]]
if (length(dv_vver) != 3L)
  stop("The DOWNLOAD_LOG.csv row for the VASCAN snapshot names no checklist version; ",
       "rebuild it with acquire_vascan_names() (A04).", call. = FALSE)

write_values(dplyr::bind_rows(
  value_row("host_species", "Native Canadian EcM host species", nrow(dv_hs)),
  value_row("native_hybrids_dropped", "Native Canadian plant names removed as hybrids",
            length(native_hybrids)),
  value_row("host_hybrids_dropped", "Hybrids that would otherwise have been hosts",
            length(hybrid_hosts_dropped)),
  value_row("host_synonyms_merged", "Host names merged into another as VASCAN synonyms",
            nrow(host_synonyms)),
  value_row("host_not_native_dropped", "Hosts dropped because VASCAN says they are not native to Canada",
            length(hosts_not_native)),
  value_row("host_not_native_list", "Those hosts, alphabetical (italic, for prose)",
            if (length(hosts_not_native)) dv_italic_list(sort(hosts_not_native)) else "none"),
  # Kept as text ("v37.17"), so V() cannot read it as a number and drop a
  # trailing zero (37.10 would print as 37.1).
  value_row("vascan_version", "VASCAN checklist version used for host names (GBIF copy)",
            paste0("v", dv_vver[2])),
  value_row("vascan_published", "Date that VASCAN version was published",
            format_date(dv_vver[3])),
  value_row("vascan_retrieved", "Date the host names were looked up in VASCAN",
            format_date(substr(dv_vlog$downloaded, 1, 10))),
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
