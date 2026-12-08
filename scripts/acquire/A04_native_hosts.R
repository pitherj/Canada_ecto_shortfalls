# =============================================================================
# A04_native_hosts.R  —  Acquire: native flora, growth forms, names (BIEN, NSR, GIFT, VASCAN)
# =============================================================================
# PURPOSE
#   Defines the four download steps used by analysis/06_native_host_list.R.
#   Sourcing this file runs nothing. Each function is reached only when the
#   raw snapshot it produces is missing, and then downloads only if downloads
#   are switched on (ECM_ALLOW_DOWNLOADS=true); otherwise the run stops and
#   names the missing file.
#
#   acquire_native_status(native_ckpt)
#     Lists Canada's plant species in BIEN, asks the Native Species Resolver
#     (NSR) the native status of each (batches of 500), checks every species
#     came back, and saves data_raw/snapshots/bien_nsr_native_species.csv.
#     Returns the table of species and native status.
#
#   acquire_bien_growthforms(em_canada_species, growthform_ckpt,
#                            growthform_queried_ckpt)
#     Asks BIEN for the growth form of each EcM host species (batches of 200)
#     and saves bien_ecm_growthforms.csv plus the list of species asked about.
#     The species come from the analysis (Step 4 of 06). Returns the trait rows.
#
#   acquire_gift_growthforms(gift_gf_ckpt)
#     Downloads GIFT growth forms (trait 1.2.1) and saves gift_growthforms.csv.
#     Returns the table of species and GIFT growth form.
#
#   acquire_vascan_names(species, vascan_ckpt)
#     Looks up each host species name in VASCAN, the Database of Vascular
#     Plants of Canada, using the CC0 copy Canadensys publishes on GBIF
#     (DOI 10.5886/zw3aqw; see the comment above the function), and saves
#     data_raw/snapshots/host_names_vascan.csv: one row per name searched and
#     per VASCAN match, with VASCAN's taxonomic status and accepted name. 06
#     uses it to merge host names that VASCAN treats as one species (Part F of
#     the November 2026 audit). Returns the table.
#
#   The first three are Steps 2-3, 5 and 7a of the former 06_host_species.R.
# =============================================================================

acquire_native_status <- function(native_ckpt) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R; audit F3).
  on.exit(record_downloads("A04 BIEN species list and NSR native status", NA_character_), add = TRUE)
  stop_if_offline("BIEN Canadian plant list and NSR native status", native_ckpt,
                  "BIEN and the Native Species Resolver (NSR)")
  bien_canada <- BIEN::BIEN_list_country("Canada", new.world = TRUE,
                                          cultivated = FALSE)
  bien_canada_species <- unique(bien_canada$scrubbed_species_binomial)

  NSR_BATCH <- 500L
  nsr_batches <- split(bien_canada_species,
                       ceiling(seq_along(bien_canada_species) / NSR_BATCH))
  nsr_list <- vector("list", length(nsr_batches))
  n_failed_batches <- 0L

  for (i in seq_along(nsr_batches)) {
    sp_batch <- nsr_batches[[i]]
    # Retry rather than skip: a failed NSR batch would drop ~500 species, and
    # because this step is checkpointed the loss would be permanent.
    res <- fetch_with_retry(
      function() NSR::NSR_simple(species = sp_batch,
                                 country = rep("Canada", length(sp_batch))),
      what = "NSR native status", batch_i = i, n_batches = length(nsr_batches)
    )
    if (is.null(res)) n_failed_batches <- n_failed_batches + 1L
    else               nsr_list[[i]] <- res
  }

  nsr_status <- dplyr::bind_rows(Filter(Negate(is.null), nsr_list))

  # NSR returns one row per species queried, so returned-vs-requested is a
  # direct completeness test. Checked BEFORE the checkpoint is written.
  assert_fetch_complete(
    n_returned       = dplyr::n_distinct(nsr_status$species),
    n_requested      = length(bien_canada_species),
    n_failed_batches = n_failed_batches,
    what             = "NSR native-status lookup"
  )

  # Persist EVERY queried species with its status, not just the natives. The
  # natives are derived on read (above). Storing the full result is what makes
  # this checkpoint self-describing and auditable.
  native_status_tbl <- nsr_status |>
    dplyr::select(species, native_status) |>
    dplyr::distinct(species, .keep_all = TRUE)

  write_checkpoint_atomically(native_ckpt,
                              function(tmp) readr::write_csv(native_status_tbl, tmp))
  native_status_tbl
}

acquire_bien_growthforms <- function(em_canada_species, growthform_ckpt,
                                     growthform_queried_ckpt) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R; audit F3).
  on.exit(record_downloads("A04 BIEN growth forms", NA_character_), add = TRUE)
  stop_if_offline("BIEN growth-form traits for the host species",
                  c(growthform_ckpt, growthform_queried_ckpt), "BIEN")
  # Batch to avoid timeouts; BIEN_trait_traitbyspecies handles a vector but
  # large vectors can time out.
  TRAIT_BATCH <- 200L
  trait_batches <- split(em_canada_species,
                         ceiling(seq_along(em_canada_species) / TRAIT_BATCH))
  trait_list <- vector("list", length(trait_batches))
  n_failed_batches <- 0L

  for (i in seq_along(trait_batches)) {
    # Retry rather than skip: a failed batch would cost ~200 species their
    # growth form, permanently.
    res <- fetch_with_retry(
      function() BIEN::BIEN_trait_traitbyspecies(
        species = trait_batches[[i]],
        trait   = "whole plant growth form"
      ) |>
        dplyr::select(scrubbed_species_binomial, trait_value) |>
        dplyr::mutate(trait_value = tolower(trait_value)),
      what = "BIEN growth form", batch_i = i, n_batches = length(trait_batches)
    )
    if (is.null(res)) n_failed_batches <- n_failed_batches + 1L
    else               trait_list[[i]] <- res
  }

  # Every batch must have come back. Because a species legitimately may have no
  # trait data, the only meaningful test is that no BATCH was lost, so the
  # requested/returned counts are expressed in batches.
  assert_fetch_complete(
    n_returned       = length(trait_batches) - n_failed_batches,
    n_requested      = length(trait_batches),
    n_failed_batches = n_failed_batches,
    what             = "BIEN growth-form lookup (counted in batches)"
  )

  growthforms_raw <- dplyr::bind_rows(Filter(Negate(is.null), trait_list))

  write_checkpoint_atomically(growthform_ckpt,
                              function(tmp) readr::write_csv(growthforms_raw, tmp))
  # Record WHICH species were asked about, so a future run can tell "no trait
  # data for this species" apart from "this species was never queried".
  write_checkpoint_atomically(
    growthform_queried_ckpt,
    function(tmp) readr::write_csv(data.frame(species = em_canada_species), tmp))
  growthforms_raw
}

acquire_gift_growthforms <- function(gift_gf_ckpt) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R; audit F3).
  on.exit(record_downloads("A04 GIFT growth forms", NA_character_), add = TRUE)
  stop_if_offline("GIFT growth-form traits", gift_gf_ckpt, "GIFT database")
  # Retried rather than abandoned: if a failed GIFT query were skipped, every
  # species GIFT would have resolved would fall to the coarser congener-modal
  # fallback (Step 7b), changing growth_form provenance with nothing in the
  # output to show it.
  gift_raw <- fetch_with_retry(
    function() GIFT::GIFT_traits(trait_IDs  = "1.2.1",
                                 agreement  = 0.66,
                                 bias_ref   = FALSE,
                                 bias_deriv = FALSE),
    what = "GIFT growth-form traits"
  )

  if (is.null(gift_raw))
    stop("GIFT growth-form query failed on every attempt.\n",
         "  Continuing would silently demote species that GIFT can resolve ",
         "to the\n  congener-modal fallback, so this stops instead. GIFT ",
         "outages are usually brief:\n  wait and re-run. Nothing has been ",
         "written.", call. = FALSE)

  # Column containing the trait value is named after the trait ID
  gf_col <- grep("1\\.2\\.1", names(gift_raw), value = TRUE)[1L]
  gift_gf <- gift_raw |>
    dplyr::select(species = work_species,
                  growth_form_gift = dplyr::all_of(gf_col)) |>
    dplyr::filter(!is.na(growth_form_gift)) |>
    dplyr::mutate(growth_form_gift = tolower(trimws(growth_form_gift)))
  write_checkpoint_atomically(gift_gf_ckpt,
                              function(tmp) readr::write_csv(gift_gf, tmp))
  gift_gf
}

# ---- VASCAN accepted names for the host species -----------------------------------
# VASCAN (the Database of Vascular Plants of Canada) is the Canadian checklist
# that the Native Species Resolver itself uses for Canadian native status, so
# native status and naming come from the same authority.
#
# Which copy of VASCAN, and why: the names are read from the copy of VASCAN
# that Canadensys publishes on GBIF (dataset key below, DOI 10.5886/zw3aqw),
# which is released under CC0 (no conditions). The VASCAN website's own search
# service is licensed CC BY-SA 3.0, whose ShareAlike condition cannot be met
# alongside the NonCommercial licence our derived data must carry. Checked on
# 7 December 2026: the two copies give the same host list.
#
# How the lookup works: each host name is searched for, as an exact name, in
# that checklist through GBIF's species service, one name per request. Every
# matching name is kept, with its taxonomic status (accepted, synonym, ...) and
# the accepted name it points to. A name can match more than one entry
# (homonyms, or a "pro parte" synonym that points to several accepted names);
# every such row is kept, so 06 can see the ambiguity and leave those names
# alone. The checklist version used is written to DOWNLOAD_LOG.csv.
VASCAN_GBIF_DATASET <- "3f8a1297-3259-4700-91fc-acc4170b27ce"

acquire_vascan_names <- function(species, vascan_ckpt) {
  api <- "https://api.gbif.org/v1"
  stop_if_offline("VASCAN accepted names for the host species (GBIF CC0 copy)", vascan_ckpt,
                  paste0(api, "/species?datasetKey=", VASCAN_GBIF_DATASET))
  # The checklist version, read first so the log names the exact release used.
  ds <- fetch_with_retry(function() jsonlite::fromJSON(
          paste0(api, "/dataset/", VASCAN_GBIF_DATASET), simplifyVector = FALSE),
        what = "VASCAN checklist version (GBIF)")
  if (is.null(ds)) stop("Could not read the VASCAN checklist version from GBIF; nothing saved.",
                        call. = FALSE)
  version <- paste0("VASCAN v", ds$version, " on GBIF (CC0), published ", substr(ds$pubDate, 1, 10))
  # Log every raw file this step writes (record_downloads(), 00_helpers.R; audit F3).
  on.exit(record_downloads(paste("A04 VASCAN accepted names:", version),
                           paste0(api, "/species?datasetKey=", VASCAN_GBIF_DATASET)), add = TRUE)

  # `%||%`: use b when a field is absent from GBIF's reply.
  `%||%` <- function(a, b) if (is.null(a)) b else a
  species <- sort(unique(species))
  rows <- vector("list", length(species))
  for (i in seq_along(species)) {
    url <- paste0(api, "/species?limit=100&datasetKey=", VASCAN_GBIF_DATASET,
                  "&name=", utils::URLencode(species[i], reserved = TRUE))
    res <- fetch_with_retry(function() jsonlite::fromJSON(url, simplifyVector = FALSE),
                            what = "VASCAN name search (GBIF)", batch_i = i,
                            n_batches = length(species))
    if (is.null(res)) stop("VASCAN search failed for '", species[i], "'; nothing saved.",
                           call. = FALSE)
    m <- res$results
    if (length(m) == 0L) {
      rows[[i]] <- data.frame(searched_name = species[i], n_matches = 0L,
        match_name = NA, match_rank = NA, status = NA, accepted_name = NA, accepted_id = NA)
    } else {
      # For an accepted entry, the accepted name is the entry itself.
      rows[[i]] <- do.call(rbind, lapply(m, function(x) {
        accepted <- toupper(x$taxonomicStatus %||% "") == "ACCEPTED"
        data.frame(searched_name = species[i], n_matches = length(m),
          match_name    = x$canonicalName %||% NA,
          match_rank    = tolower(x$rank %||% NA),
          status        = tolower(x$taxonomicStatus %||% NA),
          accepted_name = if (accepted) x$scientificName %||% NA else x$accepted %||% NA,
          accepted_id   = if (accepted) x$key %||% NA else x$acceptedKey %||% NA)
      }))
    }
    Sys.sleep(0.1)  # be polite to the service
  }
  out <- do.call(rbind, rows)
  # Every name sent must come back (a lost request would silently drop names).
  missing <- setdiff(species, out$searched_name)
  if (length(missing)) stop(length(missing), " names did not come back from GBIF: ",
                            paste(head(missing, 5), collapse = ", "), call. = FALSE)
  write_checkpoint_atomically(vascan_ckpt, function(tmp) readr::write_csv(out, tmp))
  out
}

