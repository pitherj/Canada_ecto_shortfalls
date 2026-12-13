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
#   acquire_vascan_names(species, vascan_ckpt, what, search_subspecies)
#     Looks up plant names in VASCAN, the Database of Vascular Plants of
#     Canada, using the CC0 copy Canadensys publishes on GBIF (DOI
#     10.5886/zw3aqw; see the comment above the function). Saves one row per
#     name searched and per VASCAN match, with VASCAN's taxonomic status and
#     accepted name. Used twice: by 06 for the host species
#     (data_raw/snapshots/host_names_vascan.csv), to merge host names that
#     VASCAN treats as one species; and by host_synonym_corrections()
#     (00_helpers.R; called in 21 and 22) for the plant names in sample and
#     sequence metadata (data_raw/snapshots/metadata_host_names_vascan.csv).
#     Returns the table.
#
#   acquire_vascan_status(vascan, status_ckpt)
#     Downloads VASCAN's province-by-province record of each host species
#     (present, absent or excluded; native or introduced), from the same GBIF
#     copy, and saves data_raw/snapshots/host_native_status_vascan.csv. 06 uses
#     it to check the native status given by NSR. Returns the table.
# =============================================================================

acquire_native_status <- function(native_ckpt) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R).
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

  # Every queried species is saved with its status; natives are selected on
  # read (above).
  native_status_tbl <- nsr_status |>
    dplyr::select(species, native_status) |>
    dplyr::distinct(species, .keep_all = TRUE)

  write_checkpoint_atomically(native_ckpt,
                              function(tmp) readr::write_csv(native_status_tbl, tmp))
  native_status_tbl
}

acquire_bien_growthforms <- function(em_canada_species, growthform_ckpt,
                                     growthform_queried_ckpt) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R).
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
  # Log every raw file this step writes (record_downloads(), 00_helpers.R).
  on.exit(record_downloads("A04 GIFT growth forms", NA_character_), add = TRUE)
  stop_if_offline("GIFT growth-form traits", gift_gf_ckpt, "GIFT database")
  # Retried rather than skipped.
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
# Names are read from the CC0 copy of VASCAN (the Database of Vascular Plants
# of Canada) that Canadensys publishes on GBIF (dataset key below, DOI
# 10.5886/zw3aqw); licence notes in data_raw/DATA-DICTIONARY.md.
#
# Each name is searched for, as an exact name, through GBIF's species service,
# one name per request. Every matching entry is kept, with its taxonomic status
# (accepted, synonym, ...) and the accepted name it points to. A species name
# with no entry of its own is then (unless search_subspecies is FALSE, as for the
# metadata names) searched for among VASCAN's subspecies and
# varieties: VASCAN has no entry "Alnus viridis", for example, but lists
# "Alnus viridis subsp. crispa" and others. The match_type column says which
# search found the row: "exact", "infraspecific" (found through a subspecies or
# variety) or "none". vascan_accepted_species() (00_helpers.R) decides what the
# rows mean. The checklist version is in the vascan_version column and in
# DOWNLOAD_LOG.csv. Names already searched in the SAME version are not searched
# again; if VASCAN has a new version, every name is, so that one version covers
# the whole file.
VASCAN_GBIF_DATASET <- "3f8a1297-3259-4700-91fc-acc4170b27ce"

acquire_vascan_names <- function(species, vascan_ckpt,
                                 what = "accepted names for the host species",
                                 search_subspecies = TRUE) {
  api <- "https://api.gbif.org/v1"
  stop_if_offline(paste0("VASCAN ", what, " (GBIF CC0 copy)"), vascan_ckpt,
                  paste0(api, "/species?datasetKey=", VASCAN_GBIF_DATASET))
  # The checklist version, read first so the log names the exact release used.
  ds <- fetch_with_retry(function() jsonlite::fromJSON(
          paste0(api, "/dataset/", VASCAN_GBIF_DATASET), simplifyVector = FALSE),
        what = "VASCAN checklist version (GBIF)")
  if (is.null(ds)) stop("Could not read the VASCAN checklist version from GBIF; nothing saved.",
                        call. = FALSE)
  version <- paste0("VASCAN v", ds$version, " on GBIF (CC0), published ", substr(ds$pubDate, 1, 10))
  # Log every raw file this step writes (record_downloads(), 00_helpers.R).
  on.exit(record_downloads(paste("A04 VASCAN accepted names:", version),
                           paste0(api, "/species?datasetKey=", VASCAN_GBIF_DATASET)), add = TRUE)

  # `%||%`: use b when a field is absent from GBIF's reply.
  `%||%` <- function(a, b) if (is.null(a)) b else a
  # One request, retried if it fails; the run stops if it never succeeds.
  ask <- function(url, name, i) {
    res <- fetch_with_retry(function() jsonlite::fromJSON(url, simplifyVector = FALSE),
                            what = "VASCAN name search (GBIF)", batch_i = i,
                            n_batches = length(species))
    if (is.null(res)) stop("VASCAN search failed for '", name, "'; nothing saved.", call. = FALSE)
    res
  }
  # All VASCAN entries for subspecies and varieties of a species name. The
  # service returns at most 100 entries at a time, so ask until it says it has
  # reached the end; its search is loose, so keep only names that begin with
  # the species name.
  ask_infraspecific <- function(name, i) {
    found <- list()
    offset <- 0L
    repeat {
      res <- ask(paste0(api, "/species/search?limit=100&offset=", offset, "&datasetKey=",
                        VASCAN_GBIF_DATASET, "&q=", utils::URLencode(name, reserved = TRUE)),
                 name, i)
      found <- c(found, res$results)
      if (isTRUE(res$endOfRecords) || length(res$results) == 0L) break
      offset <- offset + 100L
    }
    Filter(function(x) startsWith(x$canonicalName %||% "", paste0(name, " ")), found)
  }
  species <- sort(unique(species))
  # Answers already saved from this same version of VASCAN.
  saved <- if (file.exists(vascan_ckpt)) readr::read_csv(vascan_ckpt, show_col_types = FALSE) else NULL
  if (!is.null(saved)) {
    saved <- if (!"vascan_version" %in% names(saved)) NULL else
      saved[saved$vascan_version == paste0("v", ds$version) & saved$searched_name %in% species, ]
  }
  all_species <- species
  species <- setdiff(species, saved$searched_name)
  rows <- vector("list", length(species))
  for (i in seq_along(species)) {
    m <- ask(paste0(api, "/species?limit=100&datasetKey=", VASCAN_GBIF_DATASET,
                    "&name=", utils::URLencode(species[i], reserved = TRUE)),
             species[i], i)$results
    match_type <- "exact"
    if (length(m) == 0L && search_subspecies) {
      m <- ask_infraspecific(species[i], i)
      if (length(m)) match_type <- "infraspecific"
    }
    if (length(m) == 0L) match_type <- "none"
    if (length(m) == 0L) {
      rows[[i]] <- data.frame(searched_name = species[i], match_type = match_type, n_matches = 0L,
        match_name = NA, match_rank = NA, status = NA, accepted_name = NA, accepted_id = NA)
    } else {
      # For an accepted entry, the accepted name is the entry itself.
      rows[[i]] <- do.call(rbind, lapply(m, function(x) {
        accepted <- toupper(x$taxonomicStatus %||% "") == "ACCEPTED"
        data.frame(searched_name = species[i], match_type = match_type, n_matches = length(m),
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
  if (!is.null(out)) out$vascan_version <- paste0("v", ds$version)
  out <- rbind(as.data.frame(saved), out)
  out <- out[order(out$searched_name), ]
  # Every name sent must come back (a lost request would silently drop names).
  missing <- setdiff(all_species, out$searched_name)
  if (length(missing)) stop(length(missing), " names did not come back from GBIF: ",
                            paste(head(missing, 5), collapse = ", "), call. = FALSE)
  write_checkpoint_atomically(vascan_ckpt, function(tmp) readr::write_csv(out, tmp))
  out
}

# ---- VASCAN provincial status of the host species ----------------------------
# VASCAN records, for each province and territory, whether a plant is PRESENT,
# ABSENT (for example, no longer found there) or EXCLUDED (reported in error, or
# only cultivated), and, where it is present, whether it is native or introduced.
# For a species with subspecies or varieties, VASCAN keeps these records under
# each of those instead, so the entries one level below the species are read too.
# `vascan` is the table saved by acquire_vascan_names(). Only names VASCAN
# settles (vascan_accepted_species(), 00_helpers.R) are looked up.
# One row per host name, VASCAN entry and locality; a name for which VASCAN
# gives no locality has one row with status NA.
acquire_vascan_status <- function(vascan, status_ckpt) {
  api <- "https://api.gbif.org/v1/species/"
  stop_if_offline("VASCAN native status of the host species (GBIF CC0 copy)", status_ckpt,
                  paste0(api, "<key>/distributions"))
  version <- unique(vascan$vascan_version)
  on.exit(record_downloads(paste("A04 VASCAN native status:", paste(version, collapse = ", "),
                                 "on GBIF (CC0)"), paste0(api, "<key>/distributions")), add = TRUE)

  # All results of one request. The service returns a page at a time.
  ask_all <- function(url) {
    out <- list()
    repeat {
      res <- fetch_with_retry(function() jsonlite::fromJSON(
        paste0(url, "?limit=100&offset=", length(out)), simplifyVector = FALSE),
        what = "VASCAN native status (GBIF)")
      if (is.null(res)) stop("VASCAN status request failed: ", url, "; nothing saved.",
                             call. = FALSE)
      out <- c(out, res$results)
      if (isTRUE(res$endOfRecords) || length(res$results) == 0L) return(out)
    }
  }
  # A field of the reply, or NA if it is absent.
  field <- function(x, f) if (is.null(x[[f]])) NA_character_ else as.character(x[[f]])

  settled <- vascan_accepted_species(vascan) |> dplyr::filter(!is.na(accepted))
  keys <- vascan |>
    dplyr::filter(searched_name %in% settled$searched_name) |>
    dplyr::distinct(searched_name, accepted_name, accepted_id)
  out <- purrr::pmap_dfr(keys, function(searched_name, accepted_name, accepted_id) {
    children <- ask_all(paste0(api, accepted_id, "/children"))
    entries  <- c(list(list(key = accepted_id, scientificName = accepted_name)), children)
    purrr::map_dfr(entries, function(e) {
      d <- ask_all(paste0(api, format(e$key, scientific = FALSE), "/distributions"))
      Sys.sleep(0.1)  # be polite to the service
      if (length(d) == 0L) return(NULL)
      purrr::map_dfr(d, function(x) tibble::tibble(
        searched_name = searched_name, vascan_entry = e$scientificName,
        country = field(x, "country"), locality = field(x, "locality"),
        status = tolower(field(x, "status")),
        establishment = tolower(field(x, "establishmentMeans")),
        remarks = field(x, "remarks")))
    })
  })
  none <- setdiff(settled$searched_name, out$searched_name)
  out <- dplyr::bind_rows(out, tibble::tibble(searched_name = none)) |>
    dplyr::mutate(vascan_version = version[1]) |>
    dplyr::arrange(searched_name, vascan_entry, locality)
  write_checkpoint_atomically(status_ckpt, function(tmp) readr::write_csv(out, tmp))
  out
}
