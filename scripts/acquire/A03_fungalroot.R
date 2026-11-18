# =============================================================================
# A03_fungalroot.R  —  Acquire: FungalRoot archive and GBIF name matches
# =============================================================================
# PURPOSE
#   Defines the download steps used by analysis/05_fungalroot_hosts.R.
#   Sourcing this file runs nothing. Both functions are reached only when the
#   raw file they produce is missing, and then download only if downloads are
#   switched on (ECM_ALLOW_DOWNLOADS=true); otherwise the run stops and names
#   the missing file.
#
#   acquire_fungalroot_archive(fr_dir)
#     Requests the FungalRoot Darwin Core archive from GBIF (dataset
#     744edc21-8dd2-474e-8a0b-b8c3d56a3c2d) and saves the zip in
#     data_raw/fungalroot/. Needs GBIF_USER, GBIF_PWD and GBIF_EMAIL in
#     .Renviron. Returns the path of the zip.
#
#   acquire_fungalroot_backbone(demonstrated_binomials, ckpt_species_backbone)
#     Matches the EcM-demonstrated plant names to the GBIF taxonomic backbone,
#     in batches of 200, and saves the result as the raw snapshot
#     data_raw/snapshots/fungalroot_species_backbone.csv. The names to match
#     come from the analysis (Step 4 of 05), which is why this is a function
#     called from 05 rather than a step that could run first on its own.
#     Returns the backbone table.
#
#   Both are Steps 1 and 5 of the former 05_prepare_fungalroot.R, unchanged.
# =============================================================================

acquire_fungalroot_archive <- function(fr_dir) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R; audit F3).
  on.exit(record_downloads("A03 FungalRoot Darwin Core archive (GBIF)", NA_character_), add = TRUE)
  stop_if_offline("FungalRoot Darwin Core archive", file.path(fr_dir, "<GBIF key>.zip"),
                  "GBIF dataset 744edc21-8dd2-474e-8a0b-b8c3d56a3c2d")
  gbif_user  <- Sys.getenv("GBIF_USER")
  gbif_pwd   <- Sys.getenv("GBIF_PWD")
  gbif_email <- Sys.getenv("GBIF_EMAIL")

  if (!nzchar(gbif_user) || !nzchar(gbif_pwd) || !nzchar(gbif_email)) {
    stop(
      "GBIF credentials not found in environment.\n",
      "Add to .Renviron:\n",
      "  GBIF_USER=your_username\n",
      "  GBIF_PWD=your_password\n",
      "  GBIF_EMAIL=your_email\n",
      "Then re-run, or download manually from:\n",
      "  https://www.gbif.org/occurrence/download?dataset_key=744edc21-8dd2-474e-8a0b-b8c3d56a3c2d\n",
      "and save the zip to: ", fr_dir
    )
  }

  dl_key <- rgbif::occ_download(
    rgbif::pred("datasetKey", "744edc21-8dd2-474e-8a0b-b8c3d56a3c2d"),
    format = "DWCA",
    user   = gbif_user,
    pwd    = gbif_pwd,
    email  = gbif_email
  )
  rgbif::occ_download_wait(dl_key, status_ping = 30L)

  zip_dest <- file.path(fr_dir, paste0(dl_key, ".zip"))
  rgbif::occ_download_get(dl_key, path = fr_dir, overwrite = TRUE)
  existing_zip <- zip_dest
  existing_zip
}

# ---- GBIF backbone lookup, batched (helper for the next function) ------------
# ---- Helper: rgbif backbone lookup, batched ----------------------------------

backbone_standardize <- function(names_vec, batch_size = 200L) {
  names_vec <- as.character(names_vec)
  n_batches <- ceiling(length(names_vec) / batch_size)
  results   <- vector("list", n_batches)
  n_failed_batches <- 0L
  for (i in seq_len(n_batches)) {
    idx <- seq((i - 1L) * batch_size + 1L,
               min(i * batch_size, length(names_vec)))
    # Retry rather than fabricate. A failed batch must not be filled with
    # matchType = "NONE" rows: a transient GBIF outage would then look like
    # "GBIF does not recognize these names", and the affected species would
    # keep unstandardized names and drop out of every name-matched join while
    # row counts stayed correct.
    res <- fetch_with_retry(
      function() rgbif::name_backbone_checklist(
        name_data = data.frame(scientificName = names_vec[idx])),
      what = "GBIF backbone lookup", batch_i = i, n_batches = n_batches
    )
    if (is.null(res)) n_failed_batches <- n_failed_batches + 1L
    else               results[[i]] <- res
    if (i < n_batches) Sys.sleep(2)
  }

  # No batch may be lost. Counted in batches because name_backbone_checklist
  # returns one row per name submitted, so a lost batch is a lost block of names
  # rather than a partial result.
  assert_fetch_complete(
    n_returned       = n_batches - n_failed_batches,
    n_requested      = n_batches,
    n_failed_batches = n_failed_batches,
    what             = "GBIF name-backbone standardization (counted in batches)"
  )

  dplyr::bind_rows(results)
}

acquire_fungalroot_backbone <- function(demonstrated_binomials, ckpt_species_backbone) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R; audit F3).
  on.exit(record_downloads("A03 GBIF backbone name matching", NA_character_), add = TRUE)
  stop_if_offline("GBIF name-backbone matches for FungalRoot species",
                  ckpt_species_backbone, "GBIF species API (rgbif)")
  backbone_sp <- backbone_standardize(demonstrated_binomials)
  readr::write_csv(backbone_sp, ckpt_species_backbone)
  backbone_sp
}
