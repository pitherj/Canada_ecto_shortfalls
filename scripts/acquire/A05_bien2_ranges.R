# =============================================================================
# A05_bien2_ranges.R  —  Acquire: BIEN2 modelled host ranges
# =============================================================================
# PURPOSE
#   Defines acquire_bien2_ranges(), which makes sure the BIEN2 modelled range
#   shapefile of every native Canadian EcM host species is in
#   data_raw/bien2_ranges/ (from biendata.org; Moulatlet et al. 2025, PNAS:
#   "General laws of biodiversity: Climatic niches predict plant range size and
#   ecological dominance globally"). Sourcing this file runs nothing; the
#   function is called by analysis/07_host_range_rasters.R before it builds
#   the rasters. The host species come from the analysis (06), which is why
#   this is called from 07 rather than run first on its own.
#
#   This is the former 07_bien2_ranges.R, unchanged except that it is wrapped
#   in a function. Species whose shapefile is on disk, or which the log records
#   as settled, are skipped. Any other species would be downloaded only if
#   downloads are switched on (ECM_ALLOW_DOWNLOADS=true); otherwise the run
#   stops and names the species.
#
# INPUTS
#   data_derived/ecm_native_canada_host_species.csv  (06_native_host_list.R)
#   biendata.org (https://www.biendata.org), over the internet, only for
#   species not yet on disk
#
# OUTPUTS (data_raw/bien2_ranges/; written only when something is downloaded)
#   <Genus_species>.zip            downloaded archive
#   <Genus_species>/<files>        unzipped shapefile
#   download_log.csv               per-species status, rewritten whenever a
#                                  download was attempted
#
# RE-RUN BEHAVIOUR
#   - Species with an unzipped .shp are skipped.
#   - Species logged as not_available are skipped.
#   - Species logged as unzip_error or network_error ARE retried on the next run.
#   - Species logged as rate_limited ARE retried on the next run.
#   - Species with a .zip but no .shp are unzipped without re-downloading.
#   - HTTP 429 triggers a wait of RATE_LIMIT_WAIT_SEC, then retries (up to
#     MAX_RETRIES times); if all fail, the species is logged as rate_limited
#     and the run continues.
# =============================================================================

acquire_bien2_ranges <- function() {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R; audit F3).
  on.exit(record_downloads("A05 BIEN2 range maps", NA_character_), add = TRUE)

  # ---- Paths -------------------------------------------------------------------

  out_dir  <- paths$bien2_ranges_dir
  log_path <- file.path(out_dir, "download_log.csv")

  # ---- Parameters --------------------------------------------------------------

  BASE_URL            <- "https://biendata.org/api/download/range"
  SLEEP_SEC           <- 1.5       # polite pause between requests
  TIMEOUT_SEC         <- 60        # per-request timeout
  RATE_LIMIT_WAIT_SEC <- 16 * 60   # wait on HTTP 429 (site says 15 min)
  MAX_RETRIES         <- 3         # retry attempts per species on 429

  # ---- Check prerequisite ------------------------------------------------------

  if (!file.exists(paths$host_species)) {
    stop("Host species list not found:\n  ", paths$host_species,
         "\nRun 06_native_host_list.R first.")
  }

  hosts        <- readr::read_csv(paths$host_species, show_col_types = FALSE)
  species_list <- sort(hosts$species)
  n_total      <- length(species_list)

  # ---- Create output directory -------------------------------------------------

  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  # ---- Helper: check for .shp in a directory -----------------------------------

  shp_exists <- function(sp_dir) {
    length(list.files(sp_dir, pattern = "\\.shp$", full.names = FALSE)) > 0
  }

  # ---- Pre-filter 1: species with shapefiles already on disk ------------------
  # These are skipped before the loop; no iteration needed.

  already_shp <- vapply(species_list, function(sp) {
    sp_dir <- file.path(out_dir, gsub(" ", "_", sp))
    dir.exists(sp_dir) && shp_exists(sp_dir)
  }, logical(1))

  skip_results <- lapply(species_list[already_shp], function(sp) {
    sp_dir <- file.path(out_dir, gsub(" ", "_", sp))
    shp    <- list.files(sp_dir, pattern = "\\.shp$", full.names = TRUE)[[1]]
    data.frame(species = sp, status = "skipped",
               shp = shp, note = NA_character_,
               stringsAsFactors = FALSE)
  })

  to_process <- species_list[!already_shp]

  # ---- Pre-filter 2: species already settled in the log -----------------------
  # Only "not_available" (the server has no range for the species) is settled
  # and not retried. A network or unzip error is a failure of this attempt, so
  # the species is tried again on the next run, as is rate_limited.

  settled_results <- list()

  if (file.exists(log_path)) {
    log_prev      <- readr::read_csv(log_path, show_col_types = FALSE)
    settled_stats <- "not_available"
    settled_rows  <- log_prev[log_prev$species %in% to_process &
                                log_prev$status %in% settled_stats, ]
    if (nrow(settled_rows) > 0) {
      settled_results <- lapply(seq_len(nrow(settled_rows)), function(j) {
        data.frame(species = settled_rows$species[[j]],
                   status  = settled_rows$status[[j]],
                   shp     = NA_character_,
                   note    = settled_rows$note[[j]],
                   stringsAsFactors = FALSE)
      })
      to_process <- to_process[!to_process %in% settled_rows$species]
    }
  }

  n_todo     <- length(to_process)

  # ---- Download + unzip loop ---------------------------------------------------

  if (n_todo > 0) {

    stop_if_offline(paste0("BIEN2 modelled ranges for ", n_todo, " host species (e.g. ",
                           to_process[[1]], ")"), out_dir, BASE_URL)
    dl_results <- lapply(seq_along(to_process), function(i) {

      sp     <- to_process[[i]]
      sp_us  <- gsub(" ", "_", sp)
      sp_zip <- file.path(out_dir, paste0(sp_us, ".zip"))
      sp_dir <- file.path(out_dir, sp_us)

      # ---- Download if zip not already on disk ---------------------------------
      if (!file.exists(sp_zip) || file.size(sp_zip) <= 500) {

        Sys.sleep(SLEEP_SEC)

        # Retry loop — handles HTTP 429
        dl_result <- NULL
        for (attempt in seq_len(MAX_RETRIES)) {

          resp <- tryCatch(
            httr::GET(paste0(BASE_URL, "?species=", sp_us),
                      httr::timeout(TIMEOUT_SEC)),
            error = function(e) {
              warning(sprintf("  [%d/%d] network error: %s — %s",
                              i, n_todo, sp, conditionMessage(e)))
              NULL
            }
          )

          if (is.null(resp)) {
            dl_result <- data.frame(species = sp, status = "network_error",
                                    shp = NA_character_, note = "request failed",
                                    stringsAsFactors = FALSE)
            break
          }

          code <- httr::status_code(resp)
          ct   <- httr::headers(resp)[["content-type"]]
          ct   <- if (is.null(ct)) "" else ct

          # ---- Rate-limited: wait and retry ------------------------------------
          if (code == 429) {
            if (attempt < MAX_RETRIES) {
              Sys.sleep(RATE_LIMIT_WAIT_SEC)
              next
            } else {
              dl_result <- data.frame(species = sp, status = "rate_limited",
                                      shp = NA_character_,
                                      note = paste0("HTTP 429 after ", MAX_RETRIES, " attempts"),
                                      stringsAsFactors = FALSE)
              break
            }
          }

          # ---- Server returned JSON → no range available ----------------------
          if (!(code == 200 &&
                grepl("zip|octet-stream|shapefile|binary", ct, ignore.case = TRUE))) {
            server_msg <- tryCatch(
              httr::content(resp, "parsed", encoding = "UTF-8")[["message"]],
              error = function(e) NULL
            )
            note <- if (!is.null(server_msg)) server_msg else
              paste0("HTTP ", code, " ct=", ct)
            dl_result <- data.frame(species = sp, status = "not_available",
                                    shp = NA_character_, note = note,
                                    stringsAsFactors = FALSE)
            break
          }

          # ---- Success ---------------------------------------------------------
          writeBin(httr::content(resp, "raw"), sp_zip)
          dl_result <- "downloaded"
          break

        }  # end retry loop

        if (!identical(dl_result, "downloaded")) return(dl_result)

      }

      # ---- Unzip into per-species subdirectory ---------------------------------
      dir.create(sp_dir, showWarnings = FALSE)
      unzip_ok <- tryCatch({
        utils::unzip(sp_zip, exdir = sp_dir)
        TRUE
      }, error = function(e) {
        warning(sprintf("  [%d/%d] unzip error: %s — %s",
                        i, n_todo, sp, conditionMessage(e)))
        FALSE
      })

      if (!unzip_ok || !shp_exists(sp_dir)) {
        return(data.frame(species = sp, status = "unzip_error",
                          shp = NA_character_, note = "unzip failed or no .shp found",
                          stringsAsFactors = FALSE))
      }

      shp <- list.files(sp_dir, pattern = "\\.shp$", full.names = TRUE)[[1]]
      return(data.frame(species = sp, status = "success",
                        shp = shp, note = NA_character_,
                        stringsAsFactors = FALSE))
    })

  } else {
    dl_results <- list()
  }

  # ---- Assemble and write log --------------------------------------------------

  # The log is rewritten only when this run attempted a download. A run with
  # nothing to download leaves data_raw/ untouched.
  download_log <- dplyr::bind_rows(skip_results, settled_results, dl_results)
  if (n_todo > 0) readr::write_csv(download_log, log_path)
  invisible(NULL)
}
