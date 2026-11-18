# =============================================================================
# A07_biotime.R  —  Acquire: BioTIME database
# =============================================================================
# PURPOSE
#   Defines the two BioTIME downloads used by analysis/16_prestonian.R.
#   Sourcing this file runs nothing. Each function is reached only when no
#   matching file is in data_raw/biotime/, and then downloads only if
#   downloads are switched on (ECM_ALLOW_DOWNLOADS=true); otherwise the run
#   stops and names the missing file.
#
#   acquire_biotime_rds(biotime_rds_path, BIOTIME_RDS_URL)
#     Downloads the BioTIME raw data (.rds) and reads it. Returns the data.
#   acquire_biotime_meta(biotime_csv_path, BIOTIME_META_URL)
#     Downloads the BioTIME study metadata (.csv) and reads it. Returns the
#     table, or NULL if the download fails (as before).
#
#   Step 1 of the former 14_prestonian.R, unchanged. The archived files used
#   for the manuscript were downloaded on 5 March 2026.
# =============================================================================

acquire_biotime_rds <- function(biotime_rds_path, BIOTIME_RDS_URL) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R; audit F3).
  on.exit(record_downloads("A07 BioTIME raw data", BIOTIME_RDS_URL), add = TRUE)
  stop_if_offline("BioTIME raw data (.rds)", biotime_rds_path, BIOTIME_RDS_URL)
  dl <- tryCatch(
    httr::GET(
      BIOTIME_RDS_URL,
      httr::write_disk(biotime_rds_path, overwrite = TRUE),
      httr::progress(),
      httr::config(timeout = 900)
    ),
    error = function(e) {
      warning("  Download failed: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(dl) || httr::http_error(dl)) {
    stop(
      "Failed to download BioTIME RDS.\n",
      "Download manually from https://biotime.st-andrews.ac.uk\n",
      "and save to: data_raw/biotime/"
    )
  }
  biotime_data <- readRDS(biotime_rds_path)
  biotime_data
}

acquire_biotime_meta <- function(biotime_csv_path, BIOTIME_META_URL) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R; audit F3).
  on.exit(record_downloads("A07 BioTIME metadata", BIOTIME_META_URL), add = TRUE)
  stop_if_offline("BioTIME study metadata (.csv)", biotime_csv_path, BIOTIME_META_URL)
  dl_meta <- tryCatch(
    httr::GET(
      BIOTIME_META_URL,
      httr::write_disk(biotime_csv_path, overwrite = TRUE),
      httr::config(timeout = 300)
    ),
    error = function(e) {
      warning("  Metadata download failed: ", conditionMessage(e))
      NULL
    }
  )
  if (!is.null(dl_meta) && !httr::http_error(dl_meta)) {
    biotime_meta <- readr::read_csv(biotime_csv_path, show_col_types = FALSE)
  } else {
    biotime_meta <- NULL
  }
  biotime_meta
}
