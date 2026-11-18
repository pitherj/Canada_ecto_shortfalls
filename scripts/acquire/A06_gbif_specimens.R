# =============================================================================
# A06_gbif_specimens.R  —  Acquire: GBIF specimen records of Canadian fungi
# =============================================================================
# PURPOSE
#   Defines acquire_gbif_specimens(gbif_ckpt), used by analysis/10_linnean.R.
#   Sourcing this file runs nothing. The function is reached only when neither
#   the saved GBIF table nor a GBIF download zip in data_raw/gbif/ exists, and
#   then downloads only if downloads are switched on (ECM_ALLOW_DOWNLOADS=true);
#   otherwise the run stops and names the missing file.
#
#   It submits a GBIF occurrence download (country CA; kingdom Fungi;
#   preserved and living specimens; no geospatial issue), waits for it, saves
#   the zip in data_raw/gbif/, imports it, and writes the imported table to
#   gbif_ckpt. Needs GBIF_USER, GBIF_PWD and GBIF_EMAIL in .Renviron; without
#   them it warns and returns NULL, as before. Returns the imported table.
#
#   The archived download used for the manuscript is doi:10.15468/dl.92rns5.
#   This is the last branch of Step 6 of the former 09_linnean.R, unchanged.
# =============================================================================

acquire_gbif_specimens <- function(gbif_ckpt) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R; audit F3).
  on.exit(record_downloads("A06 GBIF specimen download", NA_character_), add = TRUE)
  stop_if_offline("GBIF occurrence download of Canadian fungal specimens",
                  file.path(paths$gbif_dir, "<GBIF key>.zip"),
                  "GBIF (doi:10.15468/dl.92rns5)")
  gbif_user  <- Sys.getenv("GBIF_USER")
  gbif_pwd   <- Sys.getenv("GBIF_PWD")
  gbif_email <- Sys.getenv("GBIF_EMAIL")

  if (any(c(gbif_user, gbif_pwd, gbif_email) == "")) {
    warning(
      "GBIF credentials not found in environment variables ",
      "(GBIF_USER, GBIF_PWD, GBIF_EMAIL).\n",
      "Set these with usethis::edit_r_environ() and restart R.\n",
      "Skipping GBIF step."
    )
    gbif_raw <- NULL
  } else {

    gbif_dl <- tryCatch(
      rgbif::occ_download(
        rgbif::pred("country",               "CA"),
        rgbif::pred("HAS_GEOSPATIAL_ISSUE",  FALSE),
        rgbif::pred("taxonKey",              5),    # Kingdom Fungi
        rgbif::pred_in("BASIS_OF_RECORD",
                       c("PRESERVED_SPECIMEN", "LIVING_SPECIMEN")),
        format = "SIMPLE_CSV",
        user   = gbif_user,
        pwd    = gbif_pwd,
        email  = gbif_email
      ),
      error = function(e) {
        warning("GBIF download submission failed: ", conditionMessage(e))
        NULL
      }
    )

    if (!is.null(gbif_dl)) {
      rgbif::occ_download_wait(gbif_dl)

      gbif_zip_dir <- paths$gbif_dir
      dir.create(gbif_zip_dir, showWarnings = FALSE, recursive = TRUE)
      gbif_zip <- rgbif::occ_download_get(gbif_dl,
                                           path      = gbif_zip_dir,
                                           overwrite = TRUE)
      gbif_raw <- rgbif::occ_download_import(gbif_zip) |>
        as.data.frame()

      readr::write_csv(gbif_raw, gbif_ckpt)

    } else {
      gbif_raw <- NULL
    }
  }
  gbif_raw
}
