# =============================================================================
# make_checksums.R  —  Record a fingerprint of every raw input file
# =============================================================================
# WHAT THIS DOES
#   Writes data_raw/CHECKSUMS.csv: one row per file in data_raw/, with its path
#   (relative to data_raw/), its size in bytes, and its SHA-256 checksum. A
#   checksum is a fingerprint of a file's contents: change a single byte and the
#   checksum changes. Anyone holding a copy of the raw data can therefore
#   confirm that every file, including the 12 GB GlobalFungi matrix, is the same
#   one these results were produced from (Part F, task F2 of the November 2026
#   audit). preflight_check.R compares the raw files against this list.
#
#   Left out, because they are records about the data that change by design,
#   not data: CHECKSUMS.csv itself, DOWNLOAD_LOG.csv, RETRIEVAL_DATES.csv,
#   DATA-DICTIONARY.md, and macOS folder-view files (.DS_Store).
#
# WHEN TO RUN
#   Only when the raw data change on purpose (a new download). The script will
#   not replace an existing CHECKSUMS.csv unless ECM_CHECKSUMS_OVERWRITE=true,
#   so a damaged or altered raw file cannot be silently written into the list.
#   Runtime: a few minutes (it reads every byte of about 16 GB).
#
# HOW TO RUN (from the project root, in a terminal)
#   Rscript scripts/make_checksums.R
#   ECM_CHECKSUMS_OVERWRITE=true Rscript scripts/make_checksums.R   # replace
# =============================================================================

source(here::here("scripts", "00_paths.R"))

out_file  <- file.path(paths$data_raw, "CHECKSUMS.csv")
overwrite <- tolower(Sys.getenv("ECM_CHECKSUMS_OVERWRITE", "false")) %in% c("true", "1", "yes")
if (file.exists(out_file) && !overwrite)
  stop("data_raw/CHECKSUMS.csv already exists. To replace it (only after an ",
       "intended change to the raw data), run with ECM_CHECKSUMS_OVERWRITE=true.",
       call. = FALSE)

# ---- Which files ---------------------------------------------------------------
# Every regular file under data_raw/, except the records listed in the header.
not_data <- c("CHECKSUMS.csv", "DOWNLOAD_LOG.csv", "RETRIEVAL_DATES.csv",
              "DATA-DICTIONARY.md")
files <- list.files(paths$data_raw, recursive = TRUE, all.files = TRUE)
files <- sort(files[!files %in% not_data & basename(files) != ".DS_Store"])

# ---- Size and SHA-256 of each ----------------------------------------------------
message("Fingerprinting ", length(files), " raw files ...")
full <- file.path(paths$data_raw, files)
checksums <- data.frame(
  file   = files,
  bytes  = file.size(full),
  sha256 = vapply(full, digest::digest, character(1), algo = "sha256", file = TRUE,
                  USE.NAMES = FALSE),
  stringsAsFactors = FALSE)

utils::write.csv(checksums, out_file, row.names = FALSE)
message("Wrote ", nrow(checksums), " rows to data_raw/CHECKSUMS.csv (",
        format(round(sum(checksums$bytes) / 1e9, 1), nsmall = 1), " GB fingerprinted).")
