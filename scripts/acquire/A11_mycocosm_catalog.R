# =============================================================================
# A11_mycocosm_catalog.R  —  Acquire: MycoCosm fungal genome catalogue
# =============================================================================
# PURPOSE
#   Defines the MycoCosm download used by analysis/17_darwinian_name_match.R
#   (and by 18_darwinian_sequence_match.R if it is run on its own). Sourcing
#   this file runs nothing. The function is reached only when the catalogue
#   file is missing from data_raw/mycocosm/, and then downloads only if
#   downloads are switched on (ECM_ALLOW_DOWNLOADS=true); otherwise the run
#   stops and names the missing file.
#
#   acquire_mycocosm_catalog(dest)
#     Downloads the list of every fungal genome in MycoCosm (JGI) as a CSV
#     file, checks it, saves it unchanged at `dest`, and records today's date
#     as its retrieval date in data_raw/RETRIEVAL_DATES.csv. Returns `dest`.
#
# WHERE THE DATA COME FROM
#   MYCOCOSM_CATALOG_URL below is the "download" address behind the MycoCosm
#   "All Fungi" table (https://mycocosm.jgi.doe.gov/fungi/fungi.info.html).
#   It needs no login. Its settings ask for every fungal genome:
#     grp=fungi              the fungi group (all MycoCosm genomes)
#     seq=all, pub=all       no filter on sequencing or publication status
#     srt=released&ord=desc  rows sorted by release date, newest first
#   The file has no date column and the service keeps no versions, so a later
#   download will list more genomes. The archived file is the data of record;
#   its retrieval date is in data_raw/RETRIEVAL_DATES.csv and its checksum in
#   data_raw/CHECKSUMS.csv.
#
#   The service writes letters outside the basic English alphabet as "?"
#   (e.g. the strain code "Přilba" arrives as "P?ilba"). The file is saved as
#   received; nothing is corrected by hand.
#
# TO REFRESH THE CATALOGUE
#   Make data_raw/mycocosm/ writable, delete the catalogue file, and run
#   scripts/run_acquire.R. Scripts 17 and 18 then use the new list; 18 searches
#   GenBank only for genomes not already in its lookup table (acquire/A08).
# =============================================================================

MYCOCOSM_CATALOG_URL <- paste0(
  "https://mycocosm.jgi.doe.gov/ext-api/mycocosm/catalog/download-group",
  "?flt=&seq=all&pub=all&grp=fungi&srt=released&ord=desc")

# The columns the service returned when this script was written. A download
# with different columns stops the run, because 17 and 18 read these by name.
MYCOCOSM_CATALOG_COLS <- c(
  "##", "name", "portal", "NCBI Taxon", "assembly length", "#of genes",
  "is restricted", "is public", "is published", "is superseded",
  "superseded by", "publication(s)", "pubmed id(s)", "doi id(s)")

acquire_mycocosm_catalog <- function(dest) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R).
  on.exit(record_downloads("A11 MycoCosm genome catalogue (JGI)", MYCOCOSM_CATALOG_URL),
          add = TRUE)
  stop_if_offline("MycoCosm fungal genome catalogue", dest, MYCOCOSM_CATALOG_URL)

  # ---- Download to a temporary file ------------------------------------------
  # The file is moved into data_raw/ only after it passes the checks below, so
  # a failed or partial download never leaves a file behind.
  tmp <- tempfile(fileext = ".csv")
  resp <- fetch_with_retry(function() {
    r <- httr::GET(MYCOCOSM_CATALOG_URL, httr::write_disk(tmp, overwrite = TRUE),
                   httr::config(timeout = 300))
    httr::stop_for_status(r)
    r
  }, "MycoCosm genome catalogue")
  if (is.null(resp)) stop("MycoCosm catalogue download failed on every attempt; nothing saved.",
                          call. = FALSE)

  # ---- Check the download ----------------------------------------------------
  # 1. It is a CSV table with exactly the expected columns (a web page, such
  #    as a login or bot-check page, fails here).
  # 2. It lists at least 1,000 genomes (MycoCosm held about 3,900 in December
  #    2026), so a truncated file is caught.
  # 3. Every row has a genome name and a portal code.
  cat_tbl <- tryCatch(
    readr::read_csv(tmp, show_col_types = FALSE, col_types = readr::cols(.default = "c")),
    error = function(e) NULL)
  if (is.null(cat_tbl) || !identical(names(cat_tbl), MYCOCOSM_CATALOG_COLS))
    stop("The MycoCosm download is not the expected table. Columns received: ",
         if (is.null(cat_tbl)) "(none; not a CSV file)" else paste(names(cat_tbl), collapse = ", "),
         "\n  Expected: ", paste(MYCOCOSM_CATALOG_COLS, collapse = ", "),
         "\n  Nothing was saved.", call. = FALSE)
  if (nrow(cat_tbl) < 1000L)
    stop("The MycoCosm download lists only ", nrow(cat_tbl),
         " genomes (expected several thousand); nothing was saved.", call. = FALSE)
  if (anyNA(cat_tbl$name) || anyNA(cat_tbl$portal))
    stop("The MycoCosm download has rows without a genome name or portal code; ",
         "nothing was saved.", call. = FALSE)

  # ---- Save unchanged, then record the retrieval date --------------------------
  dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
  if (!file.copy(tmp, dest, overwrite = FALSE))
    stop("Could not save the MycoCosm catalogue to ", dest,
         " (is data_raw/mycocosm/ writable?)", call. = FALSE)
  set_retrieval_date(
    source = "MycoCosm",
    file   = sub(paste0("^", paths$data_raw, "/"), "", dest),
    date   = Sys.Date(),
    evidence = "Downloaded by acquire/A11_mycocosm_catalog.R; date of the download")
  message("MycoCosm catalogue: ", nrow(cat_tbl), " genomes saved to ", dest)
  dest
}

# ---- set_retrieval_date(): record a download date ------------------------------
# Replaces the row(s) for `source` in data_raw/RETRIEVAL_DATES.csv with one row
# for the new file, keeping every other row as it was. Only the evidence column
# is quoted, matching how the file is written.
set_retrieval_date <- function(source, file, date, evidence) {
  d <- utils::read.csv(paths$retrieval_dates, stringsAsFactors = FALSE,
                       colClasses = "character")
  d <- d[d$source != source, , drop = FALSE]
  d <- rbind(d, data.frame(source = source, file = file,
                           retrieved_on = format(as.Date(date), "%Y-%m-%d"),
                           evidence = evidence, stringsAsFactors = FALSE))
  # The header line is written first, unquoted; then the rows.
  writeLines(paste(names(d), collapse = ","), paths$retrieval_dates)
  utils::write.table(d, paths$retrieval_dates, sep = ",", row.names = FALSE,
                     col.names = FALSE, append = TRUE, quote = 4L,
                     qmethod = "double", fileEncoding = "UTF-8")
}
