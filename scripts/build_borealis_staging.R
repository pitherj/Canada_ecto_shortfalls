# =============================================================================
# build_borealis_staging.R  —  Assemble the Borealis deposit in a staging folder
# =============================================================================
# WHAT THIS DOES
#   Copies the files that go to Borealis into a new folder beside the project
#   (../ECM_borealis_staging/ by default), in the same folder layout as the
#   project. The scripts find files relative to the project folder, so the
#   deposit must keep that layout. What goes in, and why, is set out in
#   ARCHIVING.md ("What goes where" and "Deposit structure"):
#     1. project files, scripts/, the data dictionaries, repro/CHANGELOG.md
#        and the repro/ baseline: the files git tracks (so no .Rhistory and no
#        renv package library);
#     2. ARCHIVING.md and LICENSE.txt (the two-licence file), which are kept
#        out of git; LICENSE (MIT only) comes with step 1;
#     3. every figure in figures/ (PNG, JPG and TIFF; not tracked by git,
#        because figures are data products);
#     4. the other reproducibility records in repro/ that the deposit carries:
#        the run logs of the last full run and the short reports,
#        listed by name below (not the revision-record folders, the per-check
#        verify_* files or the unpublished audit notes);
#     5. the manuscript sources only (no rendered _output/, no manuscript.tex);
#     6. the raw inputs that cannot be obtained again: gbif/, snapshots/,
#        genbank_genus_queries/, mycocosm/, mycocosm_its/, plus the record
#        files CHECKSUMS.csv, DOWNLOAD_LOG.csv and RETRIEVAL_DATES.csv;
#     7. every derived output except data_derived/spatial/canada_simple.gpkg,
#        a simplified copy of the GADM boundary, which GADM's licence does not
#        allow us to redistribute.
#   Mac Finder files (.DS_Store) are left out everywhere.
#
#   Files are copied with the Mac's clone copy (cp -c). A clone takes no extra
#   disk space until one of the two copies is changed, and the original is
#   never modified. The copies are made writable (some raw-data originals are
#   read-only).
#
#   The script stops, changing nothing, if the staging folder already exists
#   or if any file on the list is missing. To rebuild after a change, delete
#   the old staging folder first.
#
# HOW TO RUN (macOS; cp -c is a Mac feature)
#   From the project root:   Rscript scripts/build_borealis_staging.R
#   To build somewhere else, give the folder as an argument:
#     Rscript scripts/build_borealis_staging.R /path/to/new_folder
#
# CHECKS TO MAKE AFTERWARDS (see the ARCHIVING.md checklist)
#   - no GADM, WorldClim or canada_simple.gpkg files in the staging folder;
#   - the GBIF .zip tests intact (unzip -t);
#   - scripts/99_verify_reproducibility.R verify, run inside the staging
#     folder, differs from the baseline only by the missing canada_simple.gpkg.
# =============================================================================

src  <- here::here()
args <- commandArgs(trailingOnly = TRUE)
dst  <- if (length(args) >= 1) args[1] else file.path(dirname(src), "ECM_borealis_staging")

if (file.exists(dst)) stop("The staging folder already exists: ", dst,
                           "\nDelete it first to rebuild.", call. = FALSE)

# -----------------------------------------------------------------------------
# 1. Build the list of files to deposit (paths relative to the project root)
# -----------------------------------------------------------------------------
old_wd <- setwd(src)
on.exit(setwd(old_wd), add = TRUE)

# Files list.files() finds under a folder, as project-relative paths
files_under <- function(dir, pattern = NULL) {
  list.files(dir, pattern = pattern, recursive = TRUE, all.files = TRUE,
             full.names = TRUE)
}

# 1a. Files git tracks: project files, scripts/, dictionaries, change log,
#     baseline
tracked <- system2("git", c("ls-files", "--",
  ".Rprofile", ".renvignore", "ECM_manuscript.Rproj", "LICENSE", "README.md",
  "renv.lock", "renv", "scripts", "repro/CHANGELOG.md", "repro/baseline_*.csv",
  "data_raw/DATA-DICTIONARY.md", "data_derived/DATA-DICTIONARY.md",
  "data_raw/CHECKSUMS.csv", "data_raw/DOWNLOAD_LOG.csv",
  "data_raw/RETRIEVAL_DATES.csv"), stdout = TRUE)

# 1b. The other reproducibility records deposited from repro/
repro_files <- file.path("repro", c(
  "run_stdout.log", "run_stderr.log", "run_stdout_resume.log",
  "run_stderr_resume.log",
  "2026-11-14_phase4_metrics_submitted_vs_revised.csv",
  "2026-11-14_phase4_vs_submitted_report.txt",
  "genbank_fetch_gap_outcome.md", "genbank_fetch_gap_prefix_state.md",
  "silent_batch_loss_audit.md"))

# 1c. The manuscript sources
manuscript_sources <- file.path("manuscript", c(
  "manuscript.qmd", "supplemental_SM1.qmd", "supplemental_SM2.qmd",
  "supplemental_SM3.qmd", "_values.R",
  "references.bib", "facets.csl", "reference.docx", "reference_SM1.docx",
  "reference_SM2.docx", "make_reference_docx.R", "README.md"))

# 1d. The deposited raw-input folders
raw_folders <- file.path("data_raw", c("gbif", "snapshots",
  "genbank_genus_queries", "mycocosm", "mycocosm_its"))

# 1e. All derived outputs except the GADM-derived boundary
derived <- setdiff(files_under("data_derived"),
                   "data_derived/spatial/canada_simple.gpkg")

file_list <- c(tracked,
               "ARCHIVING.md", "LICENSE.txt",
               files_under("figures"),
               repro_files,
               manuscript_sources,
               unlist(lapply(raw_folders, files_under)),
               derived)
file_list <- sub("^\\./", "", file_list)
file_list <- sort(unique(file_list[!grepl("(^|/)\\.DS_Store$|\\.Rhistory$", file_list)]))

# Stop before copying anything if a listed file is missing
missing <- file_list[!file.exists(file_list)]
if (length(missing)) stop("These files are missing:\n  ",
                          paste(missing, collapse = "\n  "), call. = FALSE)

# -----------------------------------------------------------------------------
# 2. Copy each file into the staging folder, keeping its folder path
# -----------------------------------------------------------------------------
dir.create(dst, recursive = TRUE)
for (f in file_list) {
  dir.create(file.path(dst, dirname(f)), recursive = TRUE, showWarnings = FALSE)
  status <- system2("cp", c("-c", "-p", shQuote(f), shQuote(file.path(dst, f))))
  if (status != 0L) stop("Could not copy ", f, call. = FALSE)
}
system2("chmod", c("-R", "u+w", shQuote(dst)))

# -----------------------------------------------------------------------------
# 3. Report what was staged
# -----------------------------------------------------------------------------
total_mb <- sum(file.size(file.path(dst, file_list))) / 1e6
message("Staged ", length(file_list), " files (", round(total_mb), " MB, decimal) in ", dst)
for (lic in c("canada_simple", "gadm", "worldclim", "wc2")) {
  hits <- grep(lic, file_list, ignore.case = TRUE, value = TRUE)
  if (length(hits)) warning("Unexpected file(s) matching '", lic, "':\n  ",
                            paste(hits, collapse = "\n  "), call. = FALSE)
}
