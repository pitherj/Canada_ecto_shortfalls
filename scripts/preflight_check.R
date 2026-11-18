# =============================================================================
# preflight_check.R  —  Check everything the pipeline needs, before running it
# =============================================================================
# WHAT THIS DOES
#   The full pipeline takes several hours. This script takes a few seconds and
#   checks, in plain language, that the run will not fail for a missing piece:
#     1. the R version, against the one recorded in renv.lock;
#     2. the R packages, against the versions recorded in renv.lock;
#     3. the external programs ITSx, hmmscan (HMMER), vsearch and awk: found,
#        and which version;
#     4. every raw input the analysis reads, in data_raw/, and that every raw
#        file matches its recorded size (and, on request, its SHA-256
#        checksum) in data_raw/CHECKSUMS.csv;
#     5. free disk space;
#     6. the NCBI key (ENTREZ_KEY), but only if downloads are switched on.
#   It changes nothing. It ends with "READY" or with a list of problems.
#
# HOW TO RUN
#   From the project root:   Rscript scripts/preflight_check.R
#   With the full checksum comparison (about a minute; reads all ~18 GB):
#     ECM_PREFLIGHT_CHECKSUMS=true Rscript scripts/preflight_check.R
# =============================================================================

source(here::here("scripts", "00_setup.R"))

problems <- character(0)
warn     <- character(0)
say  <- function(...) cat(..., "\n", sep = "")
ok   <- function(what, detail = "") say("  OK       ", what, if (nzchar(detail)) paste0("  (", detail, ")"))
bad  <- function(what, detail) { say("  PROBLEM  ", what, ": ", detail); problems <<- c(problems, what) }
note <- function(what, detail) { say("  NOTE     ", what, ": ", detail); warn <<- c(warn, what) }

lock <- jsonlite::read_json(here::here("renv.lock"))

# ---- 1. R version ------------------------------------------------------------
say("\n1. R version")
r_lock <- lock$R$Version
r_now  <- paste(R.version$major, R.version$minor, sep = ".")
if (identical(r_now, r_lock)) ok("R", r_now) else
  note("R", paste0("running ", r_now, "; renv.lock records ", r_lock,
                   ". Results were produced under ", r_lock, "."))

# ---- 2. R packages -----------------------------------------------------------
say("\n2. R packages (versions recorded in renv.lock)")
pk <- vapply(lock$Packages, function(p) p$Version, character(1))
inst <- utils::installed.packages()[, "Version"]
missing_pk <- setdiff(names(pk), names(inst))
diff_pk <- names(pk)[names(pk) %in% names(inst) & inst[names(pk)] != pk]
if (length(missing_pk))
  bad("packages missing", paste(missing_pk, collapse = ", "))
if (length(diff_pk))
  note("package versions differ from renv.lock",
       paste0(diff_pk, " ", inst[diff_pk], " (lock ", pk[diff_pk], ")", collapse = "; "))
if (!length(missing_pk) && !length(diff_pk)) ok("all packages", paste(length(pk), "match renv.lock"))
if (length(missing_pk) || length(diff_pk))
  say("           To install the recorded versions, run in R:  renv::restore()")

# ---- 3. External programs ----------------------------------------------------
say("\n3. External programs")
tool_version <- function(bin, args) {
  out <- tryCatch(suppressWarnings(system2(bin, args, stdout = TRUE, stderr = TRUE)),
                  error = function(e) character(0))
  hit <- grep("[0-9]+\\.[0-9]+|version [0-9]+", out, value = TRUE)
  if (length(hit)) trimws(hit[1]) else "version not reported"
}
tools <- list(ITSx = "--help", hmmscan = "-h", vsearch = "--version", awk = "--version")
for (t in names(tools)) {
  bin <- Sys.which(t)
  if (!nzchar(bin)) bad(t, "not found on PATH (see README > Prerequisites)")
  else ok(t, tool_version(bin, tools[[t]]))
}

# ---- 4. Raw inputs -------------------------------------------------------------
# Every file or folder in data_raw/ that the analysis reads. (The download
# steps in scripts/acquire/ can recreate them, but only with downloads on, and
# the result would not match the published data.)
say("\n4. Raw inputs in data_raw/")
raw_needed <- c(
  paths$canada_bound_raw, paths$ne_canada_raw, paths$ne_lakes_raw,
  paths$gf_metadata, paths$gf_sh_abundance, paths$unite_fasta,
  paths$fungaltraits, paths$mycocosm_list, paths$climate_raster,
  paths$van_galen_per_sample, paths$van_galen_tif,
  paths$snap_gb_ids, paths$snap_gb_fasta, paths$snap_gb_meta, paths$snap_gb_fetch_log,
  paths$snap_fr_backbone, paths$snap_bien_native, paths$snap_bien_growth,
  paths$snap_gift_growth, paths$snap_gb_global_meta, paths$snap_gb_global_queried,
  paths$mycocosm_its_lookup, paths$mycocosm_its_seqs,
  file.path(paths$table_s4_genbank_dir, c("genus_query_log.csv", "genus_records.csv",
                                          "genus_sequences.fasta")))
raw_dirs <- c(ecoregions = file.path(paths$data_raw, "ecoregions"),
              fungalroot = paths$fungalroot_dir, gbif = paths$gbif_dir,
              biotime = paths$biotime_db, bien2_ranges = paths$bien2_ranges_dir)
miss <- raw_needed[!file.exists(raw_needed)]
empty_dirs <- names(raw_dirs)[!dir.exists(raw_dirs) |
  vapply(raw_dirs, function(d) length(list.files(d)) == 0L, logical(1))]
if (length(miss)) bad("raw files missing", paste(sub(paste0(here::here(), "/"), "", miss), collapse = ", "))
if (length(empty_dirs)) bad("raw folders missing or empty", paste0("data_raw/", empty_dirs, collapse = ", "))
if (!length(miss) && !length(empty_dirs))
  ok("raw inputs", paste(length(raw_needed), "files and", length(raw_dirs), "folders present"))

# ---- 4b. Raw files against the recorded checksums ---------------------------------
# data_raw/CHECKSUMS.csv (written by make_checksums.R) lists every raw file with
# its size and SHA-256 checksum (a fingerprint of its contents). Sizes are always
# compared, which takes no time. The checksums themselves are compared only
# when ECM_PREFLIGHT_CHECKSUMS=true, because that reads every byte.
say("\n4b. Raw files against data_raw/CHECKSUMS.csv")
ck_file <- file.path(paths$data_raw, "CHECKSUMS.csv")
if (!file.exists(ck_file)) {
  note("CHECKSUMS.csv", "not found, so raw files cannot be checked against a recorded fingerprint")
} else {
  ck <- utils::read.csv(ck_file, stringsAsFactors = FALSE)
  full <- file.path(paths$data_raw, ck$file)
  absent  <- ck$file[!file.exists(full)]
  resized <- ck$file[file.exists(full) & file.size(full) != ck$bytes]
  if (length(absent))  bad("raw files listed in CHECKSUMS.csv but missing", paste(head(absent, 10), collapse = ", "))
  if (length(resized)) bad("raw files whose size differs from CHECKSUMS.csv", paste(head(resized, 10), collapse = ", "))
  if (!length(absent) && !length(resized))
    ok("sizes", paste(nrow(ck), "raw files match their recorded sizes"))
  if (tolower(Sys.getenv("ECM_PREFLIGHT_CHECKSUMS", "false")) %in% c("true", "1", "yes")) {
    present <- file.exists(full)
    now <- vapply(full[present], digest::digest, character(1), algo = "sha256", file = TRUE,
                  USE.NAMES = FALSE)
    changed <- ck$file[present][now != ck$sha256[present]]
    if (length(changed)) bad("raw files whose checksum differs from CHECKSUMS.csv",
                             paste(head(changed, 10), collapse = ", ")) else
      ok("checksums", paste(sum(present), "raw files match their recorded SHA-256 checksums"))
  } else {
    ok("checksums not compared", "set ECM_PREFLIGHT_CHECKSUMS=true to compare them (about a minute)")
  }
}

# ---- 5. Free disk space ------------------------------------------------------
say("\n5. Free disk space")
df_out <- tryCatch(system2("df", c("-k", shQuote(here::here())), stdout = TRUE), error = function(e) character(0))
free_gb <- if (length(df_out) >= 2) as.numeric(strsplit(trimws(df_out[2]), "\\s+")[[1]][4]) / 1024^2 else NA
if (is.na(free_gb)) note("disk space", "could not be read") else if (free_gb < 10)
  bad("disk space", sprintf("%.0f GB free; a full run needs about 10 GB (outputs ~3 GB plus temporary files)", free_gb)) else
  ok("disk space", sprintf("%.0f GB free", free_gb))

# ---- 6. Downloads and the NCBI key --------------------------------------------
say("\n6. Downloads")
if (!ALLOW_DOWNLOADS) {
  ok("downloads are off", "a missing raw file will stop the run instead of being fetched")
} else if (Sys.getenv("ENTREZ_KEY") == "") {
  bad("ENTREZ_KEY", "downloads are on but no NCBI key is set in ~/.Renviron")
} else ok("downloads are on", "ENTREZ_KEY is set")

# ---- Verdict -------------------------------------------------------------------
say("")
if (length(problems)) {
  say("NOT READY: ", length(problems), " problem(s) above must be fixed before running.")
  if (!interactive()) quit(status = 1L)
} else {
  say("READY", if (length(warn)) paste0(" (with ", length(warn), " note(s) above; the run can go ahead)") else "")
}
