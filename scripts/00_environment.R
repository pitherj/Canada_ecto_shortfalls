# =============================================================================
# 00_environment.R  —  Record the software environment of a run
# =============================================================================
# PURPOSE
#   software_environment() returns a two-column table (key, value) describing
#   the software a run used:
#     - the R version and platform;
#     - a fingerprint (MD5 hash) of renv.lock, the file that pins every R
#       package version, so two runs can be checked for the same package set;
#     - the installed version of every package listed in renv.lock;
#     - the versions of the four command-line tools the pipeline calls (ITSx,
#       HMMER, vsearch, awk), read by asking each tool, not typed in.
#   A tool that is not installed is recorded as "not found".
#
#   Used by run_all.R (writes data_derived/run_env.csv next to run_log.csv)
#   and by 99_verify_reproducibility.R (writes repro/<baseline|verify>_env.csv).
#   It is self-contained (base R and jsonlite only), so 99 can use it without
#   loading the rest of the pipeline. Part F, task F1 of the November 2026 audit.
#
#   The tool versions are those installed when the run happens. Steps whose
#   results are reused from saved files (e.g. the GenBank SH assignment in 03)
#   ran the tools earlier; the record cannot show those earlier versions.
# =============================================================================

# ---- Ask one command-line tool for its version ---------------------------------
# Runs the tool with the given arguments and returns the first output line that
# matches `pattern`, reduced to the part captured by its first bracketed group.
tool_version <- function(tool, args, pattern) {
  bin <- Sys.which(tool)
  if (!nzchar(bin)) return("not found")
  out <- tryCatch(suppressWarnings(system2(bin, args, stdout = TRUE, stderr = TRUE)),
                  error = function(e) character(0))
  hit <- grep(pattern, out, value = TRUE, perl = TRUE)
  if (!length(hit)) return("version not reported")
  sub(paste0(".*?", pattern, ".*"), "\\1", hit[1], perl = TRUE)
}

software_environment <- function(lockfile = here::here("renv.lock")) {
  # R and platform
  rows <- data.frame(key   = c("R.version", "platform"),
                     value = c(R.version.string, R.version$platform),
                     stringsAsFactors = FALSE)

  # renv.lock fingerprint, and the installed version of each package it lists
  if (file.exists(lockfile)) {
    lock_pkgs <- sort(names(jsonlite::fromJSON(lockfile)$Packages))
    vers <- vapply(lock_pkgs, function(p) {
      v <- try(as.character(utils::packageVersion(p)), silent = TRUE)
      if (inherits(v, "try-error")) "not installed" else v
    }, character(1))
    rows <- rbind(rows,
      data.frame(key = c("renv.lock.md5", "renv.lock.packages"),
                 value = c(unname(tools::md5sum(lockfile)), length(lock_pkgs)),
                 stringsAsFactors = FALSE),
      data.frame(key = paste0("pkg::", lock_pkgs), value = unname(vers),
                 stringsAsFactors = FALSE))
  }

  # Command-line tools. Each prints its version differently:
  #   ITSx -h        -> "Version: 1.1.3"
  #   hmmscan -h     -> "# HMMER 3.4 (Aug 2023); http://hmmer.org/"
  #   vsearch --version -> "vsearch v2.30.4_macos_aarch64, ..."
  #   awk --version  -> "awk version 20200816" (macOS) or "GNU Awk 5.x" (Linux)
  rbind(rows, data.frame(
    key = c("tool::ITSx", "tool::HMMER", "tool::vsearch", "tool::awk"),
    value = c(tool_version("ITSx", "-h", "Version:\\s*(\\S+)"),
              tool_version("hmmscan", "-h", "HMMER\\s+(\\S+)"),
              tool_version("vsearch", "--version", "vsearch v([0-9.]+)"),
              tool_version("awk", "--version", "(?:awk version|GNU Awk)\\s+(\\S+)")),
    stringsAsFactors = FALSE))
}
