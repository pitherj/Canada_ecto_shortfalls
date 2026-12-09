# =============================================================================
# run_all.R  —  Run the whole ECM_manuscript pipeline in order
# =============================================================================
# WHAT THIS DOES
#   Sources every pipeline step in the order listed in PIPELINE_STEPS below
#   (which is the dependency order), timing each one and writing the run
#   record to data_derived/run_log.csv (script, status, seconds, started),
#   and the software environment to data_derived/run_env.csv.
#   Every script is checkpoint-guarded to varying degrees, so re-running skips
#   expensive work whose output already exists; delete a specific output in
#   data_derived/ to force that step to recompute. Figures are cheap and are
#   redrawn on every run, so they always match the current data.
#
#   Downloads are OFF (see stop_if_offline() in scripts/00_helpers.R): a
#   missing raw file stops the run rather than being fetched again.
#
# HOW TO RUN
#   From the project root (the folder containing ECM_manuscript.Rproj):
#       source(here::here("scripts", "run_all.R"))
#   or from a shell:
#       Rscript scripts/run_all.R
#
# OPTIONS (edit the two settings below, or set the environment variables)
#   SKIP_HEAVY  — if TRUE, skip the two on-demand steps that each scan the full
#                 ~13 GB GlobalFungi matrix (14_wallacean_density_map.R and
#                 15_wallacean_global_comparator.R). Handy for a routine rebuild
#                 that doesn't need the global comparators refreshed.
#                 Env override: ECM_SKIP_HEAVY=true / false
#   STOP_ON_ERROR — if TRUE (default), abort as soon as any script errors; if
#                 FALSE, log the failure and continue to the next script.
#                 Env override: ECM_STOP_ON_ERROR=true / false
#   FORCE       — steps to recompute even though their outputs exist. Every
#                 analysis script lists the files it writes (OUTPUTS, at its
#                 top); for a forced step, those files are deleted just before
#                 the step runs, so it rebuilds them. Name steps by number or
#                 file name, separated by commas. Later steps reuse their own
#                 existing outputs unless they are forced too.
#                 Env: ECM_FORCE="10,13"  or  ECM_FORCE="10_linnean.R"
#                 Note that forcing 03 or 22 repeats their slowest work
#                 (ITSx on all GenBank sequences; the 13 GB matrix scan).
# =============================================================================

# ---- Settings ---------------------------------------------------------------
SKIP_HEAVY    <- tolower(Sys.getenv("ECM_SKIP_HEAVY",    "false")) %in% c("true", "1", "yes")
STOP_ON_ERROR <- !(tolower(Sys.getenv("ECM_STOP_ON_ERROR", "true")) %in% c("false", "0", "no"))

# The two heavy, on-demand global-matrix steps.
HEAVY_SCRIPTS <- c("analysis/14_wallacean_density_map.R",
                   "analysis/15_wallacean_global_comparator.R")

# ---- The pipeline steps, in the order they must run -------------------------
# Paths are relative to scripts/. The order is written out rather than worked
# out from the file names, so that it is visible in one place. Scripts in
# analysis/ are numbered in manuscript order. The download code in acquire/ is
# not listed: each analysis script calls the acquire/ function it needs.
script_dir <- here::here("scripts")
PIPELINE_STEPS <- c(
  # Build the dataset and the reference layers
  "analysis/01_spatial_layers.R",
  "analysis/02_globalfungi_canada.R",
  "analysis/03_genbank_sh_assignment.R",
  "analysis/04_combine_ecm_dataset.R",
  "analysis/05_fungalroot_hosts.R",
  "analysis/06_native_host_list.R",
  "analysis/07_host_range_rasters.R",
  # Linnean shortfall
  "analysis/10_linnean.R",
  "analysis/11_linnean_dark_diversity_map.R",
  "analysis/12_linnean_depth_discard.R",
  # Wallacean shortfall
  "analysis/13_wallacean.R",
  "analysis/14_wallacean_density_map.R",
  "analysis/15_wallacean_global_comparator.R",
  # Prestonian, Darwinian, Raunkiaeran, Hutchinsonian shortfalls
  "analysis/16_prestonian.R",
  "analysis/17_darwinian_name_match.R",
  "analysis/18_darwinian_sequence_match.R",
  "analysis/19_raunkiaeran.R",
  "analysis/20_hutchinsonian.R",
  # Eltonian shortfall
  "analysis/21_eltonian_canada.R",
  "analysis/22_eltonian_global.R",
  "analysis/23_eltonian_host_maps.R",
  "analysis/24_eltonian_geographic_possibility.R",
  # Sampling maps (Figures 1 and S5; needs Table S4 from 10)
  "analysis/25_sampling_maps.R",
  # Sensitivity of the headline numbers to low-read detections (SM1 Table S5;
  # needs 10, 13 and 21)
  "analysis/26_sensitivity_read_threshold.R",
  # Checks whose results SM1 reports (GenBank location rule, ITS1-only
  # samples); need 04
  "diagnostics/genbank_location_summary.R",
  "diagnostics/its1_exclusion_check.R"
)
scripts <- PIPELINE_STEPS
missing_steps <- scripts[!file.exists(file.path(script_dir, scripts))]
if (length(missing_steps))
  stop("run_all.R lists step(s) that do not exist: ",
       paste(missing_steps, collapse = ", "), call. = FALSE)

if (SKIP_HEAVY) scripts <- setdiff(scripts, HEAVY_SCRIPTS)

# ---- Forced steps: delete their declared outputs before they run -------------
FORCE <- trimws(strsplit(Sys.getenv("ECM_FORCE", ""), ",")[[1]])
FORCE <- FORCE[nzchar(FORCE)]
is_forced <- function(step) {
  b <- basename(step)
  any(b == FORCE | sub("\\.R$", "", b) == FORCE | substr(b, 1, 2) == FORCE)
}
unknown <- FORCE[!vapply(FORCE, function(x) any(
  basename(scripts) == x | sub("\\.R$", "", basename(scripts)) == x |
  substr(basename(scripts), 1, 2) == x), logical(1))]
if (length(unknown))
  stop("ECM_FORCE names step(s) not in the run: ", paste(unknown, collapse = ", "), call. = FALSE)
# declared_outputs(): read the OUTPUTS list at the top of a script without
# running the script.
declared_outputs <- function(step) {
  ex <- parse(file.path(script_dir, step))
  for (e in as.list(ex))
    if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("OUTPUTS")))
      return(eval(e[[3]], baseenv()))
  stop(step, " does not declare OUTPUTS, so it cannot be forced.", call. = FALSE)
}
clear_outputs <- function(step) {
  outs <- declared_outputs(step)
  if (any(startsWith(outs, "data_raw")))
    stop(step, " lists a file in data_raw/ among its outputs; refusing to delete it.", call. = FALSE)
  f <- here::here(outs)
  n <- sum(file.exists(f))
  unlink(f[file.exists(f)])
  message("FORCE ", step, ": deleted ", n, " of its ", length(f), " declared output files.")
}

# ---- Run each script, timing and logging as we go ---------------------------
# Bookkeeping variables use a ".ra_" prefix so a sourced script can't clobber
# them, and each script is sourced into its OWN fresh environment (local = ...)
# so the objects a script creates (paths, emf, results, i, ...) stay isolated
# and never overwrite this runner's state. Scripts communicate through files in
# data_derived/, not through shared in-memory objects, so isolation is safe.
#
# The log is rewritten after every script, so a halted run still leaves a
# complete record of everything that ran up to the point of failure. Errors are
# raised as warnings (and, under STOP_ON_ERROR, a stop()) so that an unattended
# run still surfaces them on stderr.
.ra_logfile <- here::here("data_derived", "run_log.csv")
dir.create(dirname(.ra_logfile), showWarnings = FALSE, recursive = TRUE)

# The software environment of this run (R, every renv.lock package, ITSx, HMMER,
# vsearch, awk) is written next to the run log, so the record of a run says
# which software produced it (00_environment.R).
source(here::here("scripts", "00_environment.R"), local = TRUE)
utils::write.csv(software_environment(),
                 here::here("data_derived", "run_env.csv"), row.names = FALSE)

.ra_log <- data.frame(script = scripts, status = NA_character_,
                      seconds = NA_real_, started = NA_character_,
                      stringsAsFactors = FALSE)

for (.ra_i in seq_along(scripts)) {
  .ra_s  <- scripts[.ra_i]
  .ra_t0 <- Sys.time()
  .ra_log$started[.ra_i] <- format(.ra_t0, "%Y-%m-%d %H:%M:%S")
  if (is_forced(.ra_s)) clear_outputs(.ra_s)
  .ra_ok <- tryCatch({
    source(file.path(script_dir, .ra_s), local = new.env(parent = globalenv()))
    TRUE
  }, error = function(e) {
    warning(sprintf("ERROR in %s: %s", .ra_s, conditionMessage(e)), call. = FALSE)
    FALSE
  })
  .ra_log$seconds[.ra_i] <- round(as.numeric(difftime(Sys.time(), .ra_t0, units = "secs")), 1)
  .ra_log$status[.ra_i]  <- if (.ra_ok) "ok" else "ERROR"
  utils::write.csv(.ra_log, .ra_logfile, row.names = FALSE)
  if (!.ra_ok && STOP_ON_ERROR)
    stop(sprintf("Pipeline halted at %s - see %s", .ra_s, .ra_logfile), call. = FALSE)
}

utils::write.csv(.ra_log, .ra_logfile, row.names = FALSE)
