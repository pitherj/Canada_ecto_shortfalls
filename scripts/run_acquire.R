# =============================================================================
# run_acquire.R  —  Run the whole pipeline with downloads switched ON
# =============================================================================
# WHAT THIS DOES
#   Switches downloads on (ECM_ALLOW_DOWNLOADS=true) and then runs run_all.R.
#   Every step works exactly as in run_all.R, except that a raw file missing
#   from data_raw/ is fetched from its live service instead of stopping the
#   run. All the code that talks to the internet is in scripts/acquire/; each
#   analysis script calls the acquire/ function it needs, at the point it needs
#   it (some downloads need a list the analysis has just built, such as the
#   host species to ask BIEN about).
#
# WHEN TO USE IT
#   Only when you deliberately want NEW data: to rebuild data_raw/ from scratch
#   on a new machine without the archive, or to refresh a snapshot you have
#   deleted on purpose. Live services change, so the results will NOT match the
#   published ones. To reproduce the published results, restore data_raw/ from
#   the archive and use run_all.R, which never downloads.
#
#   Downloads write into data_raw/, so that folder (or the part being
#   refreshed) must be writable. API keys are read from ~/.Renviron (see the
#   README: ENTREZ_KEY; GBIF_USER, GBIF_PWD, GBIF_EMAIL).
#
# HOW TO RUN
#   From the project root:   Rscript scripts/run_acquire.R
# =============================================================================

Sys.setenv(ECM_ALLOW_DOWNLOADS = "true")
source(here::here("scripts", "run_all.R"))
