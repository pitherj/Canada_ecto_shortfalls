# =============================================================================
# 00_setup.R  —  Shared setup for the ECM_manuscript pipeline
# =============================================================================
# WHAT THIS FILE IS
#   Every pipeline script begins with:
#       source(here::here("scripts", "00_setup.R"))
#   Sourcing it:
#     (a) loads the handful of always-on packages;
#     (b) reads 00_paths.R, the single list of every file location (`paths`);
#     (c) reads 00_helpers.R, the shared constants, helper functions and the
#         strict offline setting;
#     (d) creates the empty output folders under data_derived/ the first time;
#     (e) loads the primary EcM dataset into the object `emf`, once it exists.
#
#   It writes nothing except those empty output folders.
#
# WHY ONE ENTRY POINT, SPLIT INTO THREE FILES
#   Keeping paths, constants and helpers in one place means an analysis script
#   never hard-codes a file path or re-implements a shared rule (for example,
#   how a "site" is defined). The paths and the helpers are kept in separate
#   files only so each is shorter to read. To point the pipeline at data held
#   elsewhere, edit 00_paths.R and nothing else.
#
# CONVENTIONS USED THROUGHOUT THE PIPELINE
#   * File paths are always built with here::here() from the project root
#     (the folder containing ECM_manuscript.Rproj). No absolute paths.
#   * Package functions are called with explicit namespaces (dplyr::filter(),
#     sf::st_read(), ...). The five library() calls below are the only
#     exceptions, kept for readability of the very common verbs.
# =============================================================================
# ---- Always-on packages -----------------------------------------------------
library(here)     # here::here() builds paths from the project root
library(dplyr)    # data manipulation verbs
library(tidyr)    # pivoting / reshaping
library(readr)    # fast CSV read/write
library(ggplot2)  # figures

# ---- File locations, then shared helpers ---------------------------------------
source(here::here("scripts", "00_paths.R"))
source(here::here("scripts", "00_helpers.R"))

# ---- Create empty data_derived/ output sub-directories the first time --------
for (d in c(paths$checkpoints, paths$figures,
            paths$out_linnean, paths$out_wallacean, paths$out_prestonian,
            paths$out_darwinian, paths$out_raunkiaeran, paths$out_hutchinsonian,
            paths$out_eltonian, paths$out_geo_possibility, paths$out_diagnostics,
            here::here("data_derived", "spatial"))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# ---- Load the primary EcM dataset if it exists ------------------------------
# `emf` is the combined, EcM-filtered GlobalFungi + GenBank record table
# produced by 04_combine_ecm_dataset.R. Group 0 scripts that build it run before
# it exists, so loading is conditional. The na and col_types arguments below
# suppress spurious readr parsing warnings (literal "NULL" year strings from
# GenBank, and the rarely-populated secondary_lifestyle column).
if (file.exists(paths$emf_data)) {
  emf <- readr::read_csv(paths$emf_data, show_col_types = FALSE,
                         na = c("", "NA", "NULL"),
                         col_types = readr::cols(
                           secondary_lifestyle = readr::col_character(),
                           .default = readr::col_guess()
                         )) |>
    dplyr::filter(source %in% c("GenBank", "GlobalFungi"))
}
