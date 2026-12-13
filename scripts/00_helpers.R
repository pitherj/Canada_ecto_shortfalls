# =============================================================================
# 00_helpers.R  —  Shared constants and helper functions
# =============================================================================
# Read by 00_setup.R; not run on its own. Holds the coordinate reference
# systems, the figure-export helper, the host-name, batch-download, offline,
# EcM-definition, coordinate, FASTA, SH-assignment and large-file helpers used
# by more than one script. File locations live in 00_paths.R.
# =============================================================================

# ---- Coordinate reference systems -------------------------------------------
# crs_wgs84  : lat/lon, used for all coordinate-based operations.
# crs_albers : Canada Albers Equal Area Conic, used for mapping (equal-area so
#              areas and point densities are not distorted).
crs_wgs84  <- "EPSG:4326"
crs_albers <- "+proj=aea +lat_0=40 +lon_0=-96 +lat_1=50 +lat_2=70 +x_0=0 +y_0=0 +datum=NAD83 +units=m +no_defs"

# ---- Figure 5 grey-background colour -----------------------------------------
# Figure 5 (manuscript.qmd) is a hand-assembled schematic composite that reuses
# panels from Figures 1, 3, 4, S1, S4, and S5 on a light-grey backdrop. The
# scripts producing those figures (11, 20, 23 and 25) each save TWO versions:
# the normal white-background copy used in the manuscript/SI (paths$fig_*),
# and an additional copy on this grey background (paths$fig_*_grey) for use
# only when manually assembling Figure 5.
fig5_grey_bg <- "#F2F2F2"

# ---- Multi-format figure export (journal submission) -------------------------
# save_fig_formats() wraps ggplot2::ggsave() to write the SAME figure in several
# file formats in one call. The pipeline names every figure with a .png path
# (paths$fig_*). FACETS (Canadian Science Publishing) does not accept PNG and
# instead asks for .tif / .jpg (among others), so each manuscript figure is
# written as PNG plus JPG and TIFF alongside it.
#
#   path    : canonical .png target (e.g. paths$fig_sampling_map). Its extension
#             is swapped to build the other formats in the same directory.
#   plot    : the ggplot / patchwork object to save.
#   formats : which formats to write. Default = PNG plus JPG and TIFF for
#             submission.
#   ...     : forwarded verbatim to ggplot2::ggsave() (width, height, dpi, bg,
#             units, ...), so each call sets its own sizing.
#
# Format-specific defaults (overridable through ...):
#   JPG  -> quality = 100        (FACETS: max-quality JPEG, >= 300 dpi)
#   TIFF -> compression = "none" (FACETS: uncompressed TIFF)
save_fig_formats <- function(path, plot,
                             formats = c("png", "jpg", "tif"), ...) {
  stem <- tools::file_path_sans_ext(path)
  dots <- list(...)
  for (fmt in formats) {
    ext <- switch(fmt, jpeg = "jpg", tiff = "tif", fmt)           # normalize
    dev <- switch(ext, png = "png", jpg = "jpeg", tif = "tiff",
                  stop("save_fig_formats(): unsupported format '", fmt, "'"))
    args <- c(list(filename = paste0(stem, ".", ext),
                   plot = plot, device = dev), dots)
    if (ext == "jpg" && is.null(args$quality))     args$quality     <- 100
    if (ext == "tif" && is.null(args$compression)) args$compression <- "none"
    do.call(ggplot2::ggsave, args)
  }
  invisible(path)
}

# =============================================================================
# Helper functions
# =============================================================================

# ---- parse_gb_latlon(): parse a GenBank lat_lon string -----------------------
# GenBank stores coordinates as a single string like "45.1234 N 75.4321 W".
# Returns a one-row data.frame with numeric columns lat, lon (NA if unparseable).
parse_gb_latlon <- function(x) {
  result <- data.frame(lat = NA_real_, lon = NA_real_)
  if (is.na(x) || !nchar(trimws(x))) return(result)
  m <- regmatches(x, regexpr("([0-9.]+)\\s+([NS])\\s+([0-9.]+)\\s+([EW])", x))
  if (!length(m)) return(result)
  parts <- strsplit(trimws(m), "\\s+")[[1]]
  lat <- as.numeric(parts[1]) * ifelse(parts[2] == "S", -1, 1)
  lon <- as.numeric(parts[3]) * ifelse(parts[4] == "W", -1, 1)
  data.frame(lat = lat, lon = lon)
}

# ---- snap_30arcsec(): snap a coordinate to the 30 arc-second (~1 km) grid -----
# 30 arc-seconds = 1/120 degree. Used by the Wallacean occupancy counts
# (~1 km^2 grid cells).
snap_30arcsec <- function(x) round(x * 120) / 120

# ---- canonicalize_host(): normalize a raw host-plant name --------------------
# Raw host strings come from the GenBank `host` qualifier and `isolation_source`
# field, and from GlobalFungi's `dominant_plant_species` / `other_plant_species`
# fields. This returns a clean "Genus species" (or "Genus") string, or NA when
# the input cannot be resolved to a Latin binomial. Steps, in order:
#   1. strip surrounding quotes/brackets and outer punctuation/whitespace
#   2. collapse internal whitespace
#   3. keep only the first two whitespace-separated tokens
#   4. strip residual per-token punctuation
#   5. case-normalize: Titlecase genus, lowercase species epithet (so that
#      "pinus banksiana" and "PINUS BANKSIANA" are both accepted)
#   6. reject anything that is not a valid Latin name pattern (common names such
#      as "pine", or entries with digits, become NA)
# Misspellings are handled separately by correct_host_names() (below), which
# needs the host species list built in 06.
canonicalize_host <- function(x) {
  if (length(x) == 0L) return(character(0L))
  out <- trimws(as.character(x))
  out <- gsub('^["‘’“”\\(\\[]+', "", out, perl = TRUE)
  out <- gsub('["‘’“”\\)\\]]+$',  "", out, perl = TRUE)
  out <- gsub("^[[:punct:][:space:]]+|[[:punct:][:space:]]+$", "", out)
  out <- gsub("\\s+", " ", out)
  out <- trimws(out)
  empty_idx <- !is.na(out) & !nzchar(out)
  out[empty_idx] <- NA_character_

  toks <- strsplit(out, "\\s+")
  out <- vapply(seq_along(toks), function(i) {
    if (is.na(out[i])) return(NA_character_)
    p <- toks[[i]]
    if (length(p) == 0L) return(NA_character_)
    p <- gsub("^[[:punct:]]+|[[:punct:]]+$", "", p)
    p <- p[nzchar(p)]
    if (length(p) >= 2L) paste(p[1L], p[2L])
    else if (length(p) == 1L) p[1L]
    else NA_character_
  }, character(1L))

  toks2 <- strsplit(out, " ", fixed = TRUE)
  out <- vapply(seq_along(toks2), function(i) {
    if (is.na(out[i])) return(NA_character_)
    p <- toks2[[i]]
    if (length(p) == 0L) return(NA_character_)
    g <- paste0(toupper(substring(p[1L], 1L, 1L)), tolower(substring(p[1L], 2L)))
    if (length(p) >= 2L) paste(g, tolower(p[2L])) else g
  }, character(1L))

  valid <- grepl("^[A-Z][a-z]+( [a-z][a-z-]*)?$", out)
  out[!valid] <- NA_character_
  out
}

# ---- host_typo_corrections(): find misspelled host names automatically -------
# A cleaned host name ("Genus species") that is not in the host species list
# may be a misspelling of one that is. This function proposes a correction
# only when all four conditions hold:
#   1. the genus is spelled exactly as a genus in the host list;
#   2. the species epithet differs from a listed congener's epithet by at most
#      HOST_TYPO_MAX_LETTERS letters (each added, dropped or swapped letter
#      counts as one; base R adist());
#   3. those letters are fewer than one-third of the epithet's length, so that
#      short words from free-text labels ("Betula and Alnus" gives "Betula
#      and", 2 letters from Betula nana) are not mistaken for typos;
#   4. exactly one listed congener is that close (no ties).
# HOST_TYPO_MAX_LETTERS is 2. Methods: SM1, "GenBank records".
# Returns one row per distinct input name that is not in the list:
#   host_name, status ("corrected", "unmatched: genus in host list",
#   "unmatched: genus not in host list"), corrected_to, letters_different.
HOST_TYPO_MAX_LETTERS <- 2L

host_typo_corrections <- function(x, host_species,
                                  max_letters = HOST_TYPO_MAX_LETTERS) {
  nm <- unique(x[!is.na(x) & !x %in% host_species])
  host_genus <- sub(" .*", "", host_species)
  purrr::map_dfr(nm, function(n) {
    g <- sub(" .*", "", n)
    ep <- if (grepl(" ", n)) sub("^\\S+ ", "", n) else NA_character_
    cand <- host_species[host_genus == g & grepl(" ", host_species)]
    if (!length(cand))
      return(tibble::tibble(host_name = n, status = "unmatched: genus not in host list",
                            corrected_to = NA_character_, letters_different = NA_integer_))
    if (is.na(ep))
      return(tibble::tibble(host_name = n, status = "unmatched: genus in host list",
                            corrected_to = NA_character_, letters_different = NA_integer_))
    d <- drop(adist(ep, sub("^\\S+ ", "", cand)))
    best <- which(d == min(d))
    ok <- min(d) <= max_letters && min(d) < nchar(ep) / 3 && length(best) == 1L
    tibble::tibble(host_name         = n,
                   status            = if (ok) "corrected" else "unmatched: genus in host list",
                   corrected_to      = if (ok) cand[best] else NA_character_,
                   letters_different = as.integer(min(d)))
  })
}

# ---- correct_host_names(): apply a table of corrections ----------------------
# Replaces each name for which host_typo_corrections() (above) or
# host_synonym_corrections() (below) found a correction; every other name is
# returned unchanged.
correct_host_names <- function(x, corrections) {
  fix <- dplyr::filter(corrections, status == "corrected")
  ix <- match(x, fix$host_name)
  x[!is.na(ix)] <- fix$corrected_to[ix[!is.na(ix)]]
  x
}

# ---- vascan_accepted_species(): which species is each name, by VASCAN? ------
# Takes a table saved by acquire_vascan_names() (A04) and returns one row per
# name searched, with `accepted`: the accepted species as "Genus species" (a
# subspecies or variety counts as its species), or NA if VASCAN does not settle
# it. A name is settled when either
#   - exactly one VASCAN entry has that name (match_type "exact"); or
#   - no entry has it, but VASCAN lists subspecies or varieties of it
#     ("infraspecific") and all of them belong to ONE accepted species. "Alnus
#     viridis" is settled this way (all are Alnus alnobetula); "Salix lanata"
#     is not (its subspecies belong to two species).
vascan_accepted_species <- function(vascan) {
  vascan |>
    dplyr::mutate(accepted_sp = sub("^(\\S+\\s+\\S+).*$", "\\1", accepted_name)) |>
    dplyr::group_by(searched_name) |>
    dplyr::summarise(
      settled  = !anyNA(accepted_sp) & !anyNA(status) &
        ((match_type[1] == "exact" & dplyr::n() == 1L) |
           (match_type[1] == "infraspecific" & dplyr::n_distinct(accepted_sp) == 1L)),
      accepted = dplyr::if_else(settled, accepted_sp[1], NA_character_),
      .groups  = "drop") |>
    dplyr::select(searched_name, accepted)
}

# ---- host_synonym_corrections(): plant names that are synonyms of a host -----
# The plant names in sample and sequence metadata may use another name for a
# species on the host list ("Alnus crispa" is Alnus alnobetula). A cleaned
# species name that is not on the list is replaced by a host's name if
#   1. it was merged into that host when the list was built (06, Step 4a); or
#   2. VASCAN has exactly one entry of that name, marks it a synonym, and its
#      accepted species is that of the host.
# The rule is stricter than for the host names themselves, because metadata
# (the global records above all) name plants from other continents. A name that
# VASCAN accepts is a species of its own, and is never replaced: European Betula
# pendula is not the native B. neoalaskana, though VASCAN files the latter under
# it. Nor are a name's subspecies used: VASCAN has a Carpinus betulus var.
# virginiana that is the native C. caroliniana, but C. betulus is European.
# The searches are kept in a raw snapshot (paths$snap_meta_vascan). Names it
# does not hold yet are looked up only if downloads are switched on.
# Used in 21 (Canadian records) and 22 (global records), before typo correction.
# Returns one row per synonym found: host_name, corrected_to, status
# ("corrected", so that correct_host_names() can apply the table).
host_synonym_corrections <- function(x, host_tbl) {
  nm <- unique(x[!is.na(x) & grepl(" ", x) & !x %in% host_tbl$species])
  # "Acer sp" and the like name a genus, not a species.
  nm <- nm[!grepl(" (sp|spp|cf|aff|indet|x)$", nm)]

  # 1. Names merged into a host.
  host_names <- host_range_names(host_tbl)
  merged <- host_names |>
    dplyr::filter(name != species, name %in% nm) |>
    dplyr::transmute(host_name = name, corrected_to = species)

  # 2. Names VASCAN lists as a synonym.
  ckpt <- paths$snap_meta_vascan
  vascan <- if (file.exists(ckpt)) readr::read_csv(ckpt, show_col_types = FALSE) else NULL
  if (length(setdiff(nm, vascan$searched_name))) {
    source(here::here("scripts", "acquire", "A04_native_hosts.R"), local = TRUE)
    vascan <- acquire_vascan_names(union(vascan$searched_name, nm), ckpt,
                                   what = "accepted names for plants named in metadata",
                                   search_subspecies = FALSE)
  }
  # The accepted species of each host name.
  hosts <- host_names |>
    dplyr::inner_join(vascan_accepted_species(
      readr::read_csv(paths$snap_host_vascan, show_col_types = FALSE)),
      by = c(name = "searched_name")) |>
    dplyr::filter(!is.na(accepted)) |>
    dplyr::distinct(species, accepted)
  synonyms <- vascan |>
    dplyr::filter(searched_name %in% setdiff(nm, merged$host_name),
                  n_matches == 1L, status == "synonym") |>
    vascan_accepted_species() |>
    dplyr::inner_join(hosts, by = "accepted") |>
    dplyr::transmute(host_name = searched_name, corrected_to = species)

  dplyr::bind_rows(merged, synonyms) |>
    dplyr::mutate(status = rep("corrected", dplyr::n()))
}

# ---- host_range_names(): every name each host species is filed under ---------
# One row per host species and name: its own name, plus any names merged into it
# (column synonyms_merged of the host list, 06). Range maps may be filed under
# any of them (A05, 07).
host_range_names <- function(host_tbl) {
  host_tbl |>
    dplyr::transmute(species, name = dplyr::if_else(
      is.na(synonyms_merged), species, paste(species, synonyms_merged, sep = "; "))) |>
    tidyr::separate_rows(name, sep = "; ")
}

# =============================================================================
# Batch-download safety helpers
# =============================================================================
# Several scripts retrieve data from external services (NCBI, BIEN, NSR, GBIF,
# GIFT) in batches, because a single request for thousands of records times out.
# A batch that fails and is simply skipped, combined with a checkpoint written
# regardless and an if (!file.exists(...)) guard on the step, would turn a
# transient network error into permanent, invisible data loss: nothing would
# compare what came back against what was asked for, the truncated file would
# look complete, and every later run would reuse it.
#
# The two helpers below prevent this. Scripts use them together:
# fetch_with_retry() gives a flaky batch several chances, and
# assert_fetch_complete() refuses to let the step continue if records are still
# missing afterwards.

# ---- fetch_with_retry(): run a fetch, retrying transient failures ------------
# Calls fetch_fun() up to `max_attempts` times, pausing between tries (the pause
# is multiplied by the attempt number, so it backs off politely if the server is
# rate-limiting rather than merely glitching).
#
#   fetch_fun    : a zero-argument function that performs the request
#   what         : short label for messages, e.g. "NSR native status"
#   batch_i      : which batch this is (for messages); NULL if not batched
#   n_batches    : how many batches in total (for messages)
#
# Returns whatever fetch_fun() returned on the first success, or NULL if every
# attempt failed. NULL means "this batch is lost" — the CALLER must count those
# and pass the count to assert_fetch_complete(). Never treat NULL as "no data".
fetch_with_retry <- function(fetch_fun, what, batch_i = NULL, n_batches = NULL,
                             max_attempts = 5L, pause = 3) {
  label <- if (is.null(batch_i)) what else
    sprintf("%s batch %d/%d", what, batch_i, n_batches)
  for (attempt in seq_len(max_attempts)) {
    result <- tryCatch(fetch_fun(), error = function(e) e)
    if (!inherits(result, "error")) return(result)
    if (attempt < max_attempts) {
      message(sprintf("  %s failed (attempt %d of %d): %s\n    retrying in %g s",
                      label, attempt, max_attempts,
                      conditionMessage(result), pause * attempt))
      Sys.sleep(pause * attempt)
    } else {
      warning(sprintf("%s failed on all %d attempts: %s", label, max_attempts,
                      conditionMessage(result)), call. = FALSE)
    }
  }
  NULL
}

# ---- assert_fetch_complete(): stop unless the step got what it asked for -----
# Compares records actually returned against records requested and stops with an
# informative error if the step came up short. Two independent trip conditions:
#   (a) any batch exhausted its retries — a known, located loss;
#   (b) the shortfall exceeds max_missing_frac — catches partial returns that
#       raised no error at all.
#
# max_missing_frac is not zero because a few records can legitimately disappear
# between listing and retrieval. Set it far below the size of one batch, so that
# losing even a single whole batch trips the guard.
#
# Call this BEFORE writing the checkpoint, so a short result is never persisted.
assert_fetch_complete <- function(n_returned, n_requested, n_failed_batches,
                                  what, max_missing_frac = 0.001,
                                  partial_path = NULL) {
  shortfall <- n_requested - n_returned
  frac      <- if (n_requested == 0L) 0 else shortfall / n_requested
  if (n_failed_batches == 0L && frac <= max_missing_frac) {
    return(invisible(TRUE))
  }
  stop(sprintf(
    paste0(
      "%s is incomplete: requested %s, received %s (shortfall %s, %.3f%%; ",
      "tolerance %.3f%%). Batches that failed every retry: %d.\n",
      "  Refusing to write a truncated checkpoint — a short file here would be ",
      "reused by every later run and the loss would become permanent.\n",
      "  This is usually a transient service outage: wait, then re-run.%s"
    ),
    what, format(n_requested, big.mark = ","), format(n_returned, big.mark = ","),
    format(shortfall, big.mark = ","), 100 * frac, 100 * max_missing_frac,
    n_failed_batches,
    if (is.null(partial_path)) "" else
      paste0("\n  Partial output left at: ", partial_path)
  ), call. = FALSE)
}

# ---- write_checkpoint_atomically(): write, verify, then promote --------------
# Writes to a ".partial" sibling and renames it over the target only after
# `write_fun` has returned without error. A run that dies part-way therefore
# leaves the ".partial" file (obviously not a checkpoint) rather than a
# half-written file that the next run's file.exists() test accepts as complete.
#   path      : final checkpoint path
#   write_fun : function(tmp_path) that writes the content to tmp_path
write_checkpoint_atomically <- function(path, write_fun) {
  tmp <- paste0(path, ".partial")
  write_fun(tmp)
  if (!file.exists(tmp))
    stop("write_checkpoint_atomically(): nothing was written to ", tmp,
         call. = FALSE)
  if (!file.rename(tmp, path))
    stop("write_checkpoint_atomically(): could not move ", tmp, " to ", path,
         call. = FALSE)
  invisible(path)
}

# =============================================================================
# Strict offline setting: downloads are OFF unless switched on
# =============================================================================
# The files in data_raw/ (including the live-query snapshots in
# data_raw/snapshots/) are the data of record. If one of them is missing,
# querying the live service instead would quietly give different data from a
# different day, with no error.
#
# So every step that would go to the internet first calls stop_if_offline().
# Unless downloads have been switched on, that stops the run with a message
# naming the missing file and where it comes from. Nothing is downloaded, and
# nothing is written into data_raw/.
#
# To switch downloads on (only when you deliberately want to re-acquire data
# from the live services), run scripts/run_acquire.R, or set the environment
# variable before starting R:
#     ECM_ALLOW_DOWNLOADS=true
# All the code that talks to the internet is in scripts/acquire/.
ALLOW_DOWNLOADS <- tolower(Sys.getenv("ECM_ALLOW_DOWNLOADS", "false")) %in%
  c("true", "1", "yes")

# stop_if_offline(): call immediately before any request to an external service.
#   what    : short description of the data the step needs
#   missing : the file(s) in data_raw/ that would have held it
#   source  : the service or web address it comes from
# Returns quietly when downloads are allowed; otherwise stops the run.
stop_if_offline <- function(what, missing, source) {
  if (ALLOW_DOWNLOADS) return(invisible(TRUE))
  stop(paste0(
    "Downloads are switched off, but this step needs data that is not on disk.\n",
    "  Data needed  : ", what, "\n",
    "  Missing file : ", paste(missing, collapse = ", "), "\n",
    "  Comes from   : ", source, "\n",
    "  The files in data_raw/ are the data of record. Restore the missing file\n",
    "  from the project archive (see data_raw/DATA-DICTIONARY.md). Only if you\n",
    "  deliberately want new data from the live service (it will differ from the\n",
    "  published results), run scripts/run_acquire.R instead, which switches\n",
    "  downloads on (or set ECM_ALLOW_DOWNLOADS=true yourself)."),
    call. = FALSE)
}

# ---- EcM definition: classify_ecm() and its reference tables ---------------
# One definition of "ectomycorrhizal" (EcM), used by 04_combine_ecm_dataset.R
# for our sequence records and by 10_linnean.R for GBIF specimen genera.
#   1. Genus rule: the genus is listed as EcM (primary_lifestyle) in
#      FungalTraits v1.2.
#   2. Family rule: if the genus is absent from FungalTraits, or there is no
#      genus label, the record is EcM when at least FAMILY_ECM_MIN_FRAC (two
#      thirds) of the genera FungalTraits lists in its family are EcM.
# A genus that FungalTraits lists as NOT EcM is never admitted.
FAMILY_ECM_MIN_FRAC <- 2 / 3

# GlobalFungi sample types kept, for the Canadian dataset (02) and for every
# global GlobalFungi comparison (13, 14, 15, diagnostics). A sample type not
# listed here (including one added in a future GlobalFungi release) is left out.
GF_SAMPLE_TYPES_KEPT <- c("soil", "root")

# ecm_reference(): read FungalTraits once and return what classify_ecm() needs:
# the EcM genera, all FungalTraits genera, and a per-family summary (number of
# genera, number EcM, whether the family passes, and the shared EcM lineage
# if all EcM genera in the family have the same one).
ecm_reference <- function(ft_path = paths$fungaltraits) {
  ft <- readr::read_csv(ft_path, show_col_types = FALSE) |>
    dplyr::rename_with(tolower) |>
    dplyr::mutate(genus_lower = tolower(trimws(genus)),
                  is_ecm      = primary_lifestyle %in% "ectomycorrhizal")
  family <- ft |>
    dplyr::filter(!is.na(family)) |>
    dplyr::group_by(family) |>
    dplyr::summarise(
      ft_genera      = dplyr::n_distinct(genus_lower),
      ft_ecm_genera  = dplyr::n_distinct(genus_lower[is_ecm]),
      family_lineage = {
        l <- unique(stats::na.omit(ectomycorrhiza_lineage_template[is_ecm]))
        if (length(l) == 1L) l else NA_character_
      },
      .groups = "drop") |>
    dplyr::mutate(frac_ecm      = ft_ecm_genera / ft_genera,
                  family_passes = frac_ecm >= FAMILY_ECM_MIN_FRAC)
  list(ft = ft,
       em_genera = unique(ft$genus_lower[ft$is_ecm]),
       ft_genera = unique(ft$genus_lower),
       family    = family)
}

# has_genus_label(): FALSE for a missing genus or a UNITE placeholder such as
# "Boletaceae_gen_Incertae_sedis" (an SH placed only to family).
has_genus_label <- function(genus) {
  !is.na(genus) & nzchar(trimws(genus)) & !grepl("Incertae_sedis", genus)
}

# classify_ecm(): for vectors of genus and family names, return one of
#   "genus"                  EcM by the genus rule
#   "family"                 EcM by the family rule
#   "FungalTraits: not EcM"  genus listed in FungalTraits, not as EcM
#   "family rule: refused"   family rule applied, family below the threshold
#                            or not in FungalTraits
classify_ecm <- function(genus, family, ref) {
  g   <- tolower(trimws(genus))
  fam <- sub("_.*$", "", family)               # "Boletaceae_fam..." -> "Boletaceae"
  lab <- has_genus_label(genus)
  passes <- fam %in% ref$family$family[ref$family$family_passes]
  dplyr::case_when(
    lab & g %in% ref$em_genera ~ "genus",
    lab & g %in% ref$ft_genera ~ "FungalTraits: not EcM",
    passes                     ~ "family",
    TRUE                       ~ "family rule: refused")
}

# ---- read_emf_data(): load the primary EcM dataset ---------------------------
# The combined, EcM-filtered GlobalFungi + GenBank record table written by
# 04_combine_ecm_dataset.R. 00_setup.R loads it as `emf` for every script once
# it exists. The na and col_types arguments suppress spurious readr parsing
# warnings (literal "NULL" year strings from GenBank, and the rarely-populated
# secondary_lifestyle column).
read_emf_data <- function() {
  readr::read_csv(paths$emf_data, show_col_types = FALSE,
                  na = c("", "NA", "NULL"),
                  col_types = readr::cols(
                    secondary_lifestyle = readr::col_character(),
                    .default = readr::col_guess()
                  )) |>
    dplyr::filter(source %in% c("GenBank", "GlobalFungi"))
}

# ---- coords_in_canada(): is each point inside Canada? ------------------------
# TRUE if the point lies inside the Canada boundary (paths$canada_bound, built
# in 01_spatial_layers.R and simplified at 1 km) buffered by 2 km; FALSE if
# outside; NA if lat or lon is missing. The buffer is applied in the
# equal-area projection, so it is 2 km everywhere. Used by
# 04_combine_ecm_dataset.R (coord_in_canada) and 10_linnean.R (Table S4).
coords_in_canada <- function(lat, lon, buffer_m = 2000) {
  out <- rep(NA, length(lat))
  ok  <- which(!is.na(lat) & !is.na(lon))
  if (length(ok) == 0L) return(out)
  boundary <- sf::st_read(paths$canada_bound, quiet = TRUE) |>
    sf::st_transform(crs_albers) |>
    sf::st_buffer(dist = buffer_m) |>
    sf::st_transform(4326)
  pts <- sf::st_as_sf(data.frame(lon = lon[ok], lat = lat[ok]),
                      coords = c("lon", "lat"), crs = 4326)
  old <- sf::sf_use_s2(FALSE)
  on.exit(sf::sf_use_s2(old), add = TRUE)
  # With spherical geometry off, sf prints "although coordinates are
  # longitude/latitude, st_intersects assumes that they are planar". The
  # boundary vertices are about 1 km apart, far less than the 2 km buffer, so
  # the message is silenced.
  out[ok] <- suppressMessages(lengths(sf::st_intersects(pts, boundary)) > 0)
  out
}

# ---- read_mycocosm_catalog(): the MycoCosm genome list, with short names -------
# Reads the catalogue saved by acquire/A11_mycocosm_catalog.R and keeps the
# columns used by 17 and 18, renamed for use in code:
#   taxon_name       genome name ("Laccaria bicolor S238N v1.0")
#   portal           MycoCosm portal code, a stable identifier ("Lacbi2")
#   assembly_length  assembly length (base pairs)
#   num_genes        number of predicted genes
#   publication      publication(s) describing the genome, if any
read_mycocosm_catalog <- function(path) {
  readr::read_csv(path, show_col_types = FALSE,
                  col_types = readr::cols(.default = "c")) |>
    dplyr::transmute(taxon_name      = name,
                     portal          = portal,
                     assembly_length = as.numeric(`assembly length`),
                     num_genes       = as.integer(`#of genes`),
                     publication     = `publication(s)`)
}

# ---- read_fasta_tbl() / write_fasta_tbl(): FASTA <-> table --------------------
# read: one row per sequence, `header` (without ">") and `seq` (joined across
# wrapped lines); an empty table if the file is missing or has no sequences.
read_fasta_tbl <- function(path) {
  empty <- tibble::tibble(header = character(0), seq = character(0))
  if (!file.exists(path)) return(empty)
  lines <- readr::read_lines(path)
  idx <- which(startsWith(lines, ">"))
  if (length(idx) == 0L) return(empty)
  ends <- c(idx[-1] - 1L, length(lines))
  tibble::tibble(
    header = sub("^>", "", lines[idx]),
    seq    = vapply(seq_along(idx), function(i)
      if (ends[i] > idx[i]) paste(lines[(idx[i] + 1L):ends[i]], collapse = "") else "",
      character(1)))
}
write_fasta_tbl <- function(tbl, path) {
  readr::write_lines(paste0(">", tbl$header, "\n", tbl$seq), path)
}

# ---- assign_its2_to_sh(): ITSx + vsearch SH assignment -------------------------
# The rule used for our own GenBank data (03_genbank_sh_assignment.R) and for the genome
# sequences (18): extract ITS2 with ITSx, drop fragments shorter than
# `min_len`, match against the pinned UNITE FASTA with vsearch at `identity`,
# and keep every reference tied for the best match.
# Ties are resolved as in 03: each tied hit is reduced to a "tie identity" (the
# species name for a named species, the SH code for an un-named "_sp" SH). If
# all tied hits share one identity, the sequence is credited to every SH code
# among them; otherwise it is credited to none ("ambiguous_tie").
# `seqs` needs columns `key` (a short unique label) and `seq`. Returns one row
# per key: outcome ("sh_assigned", "ambiguous_tie", "no_unite_hit",
# "no_its2"), `sh_codes` ("; "-separated; only for "sh_assigned"),
# `unite_names` (UNITE names of the tied best hits) and best identity.
assign_its2_to_sh <- function(seqs, work_prefix, identity = 0.985,
                              min_len = 100L, threads = 4L) {
  itsx_bin    <- Sys.which("ITSx")
  vsearch_bin <- Sys.which("vsearch")
  if (!nzchar(itsx_bin))    stop("ITSx not found on PATH (see 03_genbank_sh_assignment.R header).")
  if (!nzchar(vsearch_bin)) stop("vsearch not found on PATH (see 03_genbank_sh_assignment.R header).")
  input  <- paste0(work_prefix, "_input.fasta")
  prefix <- paste0(work_prefix, "_itsx")
  query  <- paste0(work_prefix, "_vsearch_query.fasta")
  hitsf  <- paste0(work_prefix, "_vsearch_hits.txt")
  # remove outputs of any earlier run, so stale files are never read
  unlink(c(input, Sys.glob(paste0(prefix, "*")), query, hitsf))

  write_fasta_tbl(dplyr::transmute(seqs, header = key, seq), input)
  ret <- system(paste(shQuote(itsx_bin), "-i", shQuote(input), "-o", shQuote(prefix),
                      "-t F", "--save_regions ITS2", "--cpu", threads,
                      "--graphical F", "--silent T"))
  if (ret != 0L) stop("ITSx failed with exit code ", ret)
  its2 <- read_fasta_tbl(paste0(prefix, ".ITS2.fasta")) |>
    dplyr::transmute(key = sub("\\|.*$", "", header),
                     seq = gsub("[^ACGTUNRYSWKMBDHV]", "N", toupper(seq))) |>
    dplyr::filter(nchar(seq) >= min_len)

  hits <- tibble::tibble(key = character(0), target_id = character(0),
                         pident = numeric(0))
  if (nrow(its2) > 0L) {
    write_fasta_tbl(dplyr::rename(its2, header = key), query)
    ret <- system(paste(shQuote(vsearch_bin), "--usearch_global", shQuote(query),
                        "--db", shQuote(paths$unite_fasta), "--id", identity,
                        "--strand both", "--maxaccepts 0", "--maxrejects 0",
                        "--blast6out", shQuote(hitsf), "--top_hits_only",
                        "--threads", threads, "--quiet"))
    if (ret != 0L) stop("vsearch failed with exit code ", ret)
    if (file.exists(hitsf) && file.size(hitsf) > 0)
      hits <- readr::read_tsv(hitsf, col_names = FALSE, show_col_types = FALSE,
                              col_types = readr::cols(.default = "c")) |>
        dplyr::transmute(key = X1, target_id = X2, pident = as.numeric(X3))
  }
  per_key <- hits |>
    dplyr::mutate(sh_code  = sub("^[^|]+\\|[^|]+\\|([^|]+)\\|.*$", "\\1", target_id),
                  unite_sp = sub("\\|.*$", "", target_id),
                  tie_id   = dplyr::if_else(grepl("_sp$", unite_sp), sh_code, unite_sp)) |>
    dplyr::group_by(key) |>
    dplyr::summarise(best_identity = max(pident),
                     n_tie_ids     = dplyr::n_distinct(tie_id),
                     sh_codes      = paste(sort(unique(sh_code)), collapse = "; "),
                     unite_names   = paste(sort(unique(unite_sp)), collapse = "; "),
                     .groups = "drop")
  dplyr::select(seqs, key) |>
    dplyr::left_join(per_key, by = "key") |>
    dplyr::mutate(
      outcome = dplyr::case_when(
        !key %in% its2$key ~ "no_its2",
        is.na(n_tie_ids)   ~ "no_unite_hit",
        n_tie_ids > 1L     ~ "ambiguous_tie",
        TRUE               ~ "sh_assigned"),
      sh_codes = dplyr::if_else(outcome == "sh_assigned", sh_codes, NA_character_)) |>
    dplyr::select(key, outcome, sh_codes, unite_names, best_identity)
}

# ---- read_big_tsv_subset(): read selected columns from a very large TSV -------
# data.table::fread(..., select = ) still has to stream and tokenize the whole
# file, which overruns R's 2^31-1-byte single-string limit on multi-GB inputs
# such as the ~13 GB GlobalFungi SH abundance matrix. This helper instead streams
# the file once through `awk`, writing ONLY the requested columns to a temporary
# TSV, then fread()s that much smaller file.
#   path : path to the large tab-separated file (with a header row)
#   cols : column NAMES to keep (first is typically the id column, e.g. sample_ID);
#          names not present in the file's header are dropped
# Returns a data.table with the kept columns, in the order given.
read_big_tsv_subset <- function(path, cols) {
  header <- names(data.table::fread(path, sep = "\t", quote = "", nrows = 0L))
  keep   <- cols[cols %in% header]
  if (length(keep) == 0L)
    stop("None of the requested columns are present in ", basename(path))
  idx <- match(keep, header)                          # 1-based column positions
  tmp <- tempfile(fileext = ".tsv")
  on.exit(unlink(tmp), add = TRUE)
  awk_prog <- paste0(
    'BEGIN{FS=OFS="\\t"; n=split(cols,a,",")} ',
    '{out=$(a[1]); for(i=2;i<=n;i++) out=out OFS $(a[i]); print out}'
  )
  cmd <- sprintf("awk -v cols=%s %s %s > %s",
                 shQuote(paste(idx, collapse = ",")),
                 shQuote(awk_prog), shQuote(path), shQuote(tmp))
  if (system(cmd) != 0L || !file.exists(tmp))
    stop("awk column subset failed for ", basename(path))
  data.table::fread(tmp, sep = "\t", quote = "")
}

# =============================================================================
# Values and tables for the documents
# =============================================================================
# The manuscript, SM1, SM2 and SM3 compute nothing: every number they print is read
# from a small file written here by the script that computes it. Two kinds:
#
#   data_derived/values/<topic>_values.csv   one row per number:
#       key    a short fixed name the documents look the number up by
#              (for example "sh_total"); never reworded once in use
#       label  what the number is, in words
#       value  the number itself (or, rarely, a short piece of text)
#   data_derived/tables/<table>.csv          a table ready for display
#
# Because these are ordinary files in data_derived/, the reproducibility check
# (99_verify_reproducibility.R) fingerprints every one of them.

# value_row(): one keyed value. Use it to build the rows passed to write_values().
# Whole numbers are written as they are (272, 1234567). Other numbers are
# written with 17 significant digits, which is enough for the number read back
# to be exactly the number computed, so rounding in the documents (to one
# decimal place, say) gives the same digits as rounding here would.
value_row <- function(key, label, value) {
  if (length(value) != 1L)
    stop("value_row(", key, "): expected one value, got ", length(value), call. = FALSE)
  v <- if (is.numeric(value)) {
    if (is.finite(value) && value == round(value) && abs(value) < 1e15)
      format(value, scientific = FALSE, trim = TRUE) else sprintf("%.17g", value)
  } else as.character(value)
  tibble::tibble(key = key, label = label, value = v)
}

# summary_value_rows(): keyed copies of rows of a metric/value summary table.
#   summary : a data frame with columns metric and value (a *_summary.csv)
#   keys    : a named character vector, c(key = "exact metric label", ...)
# Stops if a label is not found exactly once, so a reworded label cannot pass
# unnoticed.
summary_value_rows <- function(summary, keys) {
  purrr::imap_dfr(keys, function(label, key) {
    hit <- which(summary$metric == label)
    if (length(hit) != 1L)
      stop("summary_value_rows(): metric label found ", length(hit),
           " times: \"", label, "\"", call. = FALSE)
    value_row(key, label, summary$value[hit])
  })
}

# write_values(): write one topic's values file. Stops if a key is repeated or
# a value is missing, so a document can never read a blank number.
write_values <- function(rows, topic) {
  if (anyDuplicated(rows$key))
    stop("write_values(", topic, "): duplicated key(s): ",
         paste(unique(rows$key[duplicated(rows$key)]), collapse = ", "), call. = FALSE)
  if (any(is.na(rows$value) | rows$value %in% c("", "NA", "NaN")))
    stop("write_values(", topic, "): missing value for key(s): ",
         paste(rows$key[is.na(rows$value) | rows$value %in% c("", "NA", "NaN")],
               collapse = ", "), call. = FALSE)
  dir.create(paths$values_dir, showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(rows, file.path(paths$values_dir, paste0(topic, "_values.csv")))
}

# format_date(): a date as the documents print it, e.g. "5 March 2026". (The
# format code "%-d" for a day without a leading zero does not work on every
# computer; on some it prints a literal "-d", so the day is built separately.)
format_date <- function(d) {
  d <- as.Date(d)
  paste(as.integer(format(d, "%d")), format(d, "%B %Y"))
}

# retrieval_date(): the download date of a raw file, from paths$retrieval_dates,
# formatted as the documents print dates ("5 March 2026"). Stops if the file is
# not listed, so a date can never go missing silently.
#   file : path relative to data_raw/, as listed (e.g. "biotime/biotime_metadata.csv")
retrieval_date <- function(file) {
  d <- readr::read_csv(paths$retrieval_dates, show_col_types = FALSE,
                       col_types = readr::cols(.default = "c"))
  x <- d$retrieved_on[d$file == file]
  if (length(x) != 1L)
    stop("retrieval_date(): ", file, " is not listed exactly once in ",
         paths$retrieval_dates, call. = FALSE)
  format_date(x)
}

# write_table(): write one display table (data_derived/tables/<name>.csv).
write_table <- function(tbl, name) {
  dir.create(paths$tables_dir, showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(tbl, file.path(paths$tables_dir, paste0(name, ".csv")))
}


# ---- Hybrid plant names --------------------------------------------------------
# is_hybrid_name() returns TRUE for each plant name that is written as a named
# hybrid, and FALSE otherwise. Used to remove hybrids from the native host
# list (06).
#
# A name counts as a hybrid if any one of these holds:
#   1. it contains the multiplication sign "×" (the formal hybrid marker);
#   2. it contains a separate word "x" or "X" (e.g. "Betula x sargentii");
#   3. its second word starts with "x" joined to the epithet (e.g.
#      "Betula xsargentii", "Betula xutahensis"), UNLESS that word starts with
#      one of six roots used by genuine Latin epithets: xanth-, xant- (both
#      "yellow", and the place name in "xanti"), xyl- ("wood"), xer- ("dry"),
#      xiph- ("sword") or xala- (Xalapa, Mexico).
is_hybrid_name <- function(x) {
  marker_sign  <- grepl("×", x)
  marker_word  <- grepl("(^|\\s)[xX](\\s|$)", x)
  joined_x     <- grepl("^\\S+\\s+x[a-z]", x)
  latin_root   <- grepl("^\\S+\\s+x(anth|ant|yl|er|iph|ala)", x)
  marker_sign | marker_word | (joined_x & !latin_root)
}

# ---- GenBank host names --------------------------------------------------------
# genbank_host_raw() returns the host plant named by each GenBank record: the
# record's structured `host` field when it is filled in, otherwise a name
# parsed from the free-text isolation source by parse_host_from_text() (the
# capitalized word, and the word after it, that follows "of" or "on", as in
# "ectomycorrhizal root tip of Picea glauca"). One function serves both the
# Canadian records (03) and the worldwide records (22), so the two scopes
# can never read host names differently.
parse_host_from_text <- function(x) {
  pattern   <- "(?:of|on)\\s+([A-Z][a-z]+(?:\\s+[a-z]+)?)"
  has_match <- grepl(pattern, x, perl = TRUE)
  result    <- rep(NA_character_, length(x))
  result[has_match] <- sub(paste0(".*", pattern, ".*"), "\\1", x[has_match], perl = TRUE)
  result
}
genbank_host_raw <- function(host_gb, isolation_src) {
  dplyr::coalesce(
    dplyr::if_else(!is.na(host_gb) & nzchar(trimws(host_gb)), trimws(host_gb), NA_character_),
    parse_host_from_text(isolation_src))
}

# ---- n_listed(): how many plant names a host label contains ------------------
# Host labels separate plants with commas or semicolons
# ("Picea mariana, Picea glauca"). A missing label contributes no candidate
# plants. Used for the single-candidate-host flag in 21 (Canada) and 22
# (global), so both scopes count candidate plants the same way.
n_listed <- function(x) {
  ifelse(is.na(x), 0L, lengths(strsplit(x, "[,;]")))
}

# ---- drop_non_names(): remove the parts of a GenBank label that name no plant --
# In a GenBank host label with several parts, the parts that do not begin with
# a capital letter are dropped, because they are not Latin names:
# "Populus tremuloides; mature" names one plant, not two. Labels with a single
# part, and labels in which no part begins with a capital ("oak; beech"), are
# returned unchanged. Used in 21 (Canada) and 22 (global) before plants are
# counted and split.
drop_non_names <- function(x) {
  vapply(x, function(lab) {
    if (is.na(lab) || !grepl("[,;]", lab)) return(lab)
    p    <- trimws(strsplit(lab, "[,;]")[[1]])
    keep <- grepl("^[[:upper:]]", p)
    if (any(keep)) paste(p[keep], collapse = "; ") else lab
  }, character(1), USE.NAMES = FALSE)
}

# ---- record_downloads(): log every raw file a download step wrote ---------------
# Called when each download function in scripts/acquire/ finishes (through
# on.exit(), so it also runs if the function stops part-way). It finds the
# files in data_raw/ that are new, or whose size or modification time has
# changed since data_raw/CHECKSUMS.csv was last written, and for each:
#   1. appends a row to data_raw/DOWNLOAD_LOG.csv: date and time, the download
#      step (`source`), the address it came from (`url`, if given), the file,
#      its size and its SHA-256 checksum;
#   2. adds or updates its row in data_raw/CHECKSUMS.csv, so that the checksum
#      list keeps describing the raw data after an intended download.
# A raw file that changes WITHOUT a download step is therefore still caught by
# preflight_check.R. Files that
# are records rather than data (see make_checksums.R) are skipped.
record_downloads <- function(source, url = NA_character_) {
  raw  <- paths$data_raw
  ck_f <- file.path(raw, "CHECKSUMS.csv")
  lg_f <- file.path(raw, "DOWNLOAD_LOG.csv")
  not_data <- c("CHECKSUMS.csv", "DOWNLOAD_LOG.csv", "RETRIEVAL_DATES.csv", "DATA-DICTIONARY.md")
  files <- list.files(raw, recursive = TRUE, all.files = TRUE)
  files <- files[!files %in% not_data & basename(files) != ".DS_Store"]
  ck <- if (file.exists(ck_f)) utils::read.csv(ck_f, stringsAsFactors = FALSE) else
    data.frame(file = character(0), bytes = numeric(0), sha256 = character(0))
  full  <- file.path(raw, files)
  since <- if (file.exists(ck_f)) file.mtime(ck_f) else as.POSIXct(0, origin = "1970-01-01")
  known <- match(files, ck$file)
  todo  <- is.na(known) | file.size(full) != ck$bytes[known] | file.mtime(full) > since
  if (!any(todo)) return(invisible(0L))
  new <- data.frame(file = files[todo], bytes = file.size(full[todo]),
                    sha256 = vapply(full[todo], digest::digest, character(1),
                                    algo = "sha256", file = TRUE, USE.NAMES = FALSE),
                    stringsAsFactors = FALSE)
  # A file whose content is unchanged (same checksum) is not a download.
  same <- new$file %in% ck$file & new$sha256 == ck$sha256[match(new$file, ck$file)]
  new <- new[!same, , drop = FALSE]
  if (nrow(new)) {
    log_rows <- data.frame(downloaded = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                           source = source, url = url, new, stringsAsFactors = FALSE)
    utils::write.table(log_rows, lg_f, sep = ",", row.names = FALSE, qmethod = "double",
                       col.names = !file.exists(lg_f), append = file.exists(lg_f))
  }
  ck <- rbind(ck[!ck$file %in% new$file, ], new)
  utils::write.csv(ck[order(ck$file), ], ck_f, row.names = FALSE)
  invisible(nrow(new))
}
