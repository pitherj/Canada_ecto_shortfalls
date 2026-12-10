# =============================================================================
# A08_genome_its.R  —  Acquire: same-strain GenBank ITS for MycoCosm genomes
# =============================================================================
# PURPOSE
#   Defines the GenBank searches and downloads used by
#   analysis/18_darwinian_sequence_match.R. Sourcing this file runs nothing.
#   Must be sourced with local = TRUE from that script, because search_one()
#   uses its settings STRAIN_MIN_CHARS and MAX_HITS_PER_QUERY.
#
#   norm_strain(), strain_matches(), search_one()
#     Helpers: search GenBank for one genome's ITS record of the same strain,
#     and check the record's strain field really matches.
#   acquire_genome_its_links(to_search, lookup, lookup_path)
#     Runs search_one() for every genome not yet in the lookup table, appends
#     the rows and saves data_raw/mycocosm_its/mycocosm_its_lookup.csv.
#     Returns the updated lookup table.
#   acquire_genome_its_seqs(missing_acc, cache, seq_cache_path)
#     Downloads any ITS sequences not yet in the cache, checks every one
#     arrived, and saves data_raw/mycocosm_its/mycocosm_its_sequences.fasta.
#     Returns the updated cache.
#
#   With every current genome already in the lookup and every sequence in the
#   cache (the archived state), nothing is searched or downloaded. Otherwise
#   the two acquire_ functions download only if downloads are switched on
#   (ECM_ALLOW_DOWNLOADS=true); if not, the run stops and names what is
#   missing.
# =============================================================================

# ---- Small helper: normalize a strain code for comparison --------------------
# Strain codes are written inconsistently ("CBS 559.96", "CBS559.96",
# "cbs 559-96"). Accented letters are first converted to plain ones
# ("Přilba" -> "Prilba"; stringi's "Latin-ASCII" rule gives the same result on
# every computer), then lower-casing and removing everything except letters
# and digits makes these compare equal ("cbs55996").
#   keep_unknown = TRUE keeps "?" characters (see strain_matches()).
norm_strain <- function(x, keep_unknown = FALSE) {
  x <- tolower(stringi::stri_trans_general(x, "Latin-ASCII"))
  gsub(if (keep_unknown) "[^a-z0-9?]" else "[^a-z0-9]", "", x)
}

# ---- Small helper: does a strain code contain an unknown character? -----------
# The MycoCosm catalogue writes letters outside the basic English alphabet as
# "?" (acquire/A11), so "Přilba" arrives as "P?ilba", and an invisible
# character before a code arrives as "?" ("?CIRM-BRFM 1778").
has_unknown <- function(strain) grepl("?", strain, fixed = TRUE)

# ---- Small helper: does a GenBank record's strain field match? ---------------
# `fields` holds the record's strain, isolate, specimen_voucher and
# culture_collection values. A match is EITHER
#   (a) a field equal to the strain code after normalization, OR
#   (b) for codes of 5+ characters, a field that contains the code (or is
#       contained in it), e.g. "S238N" inside "S238N-H82".
# Rule (b) is not applied to short codes ("109" would match "1094"); the
# record's title is not searched.
#
# A code with unknown characters ("P?ilba") is compared as a pattern in which
# each "?" stands for one letter or digit, or for nothing (the invisible-
# character case): "P?ilba" matches "Prilba". Rule (a) then needs the whole
# field to fit the pattern; rule (b) needs the field to contain it.
strain_matches <- function(fields, strain) {
  s <- norm_strain(strain)
  f <- norm_strain(fields)
  f <- f[nzchar(f)]
  if (length(f) == 0L) return(FALSE)
  if (has_unknown(strain)) {
    pat <- gsub("?", "[a-z0-9]?", norm_strain(strain, keep_unknown = TRUE), fixed = TRUE)
    return(any(grepl(paste0("^", pat, "$"), f)) ||
             (nchar(s) >= 5L && any(grepl(pat, f))))
  }
  any(f == s) ||
    (nchar(s) >= 5L && any(grepl(s, f, fixed = TRUE) |
                             vapply(f, function(v) nchar(v) >= 5L &&
                                      grepl(v, s, fixed = TRUE), logical(1))))
}

# search_one(): runs the automatic search for one genome and returns one
# lookup row. `status` records the outcome:
#   matched          — a GenBank record with a matching strain field was found
#   no_strain_code   — the MycoCosm name carries no usable strain code
#   too_many_hits    — GenBank probably ignored the strain term (see settings),
#                      or, for a code with unknown characters, the species has
#                      more ITS records than the limit
#   no_verified_hit  — hits were found, but none had a matching strain field
search_one <- function(g) {
  row <- tibble::tibble(taxon_name = g$taxon_name, genus = g$genus,
                        epithet = g$epithet, strain = g$strain,
                        query = NA_character_, query_translation = NA_character_,
                        n_hits = NA_character_, its_accession = NA_character_,
                        its_length = NA_character_, status = NA_character_,
                        source = "auto", retrieved_on = as.character(Sys.Date()),
                        notes = NA_character_)

  if (is.na(g$strain) || nchar(norm_strain(g$strain)) < STRAIN_MIN_CHARS) {
    row$status <- "no_strain_code"
    return(row)
  }

  # Organism term: the binomial when there is a plain epithet, otherwise the
  # genus alone (for "sp.", "aff." and "cf." genomes, whose GenBank organism
  # name is unpredictable). The strain check in step 3 guards against the
  # broader search.
  plain_epithet <- !is.na(g$epithet) && grepl("^[a-z-]+$", g$epithet)
  organism <- if (plain_epithet) paste(g$genus, g$epithet) else g$genus
  # A strain code with unknown characters ("P?ilba") finds nothing in GenBank,
  # so for those the strain term is left out of the query and the strain is
  # checked only on the records returned (strain_matches()).
  strain_term <- if (has_unknown(g$strain)) "" else paste0(' AND "', g$strain, '"[All Fields]')
  q <- paste0('"', organism, '"[Organism]', strain_term,
              ' AND ("internal transcribed spacer"[All Fields] OR "ITS"[All Fields])')
  row$query <- q

  res <- fetch_with_retry(function() rentrez::entrez_search(
             db = "nuccore", term = q, retmax = MAX_HITS_PER_QUERY),
           paste("GenBank search for", g$taxon_name))
  if (is.null(res)) stop("GenBank search for ", g$taxon_name, " failed on every attempt; nothing saved.")
  Sys.sleep(0.15)  # stay under NCBI's request-rate limit
  row$query_translation <- res$QueryTranslation
  row$n_hits <- as.character(res$count)

  if (res$count == 0) {
    row$status <- "no_verified_hit"
    return(row)
  }
  if (res$count > MAX_HITS_PER_QUERY) {
    row$status <- "too_many_hits"
    return(row)
  }

  # Fetch summaries and read each record's length and strain-type fields.
  # Requested 100 records at a time, because GenBank refuses a request that
  # lists several hundred records at once.
  s <- list()
  for (b in split(res$ids, ceiling(seq_along(res$ids) / 100))) {
    sb <- fetch_with_retry(function() rentrez::entrez_summary(
             db = "nuccore", id = b, always_return_list = TRUE),
           paste("GenBank summaries for", g$taxon_name))
    if (is.null(sb)) stop("GenBank summaries for ", g$taxon_name, " failed on every attempt; nothing saved.")
    s <- c(s, sb)
    Sys.sleep(0.15)
  }
  cand <- purrr::map_dfr(res$ids, function(id) {
    rec <- s[[id]]
    if (is.null(rec)) stop("No GenBank summary returned for UID ", id)
    st <- strsplit(if (!is.null(rec$subtype)) rec$subtype else "", "|", fixed = TRUE)[[1]]
    sn <- strsplit(if (!is.null(rec$subname)) rec$subname else "", "|", fixed = TRUE)[[1]]
    keep <- st %in% c("strain", "isolate", "specimen_voucher", "culture_collection")
    keep <- keep & seq_along(st) <= length(sn)
    tibble::tibble(accession = rec$accessionversion,
                   length    = as.integer(rec$slen),
                   title     = rec$title,
                   ok        = strain_matches(sn[keep], g$strain))
  })

  # Rank the strain-verified records: records whose title says they include
  # ITS2 first (only ITS2 is used for SH assignment), then the longest; the
  # accession breaks any remaining tie, so the choice is the same on every run.
  cand <- cand |>
    dplyr::filter(ok, length <= MAX_ITS_LENGTH) |>
    dplyr::mutate(has_its2_title = grepl(
      "internal transcribed spacer 2|ITS2|internal transcribed spacer region",
      title, ignore.case = TRUE)) |>
    dplyr::arrange(dplyr::desc(has_its2_title), dplyr::desc(length), accession)

  if (nrow(cand) == 0L) {
    row$status <- "no_verified_hit"
    return(row)
  }
  row$its_accession <- cand$accession[1]
  row$its_length    <- as.character(cand$length[1])
  row$status        <- "matched"
  if (nrow(cand) > 1L) {
    row$notes <- paste0(nrow(cand), " strain-verified records; longest kept. Others: ",
                        paste(cand$accession[-1], collapse = "; "))
  }
  row
}

acquire_genome_its_links <- function(to_search, lookup, lookup_path) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R).
  on.exit(record_downloads("A08 genome ITS links (NCBI)", NA_character_), add = TRUE)
  stop_if_offline(paste0("GenBank ITS links for ", nrow(to_search),
                         " MycoCosm genomes (e.g. ", to_search$taxon_name[1], ")"),
                  lookup_path, "NCBI GenBank (Entrez)")
  if (Sys.getenv("ENTREZ_KEY") == "") {
    stop(nrow(to_search), " genome(s) are not yet in ", lookup_path,
         " and need a GenBank search, but no NCBI API key was found.\n",
         "  Set ENTREZ_KEY in your .Renviron file.")
  }
  rentrez::set_entrez_key(Sys.getenv("ENTREZ_KEY"))
  message("Step 2: searching GenBank for ", nrow(to_search), " new genome(s)...")
  new_rows <- purrr::map_dfr(seq_len(nrow(to_search)),
                             function(i) search_one(to_search[i, ]))
  lookup <- dplyr::bind_rows(lookup, new_rows) |>
    dplyr::arrange(taxon_name)
  # Written to a temporary file and moved into place only once complete, so a
  # failed run cannot leave a half-written lookup table behind.
  write_checkpoint_atomically(lookup_path,
                              function(tmp) readr::write_csv(lookup, tmp, na = ""))
  lookup
}

acquire_genome_its_seqs <- function(missing_acc, cache, seq_cache_path) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R).
  on.exit(record_downloads("A08 genome ITS sequences (NCBI)", NA_character_), add = TRUE)
  stop_if_offline(paste0(length(missing_acc), " genome ITS sequences (e.g. ",
                         missing_acc[1], ")"), seq_cache_path, "NCBI GenBank (Entrez)")
  if (Sys.getenv("ENTREZ_KEY") == "") stop("ENTREZ_KEY needed to download ITS sequences.")
  rentrez::set_entrez_key(Sys.getenv("ENTREZ_KEY"))
  fetched <- character(0)
  for (b in split(missing_acc, ceiling(seq_along(missing_acc) / 100))) {
    fetched <- c(fetched, rentrez::entrez_fetch(db = "nuccore", id = b,
                                                rettype = "fasta", retmode = "text"))
    Sys.sleep(0.15)
  }
  tmp <- tempfile(fileext = ".fasta")
  readr::write_lines(fetched, tmp)
  new_seqs <- read_fasta_tbl(tmp) |>
    dplyr::mutate(accession = sub("\\s.*$", "", header))
  still_missing <- setdiff(missing_acc, new_seqs$accession)
  if (length(still_missing) > 0L) {
    stop("GenBank did not return these ITS accessions: ",
         paste(still_missing, collapse = ", "), ". Re-run; nothing was saved.")
  }
  cache <- dplyr::bind_rows(cache, new_seqs)
  write_fasta_tbl(cache, seq_cache_path)
  message("Step 3: downloaded ", length(missing_acc), " ITS sequence(s).")
  cache
}
