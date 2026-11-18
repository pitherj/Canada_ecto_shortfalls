# =============================================================================
# A10_genbank_genus_queries.R  —  Acquire: GenBank ITS records per candidate genus
# =============================================================================
# PURPOSE
#   Defines acquire_genus_queries(), used by analysis/10_linnean.R for
#   Table S4. Sourcing this file runs nothing.
#
#   For each Table S4 candidate genus not yet in the query log, it searches
#   GenBank for the genus's fungal ITS records (at most MAX_SEQS_PER_GENUS),
#   drops whole-genome records (longer than MAX_ITS_LENGTH, or WGS "master"
#   records), downloads the sequences and their location fields, checks every
#   requested sequence arrived, and appends them to the three files in
#   data_raw/genbank_genus_queries/ (the log row last). Genera already in the
#   log are not queried again. The candidate genera come from the analysis
#   (Step 6b of 10), which is why this is a function called from 10.
#
#   With every candidate genus already in the log (the archived state),
#   nothing is downloaded. A genus that is not would be downloaded only if
#   downloads are switched on (ECM_ALLOW_DOWNLOADS=true); otherwise the run
#   stops and names it.
#
#   Returns list(qlog, recs): the query log and the record table, including
#   any rows added. This is part of Step 6b of the former 09_linnean.R,
#   unchanged.
# =============================================================================

acquire_genus_queries <- function(candidate_genera, qlog, recs, log_path, rec_path,
                                  seq_path, MAX_SEQS_PER_GENUS, MAX_ITS_LENGTH) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R; audit F3).
  on.exit(record_downloads("A10 GenBank genus queries (NCBI)", NA_character_), add = TRUE)
  # gb_summaries(): accession, length, location field and coordinates for a
  # set of GenBank UIDs, in batches of 200.
  gb_summaries <- function(uids) {
    batches <- split(uids, ceiling(seq_along(uids) / 200))
    purrr::map_dfr(seq_along(batches), function(i) {
      sm <- fetch_with_retry(function() rentrez::entrez_summary(
              db = "nuccore", id = batches[[i]], always_return_list = TRUE),
            "GenBank summaries", i, length(batches))
      if (is.null(sm)) stop("GenBank summaries could not be downloaded; nothing saved.")
      Sys.sleep(0.15)
      purrr::map_dfr(batches[[i]], function(id) {
        r  <- sm[[id]]
        st <- strsplit(if (!is.null(r$subtype)) r$subtype else "", "|", fixed = TRUE)[[1]]
        sn <- strsplit(if (!is.null(r$subname)) r$subname else "", "|", fixed = TRUE)[[1]]
        field <- function(f) { j <- which(st == f); if (length(j) && j[1] <= length(sn)) sn[j[1]] else NA_character_ }
        tibble::tibble(uid = id, accession = r$accessionversion,
                       slen = as.character(r$slen),
                       country = field("country"), lat_lon = field("lat_lon"))
      })
    })
  }

  to_query <- setdiff(candidate_genera, qlog$genus)
  if (length(to_query) > 0L) {
    stop_if_offline(paste0("GenBank ITS records for ", length(to_query),
                           " Table S4 candidate genera (e.g. ", to_query[1], ")"),
                    c(log_path, rec_path, seq_path), "NCBI GenBank (Entrez)")
    if (Sys.getenv("ENTREZ_KEY") == "")
      stop("NCBI API key not found. Set ENTREZ_KEY in your .Renviron file.")
    rentrez::set_entrez_key(Sys.getenv("ENTREZ_KEY"))
    message("Table S4: downloading GenBank ITS records for ", length(to_query), " genera")
    seq_cache <- read_fasta_tbl(seq_path)
    for (g in to_query) {
      q <- paste0('"', g, '"[Organism] AND "Fungi"[Organism] ',
                  'AND ("internal transcribed spacer"[All Fields] OR "ITS"[All Fields])')
      res <- fetch_with_retry(function() rentrez::entrez_search(
               db = "nuccore", term = q, retmax = MAX_SEQS_PER_GENUS),
             paste("GenBank search for", g))
      if (is.null(res)) stop("GenBank search for ", g, " failed; nothing saved for it.")
      meta <- if (length(res$ids)) gb_summaries(res$ids) else
        tibble::tibble(uid = character(0), accession = character(0), slen = character(0),
                       country = character(0), lat_lon = character(0))
      # Drop whole-genome records (longer than MAX_ITS_LENGTH) and whole-genome
      # "master" records (accessions such as KJNK00000000.1), which are index
      # entries that carry no sequence of their own.
      meta <- dplyr::filter(meta, as.integer(slen) <= MAX_ITS_LENGTH,
                            !grepl("^[A-Z]{4,6}0{6,}\\.[0-9]+$", accession))
      if (nrow(meta) > 0L) {
        batches <- split(meta$accession, ceiling(seq_len(nrow(meta)) / 200))
        fasta <- character(0)
        for (i in seq_along(batches)) {
          f <- fetch_with_retry(function() rentrez::entrez_fetch(
                 db = "nuccore", id = batches[[i]], rettype = "fasta", retmode = "text"),
               paste("GenBank sequences for", g), i, length(batches))
          if (is.null(f)) stop("GenBank sequences for ", g, " could not be downloaded; nothing saved for it.")
          fasta <- c(fasta, f)
          Sys.sleep(0.15)
        }
        tmp <- tempfile(fileext = ".fasta")
        readr::write_lines(fasta, tmp)
        new_seqs <- read_fasta_tbl(tmp)
        got <- sub("\\s.*$", "", new_seqs$header)
        if (!all(meta$accession %in% got))
          stop("GenBank did not return every sequence for ", g, "; nothing saved for it.")
        seq_cache <- dplyr::bind_rows(seq_cache,
                                      new_seqs[!got %in% sub("\\s.*$", "", seq_cache$header), ])
      }
      # Save sequences and records first, the log row last: a genus counts as
      # downloaded only once all three are written.
      write_fasta_tbl(seq_cache, seq_path)
      recs <- dplyr::bind_rows(recs, dplyr::mutate(meta, genus = g))
      readr::write_csv(recs, rec_path, na = "")
      qlog <- dplyr::bind_rows(qlog, tibble::tibble(
        genus = g, query = q, query_translation = res$QueryTranslation,
        n_hits = as.character(res$count), n_downloaded = as.character(nrow(meta)),
        retrieved_on = as.character(Sys.Date())))
      readr::write_csv(qlog, log_path, na = "")
      Sys.sleep(0.3)
    }
  }
  list(qlog = qlog, recs = recs)
}
