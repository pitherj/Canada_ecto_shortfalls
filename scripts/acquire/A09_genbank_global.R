# =============================================================================
# A09_genbank_global.R  —  Acquire: worldwide GenBank host metadata per genus
# =============================================================================
# PURPOSE
#   Defines acquire_genbank_global(), used by the global part of the Eltonian
#   analysis. Sourcing this file runs nothing.
#
#   For each EcM genus not yet covered by the snapshot, it searches GenBank
#   worldwide (no country filter) for the genus's fungal ITS records and
#   retrieves their host and isolation-source metadata. New rows are appended
#   to data_raw/snapshots/genbank_global_ecm_meta.csv (cached rows keep their
#   exact bytes and retrieval date), and every genus asked about is recorded
#   in genbank_global_ecm_genera_queried.csv. Both files are then set back to
#   read-only. The genera come from the EcM dataset, which is why this is a
#   function called from the analysis rather than a step run first.
#
#   With every genus already covered (the archived state), it is not called.
#   Otherwise it downloads only if downloads are switched on
#   (ECM_ALLOW_DOWNLOADS=true); if not, the run stops and names the genera.
#
#   Returns the combined table (cached rows plus any new ones). This is the
#   download branch of Part B4 of the former 18_eltonian.R, unchanged.
# =============================================================================

acquire_genbank_global <- function(genera_to_query, genera_cached,
                                   gb_global_cached, global_gb_ckpt,
                                   global_gb_queried_ckpt) {
  # Log every raw file this step writes (record_downloads(), 00_helpers.R; audit F3).
  on.exit(record_downloads("A09 GenBank global records (NCBI)", NA_character_), add = TRUE)
  if (!is.null(gb_global_cached))
    message("Part B4: global GenBank cache covers ", length(genera_cached),
            " genera; ", length(genera_to_query),
            " EcM genera are missing and will be queried and appended (",
            paste(genera_to_query, collapse = ", "), ").")

  stop_if_offline(paste0("worldwide GenBank host metadata for ",
                         length(genera_to_query), " EcM genera (e.g. ",
                         genera_to_query[1], ")"),
                  c(global_gb_ckpt, global_gb_queried_ckpt), "NCBI GenBank (Entrez)")
  if (Sys.getenv("ENTREZ_KEY") == "")
    warning("ENTREZ_KEY not set in .Renviron — the GenBank global step will be ",
            "rate-limited. Set ENTREZ_KEY for faster fetching.", call. = FALSE)

  # Helper: query one genus globally, return host_taxon metadata
  query_genus_globally <- function(genus_name) {
    search_term <- paste0(
      '"', genus_name, '"[Organism]',
      ' AND ("internal transcribed spacer"[All Fields] OR "ITS"[All Fields])',
      ' AND "Fungi"[Organism]'
    )
    tryCatch({
      search <- rentrez::entrez_search(
        db          = "nuccore",
        term        = search_term,
        retmax      = 0L,
        use_history = TRUE
      )
      # A genus with no GenBank records at all is a legitimate, successful
      # result -- some EcM genera in the dataset are taxonomic synonyms with
      # nothing deposited under that name. Return an EMPTY TABLE, not NULL:
      # NULL is reserved for "the query failed", and the completeness guard
      # below must be able to tell the two apart.
      if (search$count == 0L) return(tibble::tibble())

      # Retrieve metadata for ALL matching records (no per-genus cap). Pagination
      # goes through the NCBI history server (web_history), which — unlike a
      # historyless retstart search — has no ~10,000-record ceiling, so even the
      # most heavily sequenced genera are retrieved in full.
      batch_size <- 200L
      starts     <- seq(0L, search$count - 1L, by = batch_size)
      meta_list  <- vector("list", length(starts))

      n_failed_pages <- 0L
      for (k in seq_along(starts)) {
        # Retry rather than skip: a transient NCBI failure would otherwise drop
        # up to 200 global host-association records for this genus, and the
        # result is checkpointed, so the loss would be permanent.
        summ <- fetch_with_retry(
          function() rentrez::entrez_summary(
            db          = "nuccore",
            web_history = search$web_history,
            retstart    = starts[k],
            retmax      = batch_size
          ),
          what = sprintf("GenBank global summary for '%s'", genus_name),
          batch_i = k, n_batches = length(starts)
        )
        if (is.null(summ)) n_failed_pages <- n_failed_pages + 1L
        if (!is.null(summ)) {
          if (inherits(summ, "esummary")) summ <- list(summ)
          meta_list[[k]] <- dplyr::bind_rows(lapply(summ, function(s) {
            subtype <- strsplit(if (!is.null(s$subtype)) s$subtype else "", "\\|")[[1L]]
            subname <- strsplit(if (!is.null(s$subname)) s$subname else "", "\\|")[[1L]]
            get_sub <- function(key) {
              idx <- which(subtype == key)
              if (length(idx) > 0L) subname[idx[1L]] else NA_character_
            }
            tibble::tibble(
              genus_queried   = genus_name,
              accession       = s$caption,
              organism        = s$organism,
              country_gb      = get_sub("country"),
              host_gb         = get_sub("host"),
              isolation_src   = get_sub("isolation_source")
            )
          }))
        }
        Sys.sleep(0.15)
      }
      # A page lost after all retries means this genus's global host
      # associations are incomplete. Surface it to the caller rather than
      # returning a quietly short table.
      assert_fetch_complete(
        n_returned       = length(starts) - n_failed_pages,
        n_requested      = length(starts),
        n_failed_batches = n_failed_pages,
        what = sprintf("GenBank global query for genus '%s' (counted in pages)",
                       genus_name)
      )
      dplyr::bind_rows(meta_list)
    }, error = function(e) {
      warning(sprintf("  Genus '%s' query failed: %s", genus_name, conditionMessage(e)))
      NULL
    })
  }

  # ---- Fetch only the genera the cache does not already cover ---------------
  # `genera_to_query` is set by the staleness check above: on a first build it
  # is every EcM genus; on a top-up it is only those missing from the cache.
  # Genera already cached are NOT re-queried, so their retrieval date is
  # preserved and the cache does not silently become a mixture of dates.
  genus_results <- vector("list", length(genera_to_query))
  n_failed_genera <- 0L
  for (i in seq_along(genera_to_query)) {
    res <- query_genus_globally(genera_to_query[i])
    if (is.null(res)) {
      n_failed_genera <- n_failed_genera + 1L
    } else if (nrow(res) == 0L) {
      message("  '", genera_to_query[i], "': no GenBank records worldwide ",
              "(genus queried successfully, nothing deposited under this name).")
    }
    # Single-bracket assignment with list(): `genus_results[[i]] <- NULL` would
    # DELETE element i rather than store a NULL in it, silently shortening the
    # list and throwing the indices out of step for the rest of the loop.
    genus_results[i] <- list(res)
    Sys.sleep(0.5)
  }

  assert_fetch_complete(
    n_returned       = length(genera_to_query) - n_failed_genera,
    n_requested      = length(genera_to_query),
    n_failed_batches = n_failed_genera,
    what             = "GenBank global genus queries (counted in genera)"
  )

  new_rows <- dplyr::bind_rows(Filter(Negate(is.null), genus_results))

  if (nrow(new_rows) == 0L) {
    # Every queried genus returned nothing. Leave the cache file completely
    # alone -- there is nothing to add, and rewriting it would be pure risk.
    message("  no new records to append; cache file left untouched.")

  } else if (is.null(gb_global_cached)) {
    write_checkpoint_atomically(global_gb_ckpt,
                                function(tmp) readr::write_csv(new_rows, tmp))

  } else {
    # APPEND to a copy of the cache rather than rewriting it whole, so the rows
    # already there keep their exact original bytes. Re-serializing them is not
    # harmless: readr::read_csv trims leading whitespace from unquoted fields,
    # so a read/write round-trip silently edits values. Topping up is supposed to leave
    # cached records exactly as they were retrieved -- that includes their bytes.
    write_checkpoint_atomically(global_gb_ckpt, function(tmp) {
      # copy.mode = FALSE: the snapshot is read-only, and a copy keeping that
      # setting could not be appended to.
      if (!file.copy(global_gb_ckpt, tmp, overwrite = TRUE, copy.mode = FALSE))
        stop("Could not stage ", tmp, " for the global-GenBank top-up.",
             call. = FALSE)
      readr::write_csv(new_rows, tmp, append = TRUE)
    })
    message("  appended ", format(nrow(new_rows), big.mark = ","),
            " global records for ", length(genera_to_query), " genera.")
  }

  gb_global_meta <- dplyr::bind_rows(gb_global_cached, new_rows)

  # Record every genus now asked about, including any that returned nothing, so
  # the next run does not re-query them.
  write_checkpoint_atomically(
    global_gb_queried_ckpt,
    function(tmp) readr::write_csv(
      data.frame(genus = sort(union(genera_cached, genera_to_query))), tmp))

  # Both files are raw snapshots: set them back to read-only.
  Sys.chmod(c(global_gb_ckpt, global_gb_queried_ckpt), mode = "0444")
  gb_global_meta
}
