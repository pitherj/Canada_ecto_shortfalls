# =============================================================================
# Diagnostic: what the GenBank location rule kept and dropped
# =============================================================================
# PURPOSE
#   04_combine_ecm_dataset.R keeps a GenBank record only if its own location
#   evidence places it in Canada (location field begins "Canada", or no field
#   and coordinates inside Canada). This check summarizes the result: records
#   kept and dropped by reason, the countries named by dropped records, the
#   kept records whose coordinates disagree with their "Canada" field, and the
#   EcM taxa that the dropped records alone would have contributed.
#
# INPUTS
#   paths$emf_combined      combined dataset after the rule (04)
#   paths$genbank_excluded  GenBank records dropped by the rule (04)
#   paths$fungaltraits      for the EcM definition (classify_ecm(), 00_helpers.R)
#   emf                     the EcM dataset (04)
#
# OUTPUTS (paths$out_diagnostics/)
#   genbank_location_summary.csv          metric, value
#   genbank_excluded_countries.csv        dropped records by country named
#   genbank_kept_coordinate_conflicts.csv kept records ("Canada" field) whose
#                                         coordinates fall outside Canada
#   paths$values_dir/diag_genbank_location_values.csv
#                                         the three "carried only by dropped
#                                         records" counts, read by SM1
#
# MANUSCRIPT ITEMS IT FEEDS
#   SM1, "Combining sources and spatial validation": the EcM taxa carried
#   only by dropped records.
#
# RE-RUN WHEN
#   04_combine_ecm_dataset.R is re-run.
#   Run from the project root:  Rscript scripts/diagnostics/genbank_location_summary.R
# =============================================================================

source(here::here("scripts", "00_setup.R"))

ct <- readr::cols(.default = "c")
kept <- readr::read_csv(paths$emf_combined, col_types = ct) |>
  dplyr::filter(source == "GenBank")
dropped <- readr::read_csv(paths$genbank_excluded, col_types = ct)

# EcM taxa that only the dropped records carry, by the same EcM definition as
# 04: the genus rule, then the family rule. The file of dropped records has no
# family column, so each record's family is looked up in the UNITE taxonomy, by
# its SH code or, for records resolved only to genus, by its genus.
unite_tax <- readr::read_csv(paths$unite_taxonomy, show_col_types = FALSE)
fam_by_sh    <- dplyr::distinct(unite_tax, sh_code, .keep_all = TRUE)
fam_by_genus <- dplyr::distinct(dplyr::filter(unite_tax, !is.na(genus)), genus, .keep_all = TRUE)
ref <- ecm_reference()
dropped_ecm <- dropped |>
  dplyr::mutate(family = dplyr::coalesce(
    fam_by_sh$family[match(sh_code, fam_by_sh$sh_code, incomparables = NA)],
    fam_by_genus$family[match(genus, fam_by_genus$genus, incomparables = NA)])) |>
  dplyr::mutate(ecm_basis = classify_ecm(genus, family, ref)) |>
  dplyr::filter(ecm_basis %in% c("genus", "family"))
is_named <- function(sp) !is.na(sp) & !grepl("_sp$", sp)
lost_sh      <- setdiff(unique(stats::na.omit(dropped_ecm$sh_code)), unique(emf$sh_code))
lost_species <- setdiff(unique(dropped_ecm$species[is_named(dropped_ecm$species)]),
                        unique(emf$species))
# Placeholder labels such as "Boletaceae_gen_Incertae_sedis" are not genera.
lost_genera  <- setdiff(unique(dropped_ecm$genus[has_genus_label(dropped_ecm$genus)]),
                        unique(stats::na.omit(emf$genus)))

conflicts <- kept |>
  dplyr::filter(location_evidence == "location field: Canada",
                coord_in_canada == "FALSE") |>
  dplyr::select(accession, organism, sh_code, genus, species, country_gb, lat_lon_gb)

by_reason <- dplyr::bind_rows(
  dplyr::count(kept, location_evidence) |> dplyr::mutate(status = "kept"),
  dplyr::count(dropped, location_evidence) |> dplyr::mutate(status = "dropped"))

summary_tbl <- tibble::tibble(
  metric = c(paste0("GenBank records ", by_reason$status, ": ", by_reason$location_evidence),
             "Kept records whose coordinates fall outside Canada (field says Canada)",
             "EcM SH codes carried only by dropped records",
             "EcM named species carried only by dropped records",
             "EcM genera carried only by dropped records"),
  value = c(by_reason$n, nrow(conflicts), length(lost_sh), length(lost_species),
            length(lost_genera)))

readr::write_csv(summary_tbl, file.path(paths$out_diagnostics, "genbank_location_summary.csv"))
dropped |>
  dplyr::filter(location_evidence == "location field: another country") |>
  dplyr::mutate(country = sub(":.*$", "", country_gb)) |>
  dplyr::count(country, sort = TRUE, name = "n_records") |>
  readr::write_csv(file.path(paths$out_diagnostics, "genbank_excluded_countries.csv"))
readr::write_csv(conflicts, file.path(paths$out_diagnostics, "genbank_kept_coordinate_conflicts.csv"))

# Values read by SM1 (key, label, value; see write_values() in 00_helpers.R).
write_values(tibble::tibble(
  key   = c("diag_gb_lost_sh", "diag_gb_lost_species", "diag_gb_lost_genera"),
  label = c("EcM SH codes carried only by dropped GenBank records",
            "EcM named species carried only by dropped GenBank records",
            "EcM genera carried only by dropped GenBank records"),
  value = as.character(c(length(lost_sh), length(lost_species), length(lost_genera)))),
  "diag_genbank_location")

print(summary_tbl, n = Inf)
