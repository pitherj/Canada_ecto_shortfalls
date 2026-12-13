# `scripts/` — Pipeline Overview

The analysis runs as an ordered sequence of R scripts in `analysis/`,
numbered in the order the manuscript presents the results. Every script
begins with `source(here::here("scripts", "00_setup.R"))`, which loads the
always-on packages, the `paths` list (`00_paths.R`), the shared helpers and
the offline setting (`00_helpers.R`), and, once it exists, the primary dataset
`emf`.

Scripts communicate only through files. Each is checkpoint-guarded, so
re-running skips any step whose output already exists. To recompute a step,
force it (see "Running" below) rather than deleting files by hand.

## Two kinds of script: getting the data, and analysing it

- **`acquire/`** holds every line of code that queries an external service
  (NCBI GenBank, GBIF, BIEN, NSR, GIFT, VASCAN, biendata.org, BioTIME, the federal
  ecoregion server, GADM, Natural Earth). These files only define functions;
  sourcing one runs nothing.
- **`analysis/`** never contacts the internet itself. When a step needs raw
  data, it calls the matching `acquire/` function at that point. This is
  necessary because several queries need a list the analysis has just built
  (for example, BIEN is asked about the host species that `06` selects).

**Downloads are off by default** (`ECM_ALLOW_DOWNLOADS`, in `00_helpers.R`).
With downloads off, an `acquire/` function only checks that its raw files are
present and complete; if one is missing, the run stops with a message naming
the file and where it comes from. Nothing is downloaded and nothing is written
into `data_raw/`. The files in `data_raw/` (including `data_raw/snapshots/`)
are the data of record.

| File | Fetches | Called by |
|---|---|---|
| `acquire/A01_spatial.R` | GADM boundaries, Canadian ecoregions, Natural Earth | `01` |
| `acquire/A02_genbank_canada.R` | Canadian GenBank ITS records (search, sequences, metadata) | `03` |
| `acquire/A03_fungalroot.R` | FungalRoot archive; GBIF name-backbone matches | `05` |
| `acquire/A04_native_hosts.R` | BIEN plant list + NSR native status; VASCAN accepted names (CC0 copy on GBIF); BIEN and GIFT growth forms | `06` |
| `acquire/A05_bien2_ranges.R` | BIEN2 modelled host ranges | `07` |
| `acquire/A06_gbif_specimens.R` | GBIF specimen download | `10` |
| `acquire/A07_biotime.R` | BioTIME data and metadata | `16` |
| `acquire/A08_genome_its.R` | Same-strain GenBank ITS for MycoCosm genomes | `18` |
| `acquire/A09_genbank_global.R` | Worldwide GenBank host metadata per EcM genus | `22` |
| `acquire/A10_genbank_genus_queries.R` | GenBank ITS records of Table S4 candidate genera | `10` |
| `acquire/A11_mycocosm_catalog.R` | MycoCosm fungal genome catalogue (JGI) | `17` (and `18` if run alone) |

**Checks that are made rather than trusted.** For most steps "the file exists"
means "the step is done". These are stricter, because a file built from a
batched download, or keyed to the EcM dataset, can exist and still be wrong:

| Where | What is checked | If the check fails |
|---|---|---|
| `acquire/A02` (called by `03`) | Sequence and metadata snapshots account for every UID in the frozen search list | Missing records are fetched and appended (downloads on) or the run stops (downloads off) |
| `06_native_host_list.R` | Whether the NSR and BIEN snapshots record which species were queried | Older files without that record are used, with a warning |
| `22_eltonian_global.R` (B2) | Whether the cached global SH subset still matches the EcM dataset's SH codes | Rebuilt from the GlobalFungi matrix (local, so rebuilding is safe) |
| `22_eltonian_global.R` (B4) | Whether the global GenBank snapshot covers every EcM genus | Uncovered genera are queried and appended by `acquire/A09` (downloads on) or the run stops |

A batch that fails every retry stops the script rather than being skipped, and
no snapshot is written until its check has passed.

## Running

All commands are run from the project root.

| Command | What it does |
|---|---|
| `Rscript scripts/preflight_check.R` | Checks R and package versions, ITSx/hmmscan/vsearch/awk, every raw input, disk space; ends `READY` or `NOT READY` |
| `Rscript scripts/run_all.R` | Runs every step in `analysis/` in order, then the two checks in `diagnostics/`, downloads off; writes `data_derived/run_log.csv` |
| `Rscript scripts/run_acquire.R` | The same run with downloads on (re-acquisition; results will differ from the published ones) |
| `Rscript scripts/99_verify_reproducibility.R baseline` / `verify` | Fingerprints every output and compares a rerun with the baseline in `repro/` |
| `Rscript scripts/render_all.R` | Renders the manuscript, SM1, SM2 and SM3 and checks them for missing values |
| `Rscript scripts/build_borealis_staging.R` | Copies the files that go to Borealis into `../ECM_borealis_staging/`, in the project's folder layout (macOS); stops if that folder already exists |

Settings for `run_all.R` (environment variables):

- `ECM_SKIP_HEAVY=true` skips the two steps that scan the ~13 GB GlobalFungi
  matrix (`14_wallacean_density_map.R`, `15_wallacean_global_comparator.R`).
- `ECM_STOP_ON_ERROR=false` logs a failing step and carries on.
- `ECM_FORCE="10,13"` recomputes the named steps (by number or file name).
  Every analysis script lists the files it writes in `OUTPUTS` at its top;
  for a forced step those files are deleted just before it runs. Later steps
  reuse their existing outputs unless they are forced too. Forcing `03` or
  `22` repeats their slowest work.

## How the documents get their numbers

The manuscript, SM1, SM2 and SM3 compute nothing. Each script that computes a
number they print writes it to `data_derived/values/<topic>_values.csv`
(columns `key`, `label`, `value`), and each table to `data_derived/tables/`
(see `write_values()` and `write_table()` in `00_helpers.R`). The documents
read them through `manuscript/_values.R`, by key; a missing file or key stops
the render. Because these are ordinary output files,
`99_verify_reproducibility.R` checks every printed number.

## External requirements

| Requirement | Needed by | Notes |
|---|---|---|
| `ITSx` (≥ 1.1; developed under v1.1.3) | `03`, `10`, `18` | Extracts the ITS2 sub-region; stops with an install hint if not on `PATH` |
| `HMMER` (3.x) | `03`, `10`, `18` | ITSx's backend |
| `vsearch` (≥ 2.x) | `03`, `10`, `18` | SH assignment against the pinned UNITE build |
| `awk` | `02`, `14`, `15`; `13` and `22` through `read_big_tsv_subset()` in `00_helpers.R` | Column/row subsetting of the multi-gigabyte GlobalFungi matrices |
| Internet, `ENTREZ_KEY` | `acquire/A02`, `A08`, `A09`, `A10` | Only with downloads on |
| Internet, GBIF credentials | `acquire/A03`, `A06` | Only with downloads on, and only if the archived zips are absent |
| Internet (biendata.org; BIEN, NSR, GIFT, VASCAN) | `acquire/A04`, `A05` | Only with downloads on |

## Script sequence (`analysis/`)

| # | Script | Purpose | Manuscript items |
|---|---|---|---|
| 01 | `01_spatial_layers.R` | Canada boundary (simplified at 1 km), ecoregions, ecozone names, lakes | every map; the "inside Canada" test |
| 02 | `02_globalfungi_canada.R` | Canadian GlobalFungi records; sample-type tallies | dataset; Methods |
| 03 | `03_genbank_sh_assignment.R` | ITS2 extraction (ITSx) and UNITE SH assignment (vsearch, 98.5%) of the Canadian GenBank records | dataset |
| 04 | `04_combine_ecm_dataset.R` | Combine sources; GenBank location rule; EcM genus and family rules | primary dataset; SM1 |
| 05 | `05_fungalroot_hosts.R` | EcM-demonstrated plant species (species route) and EcM genera (genus route) | host list input |
| 06 | `06_native_host_list.R` | Native Canadian EcM host list, with growth forms | Eltonian denominator |
| 07 | `07_host_range_rasters.R` | BIEN2 host ranges rasterized: richness and per-species stack | Figure 4 inputs |
| 10 | `10_linnean.R` | Taxonomic accounting, GBIF specimens, Table S4 by sequence match | Table S4, in-text Linnean |
| 11 | `11_linnean_dark_diversity_map.R` | Dark (undescribed) EcM taxa map | Figure S1 |
| 12 | `12_linnean_depth_discard.R` | Sequencing depth discarded by EcM filtering | Figure S3 |
| 13 | `13_wallacean.R` | Occurrence and occupancy; Tables 2 and 3 | Tables 2, 3; Figure 2 |
| 14 | `14_wallacean_density_map.R` | Worldwide GlobalFungi EcM sampling density | Figure S2 |
| 15 | `15_wallacean_global_comparator.R` | GlobalFungi-wide comparator metrics; Table 1 | Table 1 |
| 16 | `16_prestonian.R` | Temporal coverage against BioTIME | in-text Prestonian |
| 17 | `17_darwinian_name_match.R` | Genome availability (MycoCosm) by species name | in-text Darwinian |
| 18 | `18_darwinian_sequence_match.R` | Genome availability per SH, by sequence | in-text Darwinian |
| 19 | `19_raunkiaeran.R` | Trait coverage (FungalTraits) | Table 4 |
| 20 | `20_hutchinsonian.R` | Climate-space and ecozone coverage | Figures 3, S4; Table S1 |
| 21 | `21_eltonian_canada.R` | Host names and Canadian host–fungus interactions (root-derived evidence) | Tables S2, S3; in-text Eltonian |
| 22 | `22_eltonian_global.R` | Global host associations; `eltonian_summary.csv` | in-text Eltonian |
| 23 | `23_eltonian_host_maps.R` | Host-coverage rasters and bivariate map | Figure 4 |
| 24 | `24_eltonian_geographic_possibility.R` | Sensitivity of the Eltonian matrix denominator to geographic possibility | in-text Eltonian; SM1 |
| 25 | `25_sampling_maps.R` | Whole-Canada sampling maps | Figures 1, S5 |
| 26 | `26_sensitivity_read_threshold.R` | Core numbers recomputed at stricter read-count thresholds | Table S5 |
| — | `diagnostics/genbank_location_summary.R` | What the GenBank location rule kept and dropped | SM1 text |
| — | `diagnostics/its1_exclusion_check.R` | What ITS1-only GlobalFungi samples would add | SM1 text |

The numbers jump from 07 to 10 so that the shortfall analyses start at 10.
Each script's header lists its inputs, outputs and when to re-run it.

## Cross-step dependencies to note

- `05 → 06 → 07`: the host list must exist before its BIEN2 ranges are
  checked and rasterized.
- `13` writes Table 2 from `10`'s summary; `15` writes Table 1 using `13`'s
  location counts.
- `21` saves the objects `22` and `23` need in
  `data_derived/checkpoints/eltonian_canada_objects.rds`; re-run `22` and
  `23` whenever `21` changes.
- `24` stops unless its recomputed denominator reproduces `22`'s
  `eltonian_summary.csv` exactly, so it runs after `22`.
- `25` reads the GBIF specimen tables written by `10`, including the subset
  confirmed by the Table S4 sequence check, which is why the Figure 1 script
  runs last rather than first.
- `14` and `15` scan the ~13 GB matrix; run them deliberately.

## Conventions

- **Paths**: always via the `paths` list in `00_paths.R` — no absolute or
  relative paths in analysis code.
- **Figure 5 grey-background variants**: Figure 5 (`Figure-05_shortfalls_summary.png`)
  is a hand-assembled schematic composite built from panels of Figures 1, 3,
  4, S1 and S4 on a light-grey (`fig5_grey_bg`, `#F2F2F2`) backdrop. Scripts
  `11`, `20`, `23` and `25` therefore each save a second, `_grey` copy of
  their figure(s), used only when assembling Figure 5. Both go to `figures/`.
- **Namespacing**: package functions are called explicitly (`dplyr::filter()`,
  `sf::st_read()`, …); only `here`, `dplyr`, `tidyr`, `readr`, `ggplot2` are
  attached in `00_setup.R`.
- **Coordinate systems**: WGS84 (`crs_wgs84`) for coordinate operations, Canada
  Albers (`crs_albers`) for mapping.
