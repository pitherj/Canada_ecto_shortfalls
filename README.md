# Background

This repo houses the reproducible analysis pipeline and manuscript sources for *An assessment of biodiversity data shortfalls for ectomycorrhizal fungi in Canada*.

**Manuscript authors**: Isaac Eckert, Justine Karst, Monika S. Fischer, Stephanie N. Kivlin, Clara Qin, Brontë R. Shelton, Diego A. Yusta Belsham, and Jason Pither

**Acknowledgements**: This manuscript is the product of a working group that was generously supported by the [Canadian Institute for Ecology and Evolution](https://www.ciee-icee.ca).  Additional funding acknowledgements are provided in the manuscript. 

**Script authors**: Jason Pither, with assistance from Claude (Sonnet 5.0 and 5.5, and Opus 4.8 and 5.5)

**Citation**: A preprint of this manuscript is available on EcoEvoRxiv: [https://ecoevorxiv.org/repository/view/14029/](https://ecoevorxiv.org/repository/view/14029/). The data and code archive on Borealis has the DOI [https://doi.org/10.5683/SP4/7OCIB2](https://doi.org/10.5683/SP4/7OCIB2) (reserved; it resolves once the deposit is published). 

**Contacts**:
- Jason Pither — jason.pither@ubc.ca | ORCID: https://orcid.org/0000-0002-7490-6839 | Irving K. Barber Faculty of Science, The University of British Columbia, Kelowna, BC, Canada

The pipeline quantifies the seven Hortal et al. (2015) biodiversity shortfalls
(Linnean, Wallacean, Prestonian, Darwinian, Raunkiæran, Hutchinsonian, Eltonian)
for ectomycorrhizal (EcM) fungi in Canada, using publicly accessible sequence
data from **GlobalFungi v5** and **NCBI GenBank**, cross-referenced with UNITE,
FungalTraits, FungalRoot, BIEN/BIEN2, MycoCosm, BioTIME, WorldClim, and the van
Galen et al. (2025) dark-taxa dataset.

## Quick start

**NOTE**: This repo holds the code, its documentation and the
reproducibility baseline. It does not hold the raw inputs (~18 GB), the
derived data (~1.4 GB) or the figures; those live in the Borealis archive (see
Archiving below).

There are three ways to use this project. All commands are run in a terminal,
from the project root (the folder containing `ECM_manuscript.Rproj`). Before
any of them, install the R packages once: in R, run `renv::restore()`.

### Route 1 — Render the documents from the archived outputs (minutes)

Prerequisites: `data_derived/` and `figures/` (both from the archive); Quarto, and
a LaTeX installation for the PDF (`quarto install tinytex`).

1. `Rscript scripts/render_all.R` — renders the manuscript, SM1, SM2 and SM3 into
   `manuscript/_output/<document>/`. The documents compute nothing: every
   number is read from `data_derived/values/` and `data_derived/tables/`.
   Success: the last line reads "no missing values found"; a missing number
   stops the render with a message naming it.

### Route 2 — Re-run the analysis from the archived raw data (hours)

Prerequisites: `data_raw/` from the archive (including `data_raw/snapshots/`),
and the external programs listed under Prerequisites. Downloads stay off, so
nothing is fetched from the internet and nothing is written into `data_raw/`.
This route is expected to reproduce the published results exactly.

1. `Rscript scripts/preflight_check.R` — checks R and package versions, the
   external programs, every raw input and free disk space. Success: it ends
   with `READY`.
2. `Rscript scripts/run_all.R` — runs every analysis step in order, then the
   two checks in `scripts/diagnostics/` (about 4.7 hours on an 11-core Mac,
   most of it in `03_genbank_sh_assignment.R`). Success: every row
   of `data_derived/run_log.csv` has status `ok`.
3. `Rscript scripts/99_verify_reproducibility.R verify` — compares the new
   outputs with the reference baseline in `repro/`. Success: `PASS`.
4. Then Route 1 to render the documents.

### Route 3 — Re-acquire the data from the live services (not expected to match)

Prerequisites: internet access, API keys in `~/.Renviron` (see API keys
below), and a writable `data_raw/`. The live services (GenBank, BIEN, NSR,
GIFT, GBIF, VASCAN) change over time and have no versioned releases, so the results
will differ from the published ones. Use this only to build a new dataset.

1. Delete (or move away) the raw files you want fetched again.
2. `Rscript scripts/run_acquire.R` — the same run as Route 2, with downloads
   switched on: each missing raw file is fetched by the code in
   `scripts/acquire/` at the point the analysis needs it. Success: as Route 2,
   step 2.

To recompute particular steps after a code change, name them in `ECM_FORCE`
(for example `ECM_FORCE="10,13" Rscript scripts/run_all.R`); see
`scripts/README.md`.

### Pipeline workflow

All code that talks to the internet is in `scripts/acquire/`; each analysis
script calls the acquisition function it needs (some queries need a list the
analysis has just built). Scripts communicate only through files.

#### Phase 1 — Build the dataset and reference layers

```mermaid
flowchart TD
    R1["GlobalFungi v5\nmetadata + SH matrix"] --> S02["02_globalfungi_canada.R"]
    R2["GenBank snapshot\n(acquire/A02)"] --> S03["03_genbank_sh_assignment.R\nITSx + vsearch"]
    R3["UNITE FASTA\nSH reference"] --> S02
    R3 --> S03
    S01["01_spatial_layers.R\n(acquire/A01)"] --> S04
    S02 --> S04["04_combine_ecm_dataset.R\ncombine + EcM filter"]
    S03 --> S04
    R4["FungalTraits"] --> S04
    S04 --> EMF["emf_canada_em_only.csv\nprimary dataset"]
    R5["FungalRoot\n(acquire/A03)"] --> S05["05_fungalroot_hosts.R"] --> S06["06_native_host_list.R\n(acquire/A04: BIEN, NSR, GIFT)"]
    S06 --> HOST["ecm_native_canada_host_species.csv"]
    HOST --> S07["07_host_range_rasters.R\n(acquire/A05: BIEN2 ranges)"]
```

#### Phase 2 — The seven shortfalls, in manuscript order

```mermaid
flowchart LR
    EMF["emf_canada_em_only.csv"] --> L["10 Linnean (acquire/A06, A10)\n11 dark diversity map\n12 depth discard"]
    EMF --> W["13 Wallacean\n14 global density map\n15 global comparator"]
    EMF --> P["16 Prestonian (acquire/A07)"]
    EMF --> D["17 Darwinian, by name\n18 Darwinian, by sequence (acquire/A08)"]
    EMF --> R["19 Raunkiaeran"]
    EMF --> H["20 Hutchinsonian"]
    EMF --> E["21 Eltonian, Canada\n22 Eltonian, global (acquire/A09)\n23 host maps\n24 geographic possibility"]
    HOST["host list (06)\nhost rasters (07)"] --> E
    L --> M["25 sampling maps\nFigures 1, S5"]
    EMF --> T["26 read-threshold sensitivity\nTable S5"]
    L & W & P & D & R & H & E & M & T --> V["data_derived/values/\ndata_derived/tables/"]
    V --> DOCS["manuscript, SM1, SM2, SM3\n(render_all.R)"]
```

## Prerequisites

### Software

- **R** (developed under v4.5.2).
- **[Quarto](https://quarto.org)** — only needed to render the manuscript or
  Supplemental Materials documents; not required to run the `scripts/` pipeline.
- **`ITSx`** (≥ 1.1; developed under v1.1.3) — required by `03_genbank_sh_assignment.R`, `10_linnean.R` and `18_darwinian_sequence_match.R` to detect and extract the
  ITS1/ITS2 sub-regions from GenBank sequences. Download from
  <https://microbiology.se/software/itsx/> and put the `ITSx` script *and its
  bundled HMM-profile directory* on `PATH`.
- **`HMMER`** (3.x) — ITSx's backend; ITSx will not run without it.
  `brew install hmmer` (macOS) / `sudo apt install hmmer` (Ubuntu).
- **`vsearch`** (≥ 2.x) — required by `03_genbank_sh_assignment.R`, `10_linnean.R` and `18_darwinian_sequence_match.R` for SH assignment.
  `brew install vsearch` (macOS) / `sudo apt install vsearch` (Ubuntu).
- **`awk`, `grep` and `wc`** (standard command-line tools) — `awk` is used by a
  shared helper in `00_helpers.R` and by `02_globalfungi_canada.R`,
  `13_wallacean.R`, `14_wallacean_density_map.R`,
  `15_wallacean_global_comparator.R` and `22_eltonian_global.R` to read parts of
  the multi-gigabyte GlobalFungi matrices without loading them into R;
  `02_globalfungi_canada.R` also calls `grep` and `wc`. All three are standard on
  macOS and Linux.

### Platform support

- **Tested on:** macOS on Apple silicon (`aarch64-apple-darwin20`), R 4.5.2. Every
  reported result was produced there.
- **Linux:** expected to work (the command-line tools above are standard), but
  not yet tested.
- **Windows:** the pipeline needs `awk`, `grep` and `wc`, so run it inside the
  [Windows Subsystem for Linux](https://learn.microsoft.com/windows/wsl/) (WSL),
  with R, ITSx, HMMER and vsearch installed there. It has not been tested on
  Windows.

### R packages (managed with `renv`)

R package dependencies are managed with [`renv`](https://rstudio.github.io/renv/),
which records exact package versions in `renv.lock` for a reproducible library.

**Restoring the library** (`renv.lock` is included in the project):

```r
install.packages("renv")   # if not already installed
renv::restore()
```

The same `renv::restore()` command works on macOS, Linux, and Windows. Packages
with compiled code may need a compiler toolchain:

> **macOS**: Xcode command line tools (`xcode-select --install`).
> **Windows**: matching [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
> for your R version.

The packages the pipeline uses (exact versions are in `renv.lock`):

```r
# core:        here, dplyr, tidyr, readr, purrr, tibble
# spatial:     sf, terra, tidyterra, geodata, rnaturalearth, foreign
# figures:     ggplot2, patchwork, scales, colorspace
# acquisition: rentrez, rgbif, BIEN, NSR, GIFT, httr, readxl
# misc:        data.table, digest, jsonlite, withr
# rendering:   knitr (manuscript/supplements only)
```

### API keys

Some acquisition steps call external services. Store keys in `~/.Renviron`
(which must be git-ignored, never committed).

| Key | Service | How to obtain | Needed for |
|---|---|---|---|
| `ENTREZ_KEY` | NCBI / Entrez | register at ncbi.nlm.nih.gov | Route 3 only: `acquire/A02`, `A08`, `A09`, `A10` (recommended; raises the rate limit) |
| `GBIF_USER`, `GBIF_PWD`, `GBIF_EMAIL` | GBIF downloads | register at gbif.org | Route 3 only: `acquire/A03`, `A06` — **only** if the archived GBIF ZIPs in `data_raw/` are absent |

`acquire/A05_bien2_ranges.R` (biendata.org) and `acquire/A04_native_hosts.R` (BIEN,
NSR, GIFT) require internet access but no key (Route 3 only).

## Project structure

```
ECM_manuscript/
├── README.md                     # this file
├── ECM_manuscript.Rproj          # RStudio project root (anchors here::here())
├── renv.lock                     # renv: pinned package versions
├── renv/                         # renv: private project library + settings
├── scripts/
│   ├── 00_setup.R                # sourced by every script: packages, then 00_paths.R and 00_helpers.R
│   ├── 00_paths.R                # every file location, in one list (`paths`)
│   ├── 00_helpers.R              # shared rules and helpers; the offline setting; write_values()
│   ├── 00_environment.R          # records R, package and external-tool versions for each run
│   ├── acquire/                  # ALL code that queries an external service (A01–A10);
│   │                             #   functions only, called by the analysis scripts
│   ├── analysis/                 # the pipeline, numbered in manuscript order (01–26)
│   ├── run_all.R                 # runs analysis/ then diagnostics/, downloads OFF (Route 2)
│   ├── run_acquire.R             # the same run with downloads ON (Route 3)
│   ├── preflight_check.R         # checks everything is in place before a run
│   ├── make_checksums.R          # writes data_raw/CHECKSUMS.csv (a fingerprint of every raw file)
│   ├── render_all.R              # renders the manuscript, SM1, SM2 and SM3
│   ├── 99_verify_reproducibility.R  # fingerprints outputs; compares with repro/ baseline
│   ├── build_borealis_staging.R  # copies the Borealis deposit into ../ECM_borealis_staging/
│   ├── diagnostics/              # two checks reported in SM1, run last
│   └── README.md                 # per-script inputs, outputs, manuscript items
├── data_raw/                     # READ-ONLY external inputs — NOT in this repo
│   └── DATA-DICTIONARY.md        #   (the dictionary IS tracked: how to obtain each input)
├── data_derived/                 # pipeline outputs — NOT in this repo
│   ├── values/                   #   every number the documents print (key, label, value)
│   ├── tables/                   #   every table the documents print
│   └── DATA-DICTIONARY.md        #   (the dictionary IS tracked)
├── figures/                      # all figures — NOT in this repo (in the Borealis deposit)
├── repro/                        # reproducibility baseline (99_verify_reproducibility.R) —
│                                 #   baseline_*.csv and CHANGELOG.md are in this repo; logs and
│                                 #   reports are in the deposit
├── ARCHIVING.md                  # Borealis deposit plan (in the Borealis copy only; not on GitHub)
├── LICENSE                       # MIT licence for the code (this repository's licence)
├── LICENSE.txt                   # both licences: MIT (code), CC BY-NC 4.0 (data) (Borealis copy only)
└── manuscript/                   # manuscript + Supplemental Materials sources
                                  #   (kept locally; NOT tracked while under review)
    ├── manuscript.qmd
    ├── supplemental_SM1.qmd
    ├── supplemental_SM2.qmd
    ├── supplemental_SM3.qmd
    ├── _values.R                 # what the documents use to read values and tables
    ├── references.bib            # shared bibliography
    └── facets.csl                # FACETS citation style
```

What is deliberately **not** in this repo: `data_raw/` and `data_derived/`
contents (volume), and the high-resolution `.tif` figure versions required by
FACETS (~350 MB, regenerable). Both data directories keep their
`DATA-DICTIONARY.md` so every input and output stays documented without being
stored here.

## Key outputs

| Manuscript item | File | Produced by (`scripts/analysis/`) |
|---|---|---|
| Figure 1 | `figures/Figure-01_sampling_map.png` (+ grey variant, see below) | `25_sampling_maps.R` |
| Figure 2 | `figures/Figure-02_wallacean_occupancy.png` | `13_wallacean.R` |
| Figure 3 | `figures/Figure-03_climate_gap.png` (+ grey variant, see below) | `20_hutchinsonian.R` |
| Figure 4 | `figures/Figure-04_host_bivariate_map.png` (+ grey variant, see below) | `23_eltonian_host_maps.R` |
| Figure 5 | `figures/Figure-05_shortfalls_summary.png` — hand-assembled schematic, not scripted (see below) | manual |
| Figure S1 | `figures/Figure-S1_dark_diversity.png` (+ grey variant, see below) | `11_linnean_dark_diversity_map.R` |
| Figure S2 | `figures/Figure-S2_gf_sampling_density_world.png` | `14_wallacean_density_map.R` |
| Figure S3 | `figures/Figure-S3_depth_discard.png` | `12_linnean_depth_discard.R` |
| Figure S4 | `figures/Figure-S4_ecozone_sampling_map.png` (+ grey variant, see below) | `20_hutchinsonian.R` |
| Figure S5 | `figures/Figure-S5_gbif_specimens.png` (+ grey variant, see below) | `25_sampling_maps.R` |
| Tables 1–4 | `data_derived/tables/table_1.csv` … `table_4.csv` | 15, 13, 13, 19 |
| Tables S1–S4 | `data_derived/tables/table_s1.csv` … `table_s4.csv` | 20, 21, 21, 10 |
| Table S5 | `data_derived/tables/table_read_threshold.csv` | `26_sensitivity_read_threshold.R` |
| Every number in the text | `data_derived/values/<topic>_values.csv` | the script that computes it |

Figure 5 is a manually assembled schematic composite built from panels taken
from Figures 1, 3, 4, S1, and S4. To support that, scripts `11`, `20`,
`23`, and `25` each save a second, `_grey`-suffixed copy of their figure(s) on
a `#F2F2F2` background (e.g. `Figure-03_climate_gap_grey.png`), alongside the
normal white-background copy used in the manuscript/SI. `25_sampling_maps.R`
also saves a grey variant of Figure S5, but it is not used in Figure 5. Both
land in `figures/`; only the white versions are referenced by the manuscript and the
Supplemental Materials documents.

## Documentation

| Document | Contents |
|---|---|
| `scripts/README.md` | Pipeline order, per-script inputs/outputs, external tools |
| `data_raw/DATA-DICTIONARY.md` | Every raw input: source, DOI, filters, sizes |
| `data_derived/DATA-DICTIONARY.md` | Every generated file and its producing script |
| `manuscript/manuscript.qmd` | Manuscript source |
| `manuscript/supplemental_SM1.qmd` | SM1: detailed methods |
| `manuscript/supplemental_SM2.qmd` | SM2: decisions log (main decisions) |
| `manuscript/supplemental_SM3.qmd` | SM3: decisions log (minor decisions, technical settings, upstream decisions) |
| `scripts/99_verify_reproducibility.R` | Fingerprints outputs and verifies a rerun reproduces them |
| `ARCHIVING.md` | Borealis deposit plan: what is archived, licences, checklist (in the Borealis copy only; not on GitHub) |

The four `manuscript/` documents listed above are kept locally and are not tracked in
this repository while the manuscript is under review. The version submitted to
FACETS can be retrieved with `git show facets-submission-2026-07:FACETS/manuscript_FACETS_final.qmd`.

## Archiving

This GitHub repository is the working home for the code and manuscript
sources. The **Borealis** deposit (UBC's Dataverse instance) will be the citable
archive of record, with the DOI [https://doi.org/10.5683/SP4/7OCIB2](https://doi.org/10.5683/SP4/7OCIB2) (reserved; it resolves once the deposit is published).

| Component | GitHub | Borealis |
|---|---|---|
| `scripts/` | ✅ tracked | ✅ snapshot at submission |
| `manuscript/` sources | ❌ not tracked while the manuscript is under review (as-submitted version kept in git history, tag `facets-submission-2026-07`) | ✅ snapshot at submission |
| `figures/` (PNG, JPG and TIF, ~390 MB) | ❌ data products (CC BY-NC 4.0); regenerable | ✅ |
| `repro/` baseline (`baseline_*.csv`) and `CHANGELOG.md` | ✅ tracked | ✅ |
| `repro/` run logs and reports | ❌ data products (CC BY-NC 4.0) | ✅ |
| `data_derived/` (~1.4 GB) | ❌ volume | ✅ |
| `data_raw/` (~18 GB) | ❌ volume | ⚠️ selectively — see below |

The full plan, including the deposit structure and checklist, is in
`ARCHIVING.md`, which is included in the Borealis deposit but not on GitHub.

**Raw inputs are cited, not copied.** Most source datasets are published,
versioned and retrievable by DOI or a stable versioned URL, so the archive
records exactly how to obtain each one rather than duplicating it. Every entry
in `data_raw/DATA-DICTIONARY.md` carries the source, version and access date
needed to rebuild `data_raw/` from scratch.

Two categories are exceptions and **are** deposited, because citation alone
does not make them retrievable:

- **The GBIF occurrence download.** GBIF deletes download files six months
  after creation; the DOI then resolves to a record of the query, not the
  data. Re-running the query later returns a different result set.
- **Live-query results** from GenBank, GBIF's name backbone, BIEN, NSR,
  VASCAN and GIFT (`data_raw/snapshots/`, plus the GenBank results in
  `data_raw/mycocosm_its/` and `data_raw/genbank_genus_queries/`), and the
  MycoCosm genome catalogue (`data_raw/mycocosm/`). These services change over
  time with no versioned releases, so the exact result cannot be re-obtained.

## How to cite

> [Journal / year — TODO: update on acceptance.]

For the code and data archive, cite the Borealis deposit:
[https://doi.org/10.5683/SP4/7OCIB2](https://doi.org/10.5683/SP4/7OCIB2).

## Licence

Code and data are licensed separately, as they are different kinds of work:

| Component | Licence |
|---|---|
| **Code** — `scripts/`, `manuscript/` sources, documentation | [MIT](LICENSE) |
| **Data** — `data_derived/`, `figures/`, `repro/` (except `CHANGELOG.md`), and the raw inputs deposited in Borealis | [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) |

This GitHub repository holds the code and its documentation, so its licence
file, `LICENSE`, is MIT alone. The one exception is the reproducibility
baseline (`repro/baseline_*.csv`), kept here so that git records how the
reference values change; like the rest of `repro/`, it is CC BY-NC 4.0. The Borealis deposit holds both code and
data; its `LICENSE.txt` states both licences and lists the folders each one
covers.

The NonCommercial condition on the data is inherited from two inputs
(FungalRoot and our GBIF occurrence download, both CC BY-NC 4.0); products
derived from them cannot be released more permissively. CC0 is therefore not
available for this deposit. No input imposes a NoDerivatives or ShareAlike
term.

Per-source terms for all 20 inputs are tabulated in
`data_raw/DATA-DICTIONARY.md` > Licence summary. Two sources — GADM and
WorldClim — prohibit redistribution entirely, and four state no licence at all;
`ARCHIVING.md` (in the Borealis deposit) describes how the deposit handles
both cases.

## References

Hortal J et al. (2015) Seven shortfalls that beset large-scale knowledge of
biodiversity. *Annual Review of Ecology, Evolution, and Systematics* 46:
523–549.

Full dataset citations are listed in `data_raw/DATA-DICTIONARY.md` and the
References section of the manuscript and Supplemental Materials.
