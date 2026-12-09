# Archiving plan — Borealis deposit

The **Borealis** deposit (Borealis is the Canadian Dataverse repository) will be
the citable record of this project, with a DOI. The
[GitHub repository](https://github.com/pitherj/Canada_ecto_shortfalls) is the
working home for the code. The two are complementary: GitHub holds the code as
it develops, and Borealis holds a fixed copy of the code together with the data
it produced.

- **Collection:** UBC BLERF — <https://borealisdata.ca/dataverse/UBC_BLERF>
- **Status:** the dataset stays an unpublished draft until the revised
  manuscript is resubmitted, and is published at resubmission or as soon after
  as feasible.
- **One DOI** covers both the code and the data. The GitHub release is a second
  home for the code, not a second citable record.
- **Who deposits:** Jason Pither, with help from the UBC data librarian.
- **Planned size:** about 2.0 GB, against about 18 GB for the full project.
  Sizes in this file are decimal (1 GB = 1,000 MB), as in `README.md`.

---

## What goes where

| Component | Size | GitHub | Borealis | Why |
|---|---|---|---|---|
| `scripts/` | 0.7 MB | ✅ | ✅ | The Borealis copy fixes the analysis to a citable version |
| `manuscript/` sources | 0.7 MB | ❌ for now | ✅ | Not tracked in git while under review; see "Manuscript sources" below |
| `figures/` PNG and JPG | 38 MB | ✅ | ✅ | Needed to render the manuscript from a fresh copy |
| `figures/` TIFF | 352 MB | ❌ | ✅ | Journal deliverables; can be regenerated, and too large for git |
| `data_derived/` | 1.4 GB | ❌ | ✅ (one file excluded) | The analysis outputs: the substance of the deposit |
| `data_raw/` | 17.6 GB | ❌ | ⚠️ 194 MB of it | Most inputs are cited, not copied; see "Raw inputs" |
| `repro/` (git-tracked files) | 0.2 MB | ✅ | ✅ | The baseline and logs showing the code reproduces the data |
| The two `DATA-DICTIONARY.md` files | < 0.1 MB | ✅ | ✅ | Documentation travels with the data it describes |
| Project files (`renv.lock`, `renv/`, `.Rprofile`, `ECM_manuscript.Rproj`, `LICENSE`, `README.md`, `ARCHIVING.md`) | < 1 MB | ✅ | ✅ | Needed to restore the package versions and run the code |

**Manuscript sources** means the Quarto documents, `_values.R`,
`references.bib`, `facets.csl`, the three `reference*.docx` style templates,
`make_reference_docx.R` and `manuscript/README.md`. Rendered output
(`_output/`) and `manuscript.tex` (a by-product of rendering the PDF) are left
out.

**`repro/`**: only the files git tracks are deposited (baseline, latest
verification run logs, change log and the short reports). The untracked
working folders (`partB_2026-11/` and similar, about 77 MB) are records of the
revision process, not evidence of reproducibility.

---

## Raw inputs: cite, don't copy

Most source datasets are published, versioned, and retrievable by DOI or a
stable versioned address. Copying them would add storage without making them
any easier to obtain. The deposit therefore records how to get each one:
every entry in `data_raw/DATA-DICTIONARY.md` gives the source, version, access
date and licence, and `scripts/run_acquire.R` downloads them.

An input is deposited anyway if citing it does **not** let someone obtain the
same data again. Two tests:

1. **Does the download expire?** If the provider deletes the file and the DOI
   then points only to a description of the query, the data are gone.
2. **Is there no versioned release?** If re-running the query today gives a
   different answer, with no way to ask for the original, the copy we used is
   the only copy.

### Verdict for each input

| Input | Location in `data_raw/` | Size | Verdict | Reason |
|---|---|---|---|---|
| GBIF occurrence download (DOI 10.15468/dl.92rns5) | `gbif/` | 93 MB | **Deposit** | Test 1. GBIF's record gives an erase date of 6 September 2026, already past (checked 8 December 2026; the record still lists a download link, but GBIF may remove the file at any time). Re-running the query returns different records. |
| GenBank, BIEN, NSR, GIFT, VASCAN and GBIF-backbone query results | `snapshots/` | 95 MB | **Deposit** | Test 2. These services have no versioned releases. VASCAN's checklist is numbered (v37.17 was used), but GBIF's search answers only from the current version, so the original lookup cannot be repeated. |
| GenBank genus-level query results | `genbank_genus_queries/` | 4.5 MB | **Deposit** | Test 2 |
| MycoCosm ITS sequences and lookup (from GenBank) | `mycocosm_its/` | 0.3 MB | **Deposit** | Test 2 |
| MycoCosm genome list | `mycocosm/` | 0.3 MB | **Deposit** | Test 2. A live web list with no versions. |
| `CHECKSUMS.csv`, `DOWNLOAD_LOG.csv`, `RETRIEVAL_DATES.csv` | top level | 0.2 MB | **Deposit** | Record what was downloaded and when, and let a re-download be checked byte for byte. `06` also reads the VASCAN version and lookup date from `DOWNLOAD_LOG.csv` for SM1, so the documents cannot be rebuilt without it |
| UNITE (2024 release, DOI-versioned) | `UNITE/` | 73 MB | Cite | Versioned release |
| GlobalFungi v5 | `GlobalFungi/` | 13.3 GB | Cite | GlobalFungi keeps every earlier release available on its website, so v5 can be downloaded again. Very large; no licence stated |
| van Galen et al. (2025) code and data (figshare) | `van_Galen_et_al_dark_taxa_code_and_data/`, `van_Galen_per_sample/` | 2.4 GB | Cite | DOI-versioned figshare deposit |
| BioTIME 2.0 | `biotime/` | 168 MB | Cite | Versioned release |
| BIEN2 host ranges | `bien2_ranges/` | 38 MB | Cite | Static published archive |
| FungalRoot (paper supplement and GBIF dataset) | `fungalroot/` | 3.3 MB | Cite | Published with the paper; GBIF dataset DOI 10.15468/a7ujmj |
| FungalTraits v1.2 | `fungaltraits/` | 2.0 MB | Cite | Published with the paper |
| Ecoregions and ecozone names (AAFC) | `ecoregions/` | 9.3 MB | Cite | Stable government release |
| Natural Earth | `natural_earth/` | 1.0 MB | Cite | Versioned release |
| GADM 4.1 boundaries | `admin_boundaries/` | 65 MB | **Exclude** | Licence forbids redistribution (below) |
| WorldClim 2.1 climate rasters | `climate/` | 1.4 GB | **Exclude** | Licence forbids redistribution (below) |

### Excluded because their licences forbid redistribution

Checked at source on 8 December 2026. GADM and WorldClim use the same wording:
free for academic and other non-commercial use, but "redistribution or
commercial use is not allowed without prior permission".

| Input | Handling |
|---|---|
| GADM 4.1 | Not deposited. `data_derived/spatial/canada_simple.gpkg` is a simplified copy of the GADM Canada boundary, so it substantially reproduces GADM and is **also excluded**. `acquire/A01_spatial.R` downloads GADM again (version pinned to 4.1) and `analysis/01_spatial_layers.R` rebuilds the file. The ecozone layers come from AAFC, not GADM, and are unaffected. |
| WorldClim 2.1 | Not deposited. No deposited file reproduces the rasters: the climate results are summaries (counts and proportions of climate zones), not copies of the climate values. |

Figures that draw these layers as map backgrounds are deposited. GADM's
licence explicitly allows maps made with its data in publications; WorldClim
values appear in Figure 3 only as binned summaries.

---

## Licensing

Code and data carry **separate licences**, because software licences fit
datasets poorly.

| Component | Licence |
|---|---|
| Code (`scripts/`, `manuscript/` sources, project files) | MIT (`LICENSE`) |
| Data (`data_derived/`, deposited `data_raw/` files, `figures/`) | CC BY-NC 4.0 |

**The NonCommercial term is inherited, not chosen.** FungalRoot and the GBIF
occurrence download are both CC BY-NC 4.0 (rechecked 8 December 2026), and
products derived from them cannot carry a more permissive licence.

> **Do not accept the Dataverse default of CC0.** CC0 would misrepresent the
> rights held in this dataset. Set the licence explicitly to CC BY-NC 4.0.

No input imposes a NoDerivatives or ShareAlike term, so nothing else limits
reuse of the derived data. (VASCAN's website is ShareAlike, so the pipeline uses
VASCAN's CC0 copy on GBIF instead.) Per-source terms for all 20 inputs are in
`data_raw/DATA-DICTIONARY.md` > Licence summary.

**Four sources state no licence:** GlobalFungi, FungalTraits, GIFT and
MycoCosm. Rechecked on 8 December 2026: still none stated. The dictionary
records that fact rather than guessing terms. All four are published, openly
distributed research resources, and all four are cited. If any later states
terms that forbid redistribution, the affected files can be withdrawn without
disturbing the rest of the deposit. The largest such files are the GlobalFungi
subsets in `data_derived/checkpoints/` and `data_derived/globalfungi_canada_long.csv`.

---

## Deposit structure

The deposit mirrors the GitHub repository's layout exactly. This matters: the
scripts find files relative to the project folder (with the `here` package,
which looks for `ECM_manuscript.Rproj`), so moving folders would break them.
Someone who downloads the deposit, adds the excluded and cited inputs to
`data_raw/`, and restores the packages can run the pipeline as is.

```
<Borealis dataset>
├── README.md                    # describes the whole project; start here
├── ARCHIVING.md                 # this file
├── LICENSE                      # MIT, for the code
├── ECM_manuscript.Rproj         # marks the project folder (used by `here`)
├── .Rprofile, renv.lock, renv/  # restore the exact package versions
├── scripts/                     # the full pipeline (acquire/, analysis/, diagnostics/)
├── manuscript/                  # manuscript and supplement sources only
├── data_raw/
│   ├── DATA-DICTIONARY.md       # acquisition guide for every input
│   ├── CHECKSUMS.csv, DOWNLOAD_LOG.csv, RETRIEVAL_DATES.csv
│   ├── gbif/                    # GBIF occurrence download
│   ├── snapshots/               # live-query results
│   ├── genbank_genus_queries/
│   ├── mycocosm/
│   └── mycocosm_its/
├── data_derived/                # all outputs except spatial/canada_simple.gpkg
│   └── DATA-DICTIONARY.md
├── figures/                     # PNG, JPG and TIFF
└── repro/                       # git-tracked files only
```

---

## Deposit checklist

**Before depositing**

- [x] Run the full pipeline from empty output folders and capture a fresh
      baseline (8 December 2026: 4 h 36 min; every number, file and figure
      reproduced; see `repro/`)
- [x] Re-render the manuscript and supplements; reported values unchanged
- [x] Figure 5 exported as JPG (assembled by hand; no TIFF, which would exceed
      40 MB, and FACETS accepts JPG at ≥ 300 dpi)
- [ ] After any further change to the pipeline (for example the MycoCosm
      update on branch `update/mycocosm-2026-12`), re-run the affected steps,
      recapture the baseline, and update this file: the MycoCosm file name in
      `data_raw/mycocosm/` and its size would change
- [ ] Assemble a staging folder in the structure above, and check that
      `canada_simple.gpkg`, GADM and WorldClim files are absent

**At deposit (with the UBC data librarian)**

- [ ] Create the dataset in the UBC BLERF collection
- [ ] Set the licence explicitly to **CC BY-NC 4.0** (not CC0)
- [ ] Upload in the structure above. Dataverse unpacks a `.zip` uploaded
      through the web page, so upload the staged folder as one zip (which
      keeps the folders), and confirm afterwards that the GBIF `.zip` inside
      it arrived as one intact file, not unpacked
- [ ] Reserve the DOI (Dataverse can reserve it while the dataset is a draft)
- [ ] If reviewers need access before publication, create a Private URL

**After the DOI is reserved**

- [ ] Replace both placeholders in `manuscript/manuscript.qmd` with the one
      Borealis DOI: "publicly available at YYY" (code) and "Borealis archive
      (DOI: )" (data)
- [ ] Add the DOI to `README.md` > How to cite
- [ ] Tag the matching GitHub release so the two archives correspond
- [ ] Publish the dataset at resubmission, or as soon after as feasible

