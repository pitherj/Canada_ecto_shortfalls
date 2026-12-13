# `data_raw/` — Raw Input Data: Acquisition Guide and Data Dictionary

All external input data for the ECM_manuscript pipeline. Everything the
pipeline generates goes to `data_derived/` instead.

> **Permissions — four subdirectories must stay writable.** The bulk of this
> directory can safely be made read-only (`chmod -R a-w data_raw`) to protect
> the inputs from accidental modification. Four subdirectories are exceptions,
> because scripts write into them:
>
> | Subdirectory | Written by | When |
> |---|---|---|
> | `bien2_ranges/` | `acquire/A05_bien2_ranges.R` | only when a host species' range is not yet downloaded; `download_log.csv` is rewritten only on those runs |
> | `biotime/` | `acquire/A07_biotime.R` (called by `16_prestonian.R`) | only if the BioTIME `.rds` is absent |
> | `mycocosm_its/` | `acquire/A08_genome_its.R` (called by `18_darwinian_sequence_match.R`) | only when the MycoCosm list contains genomes not yet in the lookup table (always true on a first run, and after a MycoCosm refresh that adds genomes) |
> | `genbank_genus_queries/` | `acquire/A10_genbank_genus_queries.R` (called by `10_linnean.R`) | only when a Table S4 candidate genus is not yet in its query log |
>
> Locking those will abort the pipeline with a "Cannot open file for writing"
> error when a download is needed (downloads are switched off by default; see
> `scripts/run_acquire.R`). To protect the inputs while keeping the pipeline runnable:
>
> ```bash
> chmod -R a-w data_raw
> chmod -R u+w data_raw/bien2_ranges data_raw/biotime data_raw/mycocosm_its data_raw/genbank_genus_queries
> chmod u+w data_raw data_raw/DATA-DICTIONARY.md   # if editing this file
> ```
>
> `acquire/A01_spatial.R` also downloads into `admin_boundaries/`, `ecoregions/`
> and `natural_earth/`, and `acquire/A11_mycocosm_catalog.R` into `mycocosm/`,
> but each download is guarded by an existence check, so those stay read-only
> once populated. In `snapshots/` the files are
> read-only but the folder itself stays writable: scripts add a snapshot when
> it is absent, and `acquire/A09_genbank_global.R` replaces its global GenBank snapshot when
> new EcM genera enter the dataset (see "Live-query snapshots" below).

Most files were obtained from external sources and copied into this directory.
A few small base layers (administrative boundaries, ecoregions, Natural Earth)
are re-downloaded automatically by `acquire/A01_spatial.R` if absent, but
copies are already present here. FungalTraits is a pinned file and is never
downloaded by the pipeline.

> **Integrity note.** Two large files dominate this directory: the GlobalFungi
> SH abundance matrix (~13 GB) and the WorldClim climate raster (~1.4 GB). If a
> download is truncated the pipeline can fail silently, so expected sizes are
> given for each entry below.

## Licence summary

Terms for every input, and what each permits for the **derived products** we
archive. Verified at source on the dates shown in each entry below; re-check
before any future release, since terms change.

| Dataset | Licence | Redistribution of derived products | Attribution |
|---|---|---|---|
| UNITE | CC BY 4.0 | ✅ Permitted | Yes |
| GBIF Backbone Taxonomy | CC BY 4.0 | ✅ Permitted | Yes |
| BIEN | CC BY 4.0 | ✅ Permitted | Yes |
| BIEN2 host ranges | CC BY 4.0 | ✅ Permitted | Yes |
| NSR (service + software) | CC BY 4.0 | ✅ Permitted | Yes |
| WCVP v13 (via POWO) | CC BY 4.0 | ✅ Permitted | Yes |
| VASCAN (GBIF-hosted checklist) | CC0 1.0 | ✅ Unrestricted | Not required |
| Natural Earth | Public domain | ✅ Unrestricted | Not required |
| van Galen et al. (2025) | CC BY 4.0 | ✅ Permitted | Yes |
| BioTIME (study 460 only) | CC BY | ✅ Permitted | Yes |
| Ecozones / ecoregions (AAFC) | Open Government Licence – Canada | ✅ Permitted incl. commercial | Yes |
| GenBank / NCBI | No NCBI-imposed restrictions | ✅ Permitted | Yes |
| **FungalRoot** | **CC BY-NC 4.0** | ⚠️ Non-commercial only | Yes |
| **GBIF occurrence download** | **CC BY-NC 4.0** | ⚠️ Non-commercial only | Yes |
| **GADM** | Academic / non-commercial | ❌ Not without prior permission | Yes |
| **WorldClim 2.1** | Academic / non-commercial | ❌ Not without prior permission | Yes |
| GlobalFungi v5 | Not indicated | Assumed permitted (aggregates public SRA data) | Yes |
| FungalTraits | Not indicated | Assumed permitted | Yes |
| GIFT | Not indicated | Assumed permitted | Yes |
| MycoCosm / JGI | Not indicated for the genome catalogue | Assumed permitted | Yes |

Four sources state no licence (GlobalFungi, FungalTraits, GIFT, MycoCosm). We
record that fact rather than infer terms. Each is a published, openly
distributed research resource, and we cite all four; if any later states terms
that conflict with redistribution, the affected derived files can be withdrawn.

**The most restrictive terms govern the archive.** Two consequences:

1. **The derived data are released under CC BY-NC 4.0.** FungalRoot and the
   GBIF occurrence download are NonCommercial, and derived products that
   incorporate them cannot carry a more permissive licence. CC0 is therefore
   not available for this deposit, despite being a common Dataverse default.
2. **No GADM- or WorldClim-derived file is deposited.** Both prohibit
   redistribution. `data_derived/spatial/canada_simple.gpkg` (GADM-derived) is
   excluded from the archive and regenerated by `acquire/A01_spatial.R`; the
   climate-space summaries are aggregate statistics, not redistributions of the
   WorldClim rasters.

No source imposes a NoDerivatives or ShareAlike term, so no upstream licence
propagates onto the derived data beyond the NonCommercial condition above.

## Directory structure summary

```
data_raw/                                   # external inputs (see permissions note above)
├── DATA-DICTIONARY.md                       # this file
├── GlobalFungi/                             # GlobalFungi v5 (~13 GB)
│   ├── GlobalFungi_5_sample_metadata.txt
│   ├── GlobalFungi_5_SH_abundance_ITS1_ITS2.txt
│   └── Metadata_table_description.pdf
├── UNITE/
│   └── sh_general_release_dynamic_04.04.2024_dev.fasta   # pinned reference
├── fungaltraits/
├── fungalroot/
├── biotime/
├── mycocosm/
│   └── mycocosm_fungi_catalog.csv           # auto via acquire/A11_mycocosm_catalog.R
├── mycocosm_its/                            # genome → GenBank ITS link (18_darwinian_sequence_match.R)
│   ├── mycocosm_its_lookup.csv              # auto-built
│   └── mycocosm_its_sequences.fasta         # cached ITS sequences
├── climate/                                 # WorldClim 2.1 (~1.4 GB)
│   └── wc2.1_country/CAN_wc2.1_30s_bio.tif
├── bien2_ranges/                            # BIEN2 modelled ranges (acquire/A05_bien2_ranges.R)
│   ├── download_log.csv
│   └── <Genus_species>/<model_name>.{dbf,prj,shp,shx}
├── van_Galen_per_sample/
│   └── GFv5_EcM_unassigned_per_sample.csv
├── van_Galen_et_al_dark_taxa_code_and_data/ # dark-taxa raster (11_linnean_dark_diversity_map.R)
│   └── 4.Dark_EcM_taxa_richness_maps/Dark_taxa_geospatial_layers.tif
├── admin_boundaries/                        # GADM (auto via acquire/A01_spatial.R)
├── ecoregions/                              # auto via acquire/A01_spatial.R
├── natural_earth/                           # auto via acquire/A01_spatial.R
├── gbif/                                     # GBIF specimen ZIP (10_linnean.R)
├── genbank_genus_queries/                    # Table S4 GenBank records (10_linnean.R)
│   ├── genus_query_log.csv
│   ├── genus_records.csv
│   └── genus_sequences.fasta
└── snapshots/                                # live-query results (03, 05, 06, 22)
```

### Records about the raw data (tracked in git)

Three small files at the top of `data_raw/` describe the data rather than being
data, and are tracked in git:

| File | Written by | Contents |
|---|---|---|
| `CHECKSUMS.csv` | `scripts/make_checksums.R`; rows updated by `record_downloads()` | Every raw file: `file` (path within `data_raw/`), `bytes`, `sha256` (SHA-256 checksum, a fingerprint of its contents). `preflight_check.R` compares the raw files against it. |
| `DOWNLOAD_LOG.csv` | `record_downloads()` (`00_helpers.R`), called by every download function in `scripts/acquire/` | One row per raw file a download step wrote: `downloaded` (date and time), `source` (the step), `url`, `file`, `bytes`, `sha256`. Covers downloads from 18 November 2026 on; earlier downloads are recorded in `RETRIEVAL_DATES.csv` and the source descriptions below. |
| `RETRIEVAL_DATES.csv` | by hand, for files that hold no date of their own | `source`, `file`, `retrieved_on`, `evidence`. Read by `retrieval_date()` so the documents can print download dates. |

---

**On the field tables below.** Each tabular file gets a table of its fields
(name, type, description, units/allowed values), following the recommended
content in UBC's data dictionary guidance
(https://ubc-library-rc.github.io/rdm/content/07_data_dictionary.html#recommended-content).
For a handful of large external reference layers whose schema is mostly
inherited wholesale from the source database (Natural Earth boundaries,
GADM boundaries, GBIF occurrence download, BioTIME raw data), only the fields
this pipeline actually reads are tabled in detail; the remainder of that
source's native schema is noted with a pointer to the source's own
documentation rather than reproduced field-by-field here.

---

## GlobalFungi v5

**Location**: `data_raw/GlobalFungi/`
**Source**: https://globalfungi.com → Downloads
**Citation**: Větrovský T et al. (2020) GlobalFungi. *Scientific Data* 7: 228.
**Licence**: Not indicated by the source. GlobalFungi aggregates sequence data from the NCBI Sequence Read Archive and other public repositories; the underlying reads are publicly available, but GlobalFungi states no licence for the compiled database.

| File | Size | Description |
|---|---|---|
| `GlobalFungi_5_sample_metadata.txt` | ~78 MB | Tab-delimited sample metadata (one row per sample; country, coordinates, barcoding region, sample type, dominant/other plant species, etc.) |
| `GlobalFungi_5_SH_abundance_ITS1_ITS2.txt` | ~13 GB | Wide-format SH abundance matrix: rows = samples, columns = UNITE v10 SH codes, values = read counts |
| `Metadata_table_description.pdf` | ~80 KB | Field descriptions for the metadata table (from GlobalFungi); reproduced in the table below |

**Filters applied by pipeline** — `02_globalfungi_canada.R` retains only:

- `country == "Canada"`
- `barcoding region %in% c("ITS2", "ITSboth")`
- `manipulated == "NO"`
- `sample_type %in% c("soil", "root")` (`GF_SAMPLE_TYPES_KEPT` in `00_helpers.R`)

then extracts the matching columns/rows from the abundance matrix using `awk`
and pivots to long format, dropping zero-abundance records.

> The GlobalFungi species-level abundance matrix
> (`GlobalFungi_5_species_abundance_ITS1_ITS2.txt`, ~4 GB) is **not used** by
> this pipeline and is not included here — the global Wallacean analysis works
> from the SH-level matrix decoded through our own pinned UNITE build.

#### `GlobalFungi_5_sample_metadata.txt` — fields

Source: `Metadata_table_description.pdf` (GlobalFungi). `"NA"` marks missing data throughout.

| Field | Type | Description | Allowed values / units |
|---|---|---|---|
| `sample_ID` | character | Unique identifier of the sample | — |
| `paper_ID` | character | Unique identifier of the source paper | — |
| `paper_title` | character | Title of paper | — |
| `paper_year` | integer | Year paper was published | — |
| `paper_authors` | character | List of paper authors | — |
| `paper_journal` | character | Journal where paper was published | — |
| `paper_doi` | character | DOI of the paper | — |
| `paper_sample_name` | character | Sample name used in the source paper | — |
| `latitude` | numeric | Sample latitude (WGS84) | decimal degrees |
| `longitude` | numeric | Sample longitude (WGS84) | decimal degrees |
| `elevation_study` | numeric | Elevation of sample location relative to sea level | m; negative = below sea level |
| `continent` | character | Continent or ocean | controlled: Africa; Antarctica; Asia; Australia; Europe; North America; South America; Atlantic/Arctic/Indian/Pacific/Southern Ocean |
| `country` | character | Country (marine samples: nearest country) | — |
| `location` | character | Geographic description of sample location | free text, e.g. "Deschutes National Forest, Oregon" |
| `year_of_sampling_from` | integer | Start of sampling year range | — |
| `year_of_sampling_to` | integer | End of sampling year range | — |
| `month_of_sampling` | integer | Month sample was collected | 1–12 |
| `day_of_sampling` | integer | Day sample was collected | 1–31 |
| `sample_type` | character | Defined sample type | controlled: air; algae; coral; deadwood; dust; fungal sporocarp; glacial ice debris; lichen; litter; moss; rhizosphere soil; root; root + rhizosphere soil; sediment; shoot; soil; topsoil; water |
| `sample_type_specification` | character | Free-text detail on `sample_type` | — |
| `environment_type` | character | Coarse environment classification | controlled: aquatic; anthropogenic; cropland; desert; grassland; forest; mangrove; shrubland; tundra; wetland; woodland |
| `ecosystem_classification` | character | Ecosystem classification per ENVO ontology hierarchy | ENVO terms (ontobee.org) |
| `dominant_plant_species` | character | Dominant plant species / sampled organism at the site | — |
| `other_plant_species` | character | Additional vegetation info | — |
| `manipulated` | character | Whether sample was experimentally manipulated | YES / NO |
| `experimental_manipulation_type` | character | Nature of manipulation | controlled: temperature; precipitation; nitrogen; and pairwise/triple combinations |
| `experimental_manipulation_direction` | character | Direction of manipulation (e.g. increase/decrease) | — |
| `experimental_manipulation_vegetation` | character | Vegetation of manipulated site | — |
| `experimental_manipulation_duration` | character | Duration of manipulation before sampling | — |
| `experimental_manipulation_frequency` | character | Frequency of manipulation applied | — |
| `experimental_manipulation_application_detail` | character | Detail on how manipulation was achieved | — |
| `experimental_manipulation_intensity` | character | Detail on manipulation magnitude | — |
| `pH` | numeric | Sample pH, as estimated by source-paper authors | — |
| `pH_method` | character | Method used to measure pH | controlled: H2O; KOH; KCl; CaCl2; other extract |
| `organic_matter_content` | numeric | Organic matter content | % |
| `organic_C_content` | numeric | Organic carbon content | % |
| `total_N_content` | numeric | Total N content | % |
| `total_Ca` | numeric | Total Ca content | ppm |
| `total_P` | numeric | Total P content | ppm |
| `total_K` | numeric | Total K content | ppm |
| `MAT_study` | numeric | Mean annual temperature of sample location | °C |
| `MAP_study` | numeric | Mean annual precipitation of sample location | mm |
| `area_GPS` | numeric | Precision/uncertainty of GPS localization | m² |
| `area_sampled` | numeric | Area covered by sampling | m² |
| `number_of_subsamples` | integer | Number of subsamples pooled into the sample | — |
| `sampling_info` | character | Additional sampling-design detail | — |
| `sample_depth` | character | Depth (or depth range) from sample surface | cm |
| `sample_info` | character | Additional sample metadata | — |
| `DNA_extraction_sample_mass` | numeric | Mass of sample used for DNA extraction | g |
| `DNA_extraction_size` | character | Extraction input size when mass unavailable | — |
| `DNA_extraction_method` | character | DNA extraction method + reference | — |
| `barcoding_region` | character | Barcoding region targeted by sequencing | controlled: ITS1; ITS2; ITSboth — **filtered by pipeline** |
| `PCR_primers` | character | PCR primer identity | — |
| `PCR_primers_sequence` | character | Forward/reverse primer sequences (no barcodes) | — |
| `sequencing_platform` | character | Sequencing platform | controlled: 454Roche; DNBSEQ-G400; Illumina; IonTorrent; Oxford Nanopore; PacBio; SOLiD |
| `ITS1_extracted` | integer | Number of ITS1 sequences extracted | — |
| `ITS2_extracted` | integer | Number of ITS2 sequences extracted | — |
| `ITS_total` | integer | Sum of ITS1 + ITS2 extracted sequences | — |
| `date_added` | date | Date added to GlobalFungi database | — |
| `submitted_by` | character | Submitting person | — |

#### `GlobalFungi_5_SH_abundance_ITS1_ITS2.txt` — structure

Not a conventional field table: this is a wide sample × SH-code matrix.

| Column | Type | Description |
|---|---|---|
| `sample_ID` | character | First column; joins to `GlobalFungi_5_sample_metadata.txt$sample_ID` |
| `SH<code>.<version>FU` | integer | One column per UNITE Species Hypothesis code (e.g. `SH0737578.10FU`); cell value = read count of that SH in that sample (0 = absent) |

---

## UNITE General FASTA (SH reference)

**Location**: `data_raw/UNITE/`
**Source**: https://unite.ut.ee/repository.php → "General FASTA releases"
**Citation**: Nilsson RH et al. (2019) *Nucleic Acids Research* 47: D259–D264.
**Licence**: CC BY 4.0 — https://unite.ut.ee/cite.php

| File | Size | Description |
|---|---|---|
| `sh_general_release_dynamic_04.04.2024_dev.fasta` | ~76 MB | **Pinned / required.** UNITE v10.0 general FASTA, build 2024-04-04, `_dev` (full-length) variant, DOI `10.15156/BIO/2959332`. One representative sequence per SH code (93,085 SH codes). |

**Format**: standard FASTA. Each header line encodes
`>accession|species|SH_code|taxonomy` (pipe-delimited); the sequence sourced
from the header's SH_code and taxonomy string is what the pipeline parses into
`unite_sh_taxonomy.csv` (a checkpoint).

**Why this build is pinned (not the newest available).** UNITE SH identifiers
are renumbered between dated builds of the same major version. GlobalFungi's
pre-assigned SH codes were generated against the 2024-04-04 build (which
resolves >99% of them, versus ~3% for the 2025-02-19 build), and GenBank SH
codes are assigned in-house by `vsearch` against this same file, so both
sources decode consistently. `paths$unite_fasta` in `00_paths.R` points every
role at this one file. Re-pin to a newer build only after confirming SH-code
match coverage is still high for the GlobalFungi component.

---

## FungalTraits (genus trait table)

**Location**: `data_raw/fungaltraits/`
**Primary source**: Põlme et al. (2020), Supplementary material 4
(`13225_2020_466_MOESM4_ESM.xlsx`, sheet `data` = Table S1, "Traits of genera").
No versioned data DOI is issued for this table; the source-XLSX md5
(`9168998921adc01b1cf63d9cdca8342e`) is recorded in `fungaltraits_version.txt`
as the verifiable fingerprint, and the authoritative frozen copy is the file
archived with this project's own deposit.
**Mirror / derivation route**: globalbioticinteractions/fungaltraits (GitHub),
commit `5deaa2f` — a documented XLSX→CSV conversion of the same MOESM4 sheet.
**Citation**: Põlme S et al. (2020) *Fungal Diversity* 105: 1–16
(DOI 10.1007/s13225-020-00466-2).
**Licence**: Not indicated by the source. The trait table is published as supplementary material to an article in a hybrid journal, with no separate licence statement.

| File | Description |
|---|---|
| `FungalTraits_1-2.csv` | **Pinned / required.** Genus-level trait table (the `data` sheet of MOESM4); the single reference read by the pipeline. SHA256 and full provenance in `fungaltraits_version.txt` |
| `fungaltraits_version.txt` | Provenance record: primary-source DOI + supplementary-file name, source-XLSX md5, local SHA256, mirror commit, EcM genus count |
| `data-dictionary-FungalTraits_1-2.csv` | Column dictionary (from the authors); category/importance metadata for the trait fields, reproduced below |

Used by `04_combine_ecm_dataset.R` to assign EcM guild at the genus level
(`primary_lifestyle == "ectomycorrhizal"`) and by `10_linnean.R`,
`14_wallacean_density_map.R`, `15_wallacean_global_comparator.R`, and
`19_raunkiaeran.R`. The reference is **pinned** (like the UNITE FASTA):
`paths$fungaltraits` in `00_paths.R` points every role at this one file, so all
scripts share an identical EcM genus definition. To re-pin, replace the file,
update `fungaltraits_version.txt`, and re-validate the EcM genus count.

#### `FungalTraits_1-2.csv` — fields

One row per fungal genus. Column names below are as they appear in the file
(several carry a `_template` suffix from the authors' original spreadsheet).

| Field | Type | Description | Allowed values |
|---|---|---|---|
| `jrk_template` | character | Author working-column artifact (row/edit marker) — not used by the pipeline | — |
| `Phylum` | character | Fungal phylum | — |
| `Class` | character | Fungal class | — |
| `Order` | character | Fungal order | — |
| `Family` | character | Fungal family | — |
| `GENUS` | character | Fungal genus (join key used by the pipeline) | — |
| `COMMENT on genus` | character | Free-text author comment on the genus call | — |
| `primary_lifestyle` | character | Primary functional guild — **filtered to `"ectomycorrhizal"` by the pipeline to define the EcM genus list** | one of 30 controlled guild terms |
| `Secondary_lifestyle` | character | Secondary functional guild | selection of 30 terms, or free text |
| `Comment_on_lifestyle_template` | character | Free-text comment on guild assignment | — |
| `Endophytic_interaction_capability_template` | character | Endophytic interaction capacity | selection of 7 terms |
| `Plant_pathogenic_capacity_template` | character | Plant-pathogenic capacity | selection of 8 terms |
| `Decay_substrate_template` | character | Substrate(s) the genus can decay | selection of 16 terms |
| `Decay_type_template` | character | Type of decay capacity | selection of 8 terms |
| `Aquatic_habitat_template` | character | Aquatic habitat capacity | selection of 7 terms |
| `Animal_biotrophic_capacity_template` | character | Animal-biotrophic (parasitic) capacity | selection of 19 terms |
| `Specific_hosts` | character | Documented specific host taxa, where known — **read by `19_raunkiaeran.R`** | free text |
| `Growth_form_template` | character | Fungal growth form | selection of 15 terms |
| `Fruitbody_type_template` | character | Fruiting body type | selection of 23 terms |
| `Hymenium_type_template` | character | Fruiting body hymenium type | selection of 7 terms |
| `Ectomycorrhiza_exploration_type_template` | character | EcM hyphal exploration type strategy | selection of 7 terms |
| `Ectomycorrhiza_lineage_template` | character | EcM phylogenetic lineage | selection of 87 terms |
| `primary_photobiont` | character | Primary lichen photobiont (lichenized genera only) | free text |
| `secondary_photobiont` | character | Secondary lichen photobiont | free text |

---

## FungalRoot database (host mycorrhizal status)

**Location**: `data_raw/fungalroot/`
**Source**: GBIF Darwin Core Archive, DOI 10.15468/a7ujmj (species-level route),
and Soudzilovskaia et al. (2020) supplementary Table S2 (genus-level route).
**Licence**: CC BY-NC 4.0 — verified via https://api.gbif.org/v1/dataset/doi/10.15468/a7ujmj
**Citation**: Soudzilovskaia NA et al. (2020) *New Phytologist* 227: 955–966.

| File | Description |
|---|---|
| `744edc21-8dd2-474e-8a0b-b8c3d56a3c2d.232.zip` | GBIF Darwin Core Archive (occurrence-level FungalRoot data). `05_fungalroot_hosts.R` extracts it into `data_derived/checkpoints/fungalroot_dwca_extracted/` when that folder does not already hold the extracted files, rather than keeping a loose extracted copy here. |
| `nph16569-sup-0002-tabless1-s4.xlsx` | Soudzilovskaia et al. (2020) supplementary tables; sheet `Table S2` is the genus-level mycorrhizal-type recommendation table read by the pipeline. |

The DwC-A carries the standard Darwin Core `occurrences.csv`/`measurements.csv`
pair plus `media.csv`, `eml.xml`, `meta.xml`, `dna_data.csv`; only the fields
below are actually read.

#### Fields used by the pipeline

| Source file | Field | Type | Description |
|---|---|---|---|
| `occurrences.csv` | `ID` | character | Darwin Core record ID; joined to `measurements.csv$coreid` |
| `occurrences.csv` | `scientificName` | character | Raw plant binomial (becomes `PlantBinomial`) |
| `measurements.csv` | `coreid` | character | Foreign key to `occurrences.csv$ID` |
| `measurements.csv` | `measurementType` | character | Measurement label; filtered to `"Mycorrhiza type"` |
| `measurements.csv` | `measurementValue` | character | Mycorrhizal-type code for the matched occurrence (becomes `MycorrhizalType`) |
| `nph16569-...xlsx`, sheet `Table S2` | column 1 (renamed `Genus`) | character | Genus name |
| `nph16569-...xlsx`, sheet `Table S2` | column 2 (renamed `MycorrhizalTypeGenus`) | character | Genus-level mycorrhizal-type recommendation (e.g. `EcM`, `EcM-AM`, `AM`, `NM`) |

`occurrences.csv` carries ~50 additional standard Darwin Core occurrence
fields (locality, coordinates, taxonomy ranks, collector, etc.) not read by
this pipeline. See the GBIF Darwin Core Archive documentation
(https://ipt.gbif.org/manual/en/ipt/latest/dwca-guide) for the full term list.

---

## BioTIME database (temporal series)

**Location**: `data_raw/biotime/`
**Source**: https://biotime.st-andrews.ac.uk
**Citation**: Dornelas M et al. (2018) *Global Ecology and Biogeography* 27: 760–786.
**Licence**: Per-study. The single study used here (STUDY_ID 460, Bavarian Forest fungi) carries `PERMISSIONS = CC-by` in the BioTIME metadata table.

Read by `16_prestonian.R` for time-series records with Canadian locations.

| File | Description |
|---|---|
| `biotime_v2_rawdata_2025.rds` | BioTIME's full long-format observation table (one row per taxon × plot × sampling event). Only the fields below are read; the file also carries BioTIME's standard abundance/biomass and sample-description columns. See BioTIME's own data structure documentation (biotime.st-andrews.ac.uk) for the complete schema. |
| `biotime_metadata.csv` | One row per BioTIME study; used to identify fungi studies and their spatial/temporal scope. |

#### Fields used from `biotime_v2_rawdata_2025.rds`

| Field (lower-cased by pipeline) | Type | Description |
|---|---|---|
| `study_id` | character/integer | BioTIME study identifier; joins to `biotime_metadata.csv$STUDY_ID` |
| `genus` | character | Taxon genus |
| `species` | character | Taxon specific epithet |
| `latitude` | numeric | Observation latitude (decimal degrees) |
| `longitude` | numeric | Observation longitude (decimal degrees) |
| `year` | integer | Sampling year |

#### `biotime_metadata.csv` — fields

| Field | Description |
|---|---|
| `STUDY_ID` | Unique study identifier (join key) |
| `REALM` | Terrestrial / Freshwater / Marine |
| `CLIMATE` | Climate zone of the study |
| `GENERAL_TREAT`, `TREATMENT`, `TREAT_COMMENTS`, `TREAT_DATE` | Experimental treatment info, if any |
| `CEN_LATITUDE`, `CEN_LONGITUDE`, `CENT_LAT`, `CENT_LONG` | Study centroid coordinates (decimal degrees) |
| `HABITAT` | Habitat description |
| `PROTECTED_AREA` | Whether the study site is in a protected area |
| `AREA`, `AREA_SQ_KM`, `GRAIN_SIZE_TEXT` | Spatial extent / sampling grain |
| `BIOME_MAP` | Biome classification |
| `TAXA`, `ORGANISMS` | Taxonomic scope of the study — **filtered for `"fungi"` by the pipeline** |
| `TITLE` | Study title |
| `AB_BIO` | Whether abundance and/or biomass data are recorded |
| `DATA_POINTS` | Number of sampling events |
| `START_YEAR`, `END_YEAR` | Temporal coverage |
| `NUMBER_OF_SPECIES`, `NUMBER_OF_SAMPLES`, `NUMBER_LAT_LONG`, `TOTAL` | Study-level summary counts |
| `CONTACT_1`, `CONTACT_2`, `CONT_1_MAIL`, `CONT_2_MAIL` | Data contributor contact info |
| `PERMISSIONS` | Data use permissions |
| `WEB_LINK` | Source URL |
| `DATA_SOURCE` | Provenance of the digitized data |
| `DATE_TO_DB` | Date added to BioTIME |
| `METHODS`, `SUMMARY_METHODS` | Sampling methodology |
| `LINK_ID` | Cross-reference identifier |
| `COMMENTS` | Free-text notes |
| `DATES_CHANGED`, `CURATOR`, `LOC_ADDED`, `DATE_STUDY_ADDED` | Curation metadata |
| `ABUNDANCE_TYPE`, `BIOMASS_TYPE` | Units/type of abundance and biomass measures |
| `SAMPLE_DESC_NAME` | Name of the sample-description field used in the raw data |

---

## JGI MycoCosm fungal genome catalogue

**Location**: `data_raw/mycocosm/mycocosm_fungi_catalog.csv`
**Source**: the download link of the MycoCosm "All Fungi" table (https://mycocosm.jgi.doe.gov/fungi/fungi.info.html); the exact address is `MYCOCOSM_CATALOG_URL` in `scripts/acquire/A11_mycocosm_catalog.R`
**Access date**: listed in `data_raw/RETRIEVAL_DATES.csv` (written by the download step)
**Downloaded by**: Automatic (`acquire/A11_mycocosm_catalog.R`), only when the file is absent and downloads are switched on. No login or key needed.
**Licence**: Not indicated for the catalogue itself. Under the JGI data policy, published data are unrestricted while use-restricted genomes require permission from the proposal PI; the list used here records genome availability rather than genome content.
**Purpose**: cross-referenced by `17_darwinian_name_match.R` to assess genome availability
for Canadian EcM genera, and by `18_darwinian_sequence_match.R` as the list of
genomes to link to GenBank ITS sequences (see the next entry).

The file is saved exactly as the service returns it: one row per genome, all
fungi, sorted by release date with the newest first. It has **no date column**,
and the service keeps no versions, so a later download lists more genomes; the
archived file is the data of record. The service writes letters outside the
basic English alphabet as "?" (e.g. the strain code "Přilba" arrives as
"P?ilba"); names are used as received. `read_mycocosm_catalog()`
(`scripts/00_helpers.R`) reads the file and keeps the five columns the pipeline
uses, renamed as shown in brackets.

| Field | Type | Description |
|---|---|---|
| `##` | integer | Row number in the download (not an identifier) |
| `name` | character | Genome name: organism, strain and assembly version (`taxon_name`) |
| `portal` | character | MycoCosm portal code, a stable identifier for the genome (`portal`) |
| `NCBI Taxon` | integer | NCBI taxonomy ID |
| `assembly length` | integer | Genome assembly length, bp (`assembly_length`) |
| `#of genes` | integer | Number of predicted genes (`num_genes`) |
| `is restricted` | Y/N | Whether use of the genome is restricted under the JGI data policy |
| `is public` | Y/N | Whether the genome is public |
| `is published` | Y/N | Whether the genome has been published |
| `is superseded` | Y/N | Whether a newer assembly replaces this one |
| `superseded by` | character | The replacing assembly, if any |
| `publication(s)` | character | Publication(s) describing the genome, if any (`publication`) |
| `pubmed id(s)` | character | PubMed ID(s) of those publications |
| `doi id(s)` | character | DOI(s) of those publications |

All genomes in the file are used, restricted or not, because the analysis asks
whether a genome exists, not what it contains.

---

## MycoCosm genome → GenBank ITS lookup (SH-level Darwinian shortfall)

**Location**: `data_raw/mycocosm_its/`
**Used by**: `18_darwinian_sequence_match.R`, which calls `acquire/A08_genome_its.R` to write both files
**Source**: NCBI GenBank nucleotide database, queried through Entrez (`rentrez`)
**Licence**: No NCBI-imposed restrictions; submitters may retain rights (as for the other GenBank inputs)
**Access date**: 14 November 2026 for most rows; rows for genomes first listed in the 9 December 2026 catalogue were searched on 9 December 2026. Each row records its own `retrieved_on` date
**Downloaded by**: Automatic, on the first run and whenever new genomes appear in the MycoCosm catalogue. Needs `ENTREZ_KEY`.
**Git-ignored**: Yes (all of `data_raw/`)

**Why it exists.** `17_darwinian_name_match.R` matches genomes to species by name, which
cannot assess UNITE Species Hypotheses (SHs) that have no species name. `18_darwinian_sequence_match.R`
instead links each MycoCosm genome in a Canadian EcM genus to an ITS sequence
deposited in GenBank **for the same strain**, then assigns that sequence to a
UNITE SH. These two files hold the genome-to-sequence link and the sequences
themselves, so later runs reuse them rather than searching again.

**How a row is built (automatic search).** The MycoCosm name is split into
genus, epithet and strain code (e.g. "Laccaria bicolor S238N v1.0" →
*Laccaria* / *bicolor* / S238N). GenBank is searched for organism + strain code
+ ITS terms. A record is accepted only if its own `strain`, `isolate`,
`specimen_voucher` or `culture_collection` field matches the strain code, after
converting accented letters to plain ones ("Přilba" → "Prilba"), lower-casing,
and removing spaces and punctuation. Codes of 5 or more characters may also
match when one contains the other (e.g. "S238N" in "S238N-H82").
Among accepted records, those whose title says they include ITS2 are preferred,
then the longest. Summaries of the records found are requested from GenBank 100
at a time.

**Strain codes with a "?".** The MycoCosm catalogue writes letters outside the
basic English alphabet as "?" (see the catalogue entry above), and GenBank
finds nothing for a term such as "P?ilba". For these codes the search leaves
the strain term out (organism + ITS terms only), and a record is accepted only
if its strain field fits the code with each "?" standing for one letter or
digit, or for nothing: "P?ilba" matches "Prilba" and "BePrilba_Czechia". If the
species has more ITS records than the 500-record limit, the genome is reported
as not assessed (`too_many_hits`).

**How the file is maintained.**
- On each run, only genomes **not already in the lookup** are searched for.
  Existing rows are reused unchanged, so results are stable between runs.
- Rows are never edited by hand: genomes the search cannot resolve are
  reported as not assessed (`data_derived/darwinian/darwinian_genomes_not_assessed.csv`),
  so updates run unattended.
- To force a row to be searched again, delete that row.
- Genomes that have dropped off the MycoCosm list keep their row but are not
  counted.

| File | Description |
|---|---|
| `mycocosm_its_lookup.csv` | One row per genome: the search sent, its outcome, and the chosen ITS accession. Written by `18_darwinian_sequence_match.R`. |
| `mycocosm_its_sequences.fasta` | The ITS sequences for every accession in the lookup with `status = matched`, as downloaded from GenBank. Headers are GenBank's (`>ACCESSION.VERSION description`). Only missing accessions are downloaded on later runs; the download stops with an error, saving nothing, if any requested accession fails to arrive. |

#### `mycocosm_its_lookup.csv` — fields

| Field | Type | Description | Nullable |
|---|---|---|---|
| `taxon_name` | character | Full MycoCosm genome name, zero-width characters removed. The key for the row. | No |
| `genus` | character | Genus parsed from `taxon_name` | No |
| `epithet` | character | Species epithet, including qualifiers or ranks where present (e.g. "aff. grandis", "muscaria var. formosa"). Empty for "sp." genomes. | Yes |
| `strain` | character | Strain code: the rest of the name after genus and epithet, with the assembly version ("v1.0") removed | Yes |
| `query` | character | Exact Entrez search string sent. Empty when no search was possible (`no_strain_code`). | Yes |
| `query_translation` | character | NCBI's interpretation of the query | Yes |
| `n_hits` | integer | Number of GenBank records the query returned | Yes |
| `its_accession` | character | Chosen GenBank accession, with version (e.g. `MZ570244.1`). Empty unless `status = matched`. | Yes |
| `its_length` | integer | Length of that record, in base pairs | Yes |
| `status` | character | `matched` (strain-verified record found); `no_strain_code` (name has no usable strain code, or one shorter than 3 characters); `no_verified_hit` (no hit, or no hit with a matching strain field); `too_many_hits` (over 500 hits, a sign that GenBank ignored the strain term) | No |
| `source` | character | Always `auto` (written by the automatic search) | No |
| `retrieved_on` | date | Date the automatic search ran (YYYY-MM-DD) | No |
| `notes` | character | When several records passed the strain check, the other accessions | Yes |

**Integrity** (the archived files): 188 rows (one per MycoCosm
genome searched in a Canadian EcM genus). Statuses:
130 `matched`, 38 `no_verified_hit`, 20 `no_strain_code`. The FASTA holds 129
sequences, one fewer than the matched rows, because two *Laccaria bicolor*
S238N genome versions share one accession.

**Caveat on accessions starting "QB".** Many accepted records carry accessions
beginning "QB". Going by their titles and strain names, these appear to be
rDNA sequences deposited by the genome projects. This has not been confirmed.
If they were assembled from genome reads, they may contain small sequence
errors.

---

## WorldClim 2.1 climate rasters

**Location**: `data_raw/climate/wc2.1_country/CAN_wc2.1_30s_bio.tif`
**Size**: ~1.4 GB
**Source**: https://worldclim.org/data/worldclim21.html → Country data → Canada
**Citation**: Fick SE & Hijmans RJ (2017) *International Journal of Climatology* 37: 4302–4315.
**Licence**: Custom — academic and other non-commercial use only; **redistribution not permitted without prior permission** — https://worldclim.org/about.html

Multi-band bioclimatic raster (30 arc-second, standard WorldClim BIO1–BIO19
band order). `20_hutchinsonian.R` uses **BIO1** (mean annual temperature) and
**BIO12** (mean annual precipitation) to define Canada's climate space; the
other 17 bands are present but not read by the pipeline.

| Band | Variable | Units |
|---|---|---|
| BIO1 | Mean annual temperature | °C — **used** |
| BIO2 | Mean diurnal range | °C |
| BIO3 | Isothermality (BIO2/BIO7 × 100) | % |
| BIO4 | Temperature seasonality (SD × 100) | — |
| BIO5 | Max temperature of warmest month | °C |
| BIO6 | Min temperature of coldest month | °C |
| BIO7 | Temperature annual range (BIO5–BIO6) | °C |
| BIO8 | Mean temperature of wettest quarter | °C |
| BIO9 | Mean temperature of driest quarter | °C |
| BIO10 | Mean temperature of warmest quarter | °C |
| BIO11 | Mean temperature of coldest quarter | °C |
| BIO12 | Annual precipitation | mm — **used** |
| BIO13 | Precipitation of wettest month | mm |
| BIO14 | Precipitation of driest month | mm |
| BIO15 | Precipitation seasonality (CV) | % |
| BIO16 | Precipitation of wettest quarter | mm |
| BIO17 | Precipitation of driest quarter | mm |
| BIO18 | Precipitation of warmest quarter | mm |
| BIO19 | Precipitation of coldest quarter | mm |

---

## BIEN2 modelled host-range shapefiles

**Location**: `data_raw/bien2_ranges/`
**Source**: biendata.org REST API
**Citation**: Moulatlet GM et al. (2025) *PNAS* 122: e2517585122.
**Licence**: CC BY 4.0 (BIEN adopted CC BY 4.0; Enquist et al. 2026, Supporting Information S1 §1.1.4).

SDM-based range polygons for the native Canadian EcM host species, downloaded
programmatically by `acquire/A05_bien2_ranges.R` (one subdirectory per species,
`<Genus_species>/<model_name>.{dbf,prj,shp,shx}`, plus `download_log.csv`). CRS
is embedded in each `.prj`. `07_host_range_rasters.R` reads each range, repairs
any invalid geometry, reprojects it to WGS84 and keeps the ranges that overlap
Canada.
Only the range polygon geometry is used from each per-species `.shp`/`.dbf`;
the shapefile attribute table (model metadata from the BIEN2 API) is not read.

| `download_log.csv` column | Type | Description |
|---|---|---|
| `species` | character | Binomial species name |
| `status` | character | `success`, `skipped`, `not_available`, `rate_limited`, `network_error`, `unzip_error` |
| `shp` | character | Path to the downloaded `.shp` (if available) |
| `note` | character | Server message or error detail |

---

## van Galen et al. (2025) — per-sample dark fraction

**Location**: `data_raw/van_Galen_per_sample/GFv5_EcM_unassigned_per_sample.csv`
**Source**: Figshare deposit DOI 10.6084/m9.figshare.28830371, folder
`1.Proportion_of_EcM_fungal_OTUs_unassigned/`
**Licence**: CC BY 4.0 — figshare deposit 10.6084/m9.figshare.28830371
**Citation**: van Galen LG et al. (2025) *Current Biology* 35: R563–R574.
**Purpose**: per-sample proportion of EcM SH codes unassigned to species level
for all GlobalFungi v5 samples. Filtered to `Country == "Canada"` in
`10_linnean.R` to provide the Canada-specific dark-fraction benchmark reported
in the manuscript's Linnean section.

| Column | Type | Description |
|---|---|---|
| `Sample_ID` | character | GlobalFungi v5 sample identifier |
| `Prop_EcM_OTUs_unassigned` | numeric | Proportion of EcM SH codes with no UNITE species-level name |
| `Prop_EcM_OTUs_assigned` | numeric | Complement of the above (sums to 1) |
| `Latitude` | numeric (°N) | Sample latitude |
| `Longitude` | numeric (°E) | Sample longitude |
| `Biome` | character | Biome classification |
| `Continent` | character | Continent |
| `Country` | character | Country |
| `Year_of_sampling` | integer | Calendar year |

## van Galen et al. (2025) — dark-taxa richness raster

**Location**: `data_raw/van_Galen_et_al_dark_taxa_code_and_data/4.Dark_EcM_taxa_richness_maps/Dark_taxa_geospatial_layers.tif`
**Size**: ~2.4 GB
**Source**: Figshare deposit DOI 10.6084/m9.figshare.28830371
**Citation**: van Galen LG et al. (2025) *Current Biology* 35: R563–R574.
**Licence**: CC BY 4.0 — figshare deposit 10.6084/m9.figshare.28830371
**Purpose**: multi-band global GeoTIFF; `11_linnean_dark_diversity_map.R` uses the
`percentage_dark_taxa` band (0–100 %) to map undescribed EcM fungal diversity
across Canada (Figure S1).

| Band | Description |
|---|---|
| `dark_taxa_EcM_richness` | estimated absolute richness of dark EcM taxa |
| `percentage_dark_taxa` | percentage of EcM OTUs undescribed (0–100 %) — the band used |
| `dark_taxa_research_priority_metric` | composite research-priority score |

---

## Administrative boundaries (GADM)

**Location**: `data_raw/admin_boundaries/`
**Source**: GADM (www.gadm.org), via the `geodata` R package.
**Licence**: Custom — academic and other non-commercial use only; **redistribution not permitted without prior permission** — https://gadm.org/license.html

| File | Description |
|---|---|
| `canada_bound_raw.gpkg` | Canada national + provincial/territorial boundaries (level 1; 13 features) |

Auto-downloaded by `acquire/A01_spatial.R` if absent. Used for coordinate
validation (`04_combine_ecm_dataset.R`) and mapping — only the geometry
column is used; the attribute fields below are GADM's native schema and are
not filtered on by the pipeline.

#### Attribute fields

| Field | Type | Description |
|---|---|---|
| `fid` | integer | Feature ID |
| `geom` | geometry | Polygon/multipolygon boundary |
| `GID_1` | character | GADM level-1 unique identifier |
| `GID_0` | character | GADM country identifier (`CAN`) |
| `COUNTRY` | character | Country name |
| `NAME_1` | character | Province/state/territory name |
| `VARNAME_1` | character | Alternate name spellings, pipe-separated |
| `NL_NAME_1` | character | Native-language name, if different |
| `TYPE_1` | character | Local administrative-division type (e.g. "Province") |
| `ENGTYPE_1` | character | English administrative-division type |
| `CC_1` | character | Local administrative-division code |
| `HASC_1` | character | Hierarchical administrative subdivision code |
| `ISO_1` | character | ISO 3166-2 subdivision code |

---

## Ecoregions (National Ecological Framework for Canada)

**Location**: `data_raw/ecoregions/`
**Source**: agr.gc.ca, downloaded by `acquire/A01_spatial.R` (with the ecozone-name
lookup DBF). Used for ecozone-level coverage analyses.
**Licence**: Open Government Licence – Canada — https://open.canada.ca/en/open-government-licence-canada (Terrestrial Ecozones of Canada, Agriculture and Agri-Food Canada; https://open.canada.ca/data/en/dataset/7ad7ea01-eb23-4824-bccc-66adb7c5bdf8)

| File | Description |
|---|---|
| `ecoregions.zip` | Original downloaded archive (kept for provenance; the pipeline reads the extracted shapefile below, not this zip) |
| `Ecoregions/ecoregions.shp` (+ `.shx`/`.prj`/`.dbf`/`.sbn`/`.sbx`) | Ecoregion polygons — **used by the pipeline** (`paths$ecoregions_raw`) |
| `Ecoregions/ecozone_names.dbf` | Ecozone code → English/French name lookup table |

#### `ecoregions.dbf` — fields

| Field | Type | Description |
|---|---|---|
| `AREA` | numeric | Polygon area (native units of the source shapefile) |
| `PERIMETER` | numeric | Polygon perimeter |
| `REGION_` | integer | Internal region sequence number |
| `REGION_ID` | integer | Ecoregion identifier |
| `ECOREGION` | integer | Ecoregion code |
| `REGION_NAM` | character | Ecoregion name (English) |
| `REGION_NOM` | character | Ecoregion name (French) |
| `ECOZONE` | integer | Ecozone code — joins to `ecozone_names.dbf$ECOZONE` |

#### `ecozone_names.dbf` — fields

| Field | Type | Description |
|---|---|---|
| `ECOZONE` | numeric | Ecozone code (join key) |
| `NAME_EN` | character | Ecozone name (English), e.g. "Arctic Cordillera" |
| `NAME_FR` | character | Ecozone name (French), e.g. "Cordillère arctique" |

---

## Natural Earth base layers

**Location**: `data_raw/natural_earth/`
**Source**: Natural Earth (www.naturalearthdata.com), via `rnaturalearth`.
**Licence**: Public domain — https://www.naturalearthdata.com/about/terms-of-use/

| File | Description |
|---|---|
| `canada_ne.gpkg` | Canada boundary (medium scale, Admin-0 countries layer) |
| `lakes_ne.gpkg` | Major lakes (physical lakes layer) |

Only the geometry is used from these files (basemap outlines); no attribute
column is filtered or read by `01_spatial_layers.R`. Each carries Natural
Earth's full native attribute schema (~140 fields for `canada_ne.gpkg`,
including multilingual name variants, ISO codes, and population/GDP
estimates; ~39 fields for `lakes_ne.gpkg`) — see Natural Earth's own field
documentation (naturalearthdata.com) for definitions of these unused fields.

---

## GBIF physical specimen occurrence download

**Location**: `data_raw/gbif/`
**Source**: GBIF occurrence download API, via `rgbif::occ_download()` in `acquire/A06_gbif_specimens.R`, called by `10_linnean.R`
**Citation**: GBIF.org GBIF Occurrence Download (Kingdom Fungi, Canada,
PRESERVED/LIVING specimens).
**Licence**: CC BY-NC 4.0 — the most restrictive licence among the 294 constituent datasets; verified via the GBIF download record for DOI 10.15468/dl.92rns5

A GBIF Simple-CSV occurrence ZIP (~90 MB) is provided here. `10_linnean.R` reads
this ZIP directly; it only calls the download API (which requires GBIF
credentials — see `README.md`) if the ZIP and its checkpoint CSV are both
absent.

#### Fields (GBIF Simple CSV / Darwin Core terms)

| Field | Description |
|---|---|
| `gbifID` | GBIF's unique record identifier |
| `datasetKey` | Source dataset UUID |
| `occurrenceID` | Source-system occurrence identifier |
| `kingdom`, `phylum`, `class`, `order`, `family`, `genus`, `species` | Taxonomic hierarchy |
| `infraspecificEpithet` | Infraspecific name, if any |
| `taxonRank` | Rank of the identification |
| `scientificName` | Full scientific name as recorded |
| `verbatimScientificName`, `verbatimScientificNameAuthorship` | As originally recorded, unstandardized |
| `countryCode` | ISO country code |
| `locality`, `stateProvince` | Location description |
| `occurrenceStatus` | Present/absent |
| `individualCount` | Number of individuals recorded |
| `publishingOrgKey` | Publishing organization UUID |
| `decimalLatitude`, `decimalLongitude` | Coordinates (WGS84) |
| `coordinateUncertaintyInMeters`, `coordinatePrecision` | Location precision |
| `elevation`, `elevationAccuracy`, `depth`, `depthAccuracy` | Site physical measurements |
| `eventDate`, `day`, `month`, `year` | Collection date |
| `taxonKey`, `speciesKey` | GBIF backbone taxonomy identifiers |
| `basisOfRecord` | e.g. `PRESERVED_SPECIMEN`, `LIVING_SPECIMEN` |
| `institutionCode`, `collectionCode`, `catalogNumber`, `recordNumber` | Specimen/collection identifiers |
| `identifiedBy`, `dateIdentified` | Identification provenance |
| `license` | Data use license |
| `rightsHolder` | Rights holder |
| `recordedBy` | Collector(s) |
| `typeStatus` | Nomenclatural type status, if any |
| `establishmentMeans` | Native/introduced status |
| `lastInterpreted` | Date GBIF last processed the record |
| `mediaType` | Associated media type, if any |
| `issue` | GBIF data-quality flags |

---

## GenBank ITS records for the Table S4 candidate genera

**Location**: `data_raw/genbank_genus_queries/`
**Used by**: `10_linnean.R` (Step 6b), which calls `acquire/A10_genbank_genus_queries.R` to write all three files
**Source**: NCBI GenBank nucleotide database, queried through Entrez (`rentrez`)
**Licence**: No NCBI-imposed restrictions; submitters may retain rights
**Access date**: 20 November 2026; each genus records its own `retrieved_on` date
**Records covered**: only records added to GenBank on or before the date of the main GenBank download (30 June 2026, read from `snapshots/genbank_fetch_log.txt`), so Table S4 describes the same GenBank as our dataset
**Downloaded by**: Automatic. A genus not yet in `genus_query_log.csv`, or logged with a different query (for example, after the main GenBank download is refreshed and the cutoff date moves), is downloaded on the next run and its old rows replaced. Needs `ENTREZ_KEY`.
**Must stay writable**: yes (new candidate genera are added)

**Why it exists.** Table S4 lists EcM genera with Canadian GBIF specimens that
are absent from our sequence dataset. To tell a real gap from a genus present
under another name, `10_linnean.R` assigns each candidate genus's GenBank ITS sequences
to UNITE SHs and compares them with ours (sequence matching, so no taxonomic
authority is needed). These files hold the downloaded GenBank records.

| File | Description |
|---|---|
| `genus_query_log.csv` | One row per genus: `genus`, `query` (exact Entrez string: `"Genus"[Organism] AND "Fungi"[Organism] AND (ITS terms) AND 1900/01/01:<cutoff>[PDAT]`, where `[PDAT]` is the date a record was added to GenBank), `query_translation` (NCBI's interpretation; shows when NCBI maps a name to another taxon, e.g. Bankera → Phellodon), `n_hits`, `n_downloaded` (at most 1,000; records over 5,000 bp and whole-genome master records are excluded), `retrieved_on`. Written last for each genus, so a genus counts as downloaded only once all three files are saved. |
| `genus_records.csv` | One row per downloaded record: `genus`, `uid`, `accession` (with version), `slen` (length, bp), `country` (GenBank location field, `/geo_loc_name`), `lat_lon`. |
| `genus_sequences.fasta` | The sequences, with GenBank's headers (`>ACCESSION.VERSION description`). |

To refresh a genus, delete its rows from all three files (or delete the folder
to refresh all) and re-run `10_linnean.R`.

---

## Live-query snapshots (`data_raw/snapshots/`)

**Location**: `data_raw/snapshots/`

Six inputs come from web services rather than downloadable files. Each
script writes its query results here on a first run (when the file is absent)
and only reads them afterwards. One exception: `acquire/A09_genbank_global.R` keeps global
GenBank records for every EcM genus in the dataset, so when the genus list
grows it queries only the new genera, appends their records (the existing rows
keep their exact bytes), and sets the file read-only again. The files are set
read-only; to refresh one, delete it (the folder is writable) and re-run the
script that writes it.

**These services have no versioned releases.** A query re-run later will not
return the same result: taxonomies are revised, records are added, and native-
status checklists are refreshed. These files are therefore the only record of
what the reported numbers were computed from. They are raw data, and are
deposited in the Borealis archive for that reason (see `ARCHIVING.md`).

| Source | Queried by | Purpose | File(s) in `data_raw/snapshots/` | Licence |
|---|---|---|---|---|
| **NCBI GenBank** (Entrez) | `acquire/A02_genbank_canada.R` | Canadian fungal ITS records and their metadata | `genbank_emf_canada_ids.txt` (UID list), `genbank_emf_canada.fasta`, `genbank_emf_canada_metadata.csv`, `genbank_no_sequence_available.csv` (UIDs with no retrievable sequence: whole-genome master accessions), `genbank_fetch_log.txt` (date and exact query) | No NCBI-imposed restrictions; submitters may retain rights |
| **NCBI GenBank** (Entrez) | `acquire/A09_genbank_global.R` | Global EcM records per genus for the Eltonian comparison | `genbank_global_ecm_meta.csv`, `genbank_global_ecm_genera_queried.csv` (genera asked about, including those with no records) | As above |
| **GBIF Backbone Taxonomy** | `acquire/A03_fungalroot.R` (`rgbif::name_backbone_checklist()`), called by `05_fungalroot_hosts.R` | Resolves plant name synonymy in FungalRoot to accepted names | `fungalroot_species_backbone.csv` | CC BY 4.0 |
| **BIEN** | `acquire/A04_native_hosts.R` (`BIEN::BIEN_list_country()`, `BIEN_trait_traitbyspecies()`), called by `06_native_host_list.R` | Vascular plant species recorded for Canada; growth-form traits | `bien_nsr_native_species.csv`, `bien_ecm_growthforms.csv`, `bien_ecm_growthforms_queried.csv` (the species sent) | CC BY 4.0 |
| **NSR** (Native Species Resolver) | `acquire/A04_native_hosts.R` (`NSR::NSR_simple()`, batched 500 spp/request), called by `06_native_host_list.R` | Native vs introduced status for each Canadian species | `bien_nsr_native_species.csv` | CC BY 4.0 |
| **VASCAN** (Database of Vascular Plants of Canada), the copy Canadensys publishes on GBIF (DOI 10.5886/zw3aqw), searched through GBIF's species service | `acquire/A04_native_hosts.R` (`acquire_vascan_names()`: one exact-name search per name and, for host names with no match, a search of their subspecies and varieties; the checklist version used is recorded in `DOWNLOAD_LOG.csv`), called by `06_native_host_list.R`, `21_eltonian_canada.R` and `22_eltonian_global.R` | Accepted names for the host species, used to merge names that are the same species (06, Step 4a); accepted names for the plants named in sample and sequence metadata, used to recognize synonyms of a host (21, 22); native status of the host species, used to check NSR's (06, Step 4a2) | `host_names_vascan.csv` (host species) and `metadata_host_names_vascan.csv` (metadata names), with the same columns (`searched_name`, `match_type` (`exact`; `infraspecific`: found through subspecies or varieties, host species only; `none`), `n_matches`, `match_name`, `match_rank`, `status` (GBIF's taxonomic status, lower case, e.g. `accepted`, `synonym`), `accepted_name`, `accepted_id` (GBIF key of the accepted name), `vascan_version`; one row per name searched and VASCAN match). `host_native_status_vascan.csv` (`acquire_vascan_status()`; columns: `searched_name`, `vascan_entry` (the species, or one of its subspecies or varieties), `country` (`CA`, `GL` Greenland, `FR` Saint Pierre and Miquelon), `locality`, `status` (`present`, `absent`, `excluded`, `doubtful`), `establishment` (`native`, `introduced`; given only where present), `remarks`, `vascan_version`; one row per host name, VASCAN entry and locality). Retrieved 13 December 2026 from VASCAN v37.17 (published 4 August 2026) | CC0 1.0. The GBIF copy is used rather than the VASCAN website's own search service, which is CC BY-SA 3.0: its ShareAlike term conflicts with this archive's NonCommercial licence |
| **GIFT** | `acquire/A04_native_hosts.R` (`GIFT::GIFT_traits()`, trait 1.2.1, `agreement = 0.66`), called by `06_native_host_list.R` | Growth forms for host species whose growth form BIEN does not resolve | `gift_growthforms.csv` | Not indicated by the source |

Two other folders also hold live-query results, kept writable because the
pipeline adds to them: `data_raw/mycocosm_its/` (`18_darwinian_sequence_match.R`) and
`data_raw/genbank_genus_queries/` (`10_linnean.R`).

### NSR's underlying checklists

NSR does not hold native-status data of its own; it compares each species
against curated regional checklists. Two of those govern the Canadian
determinations that produce our host list, and both are separately licensed:

| Checklist | Role | Refreshed by NSR | Licence |
|---|---|---|---|
| Database of Vascular Plants of Canada (VASCAN) | The Canadian native-status authority | 16 September 2024 | CC0 1.0 — GBIF dataset DOI 10.5886/zw3aqw (the same copy our own host-name lookup uses) |
| World Checklist of Vascular Plants (WCVP) v13, delivered via POWO | Global names and distribution backbone | 21 May 2024 | CC BY 4.0 — GBIF dataset `f382f0ce-323a-4091-bb9f-add557f3a9a2` |

NSR draws on twelve checklists in total (<https://nsr.biendata.org/sources/>);
the other ten cover regions outside Canada and do not affect this analysis.

**GenBank is also queried by `18_darwinian_sequence_match.R`**, for same-strain ITS
sequences of MycoCosm genomes. Unlike the queries above, those results are
cached in their own writable folder, `data_raw/mycocosm_its/`, because `18_darwinian_sequence_match.R`
adds rows whenever MycoCosm lists new genomes (see the "MycoCosm genome →
GenBank ITS lookup" entry).

**Access dates.** GenBank was queried 30 June 2026 (`acquire/A02_genbank_canada.R`,
`acquire/A09_genbank_global.R`), 14 November 2026 (`18_darwinian_sequence_match.R`) and
20 November 2026 (`10_linnean.R`, the Table S4 candidate genera). The NSR checklist refresh
dates above are properties of the service, not of our query.

**API keys.** GenBank access benefits from an `ENTREZ_KEY` (see the root
`README.md`). The BIEN, NSR, GIFT and GBIF-backbone queries need internet
access but no credentials.

## Approximate sizes

| Item | Size |
|---|---|
| GlobalFungi metadata + SH matrix | ~13 GB |
| van Galen dark-taxa raster | ~2.4 GB |
| WorldClim climate raster | ~1.4 GB |
| BioTIME | ~170 MB |
| admin boundaries (Canada) | ~65 MB |
| GBIF ZIP | ~90 MB |
| live-query snapshots (`snapshots/`) | ~95 MB |
| UNITE `_dev` FASTA | ~76 MB |
| BIEN2 ranges | ~36 MB |
| everything else | ~25 MB combined |
| **Total** | **~18 GB** |
