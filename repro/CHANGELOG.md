# Change log

Why the pipeline is built the way it is. The scripts describe only what the
current code does; the history behind it is recorded here, newest first. Git
history (`git log`) holds the full record of every change.

---

## 2026-12-13 — Native status checked against VASCAN; SM1 PDF made from Word

- **Non-native hosts removed (A04, 06):** NSR called *Larix kaempferi* (Japanese
  larch) native from the USDA list alone. A host is now dropped if VASCAN lists it
  as native nowhere in Canada and gives a definite reason: it is introduced, or
  excluded as cultivated only, not documented, misidentified, or an old report never
  established. Three are dropped: *Carya tomentosa*, *Larix kaempferi* and *Tilia
  tomentosa*. New snapshot: `host_native_status_vascan.csv`.
- **Why a reason is required:** a first version dropped every excluded species, and
  so removed *Dryas octopetala*, which the authors have sampled in British Columbia.
  VASCAN excludes it without a reason, and *Salix lutea* as "Not determined"; NSR's
  call now stands for both. A named exception was rejected, to keep updates free of
  hand steps. *Cercis canadensis* and *Lechea minor*, listed as absent, are kept: they
  may be natives that Canada has lost.
- **Results (after the synonym change below):** hosts 234 -> 231; hosts without
  root-derived data 216 -> 213 (92.3 -> 92.2%); matrix cells 315,900 -> 311,850; mapped
  in Figure 4 unchanged (209; higher-confidence 175). None of the three had a record in
  the Canadian data, so the observed pairs do not change (1,106).
- **Quarto no longer makes a PDF of SM1**, because wide tables ran off the page. The
  PDF is made from the Word file, where they fit.

---

## 2026-12-13 — Host synonyms: one name for evidence, ranges and metadata

Green alder was two host species, *Alnus alnobetula* (which had the fungal
records but no range in Canada) and *A. viridis* (which had the range but no
records), so Figure 4 showed it as a host without data over its whole range.

- **VASCAN search (A04, 06):** a host name with no VASCAN entry of its own is now
  resolved through its subspecies and varieties, if all belong to one accepted
  species. *A. viridis* is therefore merged into *A. alnobetula*. *Salix lanata*
  (two species) and *Populus tristis* (no entry) are unchanged. All host names
  were searched again (VASCAN v37.17, as before); every earlier answer was the same.
- **Ranges (A05, 07):** the BIEN2 ranges filed under every name of a merged host
  are joined. *Crocanthemum bicknellii* and *C. canadense*, filed under
  *Helianthemum*, now have ranges; those of *Arctous alpina* and *A. rubra*, partly
  filed under *Arctostaphylos*, are larger. The other 213 layers are identical.
- **Plant names in metadata (21, 22):** a synonym of a host is replaced by the
  host's name (`host_synonym_corrections()`, `00_helpers.R`; answers in the new
  snapshot `metadata_host_names_vascan.csv`). One name is affected: *Alnus
  crispa* (JF298205, *Naucoria scolecina*). Global results have none.
- **Two looser versions of that rule were rejected.** Using subspecies for metadata
  names turned European *Carpinus betulus* into the native *C. caroliniana*.
  Using names VASCAN accepts turned European *Betula pendula* into *B. neoalaskana*.
- **Results:** hosts 235 -> 234; hosts without root-derived data 217 -> 216 (92.3%
  both); observed host x species pairs 1,105 -> 1,106; hosts without a range 19 ->
  16; mapped in Figure 4 207 -> 209 (higher-confidence 173 -> 175). About 13% of
  the cells of Figure 4b change colour class. Geographic-possibility percentages
  rise by 0.4 to 0.9 points.

---

## 2026-12-13 — Corrections from an accuracy check of SM1, SM2 and SM3

Two independent reviews compared the supplements with the code and the data.

- **Genus-level host x fungus matrix (21):** records with no fungal genus were
  counted as if "missing" were a genus. Filled cells 271 -> 264; pairs resting
  on one record 72 -> 70; empty cells 96.30% -> 96.39%.
- **GenBank labels naming several plants (21, 22):** 21 read a label already cut
  to its first two words, which created the false names "Picea abies" and "Oak
  beech" and lost one label. It now splits the label as submitted. Parts that do
  not begin with a capital letter ("mature") are dropped first
  (`drop_non_names()`, `00_helpers.R`). Table S3 24 -> 22 names; records with
  host information 1,091 -> 1,092. Associations and global results unchanged.
- **Taxa only in dropped GenBank records (diagnostic):** the family rule was not
  applied. SH codes 248 -> 273; named species 128 -> 132; genera unchanged (8).
- **Hosts mapped in Figure 4 (07, 23):** nine ranges overlap Canada but fill no
  0.5-degree cell, so 207 hosts are mapped, not 216 (higher-confidence: 173, not
  182). The maps themselves do not change.
- **GlobalFungi sample-type percentages (02)** are calculated from counts, not
  by adding rounded percentages (soil 56.3 -> 56.4%).
- **New values:** `gb_records_assigned`, `geo_pct_grid`,
  `host_species_in_rasters`, `host_species_range_no_cell`,
  `diag_its1_s4_genera`, `diag_its1_s4_samples`.
- Wording in SM1, SM2, SM3 and the manuscript corrected to match the code. Host
  names from GlobalFungi soil samples are left out of Tables S2 and S3 on
  purpose; the captions now say so.

---

## 2026-12-12 — Decisions log split into SM2 and SM3

Documents only; no analysis code, output or reported result changes.

- **SM2 now lists the 41 main decisions; a new SM3 holds the rest:** 26
  minor decisions and technical settings (Part 1) and the 27 upstream decisions
  (Part 2, formerly SM2 Part B). Decision numbers are unchanged and shared by
  both documents.
- **Ten rows were retired.** Merged: C1 into C2, D6 into D5, F5 into F1, F10
  into F9, F13 into F12, F15 into F14, F22a into F22. Deleted, because
  captions in SM1 state the same thing: F22d, F26, F27.
- **Two errors corrected.** U19 said BioTIME studies were filtered by location
  and number of time points; no such filter is applied (as F9 states). F25a gave
  a typed, out-of-date "~44%" for the share of removed cells due to missing
  data; it now reads `geo_pct_removed_structural`.
- `render_all.R` and `build_borealis_staging.R` include SM3. The manuscript
  counts decisions with `n_sm2_decisions()` and `n_sm3_decisions()`.

---

## 2026-12-09 — MycoCosm catalogue downloaded by script; accented strain codes fixed

- **The MycoCosm genome list is now downloaded by
  `acquire/A11_mycocosm_catalog.R`, replacing the hand-copied list of
  5 March 2026.** The earlier list was copied from the "All Fungi" web page
  because the bulk export then needed a JGI login and was not working. The
  export address now works without a login, while the web page itself blocks
  scripts. The new file, `data_raw/mycocosm/mycocosm_fungi_catalog.csv`, is
  saved exactly as received (3,867 genomes, 9 December 2026); the script
  writes its retrieval date into `RETRIEVAL_DATES.csv`, so no step is done by
  hand. The service keeps no versions and the file has no date column, so the
  March list cannot be re-created. Its genomes are almost all still listed:
  dropping the 608 most recently released rows leaves 3,259 rows, against
  3,261 in March. The old file was removed from `data_raw/` and its row from
  `CHECKSUMS.csv`; a copy stays in the main project folder until the merge,
  then goes to `../ECM_manuscript_attic/`. `17` and `18` read the new file
  through `read_mycocosm_catalog()` (`00_helpers.R`). The output column `id`
  (a row number from the copy-and-paste) is replaced by `portal`, the
  MycoCosm portal code.
- **Strain codes with accented letters now match their GenBank records
  (`acquire/A08_genome_its.R`).** `norm_strain()` deleted accented letters
  rather than converting them, so the strain code "Přilba" became "pilba" and
  never matched GenBank's "Prilba". In March this wrongly rejected same-strain
  ITS records for the *Amanita rubescens*, *Russula emetica* and *Russula
  ochroleuca* Přilba genomes. Accents are now converted (`stringi`, "Latin-ASCII").
  The new catalogue also writes such letters as "?" ("P?ilba"), which GenBank
  cannot search, so these codes are searched without the strain term and checked
  with each "?" standing for one letter or digit, or for nothing. Record
  summaries are now requested 100 at a time, because GenBank refused a request
  for 346 at once.
- **Result changes (Darwinian only; every other output identical).** EcM-genus
  genomes 187 → 190; genomes assigned to an SH 64 → 69; Canadian SHs with a
  genome 33 → 36 (named 32 → 35; un-named unchanged at 1). Of the three new SHs,
  one comes from a newly listed genome (*Rhizopogon pseudoroseolus* 2018DF109)
  and two from the accent fix (*Amanita rubescens* Přilba; *Russula emetica*
  Přilba, whose ITS2 falls in the SH labelled *Russula paludosa*). By name: EcM
  species with a genome 58 → 59 (*R. pseudoroseolus*); species absent from
  MycoCosm 95.7% → 95.6%. The MycoCosm date printed in the documents changes
  from 5 March to 9 December 2026. Seven genomes were searched in GenBank on
  9 December 2026: the three newly listed and the four Přilba genomes, whose
  names changed spelling ("Přilba" → "P?ilba"); the old rows stay in the lookup
  table but are no longer counted.

## 2026-12-07 — VASCAN names read from the CC0 copy on GBIF

- **`acquire_vascan_names()` (`acquire/A04_native_hosts.R`) now searches the
  VASCAN checklist that Canadensys publishes on GBIF (DOI 10.5886/zw3aqw,
  CC0), through GBIF's species service, instead of the VASCAN website's search
  service. No result change.** Jason confirmed that the website's data are
  licensed CC BY-SA 3.0. Its ShareAlike term cannot be met alongside the
  CC BY-NC 4.0 licence the derived data must carry (because of FungalRoot and
  the GBIF occurrence download). The snapshot
  `data_raw/snapshots/host_names_vascan.csv` was rebuilt from VASCAN v37.17
  (published 4 August 2026; recorded in `DOWNLOAD_LOG.csv`), with the same
  columns. Re-running `06` gave a byte-identical host list and identical
  `host_list_values.csv`: the same four name pairs are merged and the list
  still has 235 species. One name resolves differently but changes nothing:
  *Salix simulans*, absent from the website search, is found as
  *Salix* ×*simulans*, which no other host name shares. The website snapshot
  is kept in `../ECM_manuscript_attic/data_raw_vascan_website_2026-11-18/`.

## 2026-12-07 — Unused per-taxon location tables no longer written

- **`13_wallacean.R` no longer writes `wallacean_locs_per_sh.csv`,
  `wallacean_locs_per_genus.csv`, `wallacean_locs_per_species.csv` or
  `wallacean_sampling_intensity.csv`, nor the value
  `wall_species_median_locations`. No result change.** Nothing read them: no
  document, table or other script. They counted distinct coordinates per taxon,
  while the reported occupancy uses 30 arc-second cells. The value
  `wall_species_n`, which the Abstract uses, is kept, now taken from the
  Table 3 species count (same definition, same value, 1052). The next
  `99_verify_reproducibility.R` run will report the four files and
  `values::wall_species_median_locations` as MISSING against the baseline.
  That is expected.

## 2026-12-07 — FungalTraits genus count taken from the paper, not calculated

- **The manuscript's FungalTraits genus count is now fixed text, "10,210 fungal
  genera", as given in the Põlme et al. (2020) abstract (`10`; value key
  `ft_genera` removed). Changes the reported number (was 10,765).** The old
  value counted distinct genus names in our FungalTraits v1.2 table. That count
  is not what the sentence describes. It includes about 150 stramenopile genera
  (Oomycota, Labyrinthulidia, Hypochytriomycota, Developea, Pirsonida), which
  are not fungi. It also includes genera with no trait data: 1,322 rows have no
  primary lifestyle. The paper reports 10,210 fungal and 151 stramenopile genera.
  Jason chose to cite the paper's figure (7 December). Script 10 still reads
  FungalTraits for the EcM genus list; only the separate genus count was
  removed. The next `99_verify_reproducibility.R` run will report
  `values::ft_genera` as MISSING against the baseline. That is expected.

## 2026-12-07 — Figures redrawn on every run

- **Every figure is redrawn each time its script runs (`11`, `12`, `13`, `14`,
  `20`, `25`). No result change.** These six scripts used to skip a figure
  whenever its image file already existed, so a figure could fall behind its
  data when inputs changed (found when Figures 2 and 3 were dated 15 November
  although their scripts and inputs changed on 17 November; on checking, both
  were still correct). Drawing is cheap (seconds per script, about 5 minutes
  for `25` because of the TIFF files), so the skips were removed. The expensive
  checkpoints (for example the 13 GB matrix scan behind Figure S2 in `14`) are
  unchanged. Check: after the change, all six scripts were re-run; every figure
  file (Figures 1-3, S1-S5 and the grey Figure 5 panels) and every derived data
  file in `values/`, `linnean/`, `wallacean/` and `hutchinsonian/` came out
  byte-for-byte identical to the files before the change.

## 2026-11-20 — Table S4 tied to the June GenBank download

- **Table S4 GenBank counts use only records added by the main download date
  (`10`, `A10`). Changes results.** The genus-by-genus GenBank queries for
  Table S4 (first run 14 November) had no date limit, so they included records
  posted after our main GenBank download (30 June 2026). Five of the eight
  "Canadian" records behind the category "Canadian ITS sequences in GenBank,
  not in our dataset" were posted after June (*Turbinellus* QB002302,
  *Phylloporus* PZ626955 and QB219489, *Melanogaster* QB288561 and QB288562).
  The queries now add `1900/01/01:<cutoff>[PDAT]`, with the cutoff read from
  the main download's fetch log; a genus logged with a different query is
  re-downloaded automatically, so the cutoff follows any future refresh of the
  main download. A check before the change confirmed that, for the genera
  tested, every record added by 30 June that mentions Canada is in the June
  download. Effects: 38 genera checked; in our data under another name 15 -> 14
  (*Gastroboletus* now has only one sequence in our SHs, below the two
  required); Canadian ITS in GenBank, not in our dataset 6 -> 3 (*Gomphus*,
  *Plicariella*, *Wynnella*); ITS only from outside Canada 14 -> 18; none 3;
  genera listed 23 -> 24; genera lacking Canadian ITS 17 -> 21; Figure S5
  plotted points with/without sequence data 4,555/58 -> 4,543/148. New value
  `s4_genbank_cutoff`.

---

## 2026-11 — Part F reproducibility hardening (independent audit, 16 November)

- **Host synonyms merged through VASCAN (follow-up to C2; `06`, `A04`).
  Changes results.** Four plants were on the host list twice, under two names
  BIEN and NSR both accept: *Arctostaphylos alpina*/*Arctous alpina*,
  *Arctostaphylos rubra*/*Arctous rubra*, *Helianthemum*/*Crocanthemum
  bicknellii* and *Helianthemum*/*Crocanthemum canadense*. New
  `acquire_vascan_names()` (A04) looks every host name up in VASCAN (the checklist
  NSR uses for Canadian native status); the result is a raw snapshot,
  `data_raw/snapshots/host_names_vascan.csv` (logged in DOWNLOAD_LOG.csv). `06`
  Step 4a merges names VASCAN resolves unambiguously to the same accepted
  species, keeping the accepted name (`synonyms_merged` column); names VASCAN
  does not hold (e.g. *Alnus viridis*) or resolves ambiguously (*Salix cordata*)
  are left alone, and no name is changed to a species not already on the list.
  GBIF's backbone was tried first and rejected: it lumps taxa Canadian floras
  keep separate (four *Dryas* species into *D. octopetala*; *Betula neoalaskana*
  into the Eurasian *B. pendula*) and, without author names, matched
  *Arctostaphylos alpina* to a different plant. Effects: hosts 239 -> 235
  (higher confidence 201 -> 197); without root-derived evidence 221 (92.5%) ->
  217 (92.3%), and 179 of 197 (90.9%) for higher-confidence hosts; with a BIEN2
  range 220 -> 216 (Figure 4 non-trees 134 -> 130); matrix 317,250 cells, 99.65%
  empty; geographic-possibility results in 24 shift slightly. No record names
  any of the eight names, so association counts are unchanged.

- **Software environment recorded on every run (F1). No change to results.**
  New `scripts/00_environment.R` (`software_environment()`) records the R
  version and platform, a fingerprint of `renv.lock`, the installed version of
  every package it lists (133), and the versions of ITSx, HMMER, vsearch and awk,
  read by running each tool. `run_all.R` writes it to `data_derived/run_env.csv`;
  `99_verify_reproducibility.R` now records the same full list (it previously
  recorded R and 10 packages). `run_env.csv` is excluded from the output
  comparison, like `run_log.csv`. `manuscript/_values.R` gains `SW()` so SM1's
  Software section can read the versions (wiring SM1 is held until Jason's
  current round of Word edits is back in the sources).
- **Checksums for every raw file (F2). No change to results.** New
  `scripts/make_checksums.R` writes `data_raw/CHECKSUMS.csv` (file, bytes,
  SHA-256) for all 1,220 raw files (17.6 GB; records such as RETRIEVAL_DATES.csv
  and .DS_Store left out); it will not replace an existing list unless
  `ECM_CHECKSUMS_OVERWRITE=true`. `preflight_check.R` compares every file's size
  on each run, and the checksums with `ECM_PREFLIGHT_CHECKSUMS=true` (about a
  minute). The list is tracked in git.
- **Unpinned downloads pinned or recorded (F3). No change to results.** GADM is
  now requested as `version = "4.1"` (A01); a fresh GADM 4.1 download (scratch
  folder, 18 November) was identical to the archived outline: same 13 units,
  attributes and all 4,023,434 vertices. The Natural Earth Canada outline comes
  from the renv-pinned rnaturalearthdata package; the lakes layer and BioTIME
  have no versioned download address, so their versions are recorded in comments
  (BioTIME 2.0, 2025 release) and every future download is logged. New
  `record_downloads()` (00_helpers.R), called on exit by every download function
  in `scripts/acquire/`, appends each new or changed raw file (date, step,
  address, size, SHA-256) to `data_raw/DOWNLOAD_LOG.csv` (tracked; empty until
  the next download) and updates its row in `CHECKSUMS.csv`. Tested in a scratch
  folder; 01, 07 and 16 re-run offline with CHECKSUMS.csv unchanged and 99 PASS.
- **Clean run log (F6). No change to results.** The readr "parsing issues"
  warning named by the audit was already gone (fixed in Part B, `guess_max` in
  15). Two harmless spatial messages remained. `coords_in_canada()` (04, 10)
  printed sf's "st_intersects assumes that they are planar" note; it is now
  silenced, with a comment explaining why a planar point-in-polygon test is
  accurate here (boundary vertices ~1 km apart, inside a 2 km buffer). `20`
  printed "attribute variables are assumed to be spatially constant" twice; the
  inputs are now declared constant with `st_set_agr("constant")`, which is the
  correct statement rather than a silenced warning. 99 PASS after re-running 10
  and 20.
- **Platform support stated (F5).** README: tested on macOS (Apple silicon) only;
  Linux expected to work but untested; Windows needs WSL because the pipeline
  calls `awk`, `grep` and `wc`. The README's list of scripts that call `awk`
  was also out of date and is corrected.
- **`.gitignore` trap (F7).** `!ECM_manuscript.Rproj` added after the
  `*manuscript.*` rule, which also matched the project file.

---

## 2026-11 — Part C analyses (independent audit, 16 November)

- **Hutchinsonian summary numbers (C5, `20`). Adds numbers.** The
  climate-coverage calculation ran only when Figure 3 was missing; it now
  always runs and writes `hutchinsonian_climate_summary.csv`. Of 800 climate
  zones present in Canada, 746 (93.25%) were never sampled by GlobalFungi and 612
  (76.5%; printed as 76% because R rounds halves to the even digit) by GlobalFungi and GenBank combined; they contain 86% and 59% of
  Canada's ~10 arc-minute grid cells. The main text now reports these numbers
  instead of calling the shortfall "enormous". Figure 3 is unchanged.

- **Global scope held to the Canadian rules (C4; `22`, `03`, `21`,
  `00_helpers.R`). Changes results.** Global GlobalFungi root samples must now
  carry an ITS2 read and be unmanipulated (8,144 of 15,865 kept); multi-plant
  GenBank host labels are split; the typo rule is applied to global host names
  (8 corrections, all genuine misspellings, listed in
  `eltonian_global_host_typo_corrections.csv`); every global record carries the
  single-candidate-host flag. GenBank host names for both scopes are read by one
  function, `genbank_host_raw()` (00_helpers.R; it reproduces 03's stored names
  exactly), and `n_listed()` moved to 00_helpers.R. Named Canadian EcM species
  without a documented host anywhere: 843 (62.4%) -> 930 (68.9%); 1,079 (79.9%)
  on single-host evidence only. Most hosts documented for one fungal species
  worldwide: 21 -> 16 (6 on single-host evidence). Canadian-scope numbers are
  unchanged.

- **Read-threshold sensitivity (C1; new script `26`). Adds numbers.** The
  headline Linnean, Wallacean and Eltonian counts recomputed keeping only
  GlobalFungi detections with >= 1, 2 or 5 reads (SM1 Table S5; one main-text
  sentence; SM2 row A5). The >= 1 column must equal the published numbers or
  the script stops. SH codes 2,719 -> 2,513 -> 2,272; % named 56.5 -> 57.5 ->
  59.7; SH codes in < 30 Canadian cells 90.6% -> 93.2% -> 95.5%; hosts without
  root-derived evidence 221 at every threshold.

- **Record identifiers and read counts in the host tables (C6, `21`). Changes
  results.** `eltonian_host_matching.csv` and `eltonian_host_names_metadata.csv`
  now carry `record_id` (`GF:<sample>` or `GB:<accession>`) and `abundance`
  (GlobalFungi reads; NA for GenBank), so every host-fungus pair can be traced
  to its records. An "occurrence" is now a distinct record rather than a table
  row: before, one sample was counted several times when several of its SH
  codes resolved to the same named species, or the same fungal genus. Pairs
  supported by exactly one record: host x named species 532 -> 540 (48.1% ->
  48.9%); host genus x fungal genus 49 -> 72 (18.1% -> 26.6%). Nothing else
  changes.

- **Host-list hygiene (C2; `05`, `06`, `21`, `00_helpers.R`). Changes results.**
  Named hybrids are now removed from the native flora before hosts are selected
  (`is_hybrid_name()`: "×", a separate "x", or an epithet starting with a joined
  "x" unless it starts with *xanth-*, *xant-*, *xyl-*, *xer-*, *xiph-* or
  *xala-*; the roots were tested against all 15,605 names in the BIEN/NSR flora
  and spare only genuine species). 148 native names are hybrids; 33 of them were
  hosts, so the host list falls from 272 to 239 species. That removes the four
  spelling duplicates (e.g. *Betula x sargentii* / *Betula xsargentii*); 06 now
  stops if two host names differ only in spacing or case. `05` writes
  FungalRoot's Table S2 call for every genus (`fungalroot_genus_calls_all.csv`),
  and `06` adds `genus_call_table_s2` and `host_confidence` ("lower" for the 38
  hosts that qualified only by an occurrence record in a genus FungalRoot
  classes as other than EcM or EcM-AM; 201 "higher"). Table S2 gains a
  confidence column, and `21` reports the host-side shortfall for the
  higher-confidence hosts too. Downstream (07, 21-24 re-run): hosts without
  root-derived evidence 254 (93.4%) -> 221 (92.5%), and 183 of 201 (91.0%) for
  higher-confidence hosts; hosts with a BIEN2 range 227 -> 220 (Figure 4: trees
  91 -> 86, non-trees 136 -> 134); hosts without a range 45 -> 19; the full
  host x named-species matrix 367,200 -> 322,650 cells, 99.70% -> 99.66%
  empty (99.59% for higher-confidence hosts); geographic-possibility results
  in 24 change accordingly. No hybrid was named in any record, so the
  association counts are unchanged.

- **Richness-estimator paragraph (C7). Text only.** Rewritten (draft for
  Jason): drops the claim that the EcM filter by itself violates the
  estimators' assumptions, and gives three data reasons instead (few EcM reads
  per sample, Figure S3; 19 pooled studies, one supplying 35%; sparse,
  clustered sampling, Figure 1). No new analysis.

- **BIEN/NSR snapshots rebuilt (C3, `06`). No change to results.** The two
  legacy snapshot files (`bien_nsr_native_species.csv` in the natives-only
  format, and `bien_ecm_growthforms.csv` without its list of species queried)
  were moved to `../ECM_manuscript_attic/snapshots_legacy_2026-11-17/` and
  rebuilt on 17 November 2026 by running `06` with downloads allowed. The new
  native file records all 15,605 species sent to NSR with the status each
  received, so it can now be checked for lost batches; the two legacy-format
  warnings no longer appear. The rebuild returned the same 4,580 native species
  and identical BIEN growth-form records, and the host list is byte-for-byte
  identical (272 species), so nothing downstream was re-run.

- **Limitation paragraphs (C8). Text only.** Three limitations added to "The
  way forward" (Fifth to Seventh, after the existing four): the named fraction
  is an upper bound; the GlobalFungi data come from few studies (19; 35% from
  one, 82% from five); UNITE names of European species on North American SHs.
  Drafted for Jason to verify; numbers read from saved values.

- **Figure 4 caption (C8). Text only.** The caption now says that a host's
  "has data" status comes from any root-derived record in Canada and is drawn
  across its whole modelled range, so the maps are not a map of sampling.

- **Study concentration numbers (C8, `04`). Adds numbers.** `04` now saves the
  number of GlobalFungi studies behind the Canadian samples (19) and the share
  of samples from the largest study (34.85%) and the five largest (82.33%),
  for the study-concentration limitation paragraph.

## 2026-11 — Part B corrections (independent audit, 16 November)

Changes to outputs (no number printed in the manuscript, SM1 or SM2 changes
unless stated):

- **Growth-form labels (`06`).** BIEN supplies herbaceous growth forms as
  `herb`, `herb*` and `forb`; the host list now reports all three as `herb`
  (33 species: 30 + 2 + 1) and keeps the label as received in a new column,
  `growth_form_raw`. The merge is made after the GIFT and congener fill-ins,
  so those steps are unaffected. The manuscript's herb count (33, previously
  obtained by subtraction) is unchanged; it is now counted directly.
- **Host list (`06`).** The column `host_demonstrated`, TRUE for every row,
  was removed.
- **Typed values now computed (B3, B4, B10).** Values typed into the
  documents are now written by scripts: Global Soil Mycobiome samples in
  Canada (`02`), the GenBank access date (`03`, from the snapshot's fetch
  log), FungalTraits genus count and the GBIF download size and date (`10`,
  the date from the time stamp inside the archived zip), the BioTIME species
  recorded in Canada and the BioTIME date (`16`), the MycoCosm date (`17`),
  the genera with a host-specificity entry (`19`) and the ecozone count (`20`).
  BioTIME and MycoCosm hold no date of their own, so their download dates are
  recorded once in `data_raw/RETRIEVAL_DATES.csv`. Three printed values
  change: the GenBank access date, 29 → 30 June 2026 (the fetch log records
  30 June, 23:48 PDT); FungalTraits "over 160,000 fungal genera" → 10,765
  (the genera in the v1.2 file); and the Table S4 retrieval date, which
  printed as "-d November 2026" because the date format `%-d` does not work
  on every computer, → 14 November 2026.
- **Download limits stated (B8).** `10` and `18` now write their GenBank
  download limits as values (Table S4: at most 1,000 records per genus,
  records over 5,000 bases and whole-genome master records skipped; genome
  search: strain codes under 3 characters not searched, results over 500
  not used), with the largest candidate genus (629 records, so the cap does
  not bind). SM1 states them, and SM2 gains rows F4c and F12c, so the
  manuscript's count of SM2 decisions rises from 72 to 74. SM2 now reads
  values like the other two documents.
- **Wallacean grain (B1, `13`). Changes results.** Table 3, the "fewer than
  30" sentence and the Abstract counted Canadian occupancy as distinct raw
  coordinates but worldwide occupancy as 30 arc-second cells, so 19 SH codes
  appeared more widespread in Canada than worldwide. Canadian occupancy is now
  counted in 30 arc-second cells too (the code already used for Figure 2,
  moved so it always runs and saves `wallacean_cells_per_sh.csv` and
  `wallacean_cells_per_species.csv`), and `13` stops if any taxon occupies
  more cells in Canada than worldwide. Changes: named species under 30 cells
  in Canada 896 → 900 (85% → 86%); SH codes 1,950 → 1,955 (90% → 91%);
  Table 3 named species Q1 2 → 1, maximum 280 → 247; SH codes Q3 10 → 9,
  maximum 306 → 248. Medians (5 and 3) and the worldwide column are
  unchanged. Figure 2 is unchanged. The Abstract's median (5) is unchanged
  but now counts cells; its wording, the "fewer than 30" sentence, SM1
  "Definition of a site" and SM2 row D7 were revised to match.
- **Table S2 is the full host list (B9, `21`). Changes Table S2.** It listed
  the 22 native hosts named in the metadata; it now lists all 272 native
  hosts, with growth form, FungalRoot route, BIEN2 range (227), named in any
  record (22) and named in a root-derived record (18). Caption revised; the
  Table S3 caption no longer says both tables are built from metadata names.
  A draft reply with the correct file path is in the response passages draft.
- **Wording corrected to match the code and data (B2, B5, B6, B7; text
  only, drafted for Jason's approval).** Prestonian: SM1 and SM2 row F9 now
  describe the actual filter (studies naming fungi in both the taxa and
  organisms fields; exact-name matching; no location or time-point filter),
  cite BioTIME 2.0 (2025) throughout, and the result is stated as absence
  "in BioTIME", with a sentence on what BioTIME does not hold. Figure 3: the
  text compares panels e and f instead of attributing panel f to GenBank
  alone. Darwinian: SM1 now says species (not genera) and no longer claims
  one identical rule; the main text adds the sequence-match figure for named
  SHs (32 of 1,535, 2.1%). SM2: row F23 cites Table S2 (not "Table 7"),
  rows U13 and U14 cite E10 (not E9), and the Part B tables are renamed
  U1–U9. The six host-specific genera were described as "all Pinaceae";
  one (Pseudoboletus) has the fungus Scleroderma as its specific host.
- **The dual-positive label, stated for the current rules (`06`; text
  only).** SM1 and SM2 row E4 justified excluding FungalRoot's "EcM,AM" label
  with "118 of 698 candidate species … 20 genera". Those numbers came from a
  host rule tried and retired on 27 June 2026 (genus status propagated from
  any EcM-demonstrated species anywhere, with the label accepted), so they no
  longer describe the pipeline. `06` now computes the cost of the exclusion
  under the current rules: 11 native species have the label as their only EcM
  evidence, and accepting it would add 7 of them (Fraxinus, Acer, Gleditsia,
  Morella, Sambucus, Shepherdia) to the 272 hosts; the other 4 qualify
  through the genus route. Names are matched exactly, so this is an estimate.
- **Tied BIEN growth forms (`06`). Changes results.** When a species' BIEN
  growth-form records were equally split (12 host species), the first value
  alphabetically was taken, so Salix bebbiana became "herb". BIEN now does not
  decide a tie: the species takes the most common growth form of its untied
  congeners in the host list, else its GIFT value, else "unknown" (new column
  `bien_tie`). GIFT alone was not used first because it calls Salix bebbiana
  and S. planifolia trees. Changes: Arbutus menziesii, Quercus garryana and
  Alnus viridis shrub → tree; Comptonia peregrina, Chimaphila menziesii,
  Pyrola elliptica, P. picta and Salix bebbiana herb → shrub; Orthilia
  secunda herb → unknown. Host species: trees 120 → 123, shrubs 119 → 121,
  herbs 33 → 27, unknown 0 → 1. Figure 4: tree panel 88 → 91 species,
  non-tree 139 → 136 (figure redrawn; the rasters are unchanged). Known
  remaining errors of this rule: Alnus viridis (a shrub) and Orthilia secunda
  (an herb); the Pyrola species are herbs that some sources call subshrubs.

---

## 2026-11 — data fixes and clean-up (second revision)

Changes that alter results (Phase 2 of the clean-up plan):

- **Canada boundary (`01`).** The outline was simplified at a 0.1-degree
  tolerance, which moved it by up to tens of kilometres (Manning Park and
  Osoyoos, BC, tested as 27 and 42 km outside Canada). It is now simplified at
  1 km in the equal-area projection. The outline decides `coord_in_canada`
  (`04`), masks the host rasters (`08`, `18`), defines Canada's climate space
  (`17`) and filters the Figure S5 points (`19`).
- **GlobalFungi sample types (`02`).** An inclusion list (soil, root)
  replaced an exclusion list (shoot, air, water, sediment), dropping 67 lichen
  samples.
- **GenBank location rule (`03`, `04`).** NCBI has no search field for a
  record's collection country: the former `"Canada"[Country]` query ran as
  `"Canada"[All Fields]`, matching submitter addresses among other things. The
  query now says `[All Fields]`, and `04` keeps a record only if its own
  location field begins with "Canada", or it has no location field and its
  coordinates are inside Canada. The earlier `canada_basis` label recorded only
  whether location evidence existed, not what it said; it was replaced by
  `location_evidence`. Audit: `repro/2026-11-12_genbank_search_only_check.md`
  (kept out of git while the manuscript is under review).
- **EcM family rule (`04`).** FungalTraits v1.2 (2020) predates the 2022 split
  of *Cortinarius* and the 2019 split of *Inocybe*, and UNITE labels some SHs
  only to family. Records FungalTraits cannot classify are now EcM if at least
  two thirds of the FungalTraits genera in their family are EcM. A strict
  "every genus" rule was rejected because FungalTraits places four
  saprotrophic genera in Cortinariaceae.
- **Table S4 (`09`).** Built by sequence matching, replacing
  `09b_table_s4_check.R` (12 November 2026), which relied on a hand-curated
  Index Fungorum synonym table and stopped for a person whenever a new genus
  appeared. Index Fungorum's web service now blocks scripts, and no scriptable
  taxonomic backbone reproduced its synonymy, so names were dropped as the
  basis of the check. GBIF specimen genera use the FungalTraits genus rule
  only, because the family rule admitted a saprotroph (*Galera*).
- **Genome coverage by SH (`15b`).** Added 14 November 2026 to answer a
  reviewer's question about un-named SHs. Hand edits to its lookup table were
  removed so updates run unattended. Its "genus with no genome" count now
  excludes SHs without a genus label.
- **Global comparators (`11` Step 5, `12`, `13`).** They still used the old
  GlobalFungi sample-type exclusion list and the FungalTraits genus list
  alone, unlike the Canadian data. They now use the shared soil-and-root list
  and EcM rule (`GF_SAMPLE_TYPES_KEPT`, `classify_ecm()`).
- **Host-name typos (`00_setup.R`, `18`).** A hand-maintained list (one entry,
  `Abies balamifera` → `Abies balsamea`) was replaced by an automatic rule:
  a Canadian host name not in the host list is corrected when its epithet is
  at most 2 letters, and fewer than a third of its length, from exactly one
  listed congener. Every unmatched name goes to
  `eltonian_host_names_unmatched.csv`. On the current data this corrects
  *Betula payrifera* and *Abies balsames* (4 record-by-plant rows), which the
  old list missed. *Abies balamifera* (4 letters off) is now listed as
  unmatched rather than corrected. The cut-off of 2: every unmatched name
  3 letters from a host species is a distinct species (*Quercus robur* vs
  *Q. rubra*).

Changes that do not alter results (Phase 3):

- **Growth-form override removed (`06`).** The one hand-entered value
  (*Saxifraga oppositifolia* = herb) was no longer used: BIEN now supplies
  it. Species no source resolves would be recorded as `unknown`.

- Live-query results moved from `data_derived/checkpoints/` to
  `data_raw/snapshots/`.

Changes made with the manuscript update (Phase 5), which do not alter results:

- **Genus labels in `linnean_summary.csv` (`09`).** Since the family rule,
  the EcM genera in our data are no longer all FungalTraits EcM genera (124 in
  all, 116 of them on the FungalTraits list). Two labels were renamed so each
  says what it counts: "Unique EcM genera (combined dataset,
  FungalTraits-filtered)" became "Unique EcM genera (combined dataset)", and
  "EcM genera observed in Canada" (with its percentage) became "FungalTraits
  EcM genera observed in Canada". A new metric, "Unique EcM genera of the
  named species (combined dataset)", counts the genera the named species
  belong to (111), which the manuscript had described with the all-records
  figure. The dashboard reads the old labels and must be updated at its
  refresh.
- **GBIF checkpoint read (`09`).** When `09` read its saved GBIF table
  instead of importing the GBIF ZIP, empty text fields became missing values
  and were written as `NA`, so the three GBIF output files differed in bytes
  (not in records or counts) between a from-scratch run and a re-run. The
  checkpoint is now read with only the literal `NA` treated as missing; the
  re-run output is byte-identical to the from-scratch output.

Change made with the manuscript update (Phase 5), which alters one result:

- **Global-scope host counts (`18`).** Global GenBank host pairs used the
  submitter's species label as found, worldwide, so the global table included
  137 fungal names not in our Canadian named-species list (other species, and
  labels such as "Inocybe sp. 4 SGT-2012"). The count of named species with a
  documented host anywhere therefore described a different set of species
  from its denominator (the Canadian named species). Global GenBank pairs now
  count only if the label matches one of our Canadian named species; the
  GlobalFungi pairs were already limited to Canadian SHs. Named species with a
  documented host anywhere: 644 → 507 (species lacking one: 706 → 843, 52% →
  62%). The maximum number of hosts for one species (21) is unchanged.
- Shared helpers in `00_setup.R` (EcM definition, coordinate test, FASTA
  input/output, SH assignment), used by `04`, `09` and `15b`.
- Diagnostics in `scripts/diagnostics/`. The ITS1 exclusion check cited in the
  reviewer response had never been saved into the project; it was rewritten.
- History moved from script comments into this file; script headers
  standardized.

---

## 2026-08 — first revision

- **Silent batch loss in downloads (`03`, `05`, `06`, `18`).** Batches that hit
  a transient network or server error were skipped with only a warning (or, in
  `18`, with no warning at all; in `05`, replaced by "no match" rows). Nothing
  compared records returned with records requested, and because the steps are
  checkpointed, every later run reused the incomplete file. The GenBank pull in
  `03` lost 3,001 of 60,911 records this way; failed NSR and BIEN batches in
  `06` cost about 500 and 200 species each; a failed GIFT query pushed species
  to the coarser congener fallback. Every download now retries, checks
  completeness, and writes its checkpoint only once complete; an incomplete
  checkpoint is topped up. Details: `repro/genbank_fetch_gap_prefix_state.md`,
  `repro/genbank_fetch_gap_outcome.md`, `repro/silent_batch_loss_audit.md`.
  - `06`: the NSR checkpoint was natives-only, with no record of which species
    were queried; it now records every species and its status. Files in the
    older format are still read, with a warning.
- **Root-evidence rule (`18`).** GenBank host links were used with no tissue
  test, while GlobalFungi host links were root-samples-only. GenBank records
  are now restricted to root or ectomycorrhizal material, in both the Canadian
  and the global branches.
- **Multi-plant host labels (`18`).** The host-name cleaner kept only the
  first two words of a label, so every plant after the first in labels such as
  "Picea mariana, Picea glauca, Pinus banksiana" was lost (*Picea glauca* was
  named in 36 of 44 Canadian root samples and captured from none). Labels are
  now split first. The tissue category "Mixed root + soil" was renamed "Root
  and soil both mentioned".
- **Stale caches (`18`).** The global GlobalFungi SH cache and the global
  GenBank genus cache were checked only for existence. The SH cache in use
  during July–August 2026 dated from 1 July and carried 124 SH codes no longer
  in the dataset. Both are now checked against the current dataset; the
  GenBank cache records which genera were asked about in a companion file, and
  appends new records without rewriting existing ones (a read/write round trip
  had altered 5 `country_gb` values).
- **Sample-type tallies (`02`, `18`).** Percentages describing GlobalFungi's
  composition had been typed into the manuscript; they are now computed.
- **Geographic-possibility sensitivity check (`21`).** Written on 5 August 2026
  as exploratory work in `temp/`, and added to the pipeline on 11 August when
  its result was cited in the revision.
