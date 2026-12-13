# =============================================================================
# 00_paths.R  —  Every file location the pipeline uses
# =============================================================================
# Read by 00_setup.R; not run on its own. Defines the single list `paths`.
# Scripts refer to files only through this list, never by typing a path.
# =============================================================================

# =============================================================================
# Canonical paths
# =============================================================================
# Two data roots:
#   data_raw/      read-only inputs (obtained from external sources; see
#                  data_raw/DATA-DICTIONARY.md). The analysis only reads them.
#                  Only code in scripts/acquire/ writes here, and downloads are off
#                  unless ECM_ALLOW_DOWNLOADS=true (see 00_helpers.R).
#   data_derived/  everything the pipeline produces. Starts empty; running the
#                  scripts in order recreates it (see data_derived/DATA-DICTIONARY.md).
# Figures go to figures/ with manuscript file names (Figure-xx_description.png).
paths <- list(

  # ---- directory roots -------------------------------------------------------
  data_raw     = here::here("data_raw"),
  data_derived = here::here("data_derived"),
  figures      = here::here("figures"),
  checkpoints  = here::here("data_derived", "checkpoints"),
  # ---- raw: live-query snapshots ---------------------------------------------
  # Results of queries to services with no dated releases (GenBank, GBIF name
  # matching, BIEN/NSR, GIFT). They cannot be downloaded again in identical
  # form, so they are raw data: kept in data_raw/snapshots/ and deposited.
  # Each is written by its script on a first run (when absent) and only read
  # afterwards. To refresh one, delete it and re-run the script that writes it.
  snapshots           = here::here("data_raw", "snapshots"),
  # Download dates of raw files that do not record their own (BioTIME,
  # MycoCosm). One row per file: source, file, retrieved_on, evidence.
  retrieval_dates     = here::here("data_raw", "RETRIEVAL_DATES.csv"),
  snap_gb_ids         = here::here("data_raw", "snapshots", "genbank_emf_canada_ids.txt"),           # 03
  snap_gb_fasta       = here::here("data_raw", "snapshots", "genbank_emf_canada.fasta"),             # 03
  snap_gb_meta        = here::here("data_raw", "snapshots", "genbank_emf_canada_metadata.csv"),      # 03
  snap_gb_nosequence  = here::here("data_raw", "snapshots", "genbank_no_sequence_available.csv"),    # 03
  snap_gb_fetch_log   = here::here("data_raw", "snapshots", "genbank_fetch_log.txt"),                # 03
  snap_fr_backbone    = here::here("data_raw", "snapshots", "fungalroot_species_backbone.csv"),      # 05
  snap_bien_native    = here::here("data_raw", "snapshots", "bien_nsr_native_species.csv"),          # 06
  snap_bien_growth    = here::here("data_raw", "snapshots", "bien_ecm_growthforms.csv"),             # 06
  snap_bien_growth_queried = here::here("data_raw", "snapshots", "bien_ecm_growthforms_queried.csv"),# 06
  snap_gift_growth    = here::here("data_raw", "snapshots", "gift_growthforms.csv"),                 # 06
  snap_host_vascan    = here::here("data_raw", "snapshots", "host_names_vascan.csv"),                # 06
  snap_host_status_vascan = here::here("data_raw", "snapshots", "host_native_status_vascan.csv"),    # 06
  snap_meta_vascan    = here::here("data_raw", "snapshots", "metadata_host_names_vascan.csv"),       # 21, 22
  snap_gb_global_meta = here::here("data_raw", "snapshots", "genbank_global_ecm_meta.csv"),          # 21
  snap_gb_global_queried = here::here("data_raw", "snapshots", "genbank_global_ecm_genera_queried.csv"), # 21
  # MycoCosm genome -> same-strain GenBank ITS link (18). Also live-query
  # results, but kept in their own writable folder because 18 adds rows for
  # newly listed genomes.
  mycocosm_its_dir    = here::here("data_raw", "mycocosm_its"),
  mycocosm_its_lookup = here::here("data_raw", "mycocosm_its", "mycocosm_its_lookup.csv"),
  mycocosm_its_seqs   = here::here("data_raw", "mycocosm_its", "mycocosm_its_sequences.fasta"),

  # ---- values and tables read by the manuscript and SM1 to SM3 ------------------
  # Every number a document prints comes from one of these two folders (see
  # write_values() and write_table() in 00_helpers.R, and manuscript/_values.R).
  values_dir = here::here("data_derived", "values"),
  tables_dir = here::here("data_derived", "tables"),

  # ---- per-shortfall output directories --------------------------------------
  out_linnean       = here::here("data_derived", "linnean"),
  out_wallacean     = here::here("data_derived", "wallacean"),
  out_prestonian    = here::here("data_derived", "prestonian"),
  out_darwinian     = here::here("data_derived", "darwinian"),
  # Stand-alone checks in scripts/diagnostics/ (not run by run_all.R)
  out_diagnostics   = here::here("data_derived", "diagnostics"),
  # SH-level genome coverage (18_darwinian_sequence_match.R)
  darwinian_genome_sh   = here::here("data_derived", "darwinian", "darwinian_genome_sh_assignments.csv"),
  darwinian_sh_coverage = here::here("data_derived", "darwinian", "darwinian_sh_coverage.csv"),
  darwinian_sh_summary  = here::here("data_derived", "darwinian", "darwinian_sh_summary.csv"),
  darwinian_not_assessed = here::here("data_derived", "darwinian", "darwinian_genomes_not_assessed.csv"),
  out_raunkiaeran   = here::here("data_derived", "raunkiaeran"),
  out_hutchinsonian = here::here("data_derived", "hutchinsonian"),
  out_eltonian      = here::here("data_derived", "eltonian"),
  # Geographic-possibility sensitivity analysis (24_eltonian_geographic_possibility.R),
  # a supplementary check on the Eltonian interaction-matrix denominator.
  out_geo_possibility = here::here("data_derived", "geo_possibility"),

  # ---- raw: spatial ----------------------------------------------------------
  canada_bound_raw = here::here("data_raw", "admin_boundaries", "canada_bound_raw.gpkg"),
  ecoregions_raw   = here::here("data_raw", "ecoregions", "Ecoregions", "ecoregions.shp"),
  ne_canada_raw    = here::here("data_raw", "natural_earth", "canada_ne.gpkg"),
  ne_lakes_raw     = here::here("data_raw", "natural_earth", "lakes_ne.gpkg"),

  # ---- raw: sequence sources -------------------------------------------------
  gf_metadata     = here::here("data_raw", "GlobalFungi", "GlobalFungi_5_sample_metadata.txt"),
  gf_sh_abundance = here::here("data_raw", "GlobalFungi", "GlobalFungi_5_SH_abundance_ITS1_ITS2.txt"),
  # UNITE reference FASTA — pinned to the 2024-04-04 build (see
  # data_raw/DATA-DICTIONARY.md for why this build, not the newest, is used).
  # GlobalFungi's pre-assigned SH codes must be decoded against this same build,
  # and GenBank SH codes are assigned in-house by vsearch against it, so both
  # roles deliberately point to one file.
  unite_fasta = here::here("data_raw", "UNITE", "sh_general_release_dynamic_04.04.2024_dev.fasta"),

  # ---- raw: trait / genome / climate reference -------------------------------
  # FungalTraits v1.2 (Põlme et al. 2020): pinned reference, as with UNITE above.
  # primary_lifestyle == "ectomycorrhizal" defines EcM dataset membership, so the
  # reference is held fixed rather than tracked to a live source. To re-pin,
  # replace the file, update data_raw/fungaltraits/fungaltraits_version.txt, and
  # re-validate the EcM genus count.
  fungaltraits   = here::here("data_raw", "fungaltraits", "FungalTraits_1-2.csv"),
  # MycoCosm fungal genome catalogue, downloaded by acquire/A11_mycocosm_catalog.R
  # (retrieval date in data_raw/RETRIEVAL_DATES.csv).
  mycocosm_list  = here::here("data_raw", "mycocosm", "mycocosm_fungi_catalog.csv"),
  climate_raster = here::here("data_raw", "climate", "wc2.1_country", "CAN_wc2.1_30s_bio.tif"),
  biotime_db     = here::here("data_raw", "biotime"),
  # BioTIME files used (downloaded 5 March 2026; see data_raw/DATA-DICTIONARY.md)
  biotime_rds    = here::here("data_raw", "biotime", "biotime_v2_rawdata_2025.rds"),
  biotime_meta   = here::here("data_raw", "biotime", "biotime_metadata.csv"),
  # van Galen et al. (2025) per-sample proportion of unassigned EcM OTUs.
  # Only this small CSV is needed (for the Linnean per-sample dark-fraction
  # comparison); the large dark-taxa GeoTIFFs are NOT part of this project.
  van_galen_per_sample = here::here("data_raw", "van_Galen_per_sample",
                                    "GFv5_EcM_unassigned_per_sample.csv"),
  # van Galen et al. (2025) dark-taxa richness GeoTIFF (band percentage_dark_taxa
  # is used for the dark-diversity map, Figure S1).
  van_galen_tif = here::here("data_raw", "van_Galen_et_al_dark_taxa_code_and_data",
                             "4.Dark_EcM_taxa_richness_maps",
                             "Dark_taxa_geospatial_layers.tif"),

  # ---- raw: downloaded source archives ---------------------------------------
  # FungalRoot Darwin Core archive and Tedersoo-lab Table S2 (05)
  fungalroot_dir = here::here("data_raw", "fungalroot"),
  # FungalRoot's published Darwin Core archive (GBIF dataset 744edc21-...,
  # version 232, 21 March 2023)
  fungalroot_dwca = here::here("data_raw", "fungalroot",
                               "744edc21-8dd2-474e-8a0b-b8c3d56a3c2d.232.zip"),
  # GBIF occurrence download of Canadian fungal specimens (10)
  gbif_dir       = here::here("data_raw", "gbif"),
  # The archived GBIF download (doi:10.15468/dl.92rns5); file named by its GBIF key
  gbif_zip       = here::here("data_raw", "gbif", "0017649-260226173443078.zip"),

  # ---- raw: BIEN2 modelled range shapefiles (from A05_bien2_ranges.R) ---------
  bien2_ranges_dir = here::here("data_raw", "bien2_ranges"),

  # ---- derived: processed spatial (from 01_spatial_layers.R) -------------------
  canada_bound         = here::here("data_derived", "spatial", "canada_simple.gpkg"),
  lakes_albers         = here::here("data_derived", "spatial", "lakes_canada_albers.gpkg"),
  ecoregions_processed = here::here("data_derived", "spatial", "ecoregions_processed.gpkg"),
  ecozone_names        = here::here("data_derived", "spatial", "ecozone_names.csv"),

  # ---- derived: sequence pipeline checkpoints & outputs ----------------------
  gf_ids_out       = here::here("data_derived", "checkpoints", "globalfungi_canada_ids.txt"),
  gf_sh_subset_out = here::here("data_derived", "checkpoints", "globalfungi_canada_SH_abundance.txt"),
  gf_meta_out      = here::here("data_derived", "checkpoints", "globalfungi_canada_metadata.csv"),
  unite_taxonomy   = here::here("data_derived", "checkpoints", "unite_sh_taxonomy.csv"),
  gf_sh_unmatched  = here::here("data_derived", "checkpoints", "globalfungi_sh_unmatched.csv"),
  # Sample-type composition of GlobalFungi v5, worldwide and Canada-wide
  # (02_globalfungi_canada.R, Step 2b). Read by the manuscript Methods.
  gf_sample_type_tally = here::here("data_derived", "globalfungi_sample_type_tally.csv"),
  # Canadian samples by sample type, kept or dropped by the sample-type
  # inclusion list (02_globalfungi_canada.R, Step 2).
  gf_sample_type_filter = here::here("data_derived", "globalfungi_canada_sample_type_filter.csv"),
  gf_long_out      = here::here("data_derived", "globalfungi_canada_long.csv"),
  gb_long_out      = here::here("data_derived", "genbank_emf_canada_long.csv"),
  emf_combined     = here::here("data_derived", "emf_canada_combined.csv"),
  # GenBank records dropped by the location rule in 04_combine_ecm_dataset.R,
  # with the reason for each.
  genbank_excluded = here::here("data_derived", "genbank_excluded_non_canadian.csv"),
  # Families considered by the EcM family rule in 04_combine_ecm_dataset.R.
  ecm_family_rule_table = here::here("data_derived", "ecm_family_rule_table.csv"),
  emf_data         = here::here("data_derived", "emf_canada_em_only.csv"),

  # ---- derived: global GlobalFungi checkpoints (13, 14, 15, 21) ---------------
  gf_global_ecm_sample_ids   = here::here("data_derived", "checkpoints", "gf_global_ecm_sample_ids.csv"),
  gf_global_comparator_cheap = here::here("data_derived", "checkpoints", "gf_global_comparator_cheap.csv"),
  gf_global_comparator_volume = here::here("data_derived", "checkpoints", "gf_global_comparator_volume.csv"),
  gf_global_root_meta        = here::here("data_derived", "checkpoints", "gf_global_root_metadata.csv"),
  gf_global_sh_subset        = here::here("data_derived", "checkpoints", "gf_global_ecm_sh_subset.rds"),

  # ---- derived: host reference (from 05_fungalroot_hosts.R) ----------------
  fungalroot_sp     = here::here("data_derived", "clean_fungalroot_species.csv"),
  fungalroot_genera = here::here("data_derived", "clean_fungalroot_genera_table_s2.csv"),
  fungalroot_genus_all = here::here("data_derived", "fungalroot_genus_calls_all.csv"),
  host_species      = here::here("data_derived", "ecm_native_canada_host_species.csv"),

  # ---- derived: BIEN2 host rasters (from 07_host_range_rasters.R) -------------------
  bien_ranges        = here::here("data_derived", "checkpoints", "bien2_ecm_host_ranges.gpkg"),
  bien_richness      = here::here("data_derived", "spatial", "bien_host_richness_0.5deg.tif"),
  bien_species_stack = here::here("data_derived", "spatial", "bien_host_species_stack.tif"),
  bien_data_rich     = here::here("data_derived", "spatial", "bien_host_data_richness_0.5deg.tif"),
  bien_proportion    = here::here("data_derived", "spatial", "bien_host_data_proportion_0.5deg.tif"),

  # ---- derived: cross-referenced shortfall outputs ---------------------------
  gbif_ecm            = here::here("data_derived", "linnean", "linnean_gbif_ecm_canada.csv"),
  gbif_ecm_nosequence = here::here("data_derived", "linnean", "linnean_gbif_ecm_nosequence_canada.csv"),
  gbif_plotted_counts = here::here("data_derived", "linnean", "linnean_gbif_plotted_counts.csv"),
  # Table S4 by sequence matching (10_linnean.R, Step 6b). Raw GenBank
  # downloads for each candidate genus are cached in data_raw/ (they cannot be
  # reproduced exactly later); the per-genus result table feeds Table S4.
  table_s4_genbank_dir = here::here("data_raw", "genbank_genus_queries"),
  table_s4             = here::here("data_derived", "linnean", "linnean_table_s4.csv"),
  table_s4_sequences   = here::here("data_derived", "linnean", "linnean_table_s4_sequence_matches.csv"),
  # GBIF records of genera confirmed (Table S4, 10) to lack Canadian ITS
  # sequences: the orange points of Figure S5.
  gbif_ecm_nosequence_confirmed = here::here("data_derived", "linnean", "linnean_gbif_ecm_nosequence_confirmed_canada.csv"),
  eltonian_global        = here::here("data_derived", "eltonian", "eltonian_global_host_associations.csv"),
  eltonian_host_matching = here::here("data_derived", "eltonian", "eltonian_host_matching.csv"),
  # Objects built by 21_eltonian_canada.R and loaded by 22 and 23
  eltonian_canada_objects = here::here("data_derived", "checkpoints", "eltonian_canada_objects.rds"),
  prestonian_out      = here::here("data_derived", "prestonian", "prestonian_biotime_matches.csv"),
  darwinian_out       = here::here("data_derived", "darwinian", "darwinian_mycocosm_matches.csv"),

  # ---- figures (manuscript file names) ---------------------------------------
  # Main text
  fig_sampling_map      = here::here("figures", "Figure-01_sampling_map.png"),
  fig_sampling_map_grey = here::here("figures", "Figure-01_sampling_map_grey.png"),
  fig_wallacean_occ    = here::here("figures", "Figure-02_wallacean_occupancy.png"),
  fig_climate_gap      = here::here("figures", "Figure-03_climate_gap.png"),
  fig_climate_gap_grey = here::here("figures", "Figure-03_climate_gap_grey.png"),
  fig_host_bivariate      = here::here("figures", "Figure-04_host_bivariate_map.png"),
  fig_host_bivariate_grey = here::here("figures", "Figure-04_host_bivariate_map_grey.png"),
  fig_shortfalls_summary  = here::here("figures", "Figure-05_shortfalls_summary.png"),
  # Supplemental
  fig_dark_diversity      = here::here("figures", "Figure-S1_dark_diversity.png"),
  fig_dark_diversity_grey = here::here("figures", "Figure-S1_dark_diversity_grey.png"),
  fig_density_world    = here::here("figures", "Figure-S2_gf_sampling_density_world.png"),
  fig_depth_discard    = here::here("figures", "Figure-S3_depth_discard.png"),
  fig_ecozone_sampling      = here::here("figures", "Figure-S4_ecozone_sampling_map.png"),
  fig_ecozone_sampling_grey = here::here("figures", "Figure-S4_ecozone_sampling_map_grey.png"),
  fig_gbif_specimens      = here::here("figures", "Figure-S5_gbif_specimens.png"),
  fig_gbif_specimens_grey = here::here("figures", "Figure-S5_gbif_specimens_grey.png")
)
