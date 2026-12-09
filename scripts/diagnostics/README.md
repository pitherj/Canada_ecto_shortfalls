# Diagnostics

Checks whose results are reported in Supplemental Materials SM1. No other
script reads their outputs. `run_all.R` runs them last, after the analysis
scripts. To run one on its own, from the project root:

```bash
Rscript scripts/diagnostics/<script>.R
```

Outputs go to `data_derived/diagnostics/`. The numbers SM1 prints are also
saved in `data_derived/values/diag_genbank_location_values.csv` and
`data_derived/values/diag_its1_values.csv`.

| Script | What it checks | Run after |
|---|---|---|
| `its1_exclusion_check.R` | What Canada's ITS1-only GlobalFungi samples would add (EcM SH codes, named species, grid cells) if they were not excluded. Several minutes (reads the 13 GB matrix). | `02`–`04` |
| `genbank_location_summary.R` | What the GenBank location rule in `04` kept and dropped, by reason; countries named by dropped records; kept records whose coordinates disagree with their "Canada" field; EcM taxa carried only by dropped records. | `04` |

The GlobalFungi sample-type tallies need no separate check: `02_globalfungi_canada.R`
writes `globalfungi_sample_type_tally.csv` and
`globalfungi_canada_sample_type_filter.csv`, and `21_eltonian_canada.R` writes
`eltonian_sample_type_tally_canada_all.csv`.
