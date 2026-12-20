# 03 — Pre-merge QC of the per-sample transcript models

**Purpose.** This step summarizes the 276 donors' GrandCanyon SQANTI3 `with_sr` rescued classifications **before the GTF merge**: structural categories, yield, transcript lengths, and quality indicators by group and sex. It also describes the final cohort (demographics, TDP-43 status). Each sample-level model counts as one observation; these are not merged transcripts.

**Depends on:** 02 (`results/02_grandcanyon_discovery/grandcanyon_results/`) and the cohort sheet `metadata/CWOW_full_long_read_cohort_n276.csv`.

## Run order (R, Posit Workbench; paths from `here::here()`)

| Script | What it does | Output (`results/03_premerge_qc/`) |
|---|---|---|
| `03a_PreMerge_SQANTI3_QC.R` | per-donor and per-group structural categories, FL yield, lengths, QC tables and figures | `03a_premerge_SQANTI3_QC_with_sr_n276/` |
| `03b_cohort_summary.R` | confirms the `with_sr` outputs for every donor; cohort characteristics table; excluded donors (none) | `03b_cohort_demographics_n276/cohort_characteristics.csv`, `CWOW_excluded_samples.csv` |
| `03c_TDP43_sample_status.R` | TDP-43 status by neuropathological group | `03b_cohort_demographics_n276/TDP43_plots/` |

**Inputs:** `<sample>.sqanti3_with_sr_rescued_classification.txt` for each donor, and the cohort sheet.
**Outputs:** QC tables and figures only. They are not used as inputs by later steps.
