# 06 — Pre-curation covariate check, donor metadata and filter sensitivity

**Purpose.** This step is a **pre-curation** check. It runs on the merged FL count matrix after the cohort confidence filter (fl3_s3), before cohort SQANTI3, the structural filter and Oarfish quantification (all in 07):

* RIN, PMI and other measures in the metadata;
* normalization;
* PCA, CCA and variance partition;
* confounding by SMRT sequencing run;
* how many transcripts the global FL support thresholds keep.

06a is also the **source of the augmented donor metadata** (workbook RIN, both SMRT-cell read-group IDs, run pairs) used by 07, 08 and 09.

The covariate conclusions here describe the FL counts of the uncurated catalog, not the counts DTE fits. Before trusting the DTE results, confirm the design on the Oarfish counts of the final reference with [09a2](../09_oarfish_DTE_DTU/README.md).

**Depends on:** 04 (confidence-filtered counts), 02 (GrandCanyon JSONs, which give each donor's two SMRT-cell read-group IDs) and the cohort sheet.

## Run order

| Script | What it does | Output (`results/06_covariate_and_filter_qc/`) |
|---|---|---|
| `06a_PreDTE_covariate_assessment.R` | technical QC, RIN associations, normalization diagnostics, PCA by covariates, CCA, variance partition; **writes `CWOW_n276_DTE_metadata_RIN_SMRTcell_RGID_augmented.tsv`** | `06a_QC_technical_RIN_normalization_CCA_with_sr_n276/` |
| `06b_PreDTE_SMRT_Run_Confounding_PC_Assessment.R` | SMRT-run confounding with group, and expression-PC associations | `06a_.../` (subfolder) |
| `06c_PreDTE_SQANTI3_FilterInvestigation.R` | transcripts kept at each FL threshold pair (no model fitting; no SQANTI3 is run) | `06c_Global_Filter_Sensitivity_with_sr_n276/<scenario>/` |

The augmented metadata is an intermediate input to 07 (pilot donors), 08 and 09. The other outputs are QC. The same checks are repeated after quantification by `09a2`.
