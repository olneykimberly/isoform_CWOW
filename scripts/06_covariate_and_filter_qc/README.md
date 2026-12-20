# 06 — Covariates and filter sensitivity (before quantification and DTE)

**Purpose.** This step chooses covariates and checks filter sensitivity on the merged FL count matrix before DTE:

* RIN, PMI and clinical traits;
* normalization;
* PCA, CCA and variance partition;
* confounding by SMRT sequencing run;
* how many transcripts the global FL support thresholds keep.

06a writes the **augmented donor metadata** used by 07, 08 and 09.

**Depends on:** 04 (confidence-filtered counts), 02 (GrandCanyon JSONs, which give each donor's two SMRT-cell read-group IDs) and the cohort sheet.

## Run order (R, Posit Workbench; paths from `../cwow_plot_functions.R`)

| Script | What it does | Output (`results/06_covariate_and_filter_qc/`) |
|---|---|---|
| `06a_PreDTE_covariate_assessment.R` | technical QC, RIN associations, normalization diagnostics, PCA by covariates, CCA, variance partition; **writes `CWOW_n276_DTE_metadata_RIN_SMRTcell_RGID_augmented.tsv`** | `06a_QC_technical_RIN_normalization_CCA_with_sr_n276/` |
| `06b_PreDTE_SMRT_Run_Confounding_PC_Assessment.R` | SMRT-run confounding with group, and expression-PC associations | `06a_.../` (subfolder) |
| `06c_PreDTE_SQANTI3_FilterInvestigation.R` | transcripts kept at each FL threshold pair (no model fitting) | `06c_Global_Filter_Sensitivity_with_sr_n276/<scenario>/` |

The augmented metadata is an intermediate input to 07 (pilot donors), 08 and 09. The other outputs are QC.
