# 05 — Post-merge QC of the cohort catalog

**Purpose.** This step audits the IsoMatch merge after the GTF merge:

* Does every transcript in the merged GTF appear in the count matrix?
* Do the IsoMatch FL counts reconcile with the per-donor SQANTI3 FL counts?
* What is in the count matrix that DTE and DTU will use (fl3_s3)?
* Which SQANTI3 structural categories do the retained transcripts come from?


**Depends on:** 04 (merged GTF, tracking file, count matrix, confidence filter) and 02 (per-donor `with_sr` classifications).

## Run order

| Script | What it does and output(s) (`results/05_postmerge_qc/`) |
|---|---|
| `05a_IsoMatch_GTF_to_Count_Audit.R` | transcript IDs in the GTF vs in the unfiltered count matrix, with tracking evidence for any missing;  `05a_merged_GTF_to_count_audit_with_sr_n276/` |
| `05b_IsoMatch_SQANTI3_FLNC_match.R` | disk-backed, resumable reconciliation of IsoMatch FL vs SQANTI3 FL per individual; `05b_QC_IsoMatch_FL_reconciliation_with_sr_n276/` |
| `05c_posit_isomatch_sqanti3_QC_sample_check.R` | sample and group plots of the 05b reconciliation; `05b_.../Sample_Reconciliation_Figures/` |
| `05d_post_isomatch_QC.R` | QC of the DTE/DTU input (`SCENARIO`, default fl3_s3): per-sample FL, transcript-to-gene mapping; `05d_DTE_DTU_input_QC_with_sr_n276/<scenario>/` |
| `05e_post_isomatch_structural_category_QC.R` | structural categories of the retained transcripts, recovered from the tracking file and per-donor SQANTI3; used by 10a; `05e_postmerge_moderate_structural_QC_with_sr_n276/` |
