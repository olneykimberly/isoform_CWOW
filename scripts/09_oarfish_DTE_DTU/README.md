# 09 — Quantification-based analyses: filter sensitivity, design check, DTE (DESeq2) and DTU (satuRn)

**Purpose.** This step tests transcripts for differential expression (DTE) and differential usage (DTU) between neuropathological groups, using Oarfish transcript quantification.

**Inputs.** The full-cohort Oarfish quantification of the curated 07 reference, from the Snakemake workflow (`quantify` target). 09a2, 09b and 09c have not yet been run on it.

**Depends on:**

* 04: confidence filter, merge manifest;
* 06a: augmented metadata, covariates;
* 02: per-donor Oarfish quantifications in `grandcanyon_results/`.

## Run order (R, Posit Workbench; paths from `../cwow_plot_functions.R`)

| Script | What it does | Output (`results/09_oarfish_DTE_DTU/`) |
|---|---|---|
| `09a_PreDTE_OARFISH_FilterInvestigation.R` | incremental filter sensitivity of the Oarfish counts (no model fitting); only quantifications newer than the merged GTF are used | `09a_Oarfish_Filter_Sensitivity_with_sr_n276/` |
| `09a2_PostQuant_Covariate_Design_Check.R` | **post-quantification covariate check of the 09b design**, on the counts 09b fits: same quants, whitelist, ≥ 5 in ≥ 10 filter and metadata coding as 09b. Repeats the 06a/06b checks (size factors, PCA, PC associations, CCA, SMRT-run confounding, design rank, run-pair partial F on PCs, variance partition with run_pair). Adds per-transcript nested F tests (run_pair given the rest; group with and without run_pair) and a left-out-variable check (partial F on PCs beyond the design; PCA of residuals). No DESeq2 fit; no covariate is chosen automatically | `09a2_PostQuant_Covariate_Design_Check_with_sr_n276/` (start with `99_design_check_summary.txt`) |
| `09b_DTE_Oarfish_IsoMatchMerge.R` | DESeq2 DTE: fl3_s3 transcripts, then ≥ 5 estimated counts in ≥ 10 samples; counts rounded once after filtering; design `~0 + group + Age + RIN + run_pair + sex`; one fit for 10 disease contrasts, plus a separate fit adding TDP-43 status | `09b_DTE_Oarfish_IsoMatchMerge_with_sr_n276/snapshot_<time>/` (immutable, one per run) |
| `09c_DTU_satuRn_Oarfish_IsoMatchMerge.R` | satuRn DTU on the same transcripts, samples and covariates as the DTE snapshot it uses (gene ≥ 5 counts in ≥ 10 samples, pooled isoform proportion ≥ 0.01, ≥ 2 isoforms per gene) | `09c_DTU_satuRn_pairwise_prop01_gene5_samples10_with_sr_n276/` (records `DTE_snapshot_used.txt`) |

Run 09a2 before 09b, and 09b before 09c. If 09a2 does not support the design, change the formula in 09b (and the matching one in 09c) before fitting. The DTE snapshots and the DTU results are the **final analysis outputs**; 10 and 11 annotate and plot them without refitting.

### 09a2 questions and where the answers are

| Question | Files |
|---|---|
| Is the 09b design estimable? | `11_design_rank_and_estimability.tsv`, `11_incremental_rank_group_and_run.tsv`, `10_group_run_pair_confounding_test.tsv` |
| Is run_pair still needed? | `12_PC1_10_run_and_group_partial_F_tests.tsv`, `13_nested_F_test_summary.tsv` (share of transcripts with a run_pair effect; group calls with vs without run_pair), `16_variance_partition_summary.tsv` |
| Does a PC track something left out of the model? | `14_PC1_10_left_out_variable_partial_F.tsv` (PMI, brain weight, Braak, Thal, cingulate LB, TDP-43, library size, detected transcripts, size factor, SMRT-cell pair), `15_residual_PC1_10_left_out_R2.tsv` |

The F tests use linear models on log2 normalized counts: they screen the design and do not replace the DESeq2 fit. 09a2 runs on the transcripts 09b keeps, roughly as many as the candidate reference holds, so give the R session enough memory (about the same as 09b). The filtered matrix is cached in the output folder and reused while the quants are unchanged.
