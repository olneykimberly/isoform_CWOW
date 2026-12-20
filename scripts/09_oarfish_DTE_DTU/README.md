# 09 — Quantification-based analyses: filter sensitivity, DTE (DESeq2) and DTU (satuRn)

**Purpose.** This step tests transcripts for differential expression (DTE) and differential usage (DTU) between neuropathological groups, using Oarfish transcript quantification.

**Current inputs are preliminary.** They are GrandCanyon's first-pass Oarfish 0.10.0 runs against the full IsoMatch merge, restricted to the fl3_s3 transcripts. 09b and 09c have not yet been run on the 276-donor merge; the earlier 274-donor results are in `results/legacy_without_sr_n274/`. The final analyses will use the full-cohort Oarfish quantification of the curated 07 reference, once the pilot is reviewed.

**Depends on:**

* 04: confidence filter, merge manifest;
* 06a: augmented metadata, covariates;
* 02: per-donor Oarfish quantifications in `grandcanyon_results/`.

## Run order (R, Posit Workbench; paths from `../cwow_plot_functions.R`)

| Script | What it does | Output (`results/09_oarfish_DTE_DTU/`) |
|---|---|---|
| `09a_PreDTE_OARFISH_FilterInvestigation.R` | incremental filter sensitivity of the Oarfish counts (no model fitting); only quantifications newer than the merged GTF are used | `09a_Oarfish_Filter_Sensitivity_with_sr_n276/` |
| `09b_DTE_Oarfish_IsoMatchMerge.R` | DESeq2 DTE: fl3_s3 transcripts, then ≥ 5 estimated counts in ≥ 10 samples; counts rounded once after filtering; design `~0 + group + Age + RIN + run_pair + sex`; one fit for 10 disease contrasts, plus a separate fit adding TDP-43 status | `09b_DTE_Oarfish_IsoMatchMerge_with_sr_n276/snapshot_<time>/` (immutable, one per run) |
| `09c_DTU_satuRn_Oarfish_IsoMatchMerge.R` | satuRn DTU on the same transcripts, samples and covariates as the DTE snapshot it uses (gene ≥ 5 counts in ≥ 10 samples, pooled isoform proportion ≥ 0.01, ≥ 2 isoforms per gene) | `09c_DTU_satuRn_pairwise_prop01_gene5_samples10_with_sr_n276/` (records `DTE_snapshot_used.txt`) |

Run 09b before 09c. The DTE snapshots and the DTU results are the **final analysis outputs**; 10 and 11 annotate and plot them without refitting.
