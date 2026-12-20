# 04 — Cohort GTF merge (IsoMatch), FL count matrix and cohort confidence filter

**Purpose.** This step merges the 276 per-donor transcript models (`with_sr` rescued GTFs from 02) into one cohort catalog with [IsoMatch](https://github.com/zhengxinchang/isomatch) 0.6.2. It then builds the merged full-length (FL) read count matrix, checks that no FL reads are lost, and computes the cohort confidence scenarios.

**This is the GTF-merge step:** 02 and 03 come before it; 05 onwards work on the merged catalog. Adapted from [mojcastampar/Kinnex_PacBio_Project](https://github.com/mojcastampar/Kinnex_PacBio_Project).

**Depends on:** 02:

* `grandcanyon_results/.../<sample>.sqanti3_with_sr_rescued.gtf` and `..._classification.txt`;
* `SQANTI3_with_sr_completion_check/SQANTI3_with_sr_all_samples.tsv`.

The merge uses `XY_LEGACY_FASTA` (`gffread -g`, `isomatch --ref-fa`) and `GENCODE_GTF`.

## Run order

Submit from this folder and wait for each job. Paths come from `../cwow_config.sh`; logs go to `logs/`.

| Script | What it does | Resources |
|---|---|---|
| `01_GTFPreprocessing.slurm` | checks both `with_sr` files of each donor, then `gffread` + sort; writes the merge manifest. Donors with missing or empty files are skipped and listed. | compute |
| `02_Merging.slurm` | `isomatch merge --tss-wob 150 --tes-wob 150` | about 2 h, < 1 GB |
| `03_PostMergeQC.slurm` → `04_Scalable_PostMergeQC_with_sr.py` | `isomatch classify` (GENCODE v38); joins the tracking file with each donor's SQANTI3 FL counts into the count matrix; **FL audit** (every donor's FL total must map to merged models); merge QC plots | 8 CPU, 120 GB |
| `05_ConfidenceFilter.slurm` → `05_CohortConfidenceFilter_with_sr.py` | scenarios `flN_sM` (≥ N FL reads in ≥ M donors): fl1_s1, fl2_s2, **fl3_s3**, fl5_s5, fl10_s10, fl20_s20; no category restriction | 4 CPU, 64 GB |

```bash
cd scripts/04_isomatch_merge
sbatch 01_GTFPreprocessing.slurm      # log should report 276 of 276; skipped_samples.tsv header only
sbatch 02_Merging.slurm
sbatch 03_PostMergeQC.slurm
sbatch 05_ConfidenceFilter.slurm
```

## Outputs (`results/04_isomatch_merge/`)

| Path | Contents |
|---|---|
| `01_sorted_gtfs/`, `manifest_allSamples.txt`, `skipped_samples.tsv` | sorted input GTFs and the merge manifest (276 donors, none skipped) |
| `02_out_CWOWSamplesCohort/` | `CWOWSamplesCohort.merged.gtf.gz` (**7,881,830 models**), `.track.tsv.gz`, post-merge classification |
| `03_qc_results_CWOWSamplesCohort_with_sr/` | `with_sr_merged_raw_count_matrix_unfiltered.tsv` (7,845,871 × 276; 2.41 billion FL reads), `with_sr_FL_count_mapping_audit.tsv`, QC plots |
| `04_confidence_filter_with_sr_n276/` | `<scenario>/CWOW_with_sr_n276.confidence_filtered.{gtf.gz,counts.tsv.gz}`, `transcript_to_gene`, `filter_summary.json`; `CWOW_with_sr_n276.filter_audit.tsv.gz`, `scenario_summary.tsv` |
| `run_summary.tsv`, `logs/` | sample count, wall time, peak RAM |

R scripts in 05, 06 and 09 find these files through `confidence_filter_file()` in `../cwow_plot_functions.R`. Step 07 reads the merged GTF, the count matrix and the audit.

**Merge classification (GENCODE v38).**

| Category | Share |
|---|---|
| FSM | 17.9 % |
| ISM | 35.3 % |
| NIC | 10.3 % |
| NNC | 12.0 % |
| genic intron | 11.9 % |
| genic | 4.2 % |
| antisense | 3.9 % |
| intergenic | 3.8 % |
| fusion | 0.7 % |

99.8 % of models have only canonical junctions. Most models have low support and appear in single samples; 07 filters them.

## Environment (once)

```bash
conda create -n isomatch_qc_env -c conda-forge -c bioconda python=3.10 gffread pip pandas numpy matplotlib seaborn plotly sysstat -y
conda activate isomatch_qc_env && pip install kaleido==0.2.1
git clone https://github.com/zhengxinchang/isomatch.git && cd isomatch
conda install -c conda-forge rust -y && cargo install --path .    # or the v0.6.2 release binary
```

The SLURM scripts activate `isomatch_qc_env` and add `~/.cargo/bin` to `PATH`. The earlier merge without short-read support (274 donors) is kept in `../legacy/isomatch_merge_without_sr_n274/` and `results/legacy_without_sr_n274/`.
