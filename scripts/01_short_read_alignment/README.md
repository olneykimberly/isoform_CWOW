# 01 — Short-read RNA-seq: download from SRA and align to the sex-matched genome

**Purpose.** This step downloads the CWOW bulk short-read RNA-seq for every donor from SRA/ENA (BioProject **PRJNA1023207**; Olney et al. 2025, *Brain* 148:69–88, [doi:10.1093/brain/awae202](https://doi.org/10.1093/brain/awae202)). It then runs the original trimming, alignment and duplicate-marking pipeline against the **sex-matched genome**:

* **males:** XY chrY-PAR-masked (`STAR_INDEX_XY_PARMASKED`)
* **females:** XX chrY-masked (`STAR_INDEX_XX`)

Two downstream inputs come from these alignments: the STAR splice junctions (SQANTI3 junction support in 02/07, IsoQuant correction in 08) and the gene counts.

**Why re-align.** The original male alignments used the legacy XY genome, which has distal chrY masked and PAR1 unmasked (see [../00_reference_genome](../00_reference_genome/README.md)). Females were aligned correctly, so for them `SET=all` reproduces the original run, for example on a new system.

**Depends on:** 00 (genomes). The donor table is `references/cwow_reference_curation/short_read_junctions/donor_SJ_files.tsv` (sample_id, sex, original SJ file → NPID; written by 07/00b). The same SRA runs are listed in [metadata/CWOW_n276_short_read_SRA_runs.tsv](../../metadata/CWOW_n276_short_read_SRA_runs.tsv).

## Data: which reads belong to which donor

* PRJNA1023207 holds 609 paired-end runs, one per donor. The ENA `sample_alias` is the donor's NPID, e.g. `NA19-060`, which is also the `NPID` column of the cohort sheet.
* All 276 CWOW donors match exactly one run (91 F, 185 M; 1.5 TB of FASTQ). The SRA sample title states the same sex for every donor.
* ENA serves the same FASTQs as SRA, over HTTPS and with MD5 checksums:

```bash
curl "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1023207&result=read_run&fields=run_accession,sample_alias,sample_title,library_layout,read_count,fastq_ftp,fastq_md5,fastq_bytes&format=tsv"
```

Why SRA and not the existing BAMs:

* the original STAR run kept no unmapped reads (`--outSAMunmapped None`, about 13 % of pairs);
* the original trimmed FASTQs were deleted.

## What is run (the original commands, plus one change)

The commands are those of `bulkRNA/scripts/snakemake/trim.Snakefile` and `SCC.star.Snakefile`; the versions are those of `LBD.yml`.

| Step | Tool | Command |
|---|---|---|
| trim | bbduk (bbmap 38.90) | `ktrim=r k=23 mink=11 hdist=1 tpe tbo ref=adapters.fa` (`ADAPTERS`: the TGen 3-sequence TruSeq file, not bbmap's bundled one) |
| index | STAR 2.7.10a | `--runMode genomeGenerate`, GENCODE v38 GTF, default `--sjdbOverhang 100` |
| align | STAR 2.7.10a | `--twopassMode Basic --quantMode TranscriptomeSAM GeneCounts --outSAMtype BAM Unsorted` **`+ --outSAMunmapped Within`** |
| post-process | Picard 2.26.10 | `SortSam SORT_ORDER=coordinate` → `MarkDuplicates` → `AddOrReplaceReadGroups`, then `samtools index` |

**The only deliberate change is `--outSAMunmapped Within`.** It keeps every read in the BAM and does not change any alignment.

## Run order

All settings are in `config.sh`, which sources `../cwow_config.sh`. `SET=males` (185 donors) is the default; `SET=all` covers all 276 donors.

| Script | Where | What it does |
|---|---|---|
| `00_setup_env.sh` | login node, once | conda env `star_realign_v2` with the original tool versions; writes `00_samples/tool_versions.tsv` |
| `01_PrepareSamples.py` | login node | joins the ENA report with the donor table (and, if present, the original STAR logs and BAM headers) → `00_samples/samples_<set>.tsv`, one row per donor (task id = array index) |
| `02_BuildSTARIndex.slurm` | 1 job, 16 CPU, 96 GB | STAR index of the XY chrY-PAR-masked genome (`GENOME=XX` builds the XX index on a new system) |
| `03_DownloadENA.slurm` | array, one task per donor | `curl` with resume and retries; MD5 must match ENA |
| `04_TrimAlign.slurm` | array, 16 CPU, 64 GB | bbduk → STAR (sex-matched index) → Picard → index. Fails unless STAR input pairs = trimmed pairs and primary BAM records = 2 × pairs. |
| `05_Summarize.slurm` → `05_Summarize.py` | 1 job | per-donor summary (old vs new where the original run exists) and the manifest of all 276 donors' STAR BAM and SJ files |

```bash
cd scripts/01_short_read_alignment
source config.sh
python 01_PrepareSamples.py --donors "$DONOR_SJ_FILES" --project "$SRA_PROJECT" --ena-api "$ENA_API" \
  --old-star-dir "$OLD_STAR_DIR" --xy-tag "$XY_TAG" --raw-dir "$RAW_FQ_DIR" --trim-dir "$TRIM_FQ_DIR" \
  --new-star-dir "$NEW_STAR_DIR" --set males --outdir "$RA_SAMPLES"      # --set all for every donor;
                                                                         # drop --old-star-dir on a new system
J_IDX=$(sbatch --parsable 02_BuildSTARIndex.slurm)
J_DL=$(sbatch --parsable --array=1-185%10 03_DownloadENA.slurm)
J_AL=$(sbatch --parsable --dependency=afterok:${J_IDX},aftercorr:${J_DL} --array=1-185%20 04_TrimAlign.slurm)
sbatch --dependency=afterok:${J_AL} 05_Summarize.slurm
# every donor: SET=all with --array=1-276 for 03 and 04, and SET=all for 05
```

Every step can be resubmitted: finished donors (`.done`) are skipped, and partial downloads resume.

## Inputs and outputs

* **Inputs:**
  * the ENA report;
  * `donor_SJ_files.tsv`;
  * the genomes and STAR indexes in `GRCH38_DIR`;
  * `ADAPTERS`;
  * optional: the original run in `BULKRNA_DIR/starAligned_SCC` (read groups and old-vs-new checks).
* **Outputs (outside the repository, under `BULKRNA_DIR`).** The names still carry the old `XY_v2` / `XYv2` label (`XY_TAG`) so that existing outputs stay valid.

```
realign_XY_v2/00_samples/       samples_<set>.tsv, ENA_PRJNA1023207_filereport.tsv, tool_versions.tsv, env .yml
realign_XY_v2/01_raw_fastq/     <SRR>_{1,2}.fastq.gz           temporary, deleted after alignment (KEEP_RAW_FASTQ=0)
realign_XY_v2/02_trimmed_fastq/ <NPID>_trimmed_R{1,2}.fastq.gz  kept (KEEP_TRIMMED_FASTQ=1)
realign_XY_v2/03_summary/       realign_summary.tsv/.json, gene_counts_old_vs_new.tsv,
                                donor_STAR_bams_XYv2.tsv  (RA_MANIFEST: all 276 donors -> read by 07 and 08)
starAligned_XY_v2/              <NPID>_STAR_sort_mkdup_rdgrp_<XYv2|XX>.bam(.bai),
                                <NPID>_STAR_<tag>.bam{SJ.out.tab,ReadsPerGene.out.tab,Log.final.out,Aligned.toTranscriptome.out.bam},
                                region_counts.tsv, realign_stats.json, Picard metrics
```

About 11 GB per donor for the BAM and 17 GB for the transcriptome BAM (`KEEP_TRANSCRIPTOME_BAM=0` drops the latter). Scratch use is about 50 GB per running task.

## Status (2026-12-20)

* Done:
  * environment;
  * `samples_males.tsv` (185 donors);
  * XY chrY-PAR-masked STAR index.
* Test donor 1 (NA19-060) is **not done**:
  * Its download failed the MD5 check on `_2.fastq.gz`: the transfer was interrupted (`curl: (18)`).
  * Its alignment task failed because the index was still building.
  * **Resubmit both** before the rest.
* Downstream: 08 should read `RA_MANIFEST` once it exists. Rebuilding the 07 short-read junction table from the manifest's `sj_file` column belongs to the planned male re-run.
