# 01 — Short-read RNA-seq: download from SRA and align to the sex-matched genome

**Purpose.** This step downloads the CWOW bulk short-read RNA-seq for every donor from SRA/ENA (BioProject **PRJNA1023207**; Olney et al. 2025, *Brain* 148:69–88, [doi:10.1093/brain/awae202](https://doi.org/10.1093/brain/awae202)). It then runs the original trimming, alignment and duplicate-marking pipeline against the **sex-matched genome**:

* **males:** XY chrY-PAR-masked (`STAR_INDEX_XY`)
* **females:** XX chrY-masked (`STAR_INDEX_XX`)

Two downstream inputs come from these alignments: the STAR splice junctions (SQANTI3 junction support in 02/07, IsoQuant correction in 08) and the gene counts.

**Which donors.** Males are aligned here to the XY genome (see [../00_reference_genome](../00_reference_genome/README.md)). Females keep the original TGen run on the XX genome; `SET=all` reproduces it, for example on a new system.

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
| `01_PrepareSamples.py` | login node | joins the ENA report with the donor table → `00_samples/samples_<set>.tsv`, one row per donor (task id = array index) |
| `02_BuildSTARIndex.slurm` | 1 job, 16 CPU, 96 GB | STAR index of the XY chrY-PAR-masked genome (`GENOME=XX` builds the XX index on a new system) |
| `03_DownloadSRA.slurm` | array, 8 CPU, 16 GB | `.sra` from NCBI's AWS copy (`SRA_URL`, about 40 MB/s; ENA's HTTPS server gave < 1 MB/s and dropped connections) → `vdb-validate` → `fasterq-dump --split-files`; spots must equal the run's `sra_read_pairs`; gzipped with `pigz`. Needs sra-tools (`ENV_SRA`). |
| `04_TrimAlign.slurm` | array, 16 CPU, 64 GB | bbduk → STAR (sex-matched index) → Picard → index; moves the SJ.out.tab to `STAR_SJ/`. Fails unless STAR input pairs = trimmed pairs and primary BAM records = 2 × pairs. |
| `05_Summarize.slurm` → `05_Summarize.py` | 1 job | per-donor summary (mapping, chrX/chrY region counts, chrY gene counts) and the manifest of all 276 donors' STAR BAM and SJ files |

```bash
cd scripts/01_short_read_alignment
source config.sh
python 01_PrepareSamples.py --donors "$DONOR_SJ_FILES" --project "$SRA_PROJECT" --ena-api "$ENA_API" \
  --raw-dir "$RAW_FQ_DIR" --trim-dir "$TRIM_FQ_DIR" --new-star-dir "$NEW_STAR_DIR" --sj-dir "$STAR_SJ_DIR" \
  --set males --outdir "$RA_SAMPLES"                                     # --set all for every donor
J_IDX=$(sbatch --parsable 02_BuildSTARIndex.slurm)
J_DL=$(sbatch --parsable --array=1-185%10 03_DownloadSRA.slurm)
J_AL=$(sbatch --parsable --dependency=afterok:${J_IDX},aftercorr:${J_DL} --array=1-185%20 04_TrimAlign.slurm)
sbatch --dependency=afterok:${J_AL} 05_Summarize.slurm
# every donor: SET=all with --array=1-276 for 03 and 04, and SET=all for 05
```

Every step can be resubmitted: finished donors (`.done`) are skipped. A failed download starts that donor again.

## Inputs and outputs

* **Inputs:**
  * the ENA report;
  * `donor_SJ_files.tsv`;
  * the genomes and STAR indexes in `GRCH38_DIR`;
  * `ADAPTERS`.
* **Outputs.** Every donor's junctions go to `STAR_SJ/<NPID>_STAR_<XY|XX>.bamSJ.out.tab` (repository root, not in git), next to the female donors' original ones. Everything else is outside the repository, under `BULKRNA_DIR`:

```
realign_XY/00_samples/       samples_<set>.tsv, ENA_PRJNA1023207_filereport.tsv, tool_versions.tsv, env .yml
realign_XY/01_raw_fastq/     <SRR>_{1,2}.fastq.gz           temporary, deleted after alignment (KEEP_RAW_FASTQ=0)
realign_XY/02_trimmed_fastq/ <NPID>_trimmed_R{1,2}.fastq.gz  kept (KEEP_TRIMMED_FASTQ=1)
realign_XY/03_summary/       realign_summary.tsv/.json, gene_counts.tsv,
                             donor_STAR_bams.tsv  (RA_MANIFEST: all 276 donors -> read by 07 and 08)
starAligned_XY/              <NPID>_STAR_sort_mkdup_rdgrp_XY.bam(.bai),
                             <NPID>_STAR_XY.bam{ReadsPerGene.out.tab,Log.final.out,Aligned.toTranscriptome.out.bam},
                                region_counts.tsv, realign_stats.json, Picard metrics
```

About 11 GB per donor for the BAM and 17 GB for the transcriptome BAM (`KEEP_TRANSCRIPTOME_BAM=0` drops the latter). Scratch use is about 50 GB per running task.

## Status (2026-12-21)

* Done: environment; XY STAR index.
* Not done: downloads and alignments of the 185 males (run them with the Snakemake workflow, `short_reads` target).
