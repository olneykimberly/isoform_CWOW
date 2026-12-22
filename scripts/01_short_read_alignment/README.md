# 01 — Short-read RNA-seq: download from SRA and align to the sex-chromosome informed genome

**Purpose.** This step downloads the CWOW bulk short-read RNA-seq for every individual from SRA (BioProject **PRJNA1023207**; Olney et al. 2025, *Brain* 148:69–88, [doi:10.1093/brain/awae202](https://doi.org/10.1093/brain/awae202)). It then runs the original trimming, alignment and duplicate-marking pipeline against the **sex-matched genome**:

* **males:** XY chrY-PAR-masked (`STAR_INDEX_XY`)
* **females:** XX chrY-masked (`STAR_INDEX_XX`)

Two downstream inputs come from these alignments: the STAR splice junctions (SQANTI3 junction support, and IsoQuant correction) and the gene counts.

**Which individuals.** Males are aligned here to the XY genome and females to an XX genome (see [../00_reference_genome](../00_reference_genome/README.md)). `SET=all` reproduces it, for example on a new system. In the Snakemake workflow, every individual is downloaded and trimmed with the same bbduk parameters, and the trimmed FASTQ are kept for short-read transcript quantification. 

**Depends on:** 00 (genomes). The individual table is `references/cwow_reference_curation/short_read_junctions/individual_SJ_files.tsv` (sample_id, sex, original SJ file → NPID). The same SRA runs are listed in [metadata/CWOW_n276_short_read_SRA_runs.tsv](../../metadata/CWOW_n276_short_read_SRA_runs.tsv).

## Data: which reads belong to which individual

* PRJNA1023207 holds 609 paired-end runs, one per individual. The ENA `sample_alias` is the individual's NPID, e.g. `NA19-060`, which is also the `NPID` column of the cohort sheet.
* All 276 CWOW individuals match exactly one run (91 F, 185 M; 1.5 TB of FASTQ). The SRA sample title states the same sex for every individual.
* ENA serves the same FASTQs as SRA, over HTTPS and with MD5 checksums:

```bash
curl "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1023207&result=read_run&fields=run_accession,sample_alias,sample_title,library_layout,read_count,fastq_ftp,fastq_md5,fastq_bytes&format=tsv"
```


## What is run (the original commands, plus one change)

The commands are those of `bulkRNA/scripts/snakemake/trim.Snakefile` and `SCC.star.Snakefile`; the versions are those of `LBD.yml`.

| Step | Tool | Command |
|---|---|---|
| trim | bbduk (bbmap 38.90) | `ktrim=r k=23 mink=11 hdist=1 tpe tbo ref=adapters.fa` (`ADAPTERS`: the TGen 3-sequence TruSeq file, not bbmap's bundled one) |
| index | STAR 2.7.10a | `--runMode genomeGenerate`, GENCODE v38 GTF, default `--sjdbOverhang 100` |
| align | STAR 2.7.10a | `--twopassMode Basic --quantMode TranscriptomeSAM GeneCounts --outSAMtype BAM Unsorted` **`+ --outSAMunmapped Within`** |
| post-process | Picard 2.26.10 | `SortSam SORT_ORDER=coordinate` → `MarkDuplicates` → `AddOrReplaceReadGroups`, then `samtools index` |

**The only deliberate change is `--outSAMunmapped Within`.** It keeps every read in the BAM and does not change any alignment. Might be helpful later to further investigate X-Y exons.

## Run order

All settings are in `config.sh`, which sources `../cwow_config.sh`. `SET=all` covers all 276 individuals.

| Script | Where | What it does |
|---|---|---|
| `00_setup_env.sh` | login node, once | conda env `star_realign_v2` with the original tool versions; writes `00_samples/tool_versions.tsv` |
| `01_PrepareSamples.py` | login node | joins the ENA report with the individual table → `00_samples/samples_<set>.tsv`, one row per individual (task id = array index) |
| `02_BuildSTARIndex.slurm` | 1 job, 16 CPU, 96 GB | STAR index of the XY chrY-PAR-masked genome (`GENOME=XX`: the XX chrY-masked genome) |
| `03_DownloadSRA.slurm` | array, 8 CPU, 16 GB | `.sra` from NCBI's AWS copy (`SRA_URL`, about 40 MB/s; ENA's HTTPS server gave < 1 MB/s and dropped connections) → `vdb-validate` → `fasterq-dump --split-files`; spots must equal the run's `sra_read_pairs`; gzipped with `pigz`. Needs sra-tools (`ENV_SRA`). |
| `04_TrimAlign.slurm` | array, 16 CPU, 64 GB | bbduk → STAR (sex-matched index) → Picard → index; moves the SJ.out.tab to `STAR_SJ/`. Fails unless STAR input pairs = trimmed pairs and primary BAM records = 2 × pairs. |
| `04a_Trim.slurm` | array, 8 CPU, 16 GB | bbduk only (the trim block of `04_TrimAlign.slurm`, same files and `.done` marker), for individuals not re-aligned; fails unless both trimmed mates have the same read count. |
| `05_Summarize.slurm` → `05_Summarize.py` | 1 job | per-individual summary (mapping, chrX/chrY region counts, chrY gene counts) and the manifest of all 276 individuals' STAR BAM and SJ files |

```bash
cd scripts/01_short_read_alignment
source config.sh
python 01_PrepareSamples.py --individuals "$individual_SJ_FILES" --project "$SRA_PROJECT" --ena-api "$ENA_API" \
  --raw-dir "$RAW_FQ_DIR" --trim-dir "$TRIM_FQ_DIR" --new-star-dir "$NEW_STAR_DIR" --sj-dir "$STAR_SJ_DIR" \
  --set males --outdir "$RA_SAMPLES"                                     # --set all for every individual
J_IDX=$(sbatch --parsable 02_BuildSTARIndex.slurm)
J_DL=$(sbatch --parsable --array=1-185%10 03_DownloadSRA.slurm)
J_AL=$(sbatch --parsable --dependency=afterok:${J_IDX},aftercorr:${J_DL} --array=1-185%20 04_TrimAlign.slurm)
sbatch --dependency=afterok:${J_AL} 05_Summarize.slurm
# every individual: SET=all with --array=1-276 for 03 and 04, and SET=all for 05
```

Every step can be resubmitted: finished individuals (`.done`) are skipped. A failed download starts that individual again.

## Inputs and outputs

* **Inputs:**
  * the ENA report;
  * `individual_SJ_files.tsv`;
  * the genomes and STAR indexes in `GRCH38_DIR`;
  * `ADAPTERS`.
* **Outputs.** Every individual's junctions go to `STAR_SJ/<NPID>_STAR_<XY|XX>.bamSJ.out.tab` (repository root), next to the female individuals' original ones. Everything else is outside the repository, under `BULKRNA_DIR`:

```
realign_all/00_samples/       samples_<set>.tsv, ENA_PRJNA1023207_filereport.tsv, tool_versions.tsv, env .yml
realign_all/01_raw_fastq/     <SRR>_{1,2}.fastq.gz           temporary, deleted after alignment (KEEP_RAW_FASTQ=0)
realign_all/02_trimmed_fastq/ <NPID>_trimmed_R{1,2}.fastq.gz  kept (KEEP_TRIMMED_FASTQ=1)
realign_all/03_summary/       realign_summary.tsv/.json, gene_counts.tsv,
                             individual_STAR_bams.tsv  (RA_MANIFEST: all 276 individuals -> read by 07 and 08)
starAligned_a;;/              <NPID>_STAR_sort_mkdup_rdgrp_XY.bam(.bai),
                             <NPID>_STAR_XY.bam{ReadsPerGene.out.tab,Log.final.out,Aligned.toTranscriptome.out.bam},
                                region_counts.tsv, realign_stats.json, Picard metrics
```

About 11 GB per individual for the BAM and 17 GB for the transcriptome BAM (`KEEP_TRANSCRIPTOME_BAM=0` drops the latter). Scratch use is about 50 GB per running task.
