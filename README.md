# isoform_CWOW

**Long-read transcriptome analysis across the Alzheimer's and Lewy body disease neuropathological spectrum**

This repository holds the scripts for characterizing full-length transcript isoforms in human anterior cingulate cortex with PacBio Kinnex long-read RNA sequencing. The cohort is **276 individuals** (91 female, 185 male) from the Mayo Clinic CWOW cohort: control, Alzheimer's disease (AD) and Lewy body disease (LBD) groups. Bulk short-read RNA-seq of the same individuals from the same cDNA library (Olney et al. 2025, *Brain* 148:69–88, [doi:10.1093/brain/awae202](https://doi.org/10.1093/brain/awae202)) provides splice-junction evidence.

The workflow:

0. obtain raw short-read and long-read RNA-seq data from the same individuals; n = 276;
1. align each samples reads and turn into transcript models;
2. merges them into one cohort catalog;
3. filters the catalog by cohort  transcript structure;
4. builds a sex-chromosome-complement information reference for alignment and quantification;
5. tests differential transcript expression (DTE) and usage (DTU).
6. identify cryptic exons

Each step has its own README with run commands, inputs and outputs; this file is the overview.

---
## Cohort and inclusion criteria

1. **Source:** CWOW individuals with SNP-array genotypes (`metadata_n580.tsv`) and neuropathology scores.
2. **RIN ≥ 5.6** (original RIN).
3. **Groups:**

   | Group | Criteria |
   |---|---|
   | CONTROL | Braak NFT ≤ 3 and Thal amyloid < 2 |
   | AD | Braak ≥ 4 and Thal ≥ 3 |
   | LBD_S | LBD, Braak NFT ≤ 3 and Thal amyloid < 2 |
   | LBD_AS | LBD, Braak ≤ 3 and Thal ≥ 3 |
   | LBD_ATS | LBD, Braak ≥ 4 and Thal ≥ 3 |
   | excluded | pathological aging (PA) amyloid only and LBD cases fitting none of the above |

4. **Replacements:** samples whose TGen re-measured RIN was < 4.5 were replaced by individuals with RIN 4.7–5.6 that met the same group rules.
5. **Long-read inclusion:** two Kinnex SMRT-cell BAMs per individual and complete SQANTI3 `with_sr` outputs. **All 276 individuals pass; none were excluded** (`results/03_premerge_qc/03b_cohort_demographics_n276/CWOW_excluded_samples.csv` is empty).
6. **Sex:** taken from the cohort sheet. It was confirmed from the short-read data and the SNP array, and it matches the SRA sample title for every individual.

Final groups: CONTROL 39, AD 27, LBD_S 61, LBD_AS 65, LBD_ATS 84 (91 F, 185 M), all independent individuals.

## Running it on another system

* **Shell scripts** take every path from [scripts/cwow_config.sh](scripts/cwow_config.sh):
  * Repository paths (`results/`, `metadata/`, `references/`, `STAR_SJ/`).
  * Only the **site-specific block** needs editing, or its variables can be exported first: `GRCH38_DIR`, `CONDA_BASE`, `TOOLS_DIR`, `LONG_READ_BAM_DIR`, `BULKRNA_DIR`, `ADAPTERS`.
  * Step settings are in each step's `config.sh`.
* **R scripts** find the repository root with `here::here()` (from `isoform_CWOW.Rproj`) and take paths from [scripts/cwow_plot_functions.R](scripts/cwow_plot_functions.R). On another system, set the environment variable `GRCH38_DIR`.
* **SLURM scripts** are submitted from their own folder (`cd scripts/NN_*; sbatch ...`). Logs go to `logs/`.
* Roughly 10TB of space are needed for this whole workflow, including the long read and matched short read RNA-seq data (3.3TB and 1.5TB). And ~150,000 CPU-hours, a largest single job of 192 GB of RAM. 

## Running the workflow (Snakemake)

The compute steps 01, 02, 04, 07 (reference), 08 and the Oarfish quantification form one
Snakemake workflow, [workflow/Snakefile](workflow/Snakefile). It uses the step scripts. The SLURM scripts still work on their own.


### What the workflow manages

| Managed by Snakemake | QC checks and plots run in R |
|---|---|
| reference checks; minimap2 / IsoQuant indexes; XX and XY genome and STAR indexes | 03, 05, 06 QC and covariate R scripts |
| 01 download + trim of every individual (trimmed FASTQ kept); STAR alignment of `sr_source=realign` individuals only; short-read BAM and trimmed-FASTQ manifests | 01  |
| 02 GrandCanyon JSONs for each individual sample (written and checked), per-individual validation| launching the GrandCanyon run on Jetstream (`discovery_source=grandcanyon_rerun`) |
| 04 merge individual GTFs, post-merge QC, confidence filter | 07 figures (04, 12) and the Oarfish pilot (10–12) |
| 07 evidence, junctions, PAR resolution, scenarios, cohort SQANTI3, filter, candidates | 08 pilot set |
| 08 IsoQuant cohort run and comparison | 09–11 DTE / DTU, annotation, figures (09 reads the workflow's Oarfish) |
| Oarfish quantification of every individual; transcript and gene count matrices | |

### Organization

```text
config/config.yaml        site paths, genomes per sex chromosome complement, parameters
config/samples.tsv        one row per individual: sample_id, project_id, NPID (sample identifier), sex, sex_chromosomes, group, sra_run, n_smrt_cells, sr_source (sr = short read), discovery_source
config/smrt_cells.tsv     one row per SMRT-cell uBAM: individual, movie, run, well, barcode pair, read group, path
workflow/Snakefile        targets; rules/*.smk one file per stage; scripts/ small helpers
workflow/envs/            GrandCanyon tool envs (exact builds) + exported/ specs of the named conda envs
workflow/profiles/slurm/  SLURM executor profile (resources from the SLURM scripts)
results/<NN>_<step>/       outputs of each step;   logs/   rule logs
```

* **Manifests.** [workflow/scripts/make_sample_manifest.py](workflow/scripts/make_sample_manifest.py) builds both manifests from:
  * the cohort sheet;
  * the SRA run table;
  * the GrandCanyon JSONs;
  * the uBAM read-group headers.

  It checks individual, NPID, sex and SMRT-cell agreement. Inclusion, sources and genomes are edited in `samples.tsv`. Nothing is inferred at run time.

* **Reference selection.** `sex_chromosome_references` in `config.yaml` is the only place a sex chromosome complement is mapped to a genome, its STAR and minimap2 indexes and an Oarfish index set:
  * **XX** → `GRCh38_Ymasked_XX.fa` (all of chrY masked);
  * **XY** → `GRCh38_YPARsmasked_XY.fa` (only the chrY PARs masked).

  Before any job runs, the genomes themselves are checked: XX must have all of chrY masked, and XY both PARs masked but not distal chrY. Each individual's discovery is also checked against its genome and junction file before it enters the merge (workflow/README.md, "Safeguards").

### Installation

```bash
conda activate snakemake_cwow      # Snakemake 9.27.2 + SLURM executor plugin 2.8.0
# conda env create -f workflow/envs/exported/snakemake_cwow.yml
```

* Rules use the existing named envs (`star_realign_v2`, `isomatch_qc_env`, `sqanti3_v6.0.1`, `oarfish_env`, `isoquant_v4.2.0`). Exact specs are in `workflow/envs/exported/`

### Snakemake

The Snakemake process submits every rule as its own SLURM job.

| Task | Command |
|---|---|
| dry run (everything) | `snakemake --profile workflow/profiles/slurm -n` |
| full run | `sbatch workflow/run_snakemake.slurm all` |
| one stage | `... references`, `short_reads`, `discovery`, `merge`, `reference`, `isoquant`, `quantify` |
| one individual | give its file, e.g. `... results/02_grandcanyon_discovery/validated/CWOW_NA19060/CWOW_NA19060/rna/isoforms/isoseq/CWOW_NA19060-LBD-ATS/CWOW_NA19060-LBD-ATS.discovery_check.json` |
| first test individual only | the same, for its STAR BAM: `... /tgen_labs/jfryer/kolney/LBD_CWOW/bulkRNA/starAligned_XY/NA19-060_STAR_sort_mkdup_rdgrp_XY.bam` |
| GrandCanyon rerun JSONs | `... grandcanyon_rerun_jsons` (after step 01; see below) |
| resume after a stop or failure | run the same command again (`rerun-incomplete` is set; IsoQuant chunks continue with `--resume`) |
| failed jobs | the summary at the end of the run; rule logs in `logs/`; SLURM logs in `.snakemake/slurm_logs/rule_<rule>/`; `sacct -j <jobid>` |

* **Starting from raw reads.** Build `config/samples.tsv` with `make_sample_manifest.py --all-from-raw --xy-discovery <source>`: every individual gets `sr_source=realign` (step 01 downloads its short reads from SRA and aligns them to its sex-chromosome informed genome) and one of two discovery sources:
  * `discovery_source=snakemake`: discovery runs inside the workflow, with the GrandCanyon commands and containers. Add `--sdm conda apptainer`.
  * `discovery_source=grandcanyon_rerun`: discovery runs on TGen Jetstream, in three steps:
    1. `sbatch workflow/run_snakemake.slurm grandcanyon_rerun_jsons` runs step 01 and writes one checked JSON per individual to `results/02_grandcanyon_discovery/grandcanyon_jsons/` (check table: `results/02_grandcanyon_discovery/grandcanyon_rerun/jsons_check.tsv`).
    2. Run each rerun JSON with the local Jetstream (conda env `jetstream_v1.7.4`, pipeline `grandcanyon@1.0.0.dev` in `~/.config/jetstream` searchpath), one test individual first. Each project folder is `grandcanyon_results/<project>/<project>`, the layout of the earlier runs. Pass the JSON again with `-C` to `jetstream pipelines`: Jetstream 1.7.4 lets the pipeline's default constants override the project's, so without it the run uses TGen's default genome and GTF (check the rendered commands with `-m`). `grandcanyon_jsons/` also holds the `grandcanyon_existing` individuals' JSONs, so loop over the check table, not `*.json`. The Jetstream controller runs for days, so submit it as a SLURM job:
       ```bash
       conda activate jetstream_v1.7.4
       awk -F'\t' 'NR>1 && $3=="pass" {print $2}' results/02_grandcanyon_discovery/grandcanyon_rerun/jsons_check.tsv |
       while read -r f; do
         J=$PWD/$f; p=$(basename "$f" .json); P=$PWD/results/02_grandcanyon_discovery/grandcanyon_results/$p/$p
         [[ -d $P/jetstream ]] || jetstream init "$P" -C "$J"
         sbatch -J "gc_$p" -c 2 --mem=8G -t 7-00:00:00 -o "$P/log.out" --wrap "source /tgen_labs/jfryer/kolney/tools/miniconda3/etc/profile.d/conda.sh && conda activate jetstream_v1.7.4 && cd $P && jetstream pipelines grandcanyon@1.0.0.dev -p . -C $J"
       done
       ```
       Results go to `results/02_grandcanyon_discovery/grandcanyon_results/<project>/`. Project == individual 
    3. Run Snakemake again. Individuals whose results have not appeared yet stop with a message naming their JSON; the others continue.
  * Every individual's discovery is validated (genome, junction file, chrY PARs empty in XY individuals) before the merge, which starts when all pass.
* **Adding or excluding individuals.** Edit `samples.tsv` (`include: no` with an `exclusion_reason`) and run again: cohort outputs, which depend on every individual, are rebuilt; per-individual outputs are reused.
* **Changing parameters.** Edit `config.yaml` (step 01: its `config.sh`). Rules whose `params` changed re-run; after editing a script, use `--forcerun <rule>`.
* **Regenerating an output.** `--forcerun <rule>` (and everything downstream), or delete the file. Never touch timestamps.
* **R scripts (09–11)** read the workflow's outputs through `scripts/cwow_plot_functions.R`; nothing needs to be set.
  * 09 reads the Oarfish quantification, `results/09_oarfish_DTE_DTU/01_oarfish_quant/permissive/<sample>/`: every individual quantified on its sex-matched index of the 07 permissive candidate, whose transcripts are the whitelist. A transcript absent from an individual's index (chrY in XX individuals) counts 0. The count matrices are in `results/09_oarfish_DTE_DTU/02_count_matrices/`.
  * 10 and 11 take transcript structures from the step-04 confidence-filtered GTF; a candidate transcript that passed only through the 07 PAR resolution has no structure annotation there.

## Workflow

The step number is the same in `scripts/` and `results/`.

| Step | Stage | Scripts | Results / outputs; What it does |
|---|---|---|---|
| 00 | references | [00_reference_genome](scripts/00_reference_genome/README.md) | `GRCH38_DIR` (shared); sex-specific GRCh38 genomes (XX chrY-masked; XY chrY-PAR-masked) |
| 01 | short-read input | [01_short_read_alignment](scripts/01_short_read_alignment/README.md) | `BULKRNA_DIR/realign_XY`, `starAligned_XY`; `STAR_SJ/`;  SRA download; bbduk for every individual (trimmed FASTQ kept); STAR → Picard against the sex-matched genome for the re-aligned males |
| 02 | **before merge**: discovery | [02_grandcanyon_discovery](scripts/02_grandcanyon_discovery/README.md) | `results/02_grandcanyon_discovery/`; per-individual GrandCanyon: Iso-Seq cluster/collapse, SQANTI3 with short-read junctions, filter and rescue |
| 03 | before merge: QC | [03_premerge_qc](scripts/03_premerge_qc/README.md) | `results/03_premerge_qc/`; per-individual SQANTI3 summaries; cohort description |
| 04 | **GTF merge** | [04_isomatch_merge](scripts/04_isomatch_merge/README.md) | `results/04_isomatch_merge/`; IsoMatch merge of 276 GTFs → 7.88 M models; FL count matrix; cohort confidence scenarios |
| 05 | after merge: QC | [05_postmerge_qc](scripts/05_postmerge_qc/README.md) | `results/05_postmerge_qc/`; GTF/count audits, FL reconciliation, structural categories |
| 06 | after merge: pre-curation covariates / filters | [06_covariate_and_filter_qc](scripts/06_covariate_and_filter_qc/README.md) | `results/06_covariate_and_filter_qc/`; augmented donor metadata (used by 07–09); pre-curation RIN, PCA/CCA, SMRT-run confounding, filter sensitivity on the FL counts |
| 07 | **transcript filtering** → reference | [07_reference_curation](scripts/07_reference_curation/README.md) | `results/07_reference_curation/`, `references/cwow_reference_curation/`; chrY PAR resolution, fl3_s3, cohort SQANTI3, structural filter → 697,452-transcript reference with XX/XY Oarfish indexes; Oarfish pilot |
| 08 | validation arm | [08_isoquant_discovery](scripts/08_isoquant_discovery/README.md) | `results/08_isoquant_discovery/`; independent IsoQuant discovery; cross-validation of novel isoforms |
| 09 | **quantification**: DTE / DTU | [09_oarfish_DTE_DTU](scripts/09_oarfish_DTE_DTU/README.md) | `results/09_oarfish_DTE_DTU/`;  Oarfish filter sensitivity, post-quantification covariate / design check (09a2), DESeq2 DTE, satuRn DTU |
| 10 | downstream | [10_annotation](scripts/10_annotation/README.md) | inside the 09 outputs; structural and GENCODE annotation of results |
| 11 | downstream | [11_figures](scripts/11_figures/README.md) | inside the 09 outputs; figures |

```
PacBio Kinnex FLNC reads (2 SMRT cells / individual)       short-read RNA-seq (SRA PRJNA1023207)
        │  (SRA PRJNA1529863)                                 │ 01 STAR (sex-matched genome)
        ▼                                                     ▼
02 GrandCanyon per individual: cluster → pbmm2 → collapse → SQANTI3 (+ STAR junctions) → rescue
        │  03 pre-merge QC
        ▼
04 IsoMatch merge (276 GTFs → 7,881,830 models) → FL count matrix → confidence scenarios
        │  05 post-merge QC · 06 pre-curation covariates, donor metadata, filter sensitivity
        ▼
07 PAR resolution → fl3_s3 → cohort SQANTI3 → structural filter → XX / XY Oarfish reference
        │  ◄── 08 IsoQuant (independent discovery, cross-validation)
        ▼
full-cohort Oarfish → 09a2 design check → 09 DTE / DTU → 10 annotation → 11 figures
```

## Data categories

| Category | What | Where |
|---|---|---|
| Raw input | PacBio `*.hifi.u.bam` (552) | SRA PRJNA1529863 `LONG_READ_BAM_DIR` (TGen sequencing-core delivery) |
| Raw input | short-read FASTQ (552)| SRA PRJNA1023207; downloaded to `BULKRNA_DIR/realign_XY/01_raw_fastq` | 
| Raw input | cohort sheet; SRA run table | `metadata/CWOW_full_long_read_cohort_n276.csv`, `metadata/CWOW_n276_short_read_SRA_runs.tsv` | 
| Workflow | sample and SMRT-cell manifests, configuration, rules, profile | `config/`, `workflow/` | 
| Reference | genomes, GENCODE v38, STAR indexes | `GRCH38_DIR` | 
| Intermediate | short-read junctions; per-individual GrandCanyon outputs; merge, counts, confidence filter; curation steps; alignments | `STAR_SJ/`; `results/02_*`, `04_*`, `07_*` (01–05 subfolders), `08_*` | 
| QC | pre/post-merge QC, covariates, pilot review | `results/03_*`, `05_*`, `06_*`, `07_*/figures`, `07_*/06_oarfish_pilot` | 
| Final | curated reference | `results/07_reference_curation/05_candidates_v1.1/permissive/` |
| Final | DTE / DTU results, annotation, figures | `results/09_oarfish_DTE_DTU/` |


## Short-read RNA-seq: obtaining the data for all 276 individuals

* **Source:** NCBI SRA BioProject **PRJNA1023207**, 609 paired-end runs (Olney et al. 2025, *Brain*). ENA mirrors the same FASTQs with MD5 checksums.
* **Identifiers:** the ENA `sample_alias` is the individual's **NPID**, the `NPID` column of the cohort sheet. [metadata/CWOW_n276_short_read_SRA_runs.tsv](metadata/CWOW_n276_short_read_SRA_runs.tsv) lists, for each individual, `sample_id`, `npid`, `sex`, `sra_run`, read pairs, bytes, both FASTQ URLs and MD5s. Every individual maps to exactly one run (1.5 TB in total).
* **Retrieval:** the scripted path is [step 01](scripts/01_short_read_alignment/README.md) (`SET=all` for every individual; `SET=males` re-aligns only the 185 males). By hand:

```bash
tail -n +2 metadata/CWOW_n276_short_read_SRA_runs.tsv |
while IFS=$'\t' read -r sid npid sex run proj pairs bytes u1 u2 m1 m2; do
  curl -L -C - --retry 5 -o "${run}_1.fastq.gz" "$u1" && curl -L -C - --retry 5 -o "${run}_2.fastq.gz" "$u2"
  printf '%s  %s\n%s  %s\n' "$m1" "${run}_1.fastq.gz" "$m2" "${run}_2.fastq.gz" | md5sum -c -
done
# alternative: SRA Toolkit  prefetch <SRR> && fasterq-dump --split-files <SRR>
```

* **Preprocessing:** these are the original bulk RNA-seq commands and versions.
  1. bbduk 38.90 adapter trimming (`ktrim=r k=23 mink=11 hdist=1 tpe tbo`, TGen `adapters.fa`).
  2. STAR 2.7.10a two-pass alignment (`--quantMode TranscriptomeSAM GeneCounts`) to the **sex-matched genome**: females to XX chrY-masked, males to XY.
  3. Picard 2.26.10 SortSam, MarkDuplicates and AddOrReplaceReadGroups.
* **Locations:**
  * Every individual's `SJ.out.tab` is in `STAR_SJ/<NPID>_STAR_<XX|XY>.bamSJ.out.tab`, used by 02 and 07.

## Long-read data

The PacBio Revio Kinnex reads were generated by TGen ([tgs_readgeneration](https://github.com/tgen/tgs_readgeneration)) and delivered as two unaligned `*.hifi.u.bam` files per individual.
* **Source:** NCBI SRA BioProject **PRJNA1529863**, 276 individual samples. 
* **Identifiers:** the ENA `sample_alias` is the individual's **NPID**, the `NPID` column of the cohort sheet. For each individual, `sample_id`, `npid`, `sex`, `sra_run`. Every individual maps to exactly one run (3.3 TB in total).

* They are already full-length non-concatemer (FLNC) reads: `ccs` → `lima` → `skera split` → `lima --isoseq` → `isoseq refine --require-polya`. This is recorded in the BAM `@PG` headers; see [step 02](scripts/02_grandcanyon_discovery/README.md).
* The same reads are used for discovery (02, 08) and for quantification (07 pilot, 09).

## Reference genomes and annotation

All steps use **GENCODE release 38** (GRCh38.p13 primary assembly, `gencode.v38.annotation.gtf`). The sex-chromosome-complement informed genomes differ from the primary assembly **only on chrY**. Details, exact coordinates, how they were made and the rationale are in [scripts/00_reference_genome/README.md](scripts/00_reference_genome/README.md).

| Genome (`cwow_config.sh`) | chrY masked (1-based) | Used for |
|---|---|---|
| **XX chrY-masked** `XX_FASTA` (`GRCh38_Ymasked_XX.fa`) | all of chrY (10,001–57,217,415) | all females: short reads, 02, 08 |
| **XY chrY-PAR-masked** `XY_FASTA` (`GRCh38_YPARsmasked_XY.fa`) | PAR1 10,001–2,781,479 and PAR2 56,887,903–57,217,415 only | all males: short reads (01), 02, 08; the merge (04) |
| unmasked primary `PRIMARY_FASTA` | none | 07 SQANTI3 QC, transcript sequences, Oarfish indexes; 11j |

**Sex chromosomes in quantification (07).** One catalog serves all individuals, with the same IDs and sequences.

* Females get an **XX index**: the catalog without chrY.
* Males get an **XY index**: the full catalog (plus a chrY GENCODE supplement for any chrY gene masked in the XY genome; expected empty).
* PAR transcripts are represented on chrX only.
* chrY transcripts are structural zeros in females. 

## Software and versions

Versions can also be obtained from BAM `@PG` headers, Jetstream job scripts and container tags, SQANTI3 parameter files, `references/cwow_reference_curation/provenance/`, and the installed conda and R environments.

| Stage | Tool | Version | Source |
|---|---|---|---|
| HiFi read generation | ccs / pbtrim / jasmine | 8.2.0 / 1.1.0 / 2.3.0 | BAM `@PG` |
| Kinnex processing | lima (barcodes) | 2.11.0 (492 BAMs), 2.12.0 (60) | BAM `@PG` |
| | skera split / lima `--isoseq` / isoseq refine | 1.3.0 / 2.12.0 / 4.2.0 | BAM `@PG` |
| 02 workflow | Jetstream / GrandCanyon | 1.7.5.dev1 / `grandcanyon@development` | `jetstream/project.yaml` |
| 02 per individual | isoseq cluster2, collapse | 26.2.0 | BAM `@PG`; container |
| | pbmm2 | 26.2.99 | BAM `@PG`; container |
| | SQANTI3 (QC, rules filter, rescue) | reports **6.0.1**; container `sqanti3:6.0.2` (see note) | `*.sqanti3_with_sr*params.txt` |
| | gffread / samtools / minimap2 | 0.12.7 / 1.20 / 2.28 | containers |
| | Oarfish (first-pass quantification) | 0.10.0 | container |
| 01 short reads (original and re-alignment) | bbmap (bbduk) / STAR / Picard | 38.90 / 2.7.10a / 2.26.10 | `bulkRNA` `LBD.yml`; env `star_realign_v2` |
| 04 merge | IsoMatch | 0.6.2 | `isomatch --version` |
| | gffread; Python / pandas / numpy | 0.12.9; 3.10.21 / 2.3.3 / 2.2.6 | env `isomatch_qc_env` |
| 07 curation | SQANTI3 (cohort QC) | 6.0.1 (release tarball, sha256 `6318bfb3…95686`) | 00a provenance |
| | minimap2 / samtools / bedtools / gffread; Python | 2.31 / 1.24 / 2.31.1 / 0.12.9; 3.11.18 | env `sqanti3_v6.0.1` |
| | Oarfish (pilot and full cohort) | 0.10.3 | env `oarfish_env` |
| 08 IsoQuant | IsoQuant / minimap2 / samtools / gffcompare; Python | 4.2.0 / 2.31 / 1.25 / 0.12.10; 3.12.16 | env `isoquant_v4.2.0` |
| 00 genome build | Python / samtools | 3.10.21 / 1.24 | `GRCh38_YPARsmasked_XY.fa.provenance.tsv` |
| R (03, 05–07, 09–11) | R | 4.5.2 | `R.version` |
| | DESeq2 / satuRn / edgeR / limma / ashr | 1.52.0 / 1.18.0 / 4.8.2 / 3.66.0 / 2.2.63 | `packageVersion` |
| | SummarizedExperiment / data.table / ggplot2 / here | 1.40.0 / 1.18.4 / 4.0.4 / 1.0.2 | `packageVersion` |
| | Claude | Opus 5.5 | Claude Code kolney's account |

| Resource | Version |
|---|---|
| Genome, annotation | GENCODE release 38: GRCh38.p13 primary assembly, `gencode.v38.annotation.gtf` |
| CAGE / TSS | refTSS v3.1 (hg38) |
| polyA sites / motifs | PolyASite 2.0 atlas (GRCh38.96); SQANTI3 `mouse_and_human.polyA_motif.txt` |


## Status (2026-12-21)

```text
[✓] 00 XX and XY chrY-PAR-masked genomes   
[✓] STAR indexes   
[✓] minimap2 indexes, IsoQuant gene DB
[ ] 01 male short-read alignment (XY)      
[ ] 02 male GrandCanyon discovery (XY, Jetstream)
[ ] 04 merge -> 07 curated reference -> 08 IsoQuant cross-check -> Oarfish counts 
[ ] 09-11 DTE / DTU, annotation, figures   [ ] DGE   
[ ] long-/short-read integration
```

## AI-Assisted Development Disclosure

Claude Code (Anthropic, Claude Opus 5.5) was used throughout this project to assist with the development, modification, and documentation of computational workflows, including writing and editing scripts and maintaining README files.
All scripts and documentation were reviewed by Kimberly C. Olney, PhD. The scientific rationale, methodological decisions, analytical design, and interpretation of results remain the responsibility of the researcher. 

## Contacts

| Contact | Email | Role |
| --- | --- | --- |
| Kimberly Olney, PhD | kolney@tgen.org | PI; co-corresponding|
| John Fryer, PhD | jfryer@tgen.org | PI; co-corresponding |