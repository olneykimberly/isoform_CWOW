# isoform_CWOW

**Long-read transcriptome analysis across the Alzheimer's and Lewy body disease neuropathological spectrum**

This repository holds the scripts for characterizing full-length transcript isoforms in human anterior cingulate cortex with PacBio Kinnex long-read RNA sequencing. The cohort is **276 donors** (91 female, 185 male) from the Mayo Clinic CWOW cohort: control, Alzheimer's disease (AD) and Lewy body disease (LBD) groups. Bulk short-read RNA-seq of the same donors (Olney et al. 2025, *Brain* 148:69–88, [doi:10.1093/brain/awae202](https://doi.org/10.1093/brain/awae202)) provides splice-junction evidence.

The workflow:

1. turns each donor's reads into transcript models;
2. merges them into one cohort catalog;
3. filters the catalog by cohort reproducibility and transcript structure;
4. builds a sex-chromosome-aware quantification reference;
5. tests differential transcript expression (DTE) and usage (DTU).

Each step has its own README with run commands, inputs and outputs; this file is the overview.

---

## Running it on another system

* **Shell scripts** take every path from [scripts/cwow_config.sh](scripts/cwow_config.sh):
  * Repository paths (`results/`, `metadata/`, `references/`, `STAR_SJ/`) are derived from the file's own location.
  * Only the **site-specific block** needs editing, or its variables can be exported first: `GRCH38_DIR`, `CONDA_BASE`, `TOOLS_DIR`, `LONG_READ_BAM_DIR`, `BULKRNA_DIR`, `ADAPTERS`.
  * Step settings are in each step's `config.sh`.
* **R scripts** find the repository root with `here::here()` (from `isoform_CWOW.Rproj`) and take paths from [scripts/cwow_plot_functions.R](scripts/cwow_plot_functions.R). On another system, set the environment variable `GRCH38_DIR`.
* **SLURM scripts** are submitted from their own folder (`cd scripts/NN_*; sbatch ...`). Logs go to `logs/` there, which git keeps as an empty folder.
* Steps that run on a login node are marked in each README. So are expensive steps: those that need many CPU-hours or TBs of disk.

## Running the workflow (Snakemake)

The compute steps 01, 02, 04, 07 (reference), 08 and the Oarfish quantification form one
Snakemake workflow, [workflow/Snakefile](workflow/Snakefile). It uses the step scripts and their
parameters unchanged. The SLURM scripts still work on their own. Design notes, the script-to-rule
map and the validation record are in [workflow/README.md](workflow/README.md).

![rule graph](workflow/rulegraph.svg)

### What the workflow manages

| Managed by Snakemake | Stand-alone (run by hand, as before) |
|---|---|
| reference checks; minimap2 / IsoQuant indexes; (optionally) XY genome and STAR indexes | 03, 05, 06 QC and covariate R scripts |
| 01 download + STAR re-alignment of `sr_source=realign` donors; short-read manifest | 01 `05_Summarize` (old-vs-new comparison) |
| 02 GrandCanyon JSONs for the rerun donors (written and checked), per-donor validation, cohort gate; native discovery rules (unused in this build) | launching the GrandCanyon run on Jetstream (`discovery_source=grandcanyon_rerun`) |
| 04 merge, post-merge QC, confidence filter | 07 figures (04, 12) and the Oarfish pilot (10–12) |
| 07 evidence, junctions, PAR resolution, scenarios, cohort SQANTI3, filter, candidates | 08 pilot set |
| 08 IsoQuant cohort run and comparison | 09–11 DTE / DTU, annotation, figures (09 reads the build's Oarfish when `CWOW_BUILD` is set) |
| Oarfish quantification of every donor; transcript and gene count matrices | |

### Organization

```text
config/config.yaml        build name, site paths, genomes per sex chromosome complement, parameters
config/samples.tsv        one row per donor: sample_id, project_id, NPID, sex, sex_chromosomes, group,
                          include, exclusion_reason, sra_run, n_smrt_cells, sr_source, discovery_source
config/smrt_cells.tsv     one row per SMRT-cell uBAM: donor, movie, run, well, barcode pair, read group, path
workflow/Snakefile        targets; rules/*.smk one file per stage; scripts/ small helpers
workflow/envs/            GrandCanyon tool envs (exact builds) + exported/ specs of the named conda envs
workflow/profiles/slurm/  SLURM executor profile (resources from the SLURM scripts)
results/<NN>_<step>/<build>/   cohort outputs of a build;   logs/<build>/   rule logs
```

* **Manifests.** [workflow/scripts/make_sample_manifest.py](workflow/scripts/make_sample_manifest.py) builds both manifests from:
  * the cohort sheet;
  * the SRA run table;
  * the GrandCanyon JSONs;
  * the uBAM read-group headers.

  It checks donor, NPID, sex and SMRT-cell agreement. Inclusion, sources and genomes are edited in `samples.tsv`. Nothing is inferred at run time.
* **Sources.** Each donor reuses an output only when it was made with the donor's genome (`config.yaml: reusable_sources`).
  * `sr_source`: `original` = the 2021 STAR run (XX donors); `realign` = step 01.
  * `discovery_source`: `grandcanyon_existing`, `snakemake` (native rules) or `grandcanyon_rerun` (a new Jetstream run).
  * Build `chrYPARmasked_n276`: the 91 XX donors are `original` + `grandcanyon_existing`; the 185 XY donors are `realign` + `grandcanyon_rerun` (`make_sample_manifest.py --xy-discovery grandcanyon_rerun`).
* **Reference selection.** `sex_chromosome_references` in `config.yaml` is the only place a sex chromosome complement is mapped to a genome, its STAR and minimap2 indexes and an Oarfish index set:
  * **XX** → `GRCh38_Ymasked_XX.fa` (all of chrY masked);
  * **XY** → `GRCh38_YPARsmasked_XY.fa` (only the chrY PARs masked).

  Before any job runs, the genomes themselves are checked: XX must have all of chrY masked, and XY both PARs masked but not distal chrY. Each donor's discovery is also checked against its genome and junction file before it enters the merge (workflow/README.md, "Safeguards").

### Installation

```bash
source /tgen_labs/jfryer/kolney/tools/miniconda3/etc/profile.d/conda.sh
conda activate snakemake_cwow      # Snakemake 9.27.2 + SLURM executor plugin 2.8.0
# elsewhere: conda env create -f workflow/envs/exported/snakemake_cwow.yml
```

* Rules use the existing named envs (`star_realign_v2`, `isomatch_qc_env`, `sqanti3_v6.0.1`, `oarfish_env`, `isoquant_v4.2.0`). Exact specs are in `workflow/envs/exported/`; to recreate one, give its `.yml` path in `config.yaml: conda_envs`.
* Only for `discovery_source=snakemake` (no donor in this build): native step 02 builds `workflow/envs/gc_*.yaml` (isoseq 26.2.0, pbtk 3.5.0, pbmm2 26.2.99) on first use, in `conda-prefix`, and runs with `--sdm conda apptainer`. The profile turns on conda only; Snakemake refuses to plan native discovery without Apptainer.
* Native step-02 SQANTI3 needs:
  * **Apptainer** on the submit host and the compute nodes;
  * the TGen SQANTI3 container (`config.yaml: discovery.sqanti3.container`; private registry, so give a local `.sif`);
  * `/home/tgenref/.../sqanti3` readable.

  `sqanti3_container_check` stops the run if the container's SQANTI3 is not 6.0.1 or a resource file is missing.

### Running

Always from the repository root. The Snakemake process (the controller) submits every rule as its own SLURM job and must stay alive until they finish, which for step 01 is days. Run anything longer than a dry run as a controller job, `sbatch workflow/run_snakemake.slurm <target>` (2 CPUs, 8 GB, 7 days; log in `logs/snakemake_<jobid>.out`). A Posit Workbench terminal, even inside `tmux`, is itself a SLURM job and stops when the session ends. Dry runs (`-n`) can run in the terminal.

| Task | Command |
|---|---|
| dry run (everything) | `snakemake --profile workflow/profiles/slurm -n` |
| why will a job run | the dry run prints a `reason:` for every job |
| full run | `sbatch workflow/run_snakemake.slurm all` |
| one stage | `... references`, `short_reads`, `discovery`, `merge`, `reference`, `isoquant`, `quantify` |
| one donor | give its file, e.g. `... results/02_grandcanyon_discovery/chrYPARmasked_n276/CWOW_NA19060/CWOW_NA19060/rna/isoforms/isoseq/CWOW_NA19060-LBD-ATS/CWOW_NA19060-LBD-ATS.discovery_check.json` |
| first test donor only | the same, for its STAR BAM: `... /tgen_labs/jfryer/kolney/LBD_CWOW/bulkRNA/starAligned_XY/NA19-060_STAR_sort_mkdup_rdgrp_XY.bam` |
| GrandCanyon rerun JSONs | `... grandcanyon_rerun_jsons` (after step 01; see below) |
| resume after a stop or failure | run the same command again (`rerun-incomplete` is set; IsoQuant chunks continue with `--resume`) |
| failed jobs | the summary at the end of the run; rule logs in `logs/<build>/`; SLURM logs in `.snakemake/slurm_logs/rule_<rule>/`; `sacct -j <jobid>` |

* **Males: the GrandCanyon rerun on Jetstream.** Discovery of the 185 XY donors runs outside Snakemake, in three steps:
  1. `sbatch workflow/run_snakemake.slurm grandcanyon_rerun_jsons`
     * This runs step 01, then writes one JSON per male into `results/02_grandcanyon_discovery/grandcanyon_jsons/` (next to the females' JSONs).
     * Each JSON is checked: its uBAMs, `GRCh38_YPARsmasked_XY.fa`, GENCODE v38, its new `STAR_SJ/<NPID>_STAR_XY` junction file and its results folder. The table is `results/02_grandcanyon_discovery/chrYPARmasked_n276/grandcanyon_rerun/jsons_check.tsv`.
     * The rule fails if any JSON is wrong. It rewrites the male JSONs each time it runs.
  2. Submit the checked JSONs to Jetstream Centro, test donor first. This is the call `fastq_to_json.py --submit` makes:
     ```bash
     for f in results/02_grandcanyon_discovery/grandcanyon_jsons/CWOW_NA19060.json; do   # then: each male's JSON
       curl --request POST --header "Content-type: application/json" -d @$f http://jetstream-centro.ad.tgen.org:9000/api/v1/new-run/
     done
     ```
     Results go to `results/02_grandcanyon_discovery/grandcanyon_results/<project>/`, next to the females' results.
  3. Run Snakemake again (`... discovery`, or the full run).
     * Every finished male is validated: genome, junction file, chrY PARs empty, distal chrY present.
     * A male whose output has not appeared yet stops with a message naming its JSON. The other donors continue (`keep-going`).
     * The merge starts when all 276 pass.
* **Adding or excluding donors.** Re-run `make_sample_manifest.py`, or set `include: no` with an `exclusion_reason`. Then set a **new `build:` name**: cohort outputs depend on every donor, while per-donor outputs are reused.
* **Changing parameters.** Edit `config.yaml`; step 01 settings are in its `config.sh`. Snakemake re-runs rules whose `params` changed. After editing a step script, or a constant written directly in a command, force it: `--forcerun <rule>`. A change to the analysis should get a new `build:` name, so that the earlier build stays intact.
* **Regenerating an output.** Use `--forcerun <rule>` (and everything downstream), or delete the file. Never touch timestamps.
* **R scripts afterwards.** Set the build before sourcing the shared functions: `Sys.setenv(CWOW_BUILD = "chrYPARmasked_n276")` in Posit, or `CWOW_BUILD=chrYPARmasked_n276 Rscript ...`. R then reads, for example, `results/04_isomatch_merge/<build>/` and writes its own outputs into `<build>/` folders. Without it, R uses the earlier results as before.
  * **09 with `CWOW_BUILD` set** reads the build's Oarfish: `results/09_oarfish_DTE_DTU/<build>/01_oarfish_quant/permissive/<sample>/<sample>.permissive.quant`.
    * Every donor is quantified on its sex-matched index of the 07 permissive candidate.
    * 09's transcript whitelist is that candidate's `transcript_to_gene.tsv.gz`, instead of the step-04 moderate set: the build quantifies only candidate transcripts.
    * A transcript absent from a donor's index (chrY in XX donors) counts 0.
    * The build has no GENCODE Oarfish run, so 09a's GENCODE arm finds no files and is skipped.
    * Without `CWOW_BUILD`, 09 reads the GrandCanyon Oarfish files against the whole merge and GENCODE, as before.
  * The Oarfish count matrices (transcript and gene) are in `results/09_oarfish_DTE_DTU/<build>/02_count_matrices/`.
  * 10 and 11 read transcript structures from the step-04 confidence-filtered GTF. A candidate transcript that passed only after the 07 PAR resolution added its chrY copy's reads is not in that GTF, so it gets no structure annotation there.
    * The earlier build had 116 such chrX PAR transcripts.
    * With chrY PARs masked, male PAR reads map to chrX directly, so the new build should have few or none.

## Workflow

The step number is the same in `scripts/` and `results/`.

| Step | Stage | Scripts | Results / outputs | What it does |
|---|---|---|---|---|
| 00 | references | [00_reference_genome](scripts/00_reference_genome/README.md) | `GRCH38_DIR` (shared) | sex-specific GRCh38 genomes (XX chrY-masked; XY chrY-PAR-masked) |
| 01 | short-read input | [01_short_read_alignment](scripts/01_short_read_alignment/README.md) | `BULKRNA_DIR/realign_XY`, `starAligned_XY`; `STAR_SJ/` | SRA download; bbduk → STAR → Picard against the sex-matched genome |
| 02 | **before merge**: discovery | [02_grandcanyon_discovery](scripts/02_grandcanyon_discovery/README.md) | `results/02_grandcanyon_discovery/` | per-donor GrandCanyon: Iso-Seq cluster/collapse, SQANTI3 with short-read junctions, filter and rescue |
| 03 | before merge: QC | [03_premerge_qc](scripts/03_premerge_qc/README.md) | `results/03_premerge_qc/` | per-donor SQANTI3 summaries; cohort description |
| 04 | **GTF merge** | [04_isomatch_merge](scripts/04_isomatch_merge/README.md) | `results/04_isomatch_merge/` | IsoMatch merge of 276 GTFs → 7.88 M models; FL count matrix; cohort confidence scenarios |
| 05 | after merge: QC | [05_postmerge_qc](scripts/05_postmerge_qc/README.md) | `results/05_postmerge_qc/` | GTF/count audits, FL reconciliation, structural categories |
| 06 | after merge: covariates / filters | [06_covariate_and_filter_qc](scripts/06_covariate_and_filter_qc/README.md) | `results/06_covariate_and_filter_qc/` | RIN, PCA/CCA, SMRT-run confounding, filter sensitivity; augmented metadata |
| 07 | **transcript filtering** → reference | [07_reference_curation](scripts/07_reference_curation/README.md) | `results/07_reference_curation/`, `references/cwow_reference_curation/` | chrY PAR resolution, fl3_s3, cohort SQANTI3, structural filter → 697,452-transcript reference with XX/XY Oarfish indexes; Oarfish pilot |
| 08 | validation arm | [08_isoquant_discovery](scripts/08_isoquant_discovery/README.md) | `results/08_isoquant_discovery/` | independent IsoQuant discovery; cross-validation of novel isoforms |
| 09 | **quantification**: DTE / DTU | [09_oarfish_DTE_DTU](scripts/09_oarfish_DTE_DTU/README.md) | `results/09_oarfish_DTE_DTU/` | Oarfish filter sensitivity, DESeq2 DTE, satuRn DTU |
| 10 | downstream | [10_annotation](scripts/10_annotation/README.md) | inside the 09 outputs | structural and GENCODE annotation of results |
| 11 | downstream | [11_figures](scripts/11_figures/README.md) | inside the 09 outputs | figures |

```
PacBio Kinnex FLNC reads (2 SMRT cells / donor)       short-read RNA-seq (SRA PRJNA1023207)
        │                                                     │ 01 STAR (sex-matched genome)
        ▼                                                     ▼
02 GrandCanyon per donor: cluster → pbmm2 → collapse → SQANTI3 (+ STAR junctions) → rescue
        │  03 pre-merge QC
        ▼
04 IsoMatch merge (276 GTFs → 7,881,830 models) → FL count matrix → confidence scenarios
        │  05 post-merge QC · 06 covariates and filter sensitivity
        ▼
07 PAR resolution → fl3_s3 → cohort SQANTI3 → structural filter → XX / XY Oarfish reference
        │  ◄── 08 IsoQuant (independent discovery, cross-validation)
        ▼
Oarfish pilot (12 donors) → full-cohort Oarfish → 09 DTE / DTU → 10 annotation → 11 figures
```

## Data categories

| Category | What | Where | In git |
|---|---|---|---|
| Raw input | PacBio `*.hifi.u.bam` (552) | `LONG_READ_BAM_DIR` (TGen sequencing-core delivery) | no |
| Raw input | short-read FASTQ | SRA/ENA PRJNA1023207; downloaded to `BULKRNA_DIR/realign_XY/01_raw_fastq` | no |
| Raw input | cohort sheet; SRA run table | `metadata/CWOW_full_long_read_cohort_n276.csv`, `metadata/CWOW_n276_short_read_SRA_runs.tsv` | **yes** |
| Workflow | sample and SMRT-cell manifests, configuration, rules, profile | `config/`, `workflow/` | **yes** |
| Reference | genomes, GENCODE v38, STAR indexes | `GRCH38_DIR` | no |
| Reference | evidence, chrY supplement, cohort junctions, curated references | `references/cwow_reference_curation/` | no |
| Intermediate | original short-read junctions; per-donor GrandCanyon outputs; merge, counts, confidence filter; curation steps; alignments | `STAR_SJ/`; `results/02_*`, `04_*`, `07_*` (01–05 subfolders), `08_*` | no |
| QC | pre/post-merge QC, covariates, pilot review | `results/03_*`, `05_*`, `06_*`, `07_*/figures`, `07_*/06_oarfish_pilot` | no |
| Final | curated reference | `results/07_reference_curation/05_candidates_v1.1/permissive/` | no |
| Final | DTE / DTU results, annotation, figures | `results/09_oarfish_DTE_DTU/` | no |
| Superseded | early exploratory scripts | `scripts/legacy/` | yes |

## Cohort and inclusion criteria

The selection logic below was reconstructed from `pilot/old_scripts/01_qc/sample_selection.Rmd` and `sample_selection_TGen_RINs.Rmd`. Those files are not in git, so **please confirm the details.**

1. **Source:** CWOW donors with SNP-array genotypes (`metadata_n580.tsv`) and neuropathology scores.
2. **RIN ≥ 5.6** (original RIN).
3. **Groups:**

   | Group | Criteria |
   |---|---|
   | CONTROL | — |
   | AD | — |
   | LBD_S | LBD, Braak NFT ≤ 3 and Thal amyloid < 2 |
   | LBD_AS | LBD, Braak ≤ 3 and Thal ≥ 3 |
   | LBD_ATS | LBD, Braak ≥ 4 and Thal ≥ 3 |
   | excluded | pathological aging (PA) and LBD cases fitting none of the above |

4. **Replacements:** samples whose TGen re-measured RIN was < 4.5 were replaced by donors with RIN 4.7–5.6 that met the same group rules.
5. **Long-read inclusion:** two Kinnex SMRT-cell BAMs per donor and complete SQANTI3 `with_sr` outputs. **All 276 donors pass; none were excluded** (`results/03_premerge_qc/03b_cohort_demographics_n276/CWOW_excluded_samples.csv` is empty).
6. **Sex:** taken from the cohort sheet. It was confirmed from the short-read data and the SNP array, and it matches the SRA sample title for every donor.

Final groups: CONTROL 39, AD 27, LBD_S 61, LBD_AS 65, LBD_ATS 84 (91 F, 185 M), all independent donors.

## Short-read RNA-seq: obtaining the data for all 276 donors

* **Source:** NCBI SRA BioProject **PRJNA1023207**, 609 paired-end runs (Olney et al. 2025, *Brain*). ENA mirrors the same FASTQs with MD5 checksums.
* **Identifiers:** the ENA `sample_alias` is the donor's **NPID**, the `NPID` column of the cohort sheet. [metadata/CWOW_n276_short_read_SRA_runs.tsv](metadata/CWOW_n276_short_read_SRA_runs.tsv) lists, for each donor, `sample_id`, `npid`, `sex`, `sra_run`, read pairs, bytes, both FASTQ URLs and MD5s. Every donor maps to exactly one run (1.5 TB in total).
* **Retrieval:** the scripted path is [step 01](scripts/01_short_read_alignment/README.md) (`SET=all` for every donor; `SET=males` re-aligns only the 185 males). By hand:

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
  * Females: the original TGen run on the XX genome, in `BULKRNA_DIR/starAligned_SCC/`.
  * Males: step 01, on the XY genome, in `BULKRNA_DIR/starAligned_XY/` (FASTQs in `BULKRNA_DIR/realign_XY/`).
  * Every donor's `SJ.out.tab` is in `STAR_SJ/<NPID>_STAR_<XX|XY>.bamSJ.out.tab`, used by 02 and 07.

## Long-read data

The PacBio Revio Kinnex reads were generated by TGen ([tgs_readgeneration](https://github.com/tgen/tgs_readgeneration)) and delivered as two unaligned `*.hifi.u.bam` files per donor.

* They are already full-length non-concatemer (FLNC) reads: `ccs` → `lima` → `skera split` → `lima --isoseq` → `isoseq refine --require-polya`. This is recorded in the BAM `@PG` headers; see [step 02](scripts/02_grandcanyon_discovery/README.md).
* The same reads are used for discovery (02, 08) and for quantification (07 pilot, 09).
* *Public deposition of the long-read data: to be added.*

## Reference genomes and annotation

All steps use **GENCODE release 38** (GRCh38.p13 primary assembly, `gencode.v38.annotation.gtf`). The sex-specific genomes differ from the primary assembly **only on chrY**. Details, exact coordinates, how they were made and the rationale are in [scripts/00_reference_genome/README.md](scripts/00_reference_genome/README.md).

| Genome (`cwow_config.sh`) | chrY masked (1-based) | Used for |
|---|---|---|
| **XX chrY-masked** `XX_FASTA` (`GRCh38_Ymasked_XX.fa`) | all of chrY (10,001–57,217,415) | all females: short reads, 02, 08 |
| **XY chrY-PAR-masked** `XY_FASTA` (`GRCh38_YPARsmasked_XY.fa`) | PAR1 10,001–2,781,479 and PAR2 56,887,903–57,217,415 only | all males: short reads (01), 02, 08; the merge (04) |
| unmasked primary `PRIMARY_FASTA` | none | 07 SQANTI3 QC, transcript sequences, Oarfish indexes; 11j |

**Sex chromosomes in quantification (07).** One catalog serves all donors, with the same IDs and sequences.

* Females get an **XX index**: the catalog without chrY.
* Males get an **XY index**: the full catalog (plus a chrY GENCODE supplement for any chrY gene masked in the XY genome; expected empty).
* PAR transcripts are represented on chrX only.
* chrY transcripts are structural zeros in females. Analyse them in males only, or leave them out of sex-combined models.

## Software and versions

Versions are taken from run records rather than documentation: BAM `@PG` headers, Jetstream job scripts and container tags, SQANTI3 parameter files, `references/cwow_reference_curation/provenance/`, and the installed conda and R environments.

| Stage | Tool | Version | Source |
|---|---|---|---|
| HiFi read generation | ccs / pbtrim / jasmine | 8.2.0 / 1.1.0 / 2.3.0 | BAM `@PG` |
| Kinnex processing | lima (barcodes) | 2.11.0 (492 BAMs), 2.12.0 (60) | BAM `@PG` |
| | skera split / lima `--isoseq` / isoseq refine | 1.3.0 / 2.12.0 / 4.2.0 | BAM `@PG` |
| 02 workflow | Jetstream / GrandCanyon | 1.7.5.dev1 / `grandcanyon@development` | `jetstream/project.yaml` |
| 02 per donor | isoseq cluster2, collapse | 26.2.0 | BAM `@PG`; container |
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

| Resource | Version |
|---|---|
| Genome, annotation | GENCODE release 38: GRCh38.p13 primary assembly, `gencode.v38.annotation.gtf` |
| CAGE / TSS | refTSS v3.1 (hg38) |
| polyA sites / motifs | PolyASite 2.0 atlas (GRCh38.96); SQANTI3 `mouse_and_human.polyA_motif.txt` |

**Per-donor SQANTI3 version.** The container tag is 6.0.2, but the recorded version is 6.0.1, and the code matches neither public release:

* Upstream 6.0.2 reports `6.0.2`.
* Public 6.0.1 crashes with `--fl_count`, which GrandCanyon used successfully.

Report it as "SQANTI3 v6.0.1 (TGen container `sqanti3:6.0.2`)".

**Oarfish version.** First-pass quantification used Oarfish 0.10.0; the 07 pilot uses 0.10.3 with the same arguments. Full-cohort quantification should use one version for all donors.

## Status (2026-12-21)

```text
[✓] 00 XX and XY chrY-PAR-masked genomes   [✓] STAR indexes   [✓] minimap2 indexes, IsoQuant gene DB
[ ] 01 male short-read alignment (XY)      [ ] 02 male GrandCanyon discovery (XY, Jetstream)
[ ] 04 merge -> 07 curated reference -> 08 IsoQuant cross-check -> Oarfish counts (Snakemake build chrYPARmasked_n276)
[ ] 09-11 DTE / DTU, annotation, figures   [ ] DGE   [ ] long-/short-read integration
```

## Known limitations and planned work

* **DTE/DTU.** 09–11 run on the full-cohort Oarfish quantification of the curated reference, after the workflow finishes.
* **Long-read vs short-read integration** is planned: shared structures, gene-level agreement and splicing events. Early scripts are in `scripts/legacy/`.

## Reorganization notes (2026-12-20)

* **Layout.** Folders were renumbered by dependency order (old → new):

  | Old | New |
  |---|---|
  | `00c` | `01` |
  | `01a` | `03` |
  | `01b` | `04` |
  | `02` | `05` |
  | `03` | `06` |
  | `01c` | `07` |
  | `01d` | `08` |
  | `04` | `09` |
  | `05` | `10` |
  | `06` | `11` |

  Generated data moved from `scripts/` to `results/`.
* **Temporary links (removed).** Symlinks from the old folder names to the new ones were kept while jobs queued before the move finished. They were removed on 2026-12-20, after the pilot jobs were cancelled. Old paths such as `scripts/01c_reference_curation` or `scripts/isomatch_outputs` no longer resolve.
* **Recorded paths.** Some existing outputs record absolute paths from before the move: the IsoMatch manifest, the 07 pilot task tables, and the 08 sample tables. Re-running the light "prepare" step of each rewrites them.
