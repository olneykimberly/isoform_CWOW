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

## Workflow

The step number is the same in `scripts/` and `results/`.

| Step | Stage | Scripts | Results / outputs | What it does |
|---|---|---|---|---|
| 00 | references | [00_reference_genome](scripts/00_reference_genome/README.md) | `GRCH38_DIR` (shared) | sex-specific GRCh38 genomes (XX chrY-masked; XY chrY-PAR-masked) |
| 01 | short-read input | [01_short_read_alignment](scripts/01_short_read_alignment/README.md) | `BULKRNA_DIR/realign_XY_v2`, `starAligned_XY_v2` | SRA download; bbduk → STAR → Picard against the sex-matched genome |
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
| Raw input | short-read FASTQ | SRA/ENA PRJNA1023207; downloaded to `BULKRNA_DIR/realign_XY_v2/01_raw_fastq` | no |
| Raw input | cohort sheet; SRA run table | `metadata/CWOW_full_long_read_cohort_n276.csv`, `metadata/CWOW_n276_short_read_SRA_runs.tsv` | **yes** |
| Reference | genomes, GENCODE v38, STAR indexes | `GRCH38_DIR` | no |
| Reference | evidence, chrY supplement, cohort junctions, curated references | `references/cwow_reference_curation/` | no |
| Intermediate | original short-read junctions; per-donor GrandCanyon outputs; merge, counts, confidence filter; curation steps; alignments | `STAR_SJ/`; `results/02_*`, `04_*`, `07_*` (01–05 subfolders), `08_*` | no |
| QC | pre/post-merge QC, covariates, pilot review | `results/03_*`, `05_*`, `06_*`, `07_*/figures`, `07_*/06_oarfish_pilot` | no |
| Final | curated reference | `results/07_reference_curation/05_candidates_v1.1/permissive/` | no |
| Final | DTE / DTU results, annotation, figures | `results/09_oarfish_DTE_DTU/` | no |
| Superseded | first-pass merge without short-read support (274 donors) | `results/legacy_without_sr_n274/`, `scripts/legacy/` | scripts only |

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
  * The original TGen run is in `BULKRNA_DIR/starAligned_SCC/`. Its `SJ.out.tab` files are copied unchanged to `STAR_SJ/<NPID>_STAR_<XX|XY>.bamSJ.out.tab` and used by 02 and 07.
  * Step 01 writes to `BULKRNA_DIR/realign_XY_v2/` and `BULKRNA_DIR/starAligned_XY_v2/`.
* **Genome caveat:** the original **male** alignments used the legacy XY genome (see below).
  * To reproduce the existing long-read results exactly, the male junctions must come from the legacy XY genome. That means the original run, or STAR against `XY_LEGACY_FASTA`.
  * Step 01 aligns males to the corrected XY genome, for the planned re-run.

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
| **XY legacy** `XY_LEGACY_FASTA` (`GRCh38_YPARsmasked_XY.fa`) | 15,223,921–end (line-number error; **PAR1 not masked**) | males: original short reads, 02; the merge (04) |
| **XY chrY-PAR-masked** `XY_PARMASKED_FASTA` (on disk `GRCh38_YPARsmasked_XY_v2.fa`) | PAR1 10,001–2,781,479 and PAR2 56,887,903–57,217,415 only | males: 01 re-alignment, 08; planned re-run |
| unmasked primary `PRIMARY_FASTA` | none | 07 SQANTI3 QC, transcript sequences, Oarfish indexes; 11j |

**Sex chromosomes in quantification (07).** One catalog serves all donors, with the same IDs and sequences.

* Females get an **XX index**: the catalog without chrY.
* Males get an **XY index**: the full catalog plus GENCODE models for the 73 distal-chrY genes that the legacy XY genome hid.
* chrY PAR transcripts were merged into or relocated to chrX.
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
| 00 genome build | Python / samtools | 3.10.21 / 1.24 | `GRCh38_YPARsmasked_XY_v2.fa.provenance.tsv` |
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

## Status (2026-12-20)

```text
[✓] 02 per-donor discovery, SQANTI3 with short-read junctions (276 donors)
[✓] 03 pre-merge QC        [✓] 04 IsoMatch merge, FL count matrix, confidence scenarios
[✓] 05 post-merge QC       [✓] 06 covariates and filter sensitivity
[✓] 07 PAR resolution, fl3_s3, cohort SQANTI3, structural filter v1.1, reference (697,452 transcripts)
[✓] 00 XY chrY-PAR-masked genome          [✓] 01 STAR index for it
[~] 01 short-read re-alignment (test donor failed: interrupted download; resubmit)
[~] 07 Oarfish pilot (task 1 done)         [~] 08 IsoQuant (inputs ready; pilot next)
[~] 09–11 DTE / DTU: preliminary runs exist only for the earlier 274-donor merge (results/legacy_without_sr_n274/); not yet run on the 276-donor merge
[ ] full-cohort Oarfish   [ ] cross-validation of novel isoforms   [ ] DGE   [ ] long-/short-read integration
```

## Known limitations and planned work

* **Male chrY discovery.** Discovery (02) and the merge (04) used the legacy XY genome. Male PAR1 reads were split between X and Y; 07 resolves this. 73 distal-chrY genes could not be discovered; 07 adds their GENCODE models to the male index, but novel isoforms of these genes are missing. Re-running 02 → 04 for the 185 males with `XY_PARMASKED_FASTA`, and with short-read junctions from step 01, would remove both problems. The steps are listed in [scripts/00_reference_genome/README.md](scripts/00_reference_genome/README.md).
* **DTE/DTU.** The only results so far are preliminary: first-pass quantification against the earlier 274-donor merge, in `results/legacy_without_sr_n274/`. 09–11 will run on the full-cohort Oarfish quantification of the curated reference.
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
* **"v2" files.** On-disk names that still say "v2" (`GRCh38_YPARsmasked_XY_v2*`, `realign_XY_v2/`, `starAligned_XY_v2/`, `XYv2` tags) are kept so that existing outputs stay valid. The repository refers to that genome as "XY chrY-PAR-masked". Rename commands are in the 00 README.
* **Recorded paths.** Some existing outputs record absolute paths from before the move: the IsoMatch manifest, the 07 pilot task tables, and the 08 sample tables. Re-running the light "prepare" step of each rewrites them.
