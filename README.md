# isoform_CWOW

**Long-read transcriptome analysis across the Alzheimer’s and Lewy body disease neuropathological spectrum**

This repository contains the workflows and downstream analyses used to characterize full-length transcript isoforms in human anterior cingulate cortex using PacBio Kinnex long-read RNA sequencing.

The study includes **276 human brain samples** (276 independent donors; 91 female, 185 male) spanning control, Alzheimer’s disease (AD), and Lewy body disease (LBD) neuropathological groups. The workflow:

1. processes PacBio Kinnex reads into sample-level transcript models
2. merges them into a cohort-wide transcript catalog
3. filters the catalog by cohort reproducibility and transcript structure
4. builds a sex-chromosome-aware quantification reference
5. generates transcript-level measurements for differential transcript expression (DTE) and differential transcript usage (DTU)

---

## Workflow overview

```text
PacBio Revio Kinnex sequencing
        │
        ▼
FLNC reads (skera → lima --isoseq → isoseq refine --require-polya)
        │
        ▼
Per sample (GrandCanyon): isoseq cluster2 → pbmm2 to sex-matched genome → isoseq collapse
        │
        ▼
SQANTI3 6.0.1 with short-read junctions (STAR SJ) + rules filter + rescue
        │
        ▼
276 sample-level rescued GTFs                                   [scripts/01b_isomatch_merge]
        │
        ▼
IsoMatch merge (TSS/TES wobble 150 bp) → 7,881,830 cohort transcript models
        │
        ▼
IsoMatch classify + full-length (FL) read count matrix (7,845,871 × 276) + merge QC
        │
        ▼
Reference curation                                          [scripts/01c_reference_curation]
  chrY PAR resolution → cohort confidence (fl3_s3) → cohort SQANTI3 QC
  → structural filter → sex-aware Oarfish reference (XX / XY indexes)
        │
        ▼
Oarfish pilot (12 donors) → review → full-cohort Oarfish quantification
        │
        ├───────────────┐
        ▼               ▼
      DTE              DTU
        │               │
        └───────┬───────┘
                ▼
     Long-read / short-read
           comparison
```

**Current stage:** reference curation (`scripts/01c_reference_curation`). The cohort threshold has been chosen (fl3_s3). The cohort-level SQANTI3 QC is running; the structural filter, the final reference build and the Oarfish pilot follow.

---

## Reference genome and annotation

Alignment and transcript annotation use **GRCh38 with GENCODE v38** (`gencode.v38.annotation.gtf`).

### Discovery: sex-informed genomes

Each sample was aligned to the genome matching its sex chromosome complement:

```text
Male   (n = 185): GRCh38_YPARsmasked_XY.fa
Female (n =  91): GRCh38_Ymasked_XX.fa
```

Sex in the metadata matched the genome used for every sample. Both genomes are identical to the GENCODE primary assembly except on chrY.

**Known limitation of the XY genome.** chrY in the XY genome was masked by FASTA *line number* rather than by coordinate:

- **chrY PAR1 is not masked.** Male PAR1 reads were split between chrX and chrY, which created 2,037 duplicate chrY PAR1 transcript models. These are resolved before filtering (see §6).
- **chrY from 15,223,921 bp to the end is all N.** This covers PAR2, as intended, but also male-specific genes such as KDM5D, EIF1AY and TXLNGY, which therefore could not be discovered.

The FL counts show the effect. X genes that escape X inactivation read higher in females when their Y partner was discoverable: DDX3X male/female ratio 0.75, KDM6A 0.75, ZFX 0.64. That female bias is absent when the Y partner was masked: KDM5C 0.99, EIF1AX 0.97, TXLNG 0.88. This is consistent with male Y-gene reads landing on the X copy.

### Quantification: sex-aware transcriptome

All donors share one transcript catalog, with the same IDs and the same sequences extracted from the unmasked GENCODE primary assembly. The sex-chromosome principle used for discovery is applied to the transcriptome:

| Discovery genome | Quantification equivalent |
|---|---|
| XY: chrY PARs masked | chrY PAR transcripts merged into or relocated to chrX, so each PAR gene exists once |
| XX: chrY masked | **XX index** (females): catalog without chrY transcripts |
| XY: male-specific chrY kept | **XY index** (males): full catalog + chrY GENCODE supplement |

The **chrY GENCODE supplement** adds back the 73 genes (214 transcripts) hidden by the XY-genome masking: protein-coding, lncRNA and transcribed pseudogenes, including KDM5D, EIF1AY, TXLNGY and RPS4Y2. Male reads from these genes are then counted against them rather than against their X partners. They are quantified as annotated models only, with no novel isoforms.

X-linked and autosomal transcripts have identical sequences in both indexes, so their counts are directly comparable between sexes. chrY transcripts are structural zeros in females.

PacBio’s prebuilt Iso-Seq/Pigeon reference set (GENCODE v39) is available at
https://downloads.pacbcloud.com/public/dataset/MAS-Seq/REF-pigeon_ref_sets/Human_hg38_Gencode_v39/
but CWOW uses GENCODE v38 throughout.

---

# 1. PacBio read generation

Initial PacBio Revio output was processed by TGen's long-read sequencing workflow
(https://github.com/tgen/tgs_readgeneration?tab=readme-ov-file#pacbio-revio), following Steps 1–3 of the PacBio Iso-Seq workflow (https://isoseq.how/clustering/cli-workflow.html).

The files provided for downstream analysis are **unmapped BAM (`*.hifi.u.bam`) files**, two per sample (552 in total). The BAM `@PG` headers of all 552 files show this preprocessing, after HiFi read generation (`ccs`, `pbtrim`, `jasmine`):

1. **`lima`**: demultiplexing at the barcoded-adapter level.
2. **`skera split`**: deconcatenating Kinnex (MAS8) arrays into S-reads.
3. **`lima --isoseq`**: primer removal (Iso-Seq v2 primers).
4. **`isoseq refine --require-polya`**: poly(A)-tail trimming and concatemer removal.

Versions are listed in [Software versions](#software-versions).

The delivered reads are therefore **full-length non-concatemer (FLNC) reads**. The same reads are used for transcript discovery and for Oarfish quantification, so discovery and quantification share one preprocessing. `scripts/01c_reference_curation` re-verifies this from the `@PG` chain for every quantified BAM.

---

# 2. TGen Jetstream / GrandCanyon workflow (per sample)

The per-sample long-read workflow runs on TGen's HPC with Jetstream/GrandCanyon ([github.com/tgen/GrandCanyon](https://github.com/tgen/GrandCanyon); `grandcanyon@development`, Jetstream 1.7.5.dev1, the same for all 276 samples). For each sample it runs:

- Iso-Seq clustering (`isoseq cluster2`)
- alignment with `pbmm2` to the sex-matched genome
- transcript collapsing (`isoseq collapse`)
- SQANTI3 QC, with the sample's STAR short-read splice junctions (`STAR_SJ/`), refTSS v3.1 CAGE peaks and the polyA motif list. The container is tagged `sqanti3:6.0.2`, but SQANTI3 inside it reports version 6.0.1 in every sample's parameter files; 6.0.1 is the program version.
- SQANTI3 rules filtering and rescue

The rescued with-short-read output (`<sample>.sqanti3_with_sr_rescued.gtf`) is the input to the cohort merge.

## Step 1 — Create cohort configuration

Generate the cohort JSON containing sample information, sequencing inputs, and sex information.

```bash
python3 create_kinnex_json_with_sex.py \
  --base /tgen_labs/jfryer/cores/tgen \
  --cohort-csv CWOW_full_long_read_cohort_n276.csv \
  --name CWOW_Kinnex_LongRead_with_sex_info \
  --study CWOW \
  --account YOUR_SLURM_ACCOUNT \
  --email YOUR_EMAIL \
  --check-pbi
```

## Step 2 — Audit input BAMs

Confirm that expected BAM files are present and correctly associated with cohort samples.

```bash
python3 audit_kinnex_bams_pandas.py \
  --base /tgen_labs/jfryer/cores/tgen \
  --csv CWOW_sample_submission_with_replacement_samples.csv
```

## Step 3 — Confirm sex-informed configuration

Generate or verify the sex-informed cohort configuration (same command as Step 1, rerun after the BAM audit).

```bash
python3 create_kinnex_json_with_sex.py \
  --base /tgen_labs/jfryer/cores/tgen \
  --cohort-csv CWOW_full_long_read_cohort_n276.csv \
  --name CWOW_Kinnex_LongRead_with_sex_info \
  --study CWOW \
  --account YOUR_SLURM_ACCOUNT \
  --email YOUR_EMAIL \
  --check-pbi
```

## Step 4 — Generate GrandCanyon submission commands

Generate sample-specific workflow JSON files and SLURM submission commands.

```bash
python3 create_all_cwow_jsons_npid_fixed_2bams.py \
  --cohort-csv CWOW_full_long_read_cohort_n276.csv \
  --fastq-to-json fastq_to_json.py \
  --template grandcanyon_template.json \
  --bam-base /tgen_labs/jfryer/cores/tgen \
  --output-dir output/jsons \
  --results-base grandcanyon/results \
  --male-reference /tgen_labs/jfryer/projects/references/human/GRCh38/GRCh38_YPARsmasked_XY.fa \
  --female-reference /tgen_labs/jfryer/projects/references/human/GRCh38/GRCh38_Ymasked_XX.fa \
  --gtf /tgen_labs/jfryer/projects/references/human/GRCh38/gencode.v38.annotation.gtf \
  --sj-root /tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/STAR_SJ \
  --account YOUR_SLURM_ACCOUNT \
  --dry-run > submit_runs_second_half.sh
```

Completion of the with-short-read SQANTI3 outputs for all 276 samples is tracked in `scripts/SQANTI3_with_sr_completion_check/`. Per-sample QC before the merge is in `scripts/01a_premerge_qc/`.

---

# 3. Cohort transcript catalog: IsoMatch merge

**Scripts:** `scripts/01b_isomatch_merge/` (full details and run order in its `README.md`).
**Software:** [IsoMatch](https://github.com/zhengxinchang/isomatch) v0.6.2.

Download:

```bash
wget https://github.com/zhengxinchang/isomatch/releases/download/v0.6.2/isomatch-v0.6.2-linux-x86_64.tar.gz
```

```bash
cd scripts/01b_isomatch_merge
sbatch 01_GTFPreprocessing.slurm   # sort the 276 rescued with_sr GTFs; write the merge manifest
sbatch 02_Merging.slurm            # isomatch merge --tss-wob 150 --tes-wob 150
sbatch 03_PostMergeQC.slurm        # isomatch classify; FL count matrix; FL audit; merge QC
sbatch 05_ConfidenceFilter.slurm   # cohort confidence scenarios (fl1_s1 … fl20_s20)
```

**Merge (276 of 276 samples, none skipped; 2 h 04 min, 0.4 GB peak RAM):**

| | Count |
|---|---:|
| Sample-level transcripts merged | 71,413,637 |
| Cohort transcript models | **7,881,830** |
| Multi-exon | 5,882,490 |
| Mono-exon | 1,999,340 (25.4%) |
| Models with FL counts (count matrix rows) | 7,845,871 |
| FL reads in the count matrix | 2,410,352,074 |

The FL count matrix is built by joining the IsoMatch tracking file with each sample's SQANTI3 FL counts. An audit confirms every sample's FL total maps to merged models, with no counts lost or added.

## IsoMatch classification (GENCODE v38)

| Category | Transcripts | Percent |
|---|---:|---:|
| FSM | 1,407,140 | 17.85% |
| ISM | 2,781,974 | 35.30% |
| NIC | 814,840 | 10.34% |
| NNC | 945,977 | 12.00% |
| Genic intron | 939,636 | 11.92% |
| Genic | 333,430 | 4.23% |
| Antisense | 310,044 | 3.93% |
| Intergenic | 296,644 | 3.76% |
| Fusion | 51,913 | 0.66% |
| More junctions | 229 | <0.01% |

7,867,140 of 7,881,827 classified models (99.8%) have only canonical splice junctions. Noncanonical junctions are therefore not the main source of the large catalog. Most models are low-support, sample-specific structures, which the cohort and structural filters below address.

Post-merge QC (count audit, SQANTI3 FLNC matching, structural-category QC) is in `scripts/02_postmerge_qc/`. Covariate and filter assessments are in `scripts/03_covariate_and_filter_qc/`.

---

# 4. Reference curation: from catalog to quantification reference

**Scripts:** `scripts/01c_reference_curation/`. Its `README.md` has the full plan, rationale, run order and reproducibility record. Outputs:

- data: `scripts/isomatch_outputs/05_reference_curation_with_sr_n276/`
- references: `references/cwow_reference_curation/`
- figures: `results/Reference_Curation_with_sr_n276/`

Three kinds of confidence are kept separate:

| Kind | Question | Where |
|---|---|---|
| Cohort | Is the model reproducibly detected across independent donors? | ≥ N FL reads in each of ≥ M donors |
| Structural | Is it a plausible RNA molecule rather than a technical artifact? | cohort SQANTI3 QC + orthogonal evidence |
| Expression | Is it quantified well enough to test? | per analysis, after full-cohort quantification |

## 4.1 chrY PAR resolution (done)

Each chrY transcript inside PAR1 or PAR2 is compared with the chrX PAR transcripts.

- **Merged into chrX (1,479 transcripts → 1,168 chrX transcripts):** identical intron chain, with TSS and TES each within 150 bp. The chrY ID is retired, and its per-donor FL counts are added to the chrX transcript *before* cohort thresholds.
- **Relocated to chrX (558 transcripts):** no chrX equivalent. The ID and counts are kept and the transcript is placed on chrX coordinates.
- **Kept on chrY (5,145 transcripts):** male-specific (non-PAR).

`par_transcript_map.tsv` records every decision.

## 4.2 Cohort confidence (done; **selected: fl3_s3**)

A transcript passes a scenario when it has ≥ N FL reads in each of ≥ M donors (276 independent donors; PAR-adjusted counts):

| Scenario | Transcripts | Genes | FL reads retained |
|---|---:|---:|---:|
| unfiltered | 7,844,403 | 471,459 | 100% |
| fl2_s2 | 3,431,674 | 171,715 | 99.2% |
| **fl3_s3 (selected)** | **1,320,904** | **57,337** | **98.1%** |
| fl5_s5 | 552,826 | 30,253 | 96.1% |
| fl3_s10 | 469,611 | 35,466 | 94.2% |
| fl5_s10 | 313,911 | 25,459 | 93.5% |
| fl10_s10 | 181,192 | 17,999 | 92.1% |

**Decision:** fl3_s3 (≥ 3 FL reads in ≥ 3 donors). fl10_s10 was judged too strict.

- **No bias by group or sex:** the per-donor share of FL reads retained does not differ by neuropathological group (Kruskal–Wallis p ≥ 0.84) or by sex (p ≥ 0.66) in any scenario.
- **Associated with RIN:** donors with higher RIN keep a smaller share of their reads (Spearman ρ = −0.36 at fl3_s3), so RIN is included as a covariate downstream.
- **ISM share:** about half the fl3_s3 transcripts are ISM, carrying 21% of reads. The donor-level ISM share is associated with RIN and PMI, and cohort filtering does not change that association. The structural filter addresses ISM fragments.

## 4.3 Cohort-level SQANTI3 QC (running)

SQANTI3 6.0.1, the same program version GrandCanyon ran per sample, is installed in a separate environment from the local 5.5. It runs on the PAR-resolved fl3_s3 set against the unmasked GRCh38 primary assembly and GENCODE v38, with orthogonal evidence:

- refTSS v3.1 (CAGE)
- PolyASite 2.0 (GRCh38.96)
- the polyA motif list
- cohort-summed STAR junctions from all 276 donors (2,247,457 junctions)

A smoke test on 20,013 transcripts passed: all evidence sources populated, 165 s on 8 CPUs.

## 4.4 Structural filter (rules in `structural_filter_rules.json`)

Rules are category-specific. A transcript is removed only when a check *fails on available evidence*; missing optional evidence never removes a transcript. Summary:

| Category | Checks |
|---|---|
| All except FSM | no RT-switching; canonical junctions or short-read-supported junctions |
| All | no internal priming (≥ 60% A downstream) *unless* the 3′ end has a polyA motif or a PolyASite cluster within 50 bp |
| ISM 3′ fragment | 5′ end at a CAGE/refTSS peak (±50 bp), i.e. alternative TSS rather than 5′ degradation |
| ISM 5′ fragment | 3′ end with polyA evidence (alternative polyadenylation) |
| ISM internal fragment / mono-exon | both end checks |
| NNC, genic, genic-intron, antisense, intergenic | novel junctions supported by short reads (≥ 3 unique reads and ≥ 2 donors) |
| Fusion | kept and flagged |

Long-read reproducibility (≥ 3 FL reads in ≥ 10 donors) can rescue selected checks but never ISM fragments, because degradation products are themselves reproducible.

## 4.5 Reference build

The selected reference is fl3_s3 transcripts that pass the structural filter. It keeps the original ISOMT/ISOMG IDs, and its sequences come from the unmasked primary assembly. Outputs:

- GTF and catalog FASTA
- **XX** and **XY** Oarfish FASTAs (§ Reference genome)
- `transcript_to_gene` with gene names, source (`catalog` / `gencode_supplement`) and index membership
- PAR-adjusted FL counts and cohort SQANTI3 classification
- an inclusion table giving the decision and reason for every transcript
- checksums

## 4.6 Oarfish pilot

The pilot uses 12 independent donors: one per group × sex stratum plus two LBD males, chosen to span RIN 4.5–8.6, PMI 2–30 h and 5.4–10.2 M FL reads. It runs Oarfish 0.10.3 (`--seq-tech pac-bio-hifi --filter-group no-filters --model-coverage`, the same arguments as GrandCanyon) on the delivered FLNC reads:

- each donor on its sex-matched index (XX or XY)
- **sex checks:**
  - female donors also on the XY index, to measure reads drawn onto chrY
  - male donors also without the chrY supplement, to measure reads moved from KDM5C, EIF1AX, TXLNG and other X partners to their Y partners

It reports mapping and assignment rates, detection, runtime and memory, and associations with RIN and PMI. **Full-cohort quantification starts only after the pilot is reviewed.**

---

# 5. Transcript quantification and downstream analysis

The final reference will be used to build a transcript × sample abundance matrix with Oarfish, from the delivered FLNC reads and each donor's sex-matched index.

**Preliminary analyses.** These use first-pass Oarfish quantification against the full, unfiltered IsoMatch catalog, run through GrandCanyon (Oarfish 0.10.0 container; about 39 h per donor), with transcripts filtered afterwards. They will be rerun with the curated reference.

| Folder | Contents |
|---|---|
| `scripts/04_oarfish_DTE_DTU/` | filtering sensitivity; DTE (DESeq2; RIN and technical covariates; 10 disease contrasts; separate TDP-43 fit); DTU (satuRn) |
| `scripts/05_annotation/` | structural-category and GENCODE structure-aware annotation of results |
| `scripts/06_figures/` | heatmaps, volcano and shrunken-effect plots, UpSet, DTU usage plots |

### Differential transcript expression (DTE)

Tests whether the abundance of an individual transcript changes between neuropathological groups.

### Differential transcript usage (DTU)

Tests whether the **relative proportion of transcripts within a gene** changes between groups, capturing isoform switching and other changes in transcript composition.

### Differential gene expression (DGE)

Gene-level expression will be evaluated alongside transcript-level results to distinguish changes in total gene abundance from changes specifically affecting transcript composition.

Of particular interest are genes showing **DTU without corresponding DGE**, which may indicate disease-associated transcript remodeling that would not be detected using conventional gene-level RNA-seq analysis.

### Sex chromosomes downstream

chrY transcripts are structural zeros in female donors. Analyse them in males only, or exclude them from sex-combined models. X-linked and autosomal transcripts are directly comparable between sexes.

---

# 6. Long-read vs. short-read comparison

Long-read transcript results will be compared with accompanying short-read RNA-seq data from the same cohort.

This enables evaluation of:

- transcript structures supported by both technologies;
- isoform-level changes detectable only with full-length sequencing;
- agreement between gene-level expression estimates;
- disease-associated transcript usage;
- novel transcript and splice-junction support; and
- potential cryptic exon or disease-associated splicing events.

Cohort short-read splice junctions are already used as structural evidence in §4.

---

# Repository structure

```text
isoform_CWOW/
├── scripts/
│   ├── 00_*                          GrandCanyon JSON generation and template
│   ├── 00_QC_scripts/                BAM header and short-read support checks
│   ├── grandcanyon/                  per-sample Jetstream/GrandCanyon results
│   ├── SQANTI3_with_sr_completion_check/
│   ├── 01a_premerge_qc/              per-sample SQANTI3 QC, cohort summary
│   ├── 01b_isomatch_merge/           IsoMatch merge, FL count matrix, confidence scenarios
│   ├── 01c_reference_curation/       PAR resolution, cohort SQANTI3, structural filter,
│   │                                 sex-aware Oarfish reference, Oarfish pilot
│   ├── 02_postmerge_qc/              merge audits and structural-category QC
│   ├── 03_covariate_and_filter_qc/   covariates, SMRT-run confounding, filter investigation
│   ├── 04_oarfish_DTE_DTU/           DTE (DESeq2) and DTU (satuRn)
│   ├── 05_annotation/                annotation of DTE/DTU results
│   ├── 06_figures/                   figures
│   ├── isomatch_outputs/             merge, count, filter and curation outputs (not in git)
│   └── cwow_plot_functions.R         shared paths, palettes and helpers for the R scripts
│
├── references/                       curated references and evidence (not in git)
├── metadata/                         cohort metadata and sample manifests
├── STAR_SJ/                          per-sample STAR short-read junctions
├── results/                          QC, curation, DTE and DTU results
└── README.md
```

> **Note:** Large sequencing files and intermediate HPC outputs are not stored in this Git repository. Paths in this README refer to TGen HPC storage and may not be accessible outside the TGen computing environment.

---

# Key software and resources

All tools, with the versions actually used, are listed in [Software versions](#software-versions) at the end of this README.

---

# Analysis status

```text
[✓] PacBio Revio sequencing
[✓] Kinnex read generation (FLNC)
[✓] Sample demultiplexing
[✓] Iso-Seq processing and alignment (sex-matched genomes)
[✓] Sample-level transcript collapsing
[✓] SQANTI3 6.0.1 with short-read junctions, filter and rescue (276 samples)
[✓] IsoMatch cohort merge (7,881,830 models)
[✓] IsoMatch classification and FL count matrix
[✓] Sample-support QC and cohort confidence scenarios
[✓] chrY PAR resolution
[✓] Cohort threshold selected: fl3_s3
[~] Cohort-level SQANTI3 QC (running)
[ ] Structural filter
[ ] Final transcript reference (sex-aware XX / XY Oarfish indexes)
[ ] Oarfish pilot (12 donors) and review
[ ] Cohort transcript quantification
[~] DTE / DTU (preliminary, on first-pass quantification; to be rerun)
[ ] Differential gene expression (DGE)
[ ] Long-read / short-read integration
```

---

## Project summary

**Cohort:** 276 human anterior cingulate cortex samples (276 donors; 91 female, 185 male)  
**Technology:** PacBio Revio Kinnex long-read RNA sequencing  
**Reference:** GRCh38 / GENCODE v38  
**Cohort catalog:** 7,881,830 merged transcript models → 1,320,904 at fl3_s3 (before the structural filter)  
**Primary objective:** identify disease-associated changes in full-length transcript expression and usage across the Alzheimer’s and Lewy body disease neuropathological spectrum.

---

# Software versions

Versions come from the run records rather than from documentation:

- the BAM `@PG` headers of all 552 delivered BAMs and all aligned BAMs
- the Jetstream job scripts and container tags of all 276 samples
- SQANTI3's own parameter files
- the 01c provenance files (`references/cwow_reference_curation/provenance/`)
- the installed R and conda environments

| Stage | Tool | Version | Source of the version |
|---|---|---|---|
| HiFi read generation | ccs | 8.2.0 | BAM `@PG` |
| | pbtrim | 1.1.0 | BAM `@PG` |
| | jasmine | 2.3.0 | BAM `@PG` |
| Kinnex processing | lima (barcode demultiplexing) | 2.11.0 (492 BAMs), 2.12.0 (60 BAMs) | BAM `@PG` |
| | skera split | 1.3.0 | BAM `@PG` |
| | lima `--isoseq` (primer removal) | 2.12.0 | BAM `@PG` |
| | isoseq refine (`--require-polya`) | 4.2.0 | BAM `@PG` |
| Workflow manager | Jetstream / GrandCanyon | 1.7.5.dev1 / `grandcanyon@development` | `jetstream/project.yaml` |
| Per-sample (GrandCanyon) | isoseq cluster2, collapse | 26.2.0 | BAM `@PG`; container `isoseq:26.2.0` |
| | pbmm2 | 26.2.99 | BAM `@PG`; container `pbmm2:26.2.99` |
| | pbtk | 3.5.0 | container |
| | SQANTI3 (QC, rules filter, rescue) | reports **6.0.1**; container `ghcr.io/tgen/containers/sqanti3:6.0.2` (see note below) | `Version` field of all 276 `*.sqanti3_with_sr*params.txt`; job scripts |
| | gffread | 0.12.7 | container |
| | samtools | 1.20 | container |
| | minimap2 + samtools | 2.28 + 1.20 | container (`minimap2-samtools_2.28_1.20.sif`) |
| | Oarfish (first-pass quantification) | 0.10.0 | container `oarfish:0.10.0` |
| | subread, bcftools, GATK, CTAT-LR-Fusion, MultiQC | 2.0.6, 1.20, 4.5.0.0, 1.4.0, 1.31 | containers (other GrandCanyon modules; not used in CWOW downstream analyses) |
| Short-read junctions | STAR | not recorded in this repository | `STAR_SJ/*SJ.out.tab` |
| Cohort merge (01b) | IsoMatch | 0.6.2 | `isomatch --version` |
| | gffread | 0.12.9 | `isomatch_qc_env` |
| | Python / pandas / numpy | 3.10.21 / 2.3.3 / 2.2.6 | `isomatch_qc_env` |
| Reference curation (01c) | SQANTI3 (cohort QC) | 6.0.1 (release tarball, sha256 `6318bfb3…95686`) | `00a` provenance |
| | minimap2 / samtools / bedtools / gffread (SQANTI3 environment) | 2.31 / 1.24 / 2.31.1 / 0.12.9 | `sqanti3_v6.0.1_environment.versions.tsv` |
| | Python (SQANTI3 environment) | 3.11.18 | same |
| | Oarfish (pilot and full-cohort quantification) | 0.10.3 | `oarfish_env` |
| | samtools (`oarfish_env`) | 1.24 | `oarfish_env` |
| Statistics (R) | R | 4.5.2 | `R.version` |
| | DESeq2 | 1.52.0 | `packageVersion` |
| | satuRn | 1.18.0 | `packageVersion` |
| | edgeR / limma | 4.8.2 / 3.66.0 | `packageVersion` |
| | ashr | 2.2.63 | `packageVersion` |
| | SummarizedExperiment | 1.40.0 | `packageVersion` |
| | data.table / ggplot2 | 1.18.4 / 4.0.4 | `packageVersion` |

| Resource | Version |
|---|---|
| Genome | GRCh38, GENCODE primary assembly; sex-informed variants `GRCh38_YPARsmasked_XY.fa`, `GRCh38_Ymasked_XX.fa` for discovery |
| Annotation | GENCODE v38 (`gencode.v38.annotation.gtf`) |
| CAGE / TSS | refTSS v3.1 (hg38) |
| polyA sites | PolyASite 2.0 atlas (GRCh38.96) |
| polyA motifs | SQANTI3 `mouse_and_human.polyA_motif.txt` |

**Note on the per-sample SQANTI3 version.** The container tag (6.0.2) and the version SQANTI3 recorded (6.0.1) differ. The code is neither the public 6.0.1 nor the public 6.0.2 release:

- upstream v6.0.2 reports `6.0.2` (`src/config.py`), so the code is not v6.0.2
- the public v6.0.1 crashes when `--fl_count` is given (a 3-argument call to a 2-argument `full_length_quantification`); GrandCanyon passed `fl_count`, and every isoform has FL values, so the code has the fix that upstream released in v6.0.2

The most likely explanation is a build of SQANTI3 code from between the two releases, or a patched 6.0.1. Upstream lists v6.0.2's changes as a TUSCO reference DOI update, a packaging change and minor bug fixes. Report it as "SQANTI3 v6.0.1 (TGen container `sqanti3:6.0.2`)". The exact commit can be confirmed by inspecting the image, or from the GrandCanyon maintainers.

Note: GrandCanyon's first-pass quantification used Oarfish 0.10.0; the 01c pilot uses 0.10.3 with the same arguments. Full-cohort quantification should use a single version for all donors.
