# 02 — Per-sample long-read transcript discovery (TGen Jetstream / GrandCanyon)

**Purpose.** This step writes one GrandCanyon workflow JSON per donor and checks the per-sample results. GrandCanyon is TGen's Jetstream long-read pipeline ([github.com/tgen/GrandCanyon](https://github.com/tgen/GrandCanyon); `grandcanyon@development`, Jetstream 1.7.5.dev1). It turns each donor's PacBio Kinnex reads into a filtered, rescued set of transcript models. These are **sample-level** models, made **before the GTF merge** in step 04.

For each donor, GrandCanyon runs:

1. `isoseq cluster2`;
2. `pbmm2` alignment to the **sex-matched genome** (XX for females, XY legacy for males);
3. `isoseq collapse`;
4. **SQANTI3 6.0.1** QC with the donor's STAR short-read junctions (`STAR_SJ/<NPID>_STAR_<XX|XY>.bamSJ.out.tab`), refTSS v3.1 and the polyA motif list;
5. SQANTI3 rules filter and rescue;
6. a first-pass Oarfish 0.10.0 quantification.

The run "with short-read support" (`with_sr`) is the one used downstream.

**Depends on:**

* 00: the genomes;
* the original short-read STAR junctions in `STAR_SJ/` (see [../01_short_read_alignment](../01_short_read_alignment/README.md));
* the cohort sheet `metadata/CWOW_full_long_read_cohort_n276.csv`;
* the delivered PacBio reads.

**Reads.** Each donor has two `*.hifi.u.bam` files (552 in total), delivered by the TGen sequencing core under `LONG_READ_BAM_DIR`. They are already full-length non-concatemer (FLNC) reads: `ccs` → `lima` → `skera split` (Kinnex MAS8) → `lima --isoseq` → `isoseq refine --require-polya`, as recorded in the BAM `@PG` headers.

## Run order

| Script | What it does |
|---|---|
| `01_create_grandcanyon_jsons.py` (+ `fastq_to_json.py`, `grandcanyon_template.json`) | For each donor: reads sex from the cohort sheet, finds its two `*.hifi.u.bam`, picks the XX or XY genome, adds the donor's STAR `SJ.out.tab`, and writes `<project>.json`. `--dry-run` writes the JSONs only; `--submit` submits to Jetstream. |
| *(Jetstream)* | runs GrandCanyon per donor; results go to `GC_RESULTS/<project>/` |
| `02_check_SQANTI3_with_sr_completion.R` | checks that every donor has the `with_sr` rescued GTF and classification (Posit) |
| `03_check_SMRTcell_read_groups.sh` | lists the BAM read groups (SMRT cells) of each donor's alignments |

```bash
cd scripts/02_grandcanyon_discovery
source ../cwow_config.sh
python3 01_create_grandcanyon_jsons.py --cohort-csv "$COHORT_CSV" --fastq-to-json fastq_to_json.py \
  --template grandcanyon_template.json --bam-base "$LONG_READ_BAM_DIR" --output-dir "$GC_JSONS" \
  --results-base "$GC_RESULTS" --male-reference "$XY_LEGACY_FASTA" --female-reference "$XX_FASTA" \
  --gtf "$GENCODE_GTF" --sj-root "$STAR_SJ_DIR" --account YOUR_SLURM_ACCOUNT --dry-run
Rscript 02_check_SQANTI3_with_sr_completion.R
bash 03_check_SMRTcell_read_groups.sh
```

## Inputs

* the cohort sheet;
* `LONG_READ_BAM_DIR/**/*.hifi.u.bam`;
* `XX_FASTA`, `XY_LEGACY_FASTA` and `GENCODE_GTF` (from `GRCH38_DIR`);
* `STAR_SJ/` (the original short-read run, 276 files).

## Outputs (`results/02_grandcanyon_discovery/`)

| Path | Contents |
|---|---|
| `grandcanyon_jsons/<project>.json` | 276 JSONs. They record the input BAMs, the genome and the SJ file of each donor. |
| `grandcanyon_results/<project>/<project>/rna/isoforms/isoseq/<sample>/` | per-donor GrandCanyon outputs (about 3.6 TB). Step 04 uses `<sample>.sqanti3_with_sr_rescued.gtf` and `<sample>.sqanti3_with_sr_rescued_classification.txt`. |
| `SQANTI3_with_sr_completion_check/` | `SQANTI3_with_sr_{all,complete,missing}_samples.tsv`: 276 complete, 0 missing. Step 04 reads `..._all_samples.tsv` as its sample list. |
| `smrt_cell_header_check.tsv` | read groups (SMRT cells) in each donor's aligned BAMs; a check, not read by later steps (06a takes the SMRT cells from the JSONs) |

`<project>` is the sample ID up to the first `-` (e.g. `CWOW_NA99167`); `<sample>` is the full ID (e.g. `CWOW_NA99167-LBD-S`).

**Notes.**

* The `--bam-base` default and `fastq_to_json.py` are specific to TGen's systems. Elsewhere, GrandCanyon has to be run from its repository with an equivalent JSON.
* The SQANTI3 container is tagged `sqanti3:6.0.2`, but it records version 6.0.1. See the main README, "Software versions".
* Two scripts named in the earlier README (`create_kinnex_json_with_sex.py` and `audit_kinnex_bams_pandas.py`) are not in this repository.
