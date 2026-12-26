# 02 — Per-sample long-read transcript discovery (TGen Jetstream / GrandCanyon)

**Purpose.** This step writes one GrandCanyon workflow JSON per individual (aka a project is a sample) and checks the per-sample results. GrandCanyon is TGen's Jetstream RNA-Seq pipeline ([github.com/tgen/GrandCanyon](https://github.com/tgen/GrandCanyon); `grandcanyon@development`, Jetstream 1.7.5.dev1). It turns each individual's PacBio Kinnex reads into a filtered, rescued set of transcript models. These are **sample-level** models, made **before the GTF merge** in step 04.

For each individual, GrandCanyon runs:

1. `isoseq cluster2`;
2. `pbmm2` alignment to the **sex-matched genome** (XX for females, XY chrY-PAR-masked for males);
3. `isoseq collapse`;
4. **SQANTI3 6.0.1** QC with the individual's STAR short-read junctions (`STAR_SJ/<NPID>_STAR_<XX|XY>.bamSJ.out.tab`), refTSS v3.1 and the polyA motif list;
5. SQANTI3 rules filter and rescue;
6. a first-pass Oarfish 0.10.0 quantification.

The run "with short-read support" (`with_sr`) is used throughout. 

**Depends on:**

* 00: the genomes;
* the original short-read STAR junctions in `STAR_SJ/` (see [../01_short_read_alignment](../01_short_read_alignment/README.md));
* the cohort sheet `metadata/CWOW_full_long_read_cohort_n276.csv`;
* the delivered PacBio reads.

**Reads.** Each individual has two `*.hifi.u.bam` files (552 in total), delivered by the TGen sequencing core under `LONG_READ_BAM_DIR`. They are already full-length non-concatemer (FLNC) reads: `ccs` → `lima` → `skera split` (Kinnex MAS8) → `lima --isoseq` → `isoseq refine --require-polya`, as recorded in the BAM `@PG` headers.

## Run order

| Script | What it does |
|---|---|
| `01_create_grandcanyon_jsons.py` (+ `fastq_to_json.py`, `grandcanyon_template.json`) | For each individual: reads sex from the cohort sheet, finds its two `*.hifi.u.bam`, picks the XX or XY genome, adds the individual's STAR `SJ.out.tab`, and writes `<project>.json`. `--dry-run` writes the JSONs only; `--submit` submits to Jetstream. |
| *(Jetstream)* | runs GrandCanyon per individual; results go to `GC_RESULTS/<project>/` |
| `run_grandcanyon_jetstream.sh` | runs the rerun (XY) individuals with the local Jetstream (`jetstream_v1.7.4`, `grandcanyon@1.0.0.dev`) as a SLURM array, 20 controllers at a time; skips individuals that already have the `with_sr` rescued GTF, so re-running it resumes failures. Needs the SQANTI3 container as a local `.sif` in `pipeline.yaml`. |
| `02_check_SQANTI3_with_sr_completion.R` | checks that every individual has the `with_sr` rescued GTF and classification |
| `03_check_SMRTcell_read_groups.sh` | lists the BAM read groups (SMRT cells) of each individual's alignments |

```bash
cd scripts/02_grandcanyon_discovery
source ../cwow_config.sh
python3 01_create_grandcanyon_jsons.py --cohort-csv "$COHORT_CSV" --fastq-to-json fastq_to_json.py \
  --template grandcanyon_template.json --bam-base "$LONG_READ_BAM_DIR" --output-dir "$GC_JSONS" \
  --results-base "$GC_RESULTS" --male-reference "$XY_FASTA" --female-reference "$XX_FASTA" \
  --gtf "$GENCODE_GTF" --sj-root "$STAR_SJ_DIR" --account YOUR_SLURM_ACCOUNT --dry-run
Rscript 02_check_SQANTI3_with_sr_completion.R
bash 03_check_SMRTcell_read_groups.sh
```

## Inputs

* the cohort sheet;
* `LONG_READ_BAM_DIR/**/*.hifi.u.bam`;
* `XX_FASTA`, `XY_FASTA` and `GENCODE_GTF` (from `GRCH38_DIR`);
* `STAR_SJ/` (the original short-read run, 276 files).

## Outputs (`results/02_grandcanyon_discovery/`)

| Path | Contents |
|---|---|
| `grandcanyon_jsons/<project>.json` | 276 JSONs. They record the input BAMs, the genome and the SJ file of each individual. |
| `grandcanyon_results/<project>/<project>/rna/isoforms/isoseq/<sample>/` | per-individual GrandCanyon outputs (about 3.6 TB). Step 04 uses `<sample>.sqanti3_with_sr_rescued.gtf` and `<sample>.sqanti3_with_sr_rescued_classification.txt`. |
| `SQANTI3_with_sr_completion_check/` | `SQANTI3_with_sr_{all,complete,missing}_samples.tsv`: 276 complete, 0 missing. Step 04 reads `..._all_samples.tsv` as its sample list. |
| `smrt_cell_header_check.tsv` | read groups (SMRT cells) in each individual's aligned BAMs; a check, not read by later steps (06a takes the SMRT cells from the JSONs) |

`<project>` is the sample ID up to the first `-` (e.g. `CWOW_NA99167`); `<sample>` is the full ID (e.g. `CWOW_NA99167-LBD-S`).

**Notes.**

* The `--bam-base` default and `fastq_to_json.py` are specific to TGen's systems. Elsewhere, GrandCanyon has to be run from its repository with an equivalent JSON.
