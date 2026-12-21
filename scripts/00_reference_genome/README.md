# 00 — Reference genomes (sex-chromosome-aware GRCh38)

**Purpose.** This step documents and builds the GRCh38 genomes used in this project. Each sample is aligned to a genome matched to its sex chromosome complement. The masking follows Olney et al. 2020, *Biology of Sex Differences* 11:42.

The three genomes:

* **XX:** all of chrY is hard-masked, so reads from X–Y homologous genes cannot misalign to chrY in samples that have no Y.
* **XY:** only the chrY pseudoautosomal regions (PARs) are masked. PAR reads then align once, to chrX, instead of splitting between identical X and Y copies.
* **Unmasked primary assembly:** the input to both masked genomes. Step 07 uses it directly.

**Depends on:** nothing. This is the first step.

## Source assembly and annotation

GENCODE release 38 (GRCh38.p13), downloaded 2021-11-30 (`original_2021/gencode.v38.README`):

```bash
wget http://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/GRCh38.primary_assembly.genome.fa.gz
wget http://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.annotation.gtf.gz
gunzip *.gz; samtools faidx GRCh38.primary_assembly.genome.fa
```

The files live in `GRCH38_DIR`, which is set in [../cwow_config.sh](../cwow_config.sh) (here: `/tgen_labs/jfryer/projects/references/human/GRCh38`). That folder is shared, so the files are not in git.

## The genomes

All genomes share the same 194 contigs, in the same order and with the same lengths. Every contig except chrY is byte-identical (MD5) to the primary assembly, including chrX and the chrY unlocalized contig `KI270740.1`, which is unmasked in every genome. chrY is 57,227,415 bp, and chrY:1–10,000 and chrY:57,217,416–57,227,415 are assembly gaps (N) in all of them. Coordinates are 1-based and inclusive.

| Variable in `cwow_config.sh` | File on disk | chrY bases set to N | Made by |
|---|---|---|---|
| `PRIMARY_FASTA` | `GRCh38.primary_assembly.genome.fa` | none | GENCODE |
| `XX_FASTA` (**XX, chrY-masked**) | `GRCh38_Ymasked_XX.fa` | **all of chrY**: every A/C/G/T, i.e. chrY:10,001–57,217,415 | `original_2021/maskChrY.py` (2021) |
| `XY_FASTA` (**XY, chrY-PAR-masked**) | `GRCh38_YPARsmasked_XY.fa` | **PAR1 chrY:10,001–2,781,479 and PAR2 chrY:56,887,903–57,217,415** only (2,778,688 A/C/G/T changed; the rest of the intervals were already N) | `make_GRCh38_YPARmasked_XY.py` (2026-12-18) |

The GRCh38 PARs (chrX:10,001–2,781,479 and chrX:155,701,383–156,030,895 on X) are defined once, as `PAR1_X/Y` and `PAR2_X/Y` in `cwow_config.sh`. **chrX is never masked.**

### How each genome was made

* **XX** (`maskChrY.py`): streams the primary assembly and replaces `[ACGT]` with `N` on every line after `>chrY` until the next header.
* **XY** (`make_GRCh38_YPARmasked_XY.py`, this folder):
  * Masks the two PAR intervals by coordinate, so it does not depend on line width and is case-insensitive.
  * Streams the input and writes `<out>.tmp`, then renames it only after all checks pass. It never overwrites an existing file.
  * The checks are recorded in `<out>.build_report.json`:
    * masked bases equal the PAR lengths exactly (2,771,479 + 329,513);
    * 0 bases changed outside the PARs;
    * every other contig is byte-identical;
    * chrY non-PAR N fraction is unchanged (0.563), so the male-specific region of chrY (KDM5D, EIF1AY, TXLNGY, ...) is intact.

STAR indexes (GENCODE v38 splice junctions, default `--sjdbOverhang 100`):

* `GRCh38_Ymasked_XX_STAR`: built in 2021 by `original_2021/build_gencode.v38.Snakefile`.
* `GRCh38_YPARsmasked_XY_STAR`: built by [../01_short_read_alignment](../01_short_read_alignment/README.md) step 02.

## How each genome is used

| Genome | Used by |
|---|---|
| XX chrY-masked | **all 91 females**: short-read STAR (`STAR_SJ/*_STAR_XX*`), 02 GrandCanyon discovery, 08 IsoQuant (minimap2 index) |
| XY chrY-PAR-masked | **all 185 males**: short-read STAR (01, `STAR_SJ/*_STAR_XY*`), 02 GrandCanyon discovery, 08 IsoQuant (minimap2 index); **cohort merge** 04 (`gffread -g`, `isomatch --ref-fa`) |
| Unmasked primary | 07 cohort SQANTI3 QC, transcript sequences, Oarfish indexes (sex handled at the transcript level, see 07); 11j protein consequences |

## Run order

| Script | What it does | Resources |
|---|---|---|
| `original_2021/` | verbatim copies of the 2021 scripts that made the XX genome and the GENCODE download (`maskChrY.py`, `build_gencode.v38.Snakefile`, `gencode.v38.README`); kept as a record, **not re-run** | — |
| `make_GRCh38_YPARmasked_XY.slurm` → `make_GRCh38_YPARmasked_XY.py` | builds the XY genome, its `.fai`, `.dict`, `.sha256`, `.provenance.tsv` and `.build_report.json` (**done** 2026-12-18) | 2 CPU, 16 GB, < 1 h |

```bash
cd scripts/00_reference_genome
sbatch make_GRCh38_YPARmasked_XY.slurm
```

**Inputs:** `PRIMARY_FASTA`; `XX_FASTA` only for the comparison in the report.
**Outputs:** `XY_FASTA` and its index files, written to `GRCH38_DIR`. Logs go to `logs/`.
