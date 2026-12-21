# 00 — Reference genomes (sex-chromosome-aware GRCh38)

**Purpose.** This step documents and builds the GRCh38 genomes used in this project. Each sample is aligned to a genome matched to its sex chromosome complement. The masking follows Olney et al. 2020, *Biology of Sex Differences*.

The three genomes:

* **Unmasked primary assembly:** the input to both masked genomes. Step 07 uses it directly.
* **XX:** all of chrY is hard-masked, so reads from X–Y homologous genes cannot misalign to chrY in samples that have no Y.
* **XY:** only the chrY pseudoautosomal regions (PARs) are masked. PAR reads then align once, to chrX, instead of splitting between identical X and Y copies.


## Source assembly and annotation

GENCODE release 38 (GRCh38.p13):

```bash
wget http://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/GRCh38.primary_assembly.genome.fa.gz
wget http://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.annotation.gtf.gz
gunzip *.gz; samtools faidx GRCh38.primary_assembly.genome.fa
```

The files live in `GRCH38_DIR`, which is set in [../cwow_config.sh](../cwow_config.sh) (here: `/tgen_labs/jfryer/projects/references/human/GRCh38`).

## The genomes

All genomes share the same 194 contigs, in the same order and with the same lengths. Every contig except chrY is byte-identical (MD5) to the primary assembly, including chrX and the chrY unlocalized contig `KI270740.1`, which is unmasked in every genome. chrY is 57,227,415 bp, and chrY:1–10,000 and chrY:57,217,416–57,227,415 are assembly gaps (N) in all of them. Coordinates are 1-based and inclusive.

| Variable in `cwow_config.sh` | File on disk | chrY bases set to N | Made by |
|---|---|---|---|
| `PRIMARY_FASTA` | `GRCh38.primary_assembly.genome.fa` | none | GENCODE |
| `XX_FASTA` (**XX, chrY-masked**) | `GRCh38_Ymasked_XX.fa` | **all of chrY**: every A/C/G/T, i.e. chrY:10,001–57,217,415 | `maskChrY.py` |
| `XY_FASTA` (**XY, chrY-PAR-masked**) | `GRCh38_YPARsmasked_XY.fa` | **PAR1 chrY:10,001–2,781,479 and PAR2 chrY:56,887,903–57,217,415** only (2,778,688 A/C/G/T changed; the rest of the intervals were already N) | `make_GRCh38_YPARmasked_XY.py` |

The GRCh38 PARs (chrX:10,001–2,781,479 and chrX:155,701,383–156,030,895 on X) are defined once, as `PAR1_X/Y` and `PAR2_X/Y` in `cwow_config.sh`. **chrX is never masked.**

### How each genome was made

* **XX** (`maskChrY.py`): streams the primary assembly and replaces `[ACGT]` with `N` on every line after `>chrY` until the next header.
* **XY** (`make_GRCh38_YPARmasked_XY.py`): Masks the two PAR intervals by coordinate.
    * chrY non-PAR N fraction is unchanged, so the male-specific region of chrY (KDM5D, EIF1AY, TXLNGY, ...) is intact.

STAR indexes (GENCODE v38 splice junctions, default `--sjdbOverhang 100`):

* `GRCh38_Ymasked_XX_STAR`: built by `build_gencode.v38.Snakefile`.
* `GRCh38_YPARsmasked_XY_STAR`: built by [../01_short_read_alignment](../01_short_read_alignment/README.md) step 02.

## How each genome is used

| Genome | Used by |
|---|---|
| XX chrY-masked | **all 91 females**: short-read STAR (`STAR_SJ/*_STAR_XX*`), 02 GrandCanyon discovery, 08 IsoQuant (minimap2 index) |
| XY chrY-PAR-masked | **all 185 males**: short-read STAR (01, `STAR_SJ/*_STAR_XY*`), 02 GrandCanyon discovery, 08 IsoQuant (minimap2 index); **cohort merge** 04 (`gffread -g`, `isomatch --ref-fa`) |
| Unmasked primary | 07 cohort SQANTI3 QC, transcript sequences, Oarfish indexes (sex handled at the transcript level, see 07)|

## Run order

| Script | What it does | Resources |
|---|---|---|
| `build_gencode.v38.Snakefile` → `maskChrY.py` | builds the XX genome and its STAR index (and an unmasked STAR index) | 8 CPU, about 40 GB for STAR |
| `make_GRCh38_YPARmasked_XY.slurm` → `make_GRCh38_YPARmasked_XY.py` | builds the XY genome, its `.fai`, `.dict`, `.sha256`, `.provenance.tsv` and `.build_report.json` | 2 CPU, 16 GB, < 1 h |

```bash
cd scripts/00_reference_genome
source ../cwow_config.sh
snakemake -s build_gencode.v38.Snakefile --directory "$GRCH38_DIR" --cores 8   # XX genome + STAR index
samtools faidx "$XX_FASTA"
sbatch make_GRCh38_YPARmasked_XY.slurm                                          # XY genome
```

**Inputs:** the GENCODE files above, in `GRCH38_DIR`; the XY build also reads `XX_FASTA`, for the comparison in its report.
**Outputs:** `XX_FASTA`, `XY_FASTA` and their index files, written to `GRCH38_DIR`. Logs go to `logs/`. The XY STAR index is built in [../01_short_read_alignment](../01_short_read_alignment/README.md) step 02.
