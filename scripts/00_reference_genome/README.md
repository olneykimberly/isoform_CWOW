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
| `XY_LEGACY_FASTA` (**XY legacy, line-number-masked**) | `GRCh38_YPARsmasked_XY.fa` | **chrY:15,223,921–end** (11,874,787 A/C/G/T changed). **PAR1 is not masked**; PAR2 is masked only because it lies inside this range. | `original_2021/maskPARY.sh` (2021) |
| `XY_PARMASKED_FASTA` (**XY, chrY-PAR-masked**) | `GRCh38_YPARsmasked_XY_v2.fa` | **PAR1 chrY:10,001–2,781,479 and PAR2 chrY:56,887,903–57,217,415** only (2,778,688 A/C/G/T changed; the rest of the intervals were already N) | `make_GRCh38_YPARmasked_XY.py` (2026-12-18) |

The GRCh38 PARs (chrX:10,001–2,781,479 and chrX:155,701,383–156,030,895 on X) are defined once, as `PAR1_X/Y` and `PAR2_X/Y` in `cwow_config.sh`. **chrX is never masked.**

The file name `GRCh38_YPARsmasked_XY_v2.fa` still carries the old "v2" label. The repository calls this genome "XY chrY-PAR-masked" (`XY_PARMASKED_FASTA`). The rename is deferred because the shared reference folder is not renamed without approval; see [Renaming later](#renaming-later).

### How each genome was made

* **XX** (`maskChrY.py`): streams the primary assembly and replaces `[ACGT]` with `N` on every line after `>chrY` until the next header.
* **XY legacy** (`maskPARY.sh`): splits the assembly into one file per contig with `csplit`, then runs `sed -e '/^>/b;253734,2741125s/[ATCG]/N/g'` and `sed -e '/^>/b;57062156,57212074s/[ATCG]/N/g'` on `chrY.fa`, then concatenates the contigs back in their original order. **sed addresses are line numbers, not base positions.** Two problems follow:
  * At 60 bases per line, line 253,734 begins at base 15,223,921, and the range runs past the last line of chrY. Everything from 15,223,921 to the end of chrY became N.
  * The PAR2 line range does not exist, so the second command changed nothing.
  * The intended coordinates (253,734–2,741,125 and 57,062,156–57,212,074) are not the GRCh38 PARs either.
  * Effect (measured 2026-12-18):
    * Male PAR1 reads split between chrX and chrY. This created 2,037 duplicate chrY PAR1 transcripts, which are resolved in step 07.
    * 73 genes in distal Yq (KDM5D, EIF1AY, TXLNGY, RPS4Y2, …) could not be discovered in males. Step 07 adds their GENCODE models to the male quantification index.
* **XY chrY-PAR-masked** (`make_GRCh38_YPARmasked_XY.py`, this folder):
  * Masks the two PAR intervals by coordinate, so it does not depend on line width and is case-insensitive.
  * Streams the input and writes `<out>.tmp`, then renames it only after all checks pass. It never overwrites an existing file.
  * The checks are recorded in `<out>.build_report.json`:
    * masked bases equal the PAR lengths exactly (2,771,479 + 329,513);
    * 0 bases changed outside the PARs;
    * every other contig is byte-identical;
    * chrY non-PAR N fraction is unchanged (0.563).
  * Comparisons with the other two genomes are in the same report.
  * **Note:** the script's usage docstring was edited during the 2026-12-20 reorganization. Its sha256 therefore no longer matches `script_sha256` in `GRCh38_YPARsmasked_XY_v2.fa.provenance.tsv`. The code is unchanged.

STAR indexes (GENCODE v38 splice junctions, default `--sjdbOverhang 100`):

* `GRCh38_Ymasked_XX_STAR` and `GRCh38_YPARsmasked_XY_STAR`: built in 2021 by `original_2021/build_gencode.v38.Snakefile`.
* `GRCh38_YPARsmasked_XY_v2_STAR`: built by [../01_short_read_alignment](../01_short_read_alignment/README.md) step 02.

## How each genome is used

| Genome | Used by |
|---|---|
| XX chrY-masked | **all 91 females**: original short-read STAR run (`STAR_SJ/*_STAR_XX*`), 02 GrandCanyon discovery, 01 re-alignment (`SET=all`), 08 IsoQuant (minimap2 index) |
| XY legacy | **all 185 males**: original short-read STAR run (`STAR_SJ/*_STAR_XY*`), 02 GrandCanyon discovery; **cohort merge** 04 (`gffread -g`, `isomatch --ref-fa`); 07 compares against it to find the chrY genes it hid |
| XY chrY-PAR-masked | **males**: 01 short-read re-alignment, 08 IsoQuant (minimap2 index). Planned: re-run of 02 → 04 for males (see the main README, "Known limitations") |
| Unmasked primary | 07 cohort SQANTI3 QC, transcript sequences, Oarfish indexes (sex handled at the transcript level, see 07); 11j protein consequences |

## Run order

| Script | What it does | Resources |
|---|---|---|
| `original_2021/` | verbatim copies of the 2021 scripts (`maskChrY.py`, `maskPARY.sh`, `build_gencode.v38.Snakefile`, `gencode.v38.README`); kept as a record, **not re-run** | — |
| `make_GRCh38_YPARmasked_XY.slurm` → `make_GRCh38_YPARmasked_XY.py` | builds the XY chrY-PAR-masked genome, its `.fai`, `.dict`, `.sha256`, `.provenance.tsv` and `.build_report.json` (**done** 2026-12-18) | 2 CPU, 16 GB, < 1 h |

```bash
cd scripts/00_reference_genome
sbatch make_GRCh38_YPARmasked_XY.slurm
```

**Inputs:** `PRIMARY_FASTA`. Also `XY_LEGACY_FASTA` and `XX_FASTA`, but only for the comparison in the report.
**Outputs:** `XY_PARMASKED_FASTA` and its index files, written to `GRCH38_DIR`. Logs go to `logs/`.

## Renaming later

When nothing uses the old names any more (no queued jobs), the shared files can get descriptive names. Do this only after approval, because the folder is shared. Then update the four variables in `../cwow_config.sh` and the `MMI_XY` line in `../08_isoquant_discovery/config.sh`:

```bash
cd "$GRCH38_DIR"
for f in GRCh38_YPARsmasked_XY_v2.*; do mv "$f" "${f/_YPARsmasked_XY_v2/_chrYPARmasked_XY}"; done
mv GRCh38_YPARsmasked_XY_v2_STAR GRCh38_chrYPARmasked_XY_STAR
mv GRCh38_YPARsmasked_XY.fa GRCh38_legacyLineMasked_XY.fa     # + .fai, .dict, _STAR, _STAR_filtered_GTF
```

Existing outputs record the old paths (GrandCanyon JSONs, IsoMatch manifests, STAR provenance). Leave symlinks at the old names, or regenerate those files.
