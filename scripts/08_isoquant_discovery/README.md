# 08 — IsoQuant: independent discovery arm for novel isoforms

**Purpose.** This step runs a second, independent isoform discovery and compares its novel isoforms with the curated catalog from 07. **Oarfish on the 07 reference stays the primary quantification;** IsoQuant counts are only a cross-check.

| | Arm A: GrandCanyon (02) → IsoMatch (04) → curation (07) | Arm B: IsoQuant (this step) |
|---|---|---|
| Discovery | per donor: isoseq cluster2 → pbmm2 → collapse → SQANTI3 filter/rescue | all donors pooled in one IsoQuant 4.2.0 run, guided by GENCODE v38 |
| Reads | delivered FLNC `*.hifi.u.bam` | the same files |
| Genome | XX / **XY legacy** (distal chrY masked) | XX / **XY chrY-PAR-masked** (only PAR1 and PAR2 masked) |
| Short reads | SQANTI3 junction support | STAR BAMs correct splice sites inside IsoQuant (`--illumina_bam`), **plus** the same cohort junction support in 06 |
| Curation | fl3_s3 + structural filter v1.1 | the **same** SQANTI3 evidence and the **same** rules (`../07_reference_curation/07_StructuralFilter.py`) |

The comparison produces three things:

* **High-confidence novel isoforms:** found by both arms and passing the filter.
* **A catalog validation rate.**
* **`candidates_to_add.gtf`:** IsoQuant novel models that pass the filter, have ≥ 3 reads in ≥ 3 donors, and are absent from the catalog. These are for review only and are never added automatically.

**Depends on:**

* 00: genomes;
* 01: short-read STAR BAMs;
* 02: GrandCanyon JSONs, i.e. the read inputs;
* 06a: metadata;
* 07: the settings in `07/config.sh`, the pilot donors, the cohort junctions, the catalog and the merge audit.

## Design

* **One experiment, all donors.** Counts are per donor (`labels` = `sample_id`). IsoQuant's `--use_replicas` requires each novel isoform to be supported by ≥ 2 donors.
* **Sex-matched alignment (03):**
  * Females are aligned to `XX_FASTA` and males to `XY_PARMASKED_FASTA`, so male-specific distal chrY genes (KDM5D, EIF1AY, …) can be discovered.
  * IsoQuant itself reads the unmasked primary assembly. All three genomes have the same contigs, and 01 checks this.
  * The minimap2 settings copy IsoQuant 4.2.0's own: index `-k15 -w5`; `-ax splice:hq -uf -Y --MD --junc-bed <GENCODE BED12>`, with no secondary alignments.
  * Each BAM must hold primary + unmapped records = input reads.
* **IsoQuant (04)** runs with `--data_type pacbio_ccs --fl_data --stranded forward --analysis quantification transcript_discovery --sqanti_output --check_canonical --counts_format matrix`. The cohort is split into 12 chromosome chunks (`--process_only_chr`), which 05 concatenates and checks for unique IDs.
* **Short reads:**
  * `STAR_BAM_DIR` points to the original TGen run (`starAligned_SCC`).
  * The male BAMs there were aligned to the XY legacy genome, which affects only chrY splice correction.
  * After 01 has run, set `SHORT_READ_MANIFEST` in `config.sh` to 01's `donor_STAR_bams_XYv2.tsv` and re-run 01_PrepareInputs.
  * `IQ_USE_SHORT_READS=0` turns short-read correction off.
* **Matching arms (07):**
  * Multi-exon models match by identical intron chain; mono-exon models by ≥ 50 % reciprocal overlap on the same strand.
  * For a model that is in the merge but not in the catalog, 07 records why it was removed in step 07.

## Run order

Settings are in `config.sh`, which sources `../07_reference_curation/config.sh` and through it `../cwow_config.sh`. Submit from this folder. `SET` is `pilot` (the 12 Oarfish pilot donors) or `cohort` (276).

| Step | Script | What it does | Resources |
|---|---|---|---|
| 00 | `00_setup_isoquant_env.sh` | conda env `isoquant_v4.2.0` (IsoQuant 4.2.0, minimap2 2.31, samtools 1.25, gffcompare 0.12.10) + self-test | login node, once (**done**) |
| 01 | `01_PrepareInputs.py` | per-set sample table, chromosome chunks, IsoQuant dataset YAML, GENCODE junction BED (**done** for pilot and cohort) | seconds |
| 02 | `02_BuildMinimap2Index.slurm` (array 1–3) | minimap2 XX and XY indexes, IsoQuant GENCODE database | 8 CPU, 48 GB |
| 03 | `03_AlignDonor.slurm <set>` (array, one per donor) | minimap2 alignment to the sex-matched genome | 16 CPU, 48 GB |
| 04 | `04_RunIsoQuant.slurm <set>` (array, one per chunk) | IsoQuant | 32 CPU, 192 GB, 48 h |
| 05 | `05_CombineChunks.slurm` → `05_CombineChunks.py` | combined GTF, per-donor counts, audit (07 column names) | 2 CPU, 64 GB |
| 06 | `06_NovelQC.slurm <set>` | SQANTI3 6.0.1 + the 07 structural filter on novel models | 16 CPU, 96 GB |
| 07 | `07_CompareToCatalog.slurm` → `07_CompareToCatalog.py` | cross-validation with the catalog and the merge | 2 CPU, 64 GB |

```bash
cd scripts/08_isoquant_discovery
J2=$(sbatch --parsable 02_BuildMinimap2Index.slurm)
J3=$(sbatch --parsable --dependency=afterok:${J2} --array=1-12 03_AlignDonor.slurm pilot)
J4=$(sbatch --parsable --dependency=afterok:${J3} --array=1 04_RunIsoQuant.slurm pilot)
J5=$(sbatch --parsable --dependency=afterok:${J4} 05_CombineChunks.slurm pilot)
J6=$(sbatch --parsable --dependency=afterok:${J5} 06_NovelQC.slurm pilot)
sbatch --dependency=afterok:${J6} 07_CompareToCatalog.slurm pilot
# cohort, after the pilot review: 03 --array=1-276%40, 04 --array=1-12, then 05-07 with "cohort"
```

Step 01. Rerun it only if the donors or paths change:

```bash
source ./config.sh
for SET in pilot cohort; do eval N=\${IQ_CHUNKS_${SET}}
  ${CONDA_BASE}/envs/${ENV_PY}/bin/python 01_PrepareInputs.py --set ${SET} --metadata "${METADATA}" \
    --pilot-donors "${PILOT_DIR}/pilot_donors.tsv" --json-dir "${SAMPLE_JSON_DIR}" \
    --donor-sj-files "${DONOR_SJ_FILES}" --star-bam-dir "${STAR_BAM_DIR}" --star-bam-pattern "${STAR_BAM_PATTERN}" \
    ${SHORT_READ_MANIFEST:+--short-read-manifest "${SHORT_READ_MANIFEST}"} \
    --xx-fasta "${XX_FASTA}" --xy-fasta "${XY_FASTA}" --mmi-xx "${MMI_XX}" --mmi-xy "${MMI_XY}" \
    --ref-fasta "${REF_FASTA}" --gencode-gtf "${GENCODE_GTF}" --junc-bed "${JUNC_BED}" \
    --aln-dir "${IQ_ALN_DIR}" --n-chunks ${N} --outdir "${IQ_SAMPLES_DIR}"
done
```

## Inputs

* the delivered FLNC BAMs, found through the GrandCanyon JSONs;
* the genomes and GENCODE in `GRCH38_DIR`;
* the STAR BAMs (`STAR_BAM_DIR` or `SHORT_READ_MANIFEST`);
* the 07 cohort junctions and evidence (`references/cwow_reference_curation/`);
* the 07 candidate reference and the 04 merge.

## Outputs (`results/08_isoquant_discovery/`)

| Folder | Contents |
|---|---|
| `00_samples/` | `samples_<set>.tsv`, `chunks_<set>.tsv`, `<set>.isoquant.yaml` |
| `01_genome_alignments/<sample>/` | `<sample>.<XX\|XY>.genome.bam` (+ `.bai`, flagstat, `align_stats.json`); about 10 GB per donor |
| `02_isoquant/<set>/chunk_<k>/` | raw IsoQuant output, `run_stats.json` |
| `03_combined/<set>/` | combined GTF, novel GTF, per-donor counts, audit, `summary.json` |
| `04_novel_qc/<set>/` | SQANTI3 and structural-filter results (07 format) |
| `05_catalog_comparison/<set>/` | `novel_comparison.tsv.gz`, `catalog_validation.tsv.gz`, `high_confidence_novel.tsv`, `candidates_to_add.gtf`, summaries |

The shared references (minimap2 indexes, junction BED, IsoQuant DB, env versions) are in `references/cwow_reference_curation/isoquant/`. The XY minimap2 index keeps its on-disk name, `GRCh38_YPARsmasked_XY_v2.splice_k15w5.mmi`.

**Status (2026-12-20).** Steps 00 and 01 are done. Steps 05 and 07 were tested on IsoQuant's toy data and stand-in files. Steps 02–04 and 06 have not run yet.
