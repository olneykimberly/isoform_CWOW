# Snakemake workflow: design notes and reference

How to run it is in the [master README](../README.md#running-the-workflow-snakemake). This file
records how the workflow maps onto the existing scripts, which outputs it reuses, and how it was
validated. Rule graph: [rulegraph.svg](rulegraph.svg).

## Principles

* **The existing scripts are the analysis.** Rules call the step scripts with the arguments their
  SLURM scripts pass. Where a SLURM script holds non-trivial shell logic (step 01 download and
  alignment, STAR / minimap2 / IsoQuant index builders, the XY genome build), the rule runs that
  script unchanged as `bash` (never `sbatch`), from its own folder.
* **Parameters are copied, not changed.** `config/config.yaml` holds the values of the steps'
  `config.sh` files. Step 01's settings are read from its `config.sh` directly. Snakemake stops if
  that file aligns a sex to a different genome or index than `config.yaml`.
* **Expected outputs come from the manifest**, never from globbing: `config/samples.tsv` (donors)
  and `config/smrt_cells.tsv` (uBAMs).
* **Builds.** Cohort outputs go to `results/<NN>_<step>/<build>/`. The earlier outputs in
  `results/<NN>_<step>/` are never written. Per-donor outputs are shared between builds because
  their path names the genome they were made with.

## Edits to existing scripts (none changes an analysis)

| File | Change |
|---|---|
| `scripts/01_short_read_alignment/config.sh` | `RA_SAMPLES` can be set from the environment, so the workflow can give its own sample table. |
| `scripts/04_isomatch_merge/04_Scalable_PostMergeQC_with_sr.py` | Optional `MERGE_REF_FASTA`, the genome of the merge being checked (default `XY_FASTA`). |
| `scripts/cwow_plot_functions.R` | Optional `CWOW_BUILD`: read and write a build's folders. With it set, Oarfish paths and the 09 transcript whitelist are the build's: `01_oarfish_quant/permissive/` and the candidate's `transcript_to_gene.tsv.gz`. Unset, nothing changes; tested identical to the committed version. |
| `scripts/09_oarfish_DTE_DTU/09a_*.R`, `09b_*.R` | Whitelist, label and messages come from `cwow_plot_functions.R` (`OARFISH_TRANSCRIPT_MAP`, `OARFISH_ISOMATCH_LABEL`, `OARFISH_REFERENCE_FILE`). Unset `CWOW_BUILD`: same values as before. |
| `scripts/07_reference_curation/08_BuildCandidates.py` | The chrY supplement table gets explicit columns. An empty supplement (expected with the chrY-PAR-masked XY genome) crashed with `AttributeError`; a non-empty one loads identically. |

## SLURM script → rule

| Existing script | Rule(s) | Notes |
|---|---|---|
| 00 `make_GRCh38_YPARmasked_XY.slurm` | `xy_parmasked_genome` | Only if `build_shared_references: true`. The script runs unchanged. |
| 01 `01_PrepareSamples.py` | `sr_donors`, `sr_samples` | Donors with `sr_source=realign`. The ENA report is frozen (`short_reads.ena_report`). |
| 01 `02_BuildSTARIndex.slurm` | `star_index` | Only if `build_shared_references: true`. |
| 01 `03_DownloadSRA.slurm` | `sr_download` | Run unchanged, with sra-tools from `workflow/envs/sra_tools.yaml`; raw FASTQ are `temp()` because the script deletes them. |
| 01 `04_TrimAlign.slurm` | `sr_trim_align` | Run unchanged. |
| 01 `05_Summarize.slurm` | (stand-alone) | The old-vs-new comparison stays manual. The manifest of every donor's BAM and SJ file is written by `sr_manifest`. |
| 02 GrandCanyon tasks: `copy_ubams`, `pbindex`, `cluster2`, `pbmm2`, `collapse`, `sqanti3` | `disc_stage_reads`, `disc_cluster2`, `disc_pbmm2`, `disc_collapse`, `disc_sqanti3` | Same commands and tool builds. uBAMs are linked, not copied. |
| 02 `01_create_grandcanyon_jsons.py` | `grandcanyon_rerun_inputs`, `grandcanyon_rerun_jsons`, `grandcanyon_rerun_pending` | Only for `discovery_source=grandcanyon_rerun` (the 185 XY donors). Runs after step 01. `check_grandcanyon_jsons.py` compares every JSON with the manifest: uBAMs, genome, GTF, junction file, results folder, isoform tasks. Jetstream is launched by hand (`curl`, see the master README). |
| 02 `02_check_SQANTI3_with_sr_completion.R` | `validate_discovery`, `discovery_complete` | Stricter checks (genome, junctions, chrY). The completion table is written in the same layout. |
| 04 `01_GTFPreprocessing.slurm` | `merge_sort_gtf`, `merge_manifest` | One job per donor, grouped 40 per SLURM job. |
| 04 `02_Merging.slurm` | `isomatch_merge` | |
| 04 `03_PostMergeQC.slurm` | `postmerge_qc` | |
| 04 `05_ConfidenceFilter.slurm` | `confidence_filter` | |
| 07 `00b_PrepareReferences.slurm` | `evidence_copy`, `polyasite_download`, `polyasite_bed`, `genome_report`, `chrY_supplement`, `cohort_junctions`, `curation_provenance` | |
| 07 `03_ScenarioEvaluation.slurm` | `par_resolution`, `scenario_evaluation` | |
| 07 `06_SQANTI3_QC.slurm` | `sqanti3_inputs`, `cohort_sqanti3` | fl3_s3. fl10_s10 runs only when a candidate is stricter than fl3_s3. |
| 07 `07_StructuralFilter.slurm` | `structural_filter`, `composition_check` | Same condition as above. |
| 07 `08_BuildCandidates.slurm` | `build_candidates` | |
| 07 `11b_OarfishIndex.slurm` | `oarfish_index` | XX and XY index of the candidate. |
| 07 `11c_OarfishPilot.slurm` | `oarfish_quant` | Every donor, on its sex-matched index. The pilot design (12 donors, cross-index checks) is not in the workflow. |
| 07 `04`, `10`, `11a`, `12` | (stand-alone) | Figures; the pilot. |
| 08 `01_PrepareInputs.py` | `isoquant_prepare` (+ `junction_bed`) | `--set cohort` |
| 08 `02_BuildMinimap2Index.slurm` | `minimap2_index`, `isoquant_genedb` | Run unchanged. |
| 08 `03_AlignDonor.slurm` | `isoquant_align`, `isoquant_alignment_check` | |
| 08 `04_RunIsoQuant.slurm` | `isoquant_chunk` | `--resume` logic kept. |
| 08 `05` / `06` / `07` | `isoquant_combine` / `isoquant_novel_sqanti3` + `isoquant_novel_filter` / `isoquant_compare` | |
| new | `count_matrices` (`workflow/scripts/oarfish_matrices.py`) | Transcript matrix: Oarfish `num_reads`. Gene matrix: sum over transcript_to_gene. |

## Safeguards

* **Sample manifest** (parse time): the run stops on any of these.
  * Unique, non-empty sample_id / NPID / SRA run; ID format; project_id.
  * include / exclusion_reason; sex ↔ sex_chromosomes.
  * Allowed sources.
  * A reused output whose genome differs from the donor's genome, e.g. a male reusing an XX-genome output.
  * SMRT cells: unknown donors, duplicate uBAMs, two uBAMs from one movie, a count different from 2 or from `n_smrt_cells`.
* **References** (parse time, cached in `.snakemake/`):
  * Both genomes have the primary assembly's 194 contigs and lengths, and their STAR indexes match them.
  * XX: chrY is all N.
  * XY: both chrY PARs are all N, and distal chrY is *not* all N (this also refuses the XX genome).
  * GENCODE release 38.
  * Step 01 and step 08 configs name the same genome and index files as `config.yaml`.
* **Paths that name a genome** are refused when the genome is not the donor's: discovery folders, IsoQuant BAMs (`.XX` / `.XY`), STAR outputs (only `sr_source=realign` donors have a rule).
* **Per-donor discovery** (`validate_discovery.py`), before a donor enters the build. It checks:
  * the SQANTI3 version and the genome, annotation and junction file recorded in `qc_params`;
  * that the junction file is this donor's STAR output;
  * at least 1,000 models, and every model classified (rescued GENCODE references excepted);
  * FL counts present;
  * XX: no chrY models;
  * XY: no models in a chrY PAR, and at least one in distal chrY.

* **Cohort gate**: `discovery_complete` needs all included donors to pass, in manifest order. The merge reads only the build's checked view.
* **IsoQuant BAMs** are shared between builds. Their `align_stats.json` must name the donor's genome.

## Existing outputs: reused or rebuilt (2026-12-21)

| Output | Status in build `chrYPARmasked_n276` |
|---|---|
| Genomes; STAR indexes; GENCODE | Reused, read-only. |
| minimap2 indexes, IsoQuant gene DB, junction BED; 07 evidence files | Reused. |
| Female (91) GrandCanyon discovery (XX genome); female `STAR_SJ` files; `starAligned_SCC` BAMs | Reused after validation (91 cheap `validate_discovery` jobs). |
| IsoQuant alignments already made (XX / XY genomes) | Reused; the rest are aligned. |
| Male (185) short reads | Aligned by step 01: BAMs in `starAligned_XY/`, junctions in `STAR_SJ/`. |
| Male (185) GrandCanyon discovery | New Jetstream run; JSONs in `grandcanyon_jsons/`, results in `grandcanyon_results/`, next to the females'. |
| Cohort outputs (04 merge onward) | Built in the `<build>/` subfolders. |

## Validation record

All checks run with Snakemake 9.27.2 (env `snakemake_cwow`), `-n` only; nothing was submitted.

* **2026-12-20**: lint (style notes only); no ambiguous rules, wildcard conflicts or cycles; corrupted copies of `samples.tsv` (duplicate donor, sex mismatch, exclusion without a reason, wrong SMRT-cell count, a male reusing an XX output) each failed with its own message; the JSON checker passed a correct JSON and failed on a wrong genome, a wrong junction file and a missing uBAM; R 09 build mode reads the workflow's outputs; the empty chrY supplement runs through `08_BuildCandidates.py`.
