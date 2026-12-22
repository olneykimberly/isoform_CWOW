# Snakemake workflow

How to run it is in the [master README](../README.md#running-the-workflow-snakemake). 
Rule graph: [rulegraph.svg](rulegraph.svg).

## Principles

* **The existing scripts are the analysis** Rules call the step scripts with the arguments their
  SLURM scripts pass. Where a SLURM script holds non-trivial shell logic (step 01 download and
  alignment, STAR / minimap2 / IsoQuant index builders, the XY genome build).
* **Parameters** `config/config.yaml` holds the values of the steps'
  `config.sh` files. Step 01's settings are read from `config.sh` directly. 
* **Expected outputs come from the manifest** `config/samples.tsv` (individual samples)
  and `config/smrt_cells.tsv` (uBAMs).
* **One result folder per step**, `results/<NN>_<step>/`, the same folders the stand-alone scripts
  and the R scripts use. Per-individual file names include the genome they were made with.

## Edits to existing scripts (none changes an analysis)

| File | Change |
|---|---|
| `scripts/01_short_read_alignment/config.sh` | `RA_SAMPLES` can be set from the environment, so the workflow can give its own sample table. |
| `scripts/04_isomatch_merge/04_Scalable_PostMergeQC_with_sr.py` | Optional `MERGE_REF_FASTA`, the genome of the merge being checked (default `XY_FASTA`). |
| `scripts/cwow_plot_functions.R` | Reads the workflow's outputs: per-individual discovery from `02_grandcanyon_discovery/validated/`, Oarfish from `09_oarfish_DTE_DTU/01_oarfish_quant/permissive/`, and the 09 transcript whitelist from the 07 candidate's `transcript_to_gene.tsv.gz`. |
| `scripts/09_oarfish_DTE_DTU/09a_*.R`, `09b_*.R` | Whitelist, label and messages come from `cwow_plot_functions.R` (`OARFISH_TRANSCRIPT_MAP`, `OARFISH_ISOMATCH_LABEL`, `OARFISH_REFERENCE_FILE`). |
| `scripts/07_reference_curation/08_BuildCandidates.py` | The chrY supplement table gets explicit columns. An empty supplement (expected with the chrY-PAR-masked XY genome) crashed with `AttributeError`; a non-empty one loads identically. |

## SLURM script → rule

| Existing script | Rule(s) | Notes |
|---|---|---|
| 00 `make_GRCh38_YPARmasked_XY.slurm` | `xy_parmasked_genome` | Only if `build_shared_references: true`. The script runs unchanged. |
| 01 `01_PrepareSamples.py` | `sr_donors`, `sr_samples` | Every included individual: `sr_source=realign` rows first (their task ids are unchanged), then the trim-only ones. |
| 01 `02_BuildSTARIndex.slurm` | `star_index` | Only if `build_shared_references: true`. |
| 01 `03_DownloadSRA.slurm` | `sr_download` | Run unchanged, with sra-tools from `workflow/envs/sra_tools.yaml`; raw FASTQ are `temp()` because the script deletes them. |
| 01 `04_TrimAlign.slurm` | `sr_trim_align` | Run unchanged; `sr_source=realign` individuals only (XY males). |
| 01 `04a_Trim.slurm` | `sr_trim`, `sr_trimmed` | bbduk only, same command and parameters as `04_TrimAlign.slurm`, for `sr_source=original` individuals (XX females, original alignment kept). Trimmed FASTQ of every individual are kept (never `temp()`); `sr_trimmed` lists them in `results/01_short_read_alignment/donor_trimmed_fastq.tsv` (input for later short-read transcript quantification). |
| 02 GrandCanyon tasks: `copy_ubams`, `pbindex`, `cluster2`, `pbmm2`, `collapse`, `sqanti3` | `disc_stage_reads`, `disc_cluster2`, `disc_pbmm2`, `disc_collapse`, `disc_sqanti3` | Same commands and tool builds. uBAMs are linked, not copied. |
| 02 `01_create_grandcanyon_jsons.py` | `grandcanyon_rerun_inputs`, `grandcanyon_rerun_jsons`, `grandcanyon_rerun_pending` | Only for `discovery_source=grandcanyon_rerun`  Runs after step 01. `check_grandcanyon_jsons.py` compares every JSON with the manifest: uBAMs, genome, GTF, junction file, results folder, isoform tasks. Jetstream is launched by hand (`curl`, see the master README). |
| 02 `02_check_SQANTI3_with_sr_completion.R` | `validate_discovery`, `discovery_complete` | Stricter checks (genome, junctions, chrY). The completion table is written in the same layout. |
| 04 `01_GTFPreprocessing.slurm` | `merge_sort_gtf`, `merge_manifest` | One job per individual, grouped 40 per SLURM job. |
| 04 `02_Merging.slurm` | `isomatch_merge` | |
| 04 `03_PostMergeQC.slurm` | `postmerge_qc` | |
| 04 `05_ConfidenceFilter.slurm` | `confidence_filter` | |
| 07 `00b_PrepareReferences.slurm` | `evidence_copy`, `polyasite_download`, `polyasite_bed`, `genome_report`, `chrY_supplement`, `cohort_junctions`, `curation_provenance` | |
| 07 `03_ScenarioEvaluation.slurm` | `par_resolution`, `scenario_evaluation` | |
| 07 `06_SQANTI3_QC.slurm` | `sqanti3_inputs`, `cohort_sqanti3` | fl3_s3. fl10_s10 runs only when a candidate is stricter than fl3_s3. |
| 07 `07_StructuralFilter.slurm` | `structural_filter`, `composition_check` | Same condition as above. |
| 07 `08_BuildCandidates.slurm` | `build_candidates` | |
| 07 `11b_OarfishIndex.slurm` | `oarfish_index` | XX and XY index of the candidate. |
| 07 `11c_OarfishPilot.slurm` | `oarfish_quant` | Every individual, on its sex-matched index. The pilot design (12 individuals, cross-index checks) is not in the workflow. |
| 07 `04`, `10`, `11a`, `12` | (stand-alone) | Figures; the pilot. |
| 08 `01_PrepareInputs.py` | `isoquant_prepare` (+ `junction_bed`) | `--set cohort` |
| 08 `02_BuildMinimap2Index.slurm` | `minimap2_index`, `isoquant_genedb` | Run unchanged. |
| 08 `03_Alignindividual.slurm` | `isoquant_align`, `isoquant_alignment_check` | |
| 08 `04_RunIsoQuant.slurm` | `isoquant_chunk` | `--resume` logic kept. |
| 08 `05` / `06` / `07` | `isoquant_combine` / `isoquant_novel_sqanti3` + `isoquant_novel_filter` / `isoquant_compare` | |
| new | `count_matrices` (`workflow/scripts/oarfish_matrices.py`) | Transcript matrix: Oarfish `num_reads`. Gene matrix: sum over transcript_to_gene. |

## Safeguards

* **Sample manifest** (parse time): the run stops on any of these.
  * Unique, non-empty sample_id / NPID / SRA run; ID format; project_id.
  * include / exclusion_reason; sex ↔ sex_chromosomes.
  * SMRT cells: unknown individuals, duplicate uBAMs, two uBAMs from one movie, a count different from 2 or from `n_smrt_cells`.
* **References** (parse time, cached in `.snakemake/`):
  * Both genomes have the primary assembly's 194 contigs and lengths, and their STAR indexes match them.
  * XX: chrY is all N.
  * XY: both chrY PARs are all N, and distal chrY is *not* all N (this also refuses the XX genome).
  * GENCODE release 38.
  * Step 01 and step 08 configs name the same genome and index files as `config.yaml`.
* **Paths that name a genome** are refused when the genome is not the individual's: discovery folders, IsoQuant BAMs (`.XX` / `.XY`), STAR outputs (only `sr_source=realign` individuals have a rule).
* **Per-individual discovery** (`validate_discovery.py`), before a individual enters the merge. It checks:
  * the SQANTI3 version and the genome, annotation and junction file recorded in `qc_params`;
  * that the junction file is this individual's STAR output;
  * at least 1,000 models, and every model classified (rescued GENCODE references excepted);
  * FL counts present;
  * XX: no chrY models;
  * XY: no models in a chrY PAR, and at least one in distal chrY.

* **Cohort gate**: `discovery_complete` needs all included individuals to pass, in manifest order. The merge reads only the checked view, `results/02_grandcanyon_discovery/validated/`.
* **IsoQuant BAMs** are shared between builds. Their `align_stats.json` must name the individual's genome.
