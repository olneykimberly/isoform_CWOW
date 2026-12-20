# 07 — Reference curation: from the cohort catalog to the Oarfish quantification reference

**Purpose.** This step turns the IsoMatch merge into the transcriptome reference that Oarfish quantifies. The merge has 7,845,871 models with full-length (FL) counts across 276 donors.

* **Kept:** the cohort threshold **fl3_s3** (≥ 3 FL reads in each of ≥ 3 donors), plus a category-specific **structural filter** (rules v1.1).
* **Result:** 697,452 transcripts, with sex-matched **XX** (female) and **XY** (male) Oarfish FASTAs.
* **Tested first:** a 12-donor Oarfish pilot, before any full-cohort quantification.

Three kinds of confidence are kept separate:

* **Cohort:** is the model detected reproducibly across donors? (03)
* **Structural:** is it a plausible molecule rather than an artifact? (06–07)
* **Expression:** is it quantified well enough to test? Decided per analysis, after quantification (09).

**Depends on:**

* 04: merged GTF, FL count matrix, `04_confidence_filter_with_sr_n276/*.filter_audit.tsv.gz`, manifest.
* 02: GrandCanyon JSONs, which give the read inputs for the pilot, and the per-donor SQANTI3 parameters, which give each donor's STAR SJ file.
* 06a: augmented donor metadata (`METADATA`), used for the pilot donor choice and the figures.
* 00: genomes.

The step never writes to the 04 outputs.

```
04 merge ─► 02 chrY PAR resolution ─► 03 cohort scenarios ─► 06 cohort SQANTI3 6.0.1 (fl3_s3)
  ─► 07 structural filter ─► 08 reference (GTF, FASTA, XX/XY FASTAs, tx2gene, counts)
  ─► 10/11 Oarfish pilot (12 donors) ─► 12 review ─► full-cohort Oarfish (09)
```

## Run order

Settings are in `config.sh`, which sources `../cwow_config.sh`. Submit from this folder; logs go to `logs/`. Every step can be restarted: finished steps (`.done`) exit, and outputs are written to temporary files and renamed only on success.

| Step | Script | What it does | Resources |
|---|---|---|---|
| 00a | `00a_setup_sqanti3_env.sh` | SQANTI3 6.0.1 conda env (`sqanti3_v6.0.1`) from the release tarball (sha256 in `config.sh`); login node, once | 20–40 min |
| 00b | `00b_PrepareReferences.slurm` → `00_reference_tools.py` | contig/N report of the genomes, chrY GENCODE supplement, refTSS/polyA motifs/PolyASite, **cohort-summed STAR junctions** (`donor_SJ_files.tsv`), checksums | 2 CPU, 24 GB |
| 02 | `02_ResolvePAR.py` (run by 03) | chrY PAR transcripts → merged into / relocated to chrX | light |
| 03 | `03_ScenarioEvaluation.slurm` → `03_ScenarioEvaluation.py` | one pass over the FL matrix: retention per scenario, by category, group, sex, RIN, PMI | 2 CPU, 32 GB |
| 04 | `04_ScenarioEvaluation_Figures.R` | scenario figures and association tests (Posit) | light |
| 05 | `05_PrepareSQANTI3Input.py` (run by 06) | PAR-resolved GTF of the chosen scenario | light |
| 06 | `06_SQANTI3_QC.slurm smoke`, then `06_SQANTI3_QC.slurm fl3_s3` | cohort SQANTI3 6.0.1 QC with orthogonal evidence | 16 CPU, 128 GB, **expensive** |
| 07 | `07_StructuralFilter.slurm` → `07_StructuralFilter.py` + `structural_filter_rules.json` | per-transcript evidence, rules, containment rescue | 2 CPU, 64 GB |
| 09 | `09_CompositionCheck.py` (optional, run by 07) | only for stricter candidates: are fl3_s3 decisions reusable? | light |
| 08 | `08_BuildCandidates.slurm` → `08_BuildCandidates.py` | candidate reference(s) | 2 CPU, 48 GB |
| 10 | `10_SelectPilotDonors.R` | 12 pilot donors (one per group × sex, plus 2 LBD males), spread over RIN, PMI and depth | light |
| 11a | `11a_PrepareOarfishPilot.py` | pilot task table; verifies each read input's `@PG` chain | light |
| 11b | `11b_OarfishIndex.slurm` (array 1–3) | Oarfish indexes: XX, XY, XY without the chrY supplement | 16 CPU, 64 GB |
| 11c | `11c_OarfishPilot.slurm` (array 1–24) | 12 primary runs + 12 sex-check runs | 16 CPU, 96 GB, **expensive** |
| 12 | `12_OarfishPilot_Figures.R` | pilot review (Posit) | light |
| — | `curation_lib.py`, `run_timed.py` | shared helpers; wall time and peak memory wrapper | — |

The 11a command, run after `source config.sh`:

```bash
activate_env ${ENV_PY}
python 11a_PrepareOarfishPilot.py --pilot-donors ${PILOT_DIR}/pilot_donors.tsv --metadata ${METADATA} \
  --json-dir ${SAMPLE_JSON_DIR} --candidate-dir ${CAND_DIR} --candidates $(for c in ${CANDIDATES}; do echo ${c%%:*}; done) \
  --sexcheck-reference ${PILOT_SEXCHECK_REFERENCE} --samtools ${CONDA_BASE}/envs/${ENV_OARFISH}/bin/samtools --outdir ${PILOT_DIR}
```

## Inputs

* `results/04_isomatch_merge/`: the merged GTF, the FL counts, the filter audit and the manifest.
* `results/02_grandcanyon_discovery/`: the JSONs and the per-donor SQANTI3 runs.
* `GRCH38_DIR`: the genomes and GENCODE v38.
* `TOOLS_DIR/sqanti3/data`: refTSS v3.1 and the polyA motif list.
* The PolyASite 2.0 atlas, downloaded by 00b.
* The delivered `*.hifi.u.bam` files, used by the pilot.

## Outputs

| Location | Contents |
|---|---|
| `results/07_reference_curation/01_par_resolution/` | `par_transcript_map.tsv` (every chrY/chrX-PAR decision) |
| `.../02_scenario_evaluation/` | scenario retention tables, `par_count_merges.tsv` |
| `.../03_sqanti3_qc/<label>/` | cohort SQANTI3 classification, `run_stats.json` |
| `.../04_structural_filter_v1.1/` | `structural_decisions.tsv.gz`, `evidence_rates_by_category.tsv`, `filter_summary.json` (v1.0 kept in `04_structural_filter/`) |
| `.../05_candidates_v1.1/permissive/` | **final reference**: `CWOW_with_sr_n276.permissive.{gtf.gz, transcripts.fa.gz, XX.transcripts.fa.gz, XY.transcripts.fa.gz, transcript_to_gene.tsv.gz, counts.tsv.gz, sqanti3_classification.tsv.gz, inclusion_table.tsv.gz, summary.json, sha256sums.txt}` (v1.0 in `05_candidates/`) |
| `.../06_oarfish_pilot/` | `pilot_donors.tsv`, task table, indexes, per-task quantification, review tables |
| `.../figures/` | figures from 04 and 12 |
| `references/cwow_reference_curation/` | genome reports, evidence files, `chrY_supplement/`, `short_read_junctions/` (`donor_SJ_files.tsv`, cohort-summed junctions), `provenance/` (versions, checksums) |

R scripts get these paths from `candidate_file(...)` and `CURATION_DIR` in `../cwow_plot_functions.R`.

## Decisions and rules (details in the files named)

**chrY PAR resolution (02).** The legacy XY genome left PAR1 unmasked (see `../00_reference_genome`). Every chrY transcript lying fully in a PAR is moved to chrX coordinates (PAR2 shift +98,813,480) and compared with chrX on the same strand:

| Action | Rule | n |
|---|---|---|
| merge into chrX | identical intron chain and TSS/TES within 150 bp (the merge wobble); its FL counts are **added** to the chrX transcript **before** the cohort thresholds | 1,479 → 1,168 |
| relocate to chrX | no chrX equivalent; the ID and counts are kept | 558 |
| keep on chrY | male-specific region | 5,145 |

**Sex chromosomes in the reference (00b, 08).** All donors share one catalog, with the same IDs and with sequences taken from the unmasked primary assembly. Sex is handled by which transcripts each donor's index contains:

* **XX index** (females): the catalog without chrY transcripts.
* **XY index** (males): the catalog plus the **chrY GENCODE supplement**. The supplement holds the 73 GENCODE v38 chrY genes (214 transcripts) that are ≥ 50 % N in the legacy XY genome but not in the primary assembly, restricted to protein-coding, lncRNA and transcribed pseudogenes (KDM5D, EIF1AY, TXLNGY, RPS4Y2, …). Without it, male reads from these genes would be counted against their X partners.

X-linked and autosomal transcripts have identical sequences in both indexes. chrY transcripts are structural zeros in females. The pilot measures both effects:

* female reads drawn onto chrY when females are run on the XY index;
* reads that move between X partners and Y partners when males are run without the supplement.

**Cohort threshold (03; decision 2026-12-18: fl3_s3).**

* Retained at fl3_s3: 1,320,904 transcripts, 57,337 genes and 98.1 % of FL reads.
* Retention does not differ by group (Kruskal–Wallis p ≥ 0.84) or by sex (p ≥ 0.66).
* Retention falls with RIN (Spearman ρ = −0.36), so RIN is a downstream covariate.
* fl10_s10 was judged too strict, so only the `permissive` candidate is built.

**Cohort SQANTI3 (06).** SQANTI3 6.0.1 runs against the unmasked primary assembly and GENCODE v38, with this evidence:

* refTSS v3.1 (CAGE)
* the polyA motif list
* PolyASite 2.0 (GRCh38.96)
* cohort-summed STAR junctions from all 276 donors (2,247,457)

`--fl_count` is not used: public 6.0.1 crashes with it, so FL counts are joined after QC.

**Structural filter (07, `structural_filter_rules.json`).** A transcript is removed only when a check fails on available evidence; missing evidence never removes it.

| Category | Checks |
|---|---|
| FSM | intrapriming (≥ 60 % A downstream) **without** TTS support (polyA motif or PolyASite ≤ 50 bp) |
| ISM | as FSM, plus RT-switching and unsupported non-canonical junctions. 3′ fragment needs TSS support (refTSS ≤ 50 bp); 5′ fragment needs TTS support; internal / mono-exon need both. Long-read reproducibility never rescues ISM fragments. |
| NIC | as FSM, plus RT-switching and non-canonical junctions without short-read support |
| NNC, genic, genic intron, intergenic, antisense | as NIC, plus every novel junction supported by short reads (≥ 3 unique reads in ≥ 2 donors) or long-read strong (≥ 3 FL in ≥ 10 donors); extra end checks for mono-exon models |
| Fusion | kept, flagged `fusion_review` |

**Containment rescue (rules v1.1).** An FSM or ISM that fails only the end-support checks is removed only when a kept transcript contains it: ≥ 90 % of its exonic bases fall inside that transcript, and its junctions form a contiguous sub-chain of the kept transcript's. Oarfish can then assign its reads to the containing transcript.

| fl3_s3 | v1.0 | **v1.1 (selected)** |
|---|---|---|
| transcripts kept | 681,443 | 697,452 |
| FL reads in removed, non-contained transcripts | 104 M (4.4 %) | 9.1 M (0.4 %) |
| GENCODE genes with no kept transcript | 1,229 | 155 (mostly readthrough) |

**Excluded at build (08).** Three IsoMatch models with end < start (`invalid_coordinates`) are removed, along with any transcript whose sequence is more than 1 % N (`masked_or_gap_sequence`). Every decision and its reason is in `inclusion_table.tsv.gz`.

**Oarfish pilot (10–12).** Oarfish 0.10.3 runs with `--seq-tech pac-bio-hifi --filter-group no-filters --model-coverage` (the GrandCanyon arguments) on the delivered FLNC reads. Oarfish 0.10.3 cannot index gzipped FASTA, so 11b indexes an uncompressed copy.

* Task 1 (female, XX index) took 4.9 h and 25 GB.
* 79 % of its reads had a valid alignment.
* Gene-level counts matched GENCODE (median ratio 0.99).

Full-cohort quantification waits for the pilot review.

## Reproducibility record

| What | Where |
|---|---|
| Versions | `references/cwow_reference_curation/provenance/`, `03_sqanti3_qc/<label>/sqanti3_version.txt` |
| Checksums | `provenance/reference_checksums.sha256`, per-candidate `sha256sums.txt` |
| Parameters | `config.sh`, `structural_filter_rules.json` (its sha256 is recorded in each `filter_summary.json`), the argv in every JSON `run_info` |
| Runtime and memory | `run_stats.json` / `task_stats.json` (`run_timed.py`), `sacct` |
