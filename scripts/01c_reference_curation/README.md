# 01c Reference curation: cohort confidence, structural QC and Oarfish candidate references

Turns the with_sr IsoMatch merge (7,845,871 transcript models, 276 donors) into the Oarfish
transcriptome reference: cohort threshold fl3_s3 (≥ 3 FL reads in ≥ 3 donors) plus the
structural filter, with sex-matched XX/XY indexes. It is tested on 12 pilot donors before any
full-cohort quantification.

```
01b IsoMatch merge ─► 02 chrY PAR resolution ─► 03 cohort confidence scenarios (one matrix pass)
  ─► 06 cohort SQANTI3 6.0.1 QC (fl3_s3) ─► 07 structural filter
  ─► 08 reference: fl3_s3 + structural pass (GTF, FASTA, tx2gene, counts)
     each with an XX (female) and XY (male, + chrY GENCODE supplement) Oarfish FASTA
  ─► 11 Oarfish pilot (12 donors, sex-matched index + sex checks) ─► 12 review
  ─► [you choose] full-cohort Oarfish
```

The pipeline keeps three kinds of confidence separate:

| Kind | Question | Where |
|---|---|---|
| Cohort | Is the model reproducibly detected across independent donors? | 03 (≥ N FL reads in each of ≥ M donors) |
| Structural | Is it a plausible RNA molecule rather than a technical artifact? | 06–07 (SQANTI3 + orthogonal evidence) |
| Expression | Is it quantified well enough to test? | after full-cohort Oarfish, per analysis (DTE/DTU/DGE); not here |

All settings are in `config.sh`. 01c reads the 01b outputs but never writes to them. Every
output goes to new folders:

- `scripts/isomatch_outputs/05_reference_curation_with_sr_n276/` (data)
- `references/cwow_reference_curation/` (genome, evidence, checksums)
- `results/Reference_Curation_with_sr_n276/` (figures)

---

## 1. What was verified before building (2026-12-18)

| Item | Finding | Consequence |
|---|---|---|
| Donors | 276 samples, 276 unique NPIDs; manifest = count matrix = metadata. The old "274" was the pass-1 (without_sr) merge, which had 274 classification files. | Sample prevalence equals independent donor prevalence. 03 re-checks NPID uniqueness. |
| Discovery genomes | 91 female donors used `GRCh38_Ymasked_XX.fa` and 185 male donors used `GRCh38_YPARsmasked_XY.fa`, matching recorded sex in every case. Both genomes have the same 194 contigs and lengths. | One catalog, one set of sequences (unmasked primary assembly); sex is handled by which transcripts each donor's Oarfish index contains (§2b). |
| XY genome masking | `maskPARY.sh` masked by **FASTA line number**. chrY PAR1 is *unmasked*; chrY from about 15 Mb to the end, including PAR2, is all N (first N at chrY:15,223,921; KDM5D, EIF1AY, TXLNGY lost; DDX3Y, UTY, USP9Y, NLGN4Y intact). | Male PAR1 reads were split between X and Y, so the merge contains 2,037 chrY PAR1 copies (step 02). Distal-Y genes are added to the male index from GENCODE (§2b); their novel isoforms cannot be recovered without new discovery, a limitation to state in the methods. |
| chrY in females | 0 FL reads on any chrY transcript in all 91 female donors (03 test). | No X→Y cross-mapping at the discovery level. The pilot re-checks this for Oarfish. |
| Oarfish read input | Every one of the 552 delivered `*.hifi.u.bam` files (276 donors × 2 runs) went through `skera split` (mas8) → `lima --isoseq` (IsoSeq v2 primers removed) → `isoseq refine 4.2.0 --require-polya`, and is read type SEGMENT. GrandCanyon gave these to Oarfish and to `isoseq cluster2`, with no further refine. | **Read input for Oarfish: the delivered FLNC reads** (primers removed, polyA trimmed, concatemers removed). These are the reads the transcript models were discovered from, so no separate read-input benchmark is run (§6). |
| Minimum FLNC | Every donor-level collapsed isoform has FL ≥ 2. | A 2-read minimum was already in effect per donor. |
| Donor SQANTI3 | v6.0.1 (GrandCanyon container): GENCODE v38, sex-specific genome, donor STAR SJ.out.tab, refTSS v3.1, polyA motif list, no polyA-site atlas, rules `filter_default.json`, rescue automatic/rules. Local installs: v5.5 only. | 00a installs 6.0.1 separately. |
| SQANTI3 6.0.1 bug | In the public v6.0.1 tag, `full_length_quantification()` takes 2 arguments but is called with 3, so `--fl_count` raises a TypeError. | `--fl_count` is never passed. Cohort FL counts are joined after QC (07), which also avoids 276 FL columns. |
| GrandCanyon "gencode_v38_annotation" quant | Actually run against Ensembl v113 `Homo_sapiens.GRCh38.113.ucsc.transcriptome.fasta`. | Affects the GENCODE arm of `03_covariate_and_filter_qc/03c`. Not used here. |
| Existing IsoMatch Oarfish quants | About 39 h per donor against all 7.88M transcripts (raw-read mode, 16 threads). | The filtered references are 6–40× smaller. Indexes are built once (11b). |

## 2. chrY pseudoautosomal regions (step 02, already run: `01_par_resolution/`)

Each chrY transcript lying fully inside PAR1 or PAR2 is moved to chrX coordinates. PAR1 uses
the same coordinates on X and Y; PAR2 is shifted by +98,813,480. It is then compared with the
chrX PAR transcripts on the same strand:

| Action | Rule | n |
|---|---|---|
| `merge_into_chrX` | Identical intron chain, and TSS and TES each within 150 bp (the IsoMatch `--tss-wob/--tes-wob` used for the merge). For mono-exon transcripts, both ends within 150 bp. The chrY ID is retired and its per-donor FL counts are **added** to the chrX transcript **before** cohort thresholds (03). | 1,479 → 1,168 chrX transcripts |
| `relocate_to_chrX` | No equivalent chrX model: 96 have the same intron chain with ends > 150 bp apart, 167 are overlapping mono-exon, 210 share some junctions, 85 have no overlap. The ISOMT ID and counts are kept and the transcript is represented on chrX (identical sequence). Gene is the overlapping chrX ISOMG (531) or its own ISOMG (27). | 558 |
| `retain_chrY_nonPAR` | Male-specific chrY, unchanged. | 5,145 |
| PAR2 | No chrY PAR2 transcripts exist, because the discovery genome masked PAR2. chrX PAR2 has 702. | 0 |
| Spanning a PAR boundary | chrY: none. chrX: 14, kept. | – |

`par_transcript_map.tsv` records every chrY and chrX-PAR transcript with its action, target
transcript and gene, new coordinates, match type, shared junctions, and ΔTSS/ΔTES. This is the
transcript ID mapping table. `02_scenario_evaluation/par_count_merges.tsv` records every
count merge, with donor support before and after.

## 2b. Sex chromosomes in the reference (00b, 08, 11)

Discovery aligned each donor to a genome matching their sex chromosome complement. Quantification
keeps that principle, but applies it to the **transcriptome**. All donors share one catalog
(the same IDs and sequences), and the transcripts in each donor's Oarfish index depend on sex.

| Discovery genome | Transcriptome equivalent used here |
|---|---|
| XY: chrY PARs masked | chrY PAR transcripts merged into or relocated to chrX (02), so each PAR gene exists once, on chrX, for both sexes |
| XX: all of chrY masked | **XX index** (female donors): catalog without chrY transcripts |
| XY: male-specific chrY kept | **XY index** (male donors): full catalog + chrY GENCODE supplement |

**Genome for QC and sequence extraction:** the unmasked GENCODE primary assembly (`REF_FASTA`).
Its chrX and autosomes are byte-identical to the discovery XY genome (MD5 checked), and every
retained chrY catalog transcript lies in chrY:2.79–15.12 Mb, where the two genomes also agree.
00b records per-contig MD5s and chrY N profiles for all three genomes
(`genome/contig_report.tsv`, `genome/region_N_fraction.tsv`). Step 08 still excludes any
transcript with more than 1% N, with reason `masked_or_gap_sequence`.

**Why the chrY GENCODE supplement.** The discovery XY genome is all N from chrY:15,223,921, so
male reads from KDM5D, EIF1AY, TXLNGY and other genes there could not form transcript models.
The FL counts carry a trace of this. X genes that escape X inactivation normally read higher in
females, and they do when their Y partner was discoverable. When the Y partner was masked, that
female bias is gone, consistent with male Y-gene reads landing on the X copy:

| X gene (Y partner) | Y partner in discovery genome | Male/female median FL CPM (fl3_s3) |
|---|---|---|
| DDX3X (DDX3Y) | intact | 0.75 |
| KDM6A (UTY) | intact | 0.75 |
| ZFX (ZFY) | intact | 0.64 |
| PRKX (PRKY) | intact | 0.36 |
| KDM5C (KDM5D) | masked, absent from catalog | 0.99 |
| EIF1AX (EIF1AY) | masked, absent from catalog | 0.97 |
| TXLNG (TXLNGY) | masked, absent from catalog | 0.88 |

Oarfish with `--filter-group no-filters` keeps lower-identity alignments. Without the Y gene in
the index, male KDM5D reads would be counted as KDM5C, which would create or hide sex
differences in exactly these genes.

00b therefore selects every GENCODE v38 chrY gene that meets all of these conditions:

- at least 50% of its exonic bases are N in the discovery XY genome but not in the primary assembly
- it lies outside the PARs
- its type is protein_coding, lncRNA or a transcribed pseudogene

Untranscribed pseudogenes are not added, because they would take reads from their parent genes.
Measured: 73 genes and 214 transcripts, including KDM5D, EIF1AY, TXLNGY, RPS4Y2, BCORP1, OFD1P6Y
and TTTY14; most of the rest are testis-specific (DAZ, RBMY, CDY and others). Their transcripts
go into the XY index only, keep their ENST/ENSG IDs, and are flagged
`source = gencode_supplement` in `transcript_to_gene.tsv.gz`. Their limitation is that they
are quantified only as annotated models, with no novel isoforms.

**Downstream.** X-linked and autosomal transcripts have identical sequences in both indexes,
so their counts are directly comparable between sexes. chrY transcripts are structural zeros in
females; analyse them in males only, or exclude them from sex-combined models.

**Tested in the pilot (§6),** so the design rests on data rather than assumption:

- **Female donors** are also quantified on the XY index: how many reads are drawn onto chrY, and what that does to their X partners.
- **Male donors** are also quantified without the supplement: how many reads move from KDM5C, EIF1AX, TXLNG and others to their Y partners.

If both effects are negligible, a single shared index is defensible.

## 3. Cohort confidence scenarios (step 03 + 04)

Scenarios are written `flN_sM`: ≥ N FL reads **in each of** ≥ M donors (not a cohort total):

| | fl2_s2 | fl3_s3 | fl5_s5 | fl3_s10 | fl5_s10 | fl10_s10 |
|---|---|---|---|---|---|---|
| FL reads per donor | 2 | 3 | 5 | 3 | 5 | 10 |
| Donors | 2 | 3 | 5 | 10 | 10 | 10 |

03 makes one streaming pass over the 4.4 GB matrix, about 10–20 min (tested at 13 k rows/s).
The 01b audit file supplies genes and categories in the same row order, and IDs are checked
for every row. 04 writes:

- retention of transcripts, genes and FL reads, overall and within each structural category
- transcripts-per-gene distributions
- per-donor FL retention by group and by sex, and against RIN and PMI
- ISM read fraction against RIN and PMI
- `association_tests_group_sex_RIN_PMI.tsv`: Kruskal–Wallis for group, Wilcoxon for sex, Spearman for RIN and PMI, and `lm(y ~ group + sex + RIN [+ log10 PMI])`

PMI is missing for 101 donors, so PMI models use n = 175. In the test subset, ISM read
fraction already correlated with RIN (ρ ≈ −0.30). The full run will show whether thresholds
change this.

## 4. Structural filter (steps 06, 07, 09)

**Input.** SQANTI3 6.0.1 QC runs on the PAR-resolved `fl3_s3` set (`SQ3_SCENARIO`, configurable).
The input GTFs carry only `gene_id`/`transcript_id` (05 drops the IsoMatch `ISOM_SRC` provenance
attributes: fl3_s3 1.1 GB instead of 4.4 GB; structures unchanged). Sources:

- the unmasked GENCODE primary assembly (§2b) and GENCODE v38
- refTSS v3.1 (CAGE)
- the SQANTI3 human/mouse polyA motif list
- the **PolyASite 2.0 atlas** (GRCh38.96, converted to `chr` names)
- **cohort-summed short-read junctions**: the exact STAR `SJ.out.tab` each donor used in its own SQANTI3 run, combined by 00b with donor counts (`n_donors_unique`, `n_female_unique`, `n_male_unique`)

ORF prediction and isoAnnotLite are off and rescue is not run. A 20 k-transcript smoke test
(seeded, plus all relocated PAR transcripts) sets the resources for the full run.

**Evidence.** Each item is tri-state: True, False, or NA (unavailable).

| Evidence | Definition (`structural_filter_rules.json`) |
|---|---|
| intrapriming | `perc_A_downstream_TTS` ≥ 60 (SQANTI3 default threshold) |
| TTS support | polyA motif found, OR a PolyASite cluster within 50 bp |
| TSS support | within or ≤ 50 bp from a refTSS peak |
| SR support (junction) | ≥ 3 cohort unique STAR reads AND ≥ 2 donors |
| RTS | SQANTI3 RT-switching call |
| LR strong | ≥ 3 FL reads in ≥ 10 donors (PAR-adjusted) |

**Rules.** A check removes a transcript only when it fails on available evidence. NA never
removes; it is listed in `unavailable_checks`.

| Category | Checks (subcategory checks are added to the category default) |
|---|---|
| FSM | intrapriming **without** TTS support (not intrapriming alone) |
| ISM | intrapriming without TTS support, RTS, unsupported non-canonical junction. Then by subcategory: 3′ fragment (5′ exons missing) needs TSS support; 5′ fragment (3′ exons missing) needs TTS support; internal fragment and mono-exon need both; intron retention adds nothing. **LR reproducibility never rescues ISM**: degradation fragments are reproducible across donors too. |
| NIC | intrapriming without TTS support, RTS, non-canonical junction without SR support; mono-exon-by-IR needs TTS support |
| NNC | as NIC, plus every novel junction SR-supported, or LR strong |
| Genic | as NNC; mono-exon needs TTS support (pre-mRNA / genomic) |
| Genic intron, intergenic | as NNC; mono-exon needs TTS support and (TSS support or LR strong) |
| Antisense | as NNC with all junctions canonical (the splice motifs fix the strand); mono-exon needs TTS and TSS support |
| Fusion | kept and flagged `fusion_review` (set `"default": ["exclude"]` to remove) |

**Why these rules.**
- The SQANTI3 default removes every FSM or ISM with `perc_A` ≥ 60. In one donor that flags about half of all isoforms, yet 64% have a polyA motif. Treating A-rich genome downstream of the 3′ end as intrapriming *only without* polyA evidence avoids discarding real 3′ ends.
- In the same donor test, 93% of 3′-fragment ISMs lacked a refTSS peak at their 5′ end, and they start a median 869 bp inside the annotated TSS. This is the signature of 5′ truncation.
- The FSM positive control shows refTSS supports 91% of exact reference starts but only 39% of alternative-5′-end FSMs. So the 3′-fragment TSS requirement will also remove some genuine alternative TSSs.
- 07 writes `evidence_rates_by_category.tsv` so this trade-off can be judged on cohort data. The rule can be switched off in the JSON (remove `tss_support` from `3prime_fragment`).

**Outputs.** 07 writes, per transcript:

- the evidence values, the checks applied, and the failed and unavailable checks
- the CWOW decision, alongside the decision SQANTI3's `filter_default.json` would make
- a comparison of ISOMG genes with SQANTI3 `associated_gene` (reported, never substituted)

**Cohort threshold decision (2026-12-18): fl3_s3.** fl10_s10 was judged too strict, so only
the `permissive` (fl3_s3) reference is built, and its structural decisions come directly from
the fl3_s3 SQANTI3 run. The fl10_s10 run and the composition check below are therefore not run.
They are kept in case a stricter candidate is added to `CANDIDATES` later.

**Reusing fl3_s3 decisions for stricter sets (09, optional).** SQANTI3 is also run on `fl10_s10` alone. For shared
transcripts, 09 compares every classification column and every decision. 08 refuses to reuse
the `fl3_s3` decisions for stricter candidates unless the check finds them identical
(`FORCE_REUSE=1` overrides). `FSM_class`, novel gene numbering and expression ratios depend on
which other transcripts are present, so the rules do not use them.

## 5. Candidate references (step 08)

| Candidate | Cohort scenario | Structural |
|---|---|---|
| permissive (**selected**) | fl3_s3 | 07 pass |
| moderate (not built) | fl5_s5 | 07 pass |
| stringent (not built) | fl10_s10 | 07 pass |

Each folder `05_candidates/<name>/CWOW_with_sr_n276.<name>.*` contains:

- `gtf.gz`: original ISOMT/ISOMG IDs, PAR changes applied
- `transcripts.fa.gz`: all catalog transcripts, from `gffread -w` on the unmasked primary assembly
- `XX.transcripts.fa.gz` (female index: catalog without chrY) and `XY.transcripts.fa.gz` (male index: catalog + chrY GENCODE supplement); shared IDs have identical sequences
- `gencode_supplement.gtf.gz`: the supplement models in the XY FASTA
- `transcript_to_gene.tsv.gz`: transcript_id, gene_id (ISOMG; ENSG for the supplement), gene_name (SQANTI3 associated_gene, which the cohort run reports as GENCODE gene_ids, translated to GENCODE gene names; fusions as `NAMEA_NAMEB`; `novelGene_*` kept), chrom, source, in_XX_index, in_XY_index
- `counts.tsv.gz` (PAR-adjusted FL), `sqanti3_classification.tsv.gz` (catalog transcripts)
- `inclusion_table.tsv.gz`: every `fl3_s3` transcript plus the PAR-merged IDs, with the decision and reason (`cohort_confidence_*`, `structural:<checks>`, `masked_or_gap_sequence`, `par_merged_into:<ID>`)
- `summary.json`, `sha256sums.txt`

Validation in 08: unique IDs; the same ID set across GTF, FASTA, tx2gene, counts and
classification; each sequence length equal to its exon sum; no relocated transcript left on
chrY; FASTA record counts XX = catalog − chrY and XY = catalog + supplement; no supplement gene
overlapping a discovered chrY model (such genes would be skipped and listed in `summary.json`). In R, `candidate_file("permissive", "transcript_to_gene.tsv.gz")` gives the paths.

## 6. Oarfish pilot (steps 10–12)

**Donors (10, done).** `06_oarfish_pilot/pilot_donors.tsv`: 12 independent donors, one per
group × sex stratum plus two LBD male donors, chosen by greedy max-min in RIN / log PMI /
log-depth quantile space. That gives RIN 4.5–8.6, PMI 2–30 h and 5.4–10.2 M FL reads,
spanning quantiles of about 0.02–0.98. To override, write `pilot_donors_manual.tsv`.

**Runs (11a–c).**
- The same donors, Oarfish 0.10.3 build and `OARFISH_ARGS` are used for every task. The arguments match GrandCanyon: `--seq-tech pac-bio-hifi --filter-group no-filters --model-coverage`.
- 11b builds 3 indexes once: XX and XY for the permissive (fl3_s3) reference, plus `XY_catalog_only` (no supplement) for `PILOT_SEXCHECK_REFERENCE` (permissive).
- 11c runs 24 tasks:
  - `primary` (12): every donor on the sex-matched index (XX for females, XY for males)
  - `female_on_XY_index` (5): female donors on the XY index
  - `male_without_Y_supplement` (7): male donors on the `XY_catalog_only` index
- With a single reference, 12 reports per-donor performance and the sex checks; the between-reference concordance section is skipped.
- 11a checks pilot donor sex against the metadata and records each input's processing history (`read_input_provenance.tsv`).

**Read input.** Every task quantifies the delivered `*.hifi.u.bam` reads, which are refined
FLNC (`skera split` → `lima --isoseq` → `isoseq refine --require-polya`). This is the standard
input for transcript quantification and the same read set used for discovery, so quantified
reads and transcript models share one preprocessing. 11a confirms this for every input from the
BAM `@PG` chain (`read_input_provenance.tsv`); all 24 pilot BAMs pass.

**Review (12).** Per task:

- mapping rate = valid best alignments / input reads
- assignment rate = estimated reads / input reads
- unique-alignment fraction
- transcripts ≥ 5 reads and genes ≥ 1 read
- wall time and peak RSS

Across references (primary tasks): shared-transcript and gene-level concordance, within-gene
usage agreement, share of reads by structural category, read distribution by transcript length,
and Spearman associations of rates with RIN and PMI.

Sex-chromosome checks:

| File | Contents |
|---|---|
| `pilot_sexcheck_chrY_reads.tsv` | % of reads on chrY (catalog and supplement) under each index |
| `pilot_sexcheck_X_partner_reads.tsv`, `_summary.tsv`, `pilot_sexcheck_X_partners.pdf` | X-partner reads, sex-matched index vs alternative (log2), split by whether the Y partner was discoverable |
| `pilot_chrY_transcripts_with_female_reads.tsv` | which chrY transcripts attract female reads |
| `pilot_supplement_genes_male_reads.tsv` | which supplement genes males express |
**Full-cohort Oarfish is not part of 01c**; it waits for your choice of reference.

## 7. Run order

Submit from this folder (`logs/` must exist before `sbatch`; it does, and its contents are git-ignored).

| Step | Command | Resources (initial) | Cost |
|---|---|---|---|
| 00a | `bash 00a_setup_sqanti3_env.sh` (login node, internet) | — | 20–40 min, once |
| 00b | `sbatch 00b_PrepareReferences.slurm` | 2 CPU, 24 GB, 4 h | light; downloads PolyASite (14 MB); builds the chrY supplement |
| 02+03 | `sbatch 03_ScenarioEvaluation.slurm` (02 already done) | 2 CPU, 32 GB, 4 h | light |
| 04 | `Rscript 04_ScenarioEvaluation_Figures.R` | Posit | light |
| 06 smoke | `sbatch --job-name=sq3_smoke --cpus-per-task=8 --mem=48G --time=8:00:00 06_SQANTI3_QC.slurm smoke` | 8 CPU, 48 GB | **check `run_stats.json` before the next step** |
| 06 main | `sbatch --time=12:00:00 06_SQANTI3_QC.slurm fl3_s3` | 16 CPU, 128 GB (smoke: 20 k tx in 165 s on 8 CPU, 5.2 GB per process) | **expensive** |
| 06 check | not run (only for stricter candidates): `06_SQANTI3_QC.slurm fl10_s10` | 8 CPU, 64 GB | — |
| 07 | `sbatch 07_StructuralFilter.slurm` (09 is skipped automatically without the check run) | 2 CPU, 64 GB, 4 h | light |
| 08 | `sbatch 08_BuildCandidates.slurm` | 2 CPU, 48 GB, 6 h | light |
| 10 | `Rscript 10_SelectPilotDonors.R` (done) | — | — |
| 11a | `python 11a_PrepareOarfishPilot.py ...` (command below) | — | light |
| 11b | `sbatch 11b_OarfishIndex.slurm` (array 1–3) | 16 CPU, 64 GB, 6 h × 3 | moderate |
| 11c test | `sbatch --array=1 11c_OarfishPilot.slurm` | 16 CPU, 96 GB, 48 h | **check before the rest** |
| 11c | `sbatch --array=2-24 11c_OarfishPilot.slurm` | 16 CPU, 96 GB | **expensive** |
| 12 | `Rscript 12_OarfishPilot_Figures.R` | Posit | light |

The 11a command (after `source config.sh`):

```bash
activate_env ${ENV_PY}
python 11a_PrepareOarfishPilot.py --pilot-donors ${PILOT_DIR}/pilot_donors.tsv --metadata ${METADATA} \
  --json-dir ${SAMPLE_JSON_DIR} --candidate-dir ${CAND_DIR} --candidates $(for c in ${CANDIDATES}; do echo ${c%%:*}; done) \
  --sexcheck-reference ${PILOT_SEXCHECK_REFERENCE} \
  --samtools ${CONDA_BASE}/envs/${ENV_OARFISH}/bin/samtools --outdir ${PILOT_DIR}
```

Chain the light steps with `--dependency=afterok:<jobid>`. Every step is restartable:

- a finished step (`.done` marker or existing outputs) exits immediately
- SQANTI3 moves an unfinished output folder aside instead of overwriting it
- Python writes to temporary files and renames them only on success

## 8. Reproducibility record

| What | Where |
|---|---|
| Software versions | `references/cwow_reference_curation/provenance/` (`sqanti3_v6.0.1_environment.*`, `tool_versions_01c.tsv`) and `06_sqanti3_qc/<label>/sqanti3_version.txt` |
| Checksums | `provenance/reference_checksums.sha256` (genomes, GENCODE, refTSS, motifs, PolyASite, junctions, 01b inputs), SQANTI3 tarball sha256 in `config.sh`, per-candidate `sha256sums.txt` |
| Annotation | GENCODE v38 (`gencode.v38.annotation.gtf`), refTSS v3.1, PolyASite 2.0 GRCh38.96 (download date in `*.downloaded`) |
| Parameters | `config.sh`, `structural_filter_rules.json` (its sha256 is in each `filter_summary.json`), the argv in every JSON `run_info` |
| Decisions | `par_transcript_map.tsv`, `par_count_merges.tsv`, `structural_decisions.tsv.gz`, `inclusion_table.tsv.gz` |
| Runtime and memory | `run_stats.json` / `task_stats.json` (via `run_timed.py`; GNU time is not installed), and `sacct` |

## Files

| File | Step |
|---|---|
| `config.sh` | all settings |
| `curation_lib.py` | shared GTF / PAR-map / I/O helpers |
| `00a_setup_sqanti3_env.sh` | SQANTI3 6.0.1 environment |
| `00_reference_tools.py`, `00b_PrepareReferences.slurm` | contig report, chrY GENCODE supplement, PolyASite, combined junctions, checksums |
| `02_ResolvePAR.py` | chrY PAR resolution |
| `03_ScenarioEvaluation.py/.slurm`, `04_ScenarioEvaluation_Figures.R` | cohort scenarios |
| `05_PrepareSQANTI3Input.py`, `06_SQANTI3_QC.slurm` | SQANTI3 inputs and QC |
| `07_StructuralFilter.py/.slurm`, `structural_filter_rules.json`, `09_CompositionCheck.py` | structural filter |
| `08_BuildCandidates.py/.slurm` | candidate references |
| `10_SelectPilotDonors.R`, `11a_PrepareOarfishPilot.py`, `11b_OarfishIndex.slurm`, `11c_OarfishPilot.slurm`, `12_OarfishPilot_Figures.R` | Oarfish pilot |
| `run_timed.py` | wall time and peak memory wrapper |
