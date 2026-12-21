# Step 07: reference curation of the merged catalog (scripts/07_reference_curation, steps 00b-08):
# orthogonal evidence, cohort STAR junctions, chrY PAR resolution, scenario evaluation, cohort
# SQANTI3 6.0.1 QC, structural filter, candidate transcriptomes (GTF + XX / XY FASTAs).
# The Oarfish pilot (steps 10-12) is not part of the workflow (README: what is not managed).

STEP07 = "scripts/07_reference_curation"
CCFG = config["curation"]
PREFIX = CCFG["prefix"]
EVID = CCFG["evidence_dir"]                       # shared by every build
REF07 = f"{R07}/00_references"                    # build-specific references
SJ_DIR = f"{REF07}/short_read_junctions"
COMBINED_SJ = f"{SJ_DIR}/CWOW_n{N_SAMPLES}_STAR_combined.SJ.out.tab"
SJ_SUPPORT = f"{SJ_DIR}/CWOW_n{N_SAMPLES}_junction_donor_support.tsv.gz"
DONOR_SJ_FILES = f"{SJ_DIR}/donor_SJ_files.tsv"
Y_SUPP = f"{REF07}/chrY_supplement/gencode_v38_chrY_discovery_masked"
PAR_DIR = f"{R07}/01_par_resolution"
EVAL_DIR = f"{R07}/02_scenario_evaluation"
SQ3_DIR = f"{R07}/03_sqanti3_qc"
FILTER_DIR = f"{R07}/04_structural_filter_{CCFG['filter_version']}"
CAND_DIR = f"{R07}/05_candidates_{CCFG['filter_version']}"
PAR_MAP = f"{PAR_DIR}/par_transcript_map.tsv"
PAR_AUDIT = f"{EVAL_DIR}/{PREFIX}.par_adjusted_audit.tsv.gz"
DONOR_META = f"{R00}/donor_metadata.tsv"
SQ3_SRC = fmt(CCFG["sqanti3_src"])
REFTSS = f"{EVID}/{Path(fmt(CCFG['reftss_src'])).name}"
POLYA_MOTIFS = f"{EVID}/{Path(fmt(CCFG['polya_motif_src'])).name}"
ATLAS_GZ = f"{EVID}/{Path(CCFG['polyasite_url']).name}"
POLYASITE_BED = ATLAS_GZ.replace(".bed.gz", ".chr.bed")
A_SCEN, B_SCEN = CCFG["sqanti3_scenario"], CCFG["check_scenario"]
CANDIDATES = {c.split(":")[0]: c.split(":")[1] for c in CCFG["candidates"]}
NEED_CHECK = any(s != A_SCEN for s in CANDIDATES.values())   # 08_BuildCandidates.slurm logic
SQ3_LABELS = [A_SCEN] + ([B_SCEN] if NEED_CHECK else [])
SQ3_EVIDENCE = [REFTSS, POLYA_MOTIFS, POLYASITE_BED, COMBINED_SJ]


def cand_file(name, suffix):
    return f"{CAND_DIR}/{name}/{PREFIX}.{name}.{suffix}"


localrules: donor_metadata, evidence_copy, polyasite_download


rule donor_metadata:
    """Donor table read by steps 07 and 08 (--metadata): from samples.tsv, included donors only."""
    input:
        config["samples"],
    output:
        DONOR_META,
    run:
        S[["sample_id", "NPID", "sex", "sex_chromosomes", "group"]].to_csv(output[0], sep="\t", index=False)


# ------------------------------------------------------------------ 00b evidence (shared folder)
rule evidence_copy:
    """07 00b: local copies of refTSS v3.1 (CAGE) and the polyA motif list used by donor SQANTI3."""
    input:
        reftss=ancient(fmt(CCFG["reftss_src"])),
        motifs=ancient(fmt(CCFG["polya_motif_src"])),
    output:
        reftss=REFTSS,
        motifs=POLYA_MOTIFS,
    shell:
        "cp -p {input.reftss} {output.reftss} && cp -p {input.motifs} {output.motifs}"


rule polyasite_download:
    """07 00b: PolyASite 2.0 atlas (GRCh38.96); needs internet."""
    output:
        gz=ATLAS_GZ,
        stamp=f"{ATLAS_GZ}.downloaded",
    params:
        url=CCFG["polyasite_url"],
    shell:
        """
        curl -sSL --fail -o {output.gz}.tmp {params.url} && mv {output.gz}.tmp {output.gz}
        date '+%Y-%m-%d %H:%M:%S' > {output.stamp}; echo {params.url} >> {output.stamp}
        """


rule polyasite_bed:
    """07 00b: PolyASite atlas with GENCODE chromosome names (00_reference_tools.py polyasite)."""
    input:
        atlas=ancient(ATLAS_GZ),
        fai=ancient(f"{PRIMARY_FASTA}.fai"),
    output:
        POLYASITE_BED,
    log:
        f"{LOGS}/07_curation/polyasite_bed.log",
    conda:
        conda_env("python")
    shell:
        "python {STEP07}/00_reference_tools.py polyasite --atlas {input.atlas} --fai {input.fai} --out {output} > {log} 2>&1"


# ------------------------------------------------------------------ 00b build-specific references
rule genome_report:
    """07 00b: contigs and N fraction of the primary assembly vs this build's discovery genomes."""
    input:
        primary=PRIMARY_FASTA,
        xy=SXC_FASTA["XY"],
        xx=SXC_FASTA["XX"],
    output:
        contigs=f"{REF07}/genome/contig_report.tsv",
        regions=f"{REF07}/genome/region_N_fraction.tsv",
    log:
        f"{LOGS}/07_curation/genome_report.log",
    conda:
        conda_env("python")
    shell:
        """
        python {STEP07}/00_reference_tools.py contig-report --fasta primary={input.primary} \
          --fasta discovery_XY={input.xy} --fasta discovery_XX={input.xx} \
          --out-contigs {output.contigs} --out-regions {output.regions} > {log} 2>&1
        """


rule chrY_supplement:
    """07 00b: GENCODE chrY genes hidden from male discovery by the XY genome's masking (expected
    empty with the chrY-PAR-masked genome: only PAR genes are masked, and those are excluded)."""
    input:
        xy=SXC_FASTA["XY"],
        primary=PRIMARY_FASTA,
        gtf=GENCODE_GTF,
    output:
        gtf=f"{Y_SUPP}.gtf",
        genes=f"{Y_SUPP}.genes.tsv",
        fa=f"{Y_SUPP}.transcripts.fa",
        summary=f"{REF07}/chrY_supplement/summary.json",
    params:
        types=CCFG["y_supplement_types"],
        min_hidden=CCFG["y_supplement_min_hidden"],
    log:
        f"{LOGS}/07_curation/chrY_supplement.log",
    conda:
        conda_env("python")
    shell:
        """
        exec > {log} 2>&1
        python {STEP07}/00_reference_tools.py y-supplement --discovery-fasta {input.xy} \
          --primary-fasta {input.primary} --gencode-gtf {input.gtf} --gene-types {params.types} \
          --min-hidden {params.min_hidden} --out-gtf {output.gtf} --out-genes {output.genes} \
          --out-summary {output.summary} --overwrite
        gffread -w {output.fa}.tmp -g {input.primary} {output.gtf}
        mv {output.fa}.tmp {output.fa}; rm -f {output.fa}.tmp.fai
        """


rule cohort_junctions:
    """07 00b: cohort-summed STAR junctions from the exact SJ file each donor's SQANTI3 used
    (00_reference_tools.py combine-sj reads it from the donor's qc_params)."""
    input:
        manifest=MERGE_MANIFEST,
        meta=DONOR_META,
        qc=[view_file(s, "qc_params") for s in SAMPLES],
    output:
        sj=COMBINED_SJ,
        support=SJ_SUPPORT,
        manifest=DONOR_SJ_FILES,
    params:
        n=N_SAMPLES,
    log:
        f"{LOGS}/07_curation/cohort_junctions.log",
    conda:
        conda_env("python")
    shell:
        """
        python {STEP07}/00_reference_tools.py combine-sj --manifest {input.manifest} --metadata {input.meta} \
          --premerge-dir {R02} --expected-samples {params.n} --out-sj {output.sj} \
          --out-support {output.support} --out-manifest {output.manifest} > {log} 2>&1
        """


rule curation_provenance:
    """07 00b: sha256 of every reference and step-04 input; tool versions."""
    input:
        refs=[PRIMARY_FASTA, SXC_FASTA["XY"], SXC_FASTA["XX"], GENCODE_GTF, f"{Y_SUPP}.gtf", f"{Y_SUPP}.transcripts.fa",
              REFTSS, POLYA_MOTIFS, ATLAS_GZ, POLYASITE_BED, COMBINED_SJ, MERGED_GTF, FL_COUNTS, CONF_AUDIT,
              MERGE_MANIFEST, DONOR_META],
    output:
        sums=f"{REF07}/provenance/reference_checksums.sha256",
        versions=f"{REF07}/provenance/tool_versions.tsv",
    log:
        f"{LOGS}/07_curation/provenance.log",
    conda:
        conda_env("python")
    shell:
        """
        sha256sum {input.refs} > {output.sums} 2> {log}
        {{
          echo -e "tool\\tversion"
          echo -e "python\\t$(python --version 2>&1)"
          echo -e "pandas\\t$(python -c 'import pandas; print(pandas.__version__)')"
          echo -e "gffread\\t$(gffread --version 2>&1)"
          echo -e "isomatch\\t$({SITE[isomatch]} --version 2>&1 | head -1)"
          echo -e "workflow_commit\\t$(git rev-parse HEAD 2>/dev/null)$(git diff --quiet 2>/dev/null || echo '+uncommitted')"
        }} > {output.versions}
        """


# ------------------------------------------------------------------ 02-03 PAR resolution, scenarios
rule par_resolution:
    """07 02_ResolvePAR.py: chrY PAR transcripts merged into / relocated to chrX."""
    input:
        MERGED_GTF,
    output:
        map=PAR_MAP,
        summary=f"{PAR_DIR}/par_summary.json",
    params:
        wobble=CCFG["isomatch_wobble"],
    log:
        f"{LOGS}/07_curation/par_resolution.log",
    conda:
        conda_env("python")
    shell:
        """
        python {STEP07}/02_ResolvePAR.py --merged-gtf {input} --outdir {PAR_DIR} --wobble {params.wobble} \
          --overwrite > {log} 2>&1
        """


rule scenario_evaluation:
    """07 03_ScenarioEvaluation.py: PAR-adjusted FL audit, every scenario, counts of fl3_s3."""
    input:
        counts=FL_COUNTS,
        audit=CONF_AUDIT,
        par=PAR_MAP,
        meta=DONOR_META,
        manifest=MERGE_MANIFEST,
    output:
        audit=PAR_AUDIT,
        counts=f"{EVAL_DIR}/{PREFIX}.par_adjusted.{A_SCEN}.counts.tsv.gz",
        summary=f"{EVAL_DIR}/scenario_summary.tsv",
        done=f"{EVAL_DIR}/.done",
    params:
        scen=" ".join(f"--scenario {s}" for s in CCFG["scenarios"]),
        n=N_SAMPLES,
    log:
        f"{LOGS}/07_curation/scenario_evaluation.log",
    conda:
        conda_env("python")
    shell:
        """
        python {STEP07}/03_ScenarioEvaluation.py --counts {input.counts} --audit {input.audit} \
          --par-map {input.par} --metadata {input.meta} --manifest {input.manifest} \
          --expected-samples {params.n} {params.scen} --write-counts {A_SCEN} --prefix {PREFIX} \
          --outdir {EVAL_DIR} --overwrite > {log} 2>&1
        """


# ------------------------------------------------------------------ 05-06 cohort SQANTI3
rule sqanti3_inputs:
    """07 05_PrepareSQANTI3Input.py (as 06_SQANTI3_QC.slurm runs it): fl3_s3, fl10_s10 and smoke sets."""
    input:
        gtf=MERGED_GTF,
        par=PAR_MAP,
        audit=PAR_AUDIT,
        done=f"{EVAL_DIR}/.done",
    output:
        gtfs=expand(f"{SQ3_DIR}/inputs/{{label}}.gtf", label=[A_SCEN, B_SCEN, "smoke"]),
        ids=expand(f"{SQ3_DIR}/inputs/{{label}}.transcript_ids.txt", label=[A_SCEN, B_SCEN, "smoke"]),
    params:
        smoke=f"smoke:{A_SCEN}:{CCFG['smoke_n']}",
    log:
        f"{LOGS}/07_curation/sqanti3_inputs.log",
    conda:
        conda_env("python")
    shell:
        """
        python {STEP07}/05_PrepareSQANTI3Input.py --merged-gtf {input.gtf} --par-map {input.par} \
          --audit {input.audit} --set {A_SCEN}:{A_SCEN} --set {B_SCEN}:{B_SCEN} --smoke {params.smoke} \
          --outdir {SQ3_DIR}/inputs --overwrite > {log} 2>&1
        """


rule cohort_sqanti3:
    """07 06_SQANTI3_QC.slurm: SQANTI3 6.0.1 QC on the unmasked primary assembly with cohort evidence
    (refTSS, polyA motifs, PolyASite, cohort STAR junctions); no rescue, no report."""
    input:
        gtf=f"{SQ3_DIR}/inputs/{{label}}.gtf",
        ids=f"{SQ3_DIR}/inputs/{{label}}.transcript_ids.txt",
        fasta=PRIMARY_FASTA,
        ref_gtf=GENCODE_GTF,
        reftss=REFTSS,
        motifs=POLYA_MOTIFS,
        polyasite=POLYASITE_BED,
        sj=COMBINED_SJ,
    output:
        classification=f"{SQ3_DIR}/{{label}}/{PREFIX}.{{label}}_classification.txt",
        junctions=f"{SQ3_DIR}/{{label}}/{PREFIX}.{{label}}_junctions.txt",
        done=f"{SQ3_DIR}/{{label}}/.done",
    wildcard_constraints:
        label="|".join([A_SCEN, B_SCEN, "smoke"]),
    log:
        f"{LOGS}/07_curation/cohort_sqanti3_{{label}}.log",
    conda:
        conda_env("sqanti3")
    shell:
        """
        exec > {log} 2>&1
        OUT={SQ3_DIR}/{wildcards.label}
        python {SQ3_SRC}/sqanti3_qc.py --version > $OUT/sqanti3_version.txt 2>&1
        python {STEP07}/run_timed.py $OUT/run_stats.json -- \
          python {SQ3_SRC}/sqanti3_qc.py --isoforms {input.gtf} --refGTF {input.ref_gtf} \
            --refFasta {input.fasta} --CAGE_peak {input.reftss} --polyA_motif_list {input.motifs} \
            --polyA_peak {input.polyasite} --coverage {input.sj} --sites ATAC,GCAG,GTAG --window 20 \
            --cpus {threads} --chunks {threads} --report skip -o {PREFIX}.{wildcards.label} -d $OUT
        test -s {output.classification}
        n_in=$(grep -c . {input.ids}); n_out=$(($(wc -l < {output.classification}) - 1))
        echo "Classification rows: $n_out (input $n_in)"
        touch {output.done}
        """


# ------------------------------------------------------------------ 07-09 structural filter, candidates
rule structural_filter:
    """07 07_StructuralFilter.py (rules v1.1) on one SQANTI3 label."""
    input:
        classification=f"{SQ3_DIR}/{{label}}/{PREFIX}.{{label}}_classification.txt",
        junctions=f"{SQ3_DIR}/{{label}}/{PREFIX}.{{label}}_junctions.txt",
        done=f"{SQ3_DIR}/{{label}}/.done",
        sj_support=SJ_SUPPORT,
        audit=PAR_AUDIT,
        ids=f"{SQ3_DIR}/inputs/{{label}}.transcript_ids.txt",
        gtf=f"{SQ3_DIR}/inputs/{{label}}.gtf",
        rules=CCFG["filter_rules"],
    output:
        decisions=f"{FILTER_DIR}/{{label}}.structural_decisions.tsv.gz",
        summary=f"{FILTER_DIR}/{{label}}.filter_summary.json",
    wildcard_constraints:
        label="|".join([A_SCEN, B_SCEN]),
    log:
        f"{LOGS}/07_curation/structural_filter_{{label}}.log",
    conda:
        conda_env("python")
    shell:
        """
        python {STEP07}/07_StructuralFilter.py --classification {input.classification} \
          --junctions {input.junctions} --sj-support {input.sj_support} --audit {input.audit} \
          --input-ids {input.ids} --gtf {input.gtf} --rules {input.rules} --label {wildcards.label} \
          --outdir {FILTER_DIR} --overwrite > {log} 2>&1
        """


CHECK_JSON = f"{FILTER_DIR}/composition_check_{B_SCEN}_vs_{A_SCEN}/composition_check.json"


rule composition_check:
    """07 09_CompositionCheck.py: needed only for candidates stricter than the SQANTI3 scenario."""
    input:
        large_c=f"{SQ3_DIR}/{A_SCEN}/{PREFIX}.{A_SCEN}_classification.txt",
        small_c=f"{SQ3_DIR}/{B_SCEN}/{PREFIX}.{B_SCEN}_classification.txt",
        large_d=f"{FILTER_DIR}/{A_SCEN}.structural_decisions.tsv.gz",
        small_d=f"{FILTER_DIR}/{B_SCEN}.structural_decisions.tsv.gz",
    output:
        CHECK_JSON,
    log:
        f"{LOGS}/07_curation/composition_check.log",
    conda:
        conda_env("python")
    shell:
        """
        python {STEP07}/09_CompositionCheck.py --large-classification {input.large_c} \
          --small-classification {input.small_c} --large-decisions {input.large_d} \
          --small-decisions {input.small_d} --outdir $(dirname {output}) > {log} 2>&1
        python -c "import json,sys; v=json.load(open('{output}')); sys.exit(0 if v['reuse_justified'] else 1)" \
          || {{ echo "Composition check does not justify reuse; inspect {output}" >&2; exit 1; }}
        """


rule build_candidates:
    """07 08_BuildCandidates.py: candidate transcriptomes (GTF, XX / XY transcript FASTAs,
    transcript-to-gene, inclusion table) from the fl3_s3 SQANTI3 run and structural decisions."""
    input:
        gtf=MERGED_GTF,
        par=PAR_MAP,
        audit=PAR_AUDIT,
        counts=f"{EVAL_DIR}/{PREFIX}.par_adjusted.{A_SCEN}.counts.tsv.gz",
        decisions=f"{FILTER_DIR}/{A_SCEN}.structural_decisions.tsv.gz",
        classification=f"{SQ3_DIR}/{A_SCEN}/{PREFIX}.{A_SCEN}_classification.txt",
        genome=PRIMARY_FASTA,
        y_gtf=f"{Y_SUPP}.gtf",
        y_fa=f"{Y_SUPP}.transcripts.fa",
        y_genes=f"{Y_SUPP}.genes.tsv",
        check=[CHECK_JSON] if NEED_CHECK else [],
    output:
        [cand_file(n, s) for n in CANDIDATES for s in ("gtf.gz", "transcripts.fa.gz", "XX.transcripts.fa.gz",
                                                       "XY.transcripts.fa.gz", "transcript_to_gene.tsv.gz",
                                                       "sqanti3_classification.tsv.gz", "inclusion_table.tsv.gz",
                                                       "summary.json")],
        [f"{CAND_DIR}/{n}/.done" for n in CANDIDATES],
    params:
        cand=" ".join(f"--candidate {c}" for c in CCFG["candidates"]),
        max_n=CCFG["max_n_fraction"],
    log:
        f"{LOGS}/07_curation/build_candidates.log",
    conda:
        conda_env("python")
    shell:
        """
        python {STEP07}/08_BuildCandidates.py --merged-gtf {input.gtf} --par-map {input.par} \
          --audit {input.audit} --counts {input.counts} --decisions {input.decisions} \
          --classification {input.classification} --genome {input.genome} --gffread $(command -v gffread) \
          {params.cand} --gencode-gtf {GENCODE_GTF} --y-supplement-gtf {input.y_gtf} \
          --y-supplement-fa {input.y_fa} --y-supplement-genes {input.y_genes} \
          --max-n-fraction {params.max_n} --prefix {PREFIX} --outdir {CAND_DIR} --overwrite > {log} 2>&1
        """
