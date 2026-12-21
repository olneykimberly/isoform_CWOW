# Step 02: per-donor isoform discovery, as in GrandCanyon (Jetstream task commands of the 2026
# run): Iso-Seq cluster2 -> pbmm2 to the sex-matched genome -> isoseq collapse -> SQANTI3 6.0.1
# (qc + filter + rescue) with the donor's STAR junctions. Where a donor's result comes from is set
# per donor in samples.tsv (discovery_source):
#   grandcanyon_existing  outputs of the 2026 GrandCanyon run (reusable for XX donors only)
#   snakemake             these rules (same commands and tool builds)
#   grandcanyon_rerun     a new GrandCanyon run launched outside Snakemake (JSONs written here)
# Whatever the source, every donor is checked (validate_discovery.py) before its files are linked
# into the checked GrandCanyon-layout view, {R02}; steps 04 and 07 read only the view.

DISC_OUT = DISC["outdir"]
SQ3 = DISC["sqanti3"]
GC_ENV = {k: str(ROOT / v) for k, v in config["grandcanyon_envs"].items()}
GC_CONTAINER = config["grandcanyon_containers"]


# Native discovery runs GrandCanyon's containers (Iso-Seq, pbmm2, TGen SQANTI3): it needs Apptainer,
# which the profile does not turn on by default. Refuse to plan it without.
_NATIVE = samples_where(discovery_source="snakemake")
if _NATIVE:
    from snakemake.settings.types import DeploymentMethod
    if DeploymentMethod.APPTAINER not in workflow.deployment_settings.deployment_method:
        raise WorkflowError(f"{len(_NATIVE)} donors have discovery_source=snakemake, which runs in containers: "
                            "add --sdm conda apptainer (Apptainer, the TGen SQANTI3 image and "
                            f"{SQ3['resources_dir']} must be available)")


def _native(w):
    """Inputs of a native (discovery_source=snakemake) donor; refuses a genome label it does not use."""
    if S.loc[w.sample, "discovery_source"] != "snakemake":
        raise WorkflowError(f"{w.sample}: discovery_source is {S.loc[w.sample, 'discovery_source']}, not snakemake")
    check_label(w.sample, w.label)


def ddir(label="{label}", sample="{sample}"):
    return f"{DISC_OUT}/{label}/{sample}"


rule disc_stage_reads:
    """GrandCanyon copy_ubams + pbindex: the donor's SMRT-cell uBAMs (linked, not copied) and a fofn."""
    input:
        lambda w: _native(w) or [ancient(b) for b in CELLS[w.sample]],
    output:
        temp(directory(f"{ddir()}/staging")),
    params:
        n=config["expected_smrt_cells_per_donor"],
    log:
        f"{LOGS}/02_discovery/stage/{{label}}/{{sample}}.log",
    conda:
        GC_ENV["isoseq"]
    container:
        GC_CONTAINER["pbtk"]
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {output}
        for f in {input}; do
          ln -s "$f" {output}/
          pbindex {output}/$(basename "$f")
        done
        ls $PWD/{output}/*.hifi.u.bam > {output}/{wildcards.sample}.fofn
        [[ $(grep -c . {output}/{wildcards.sample}.fofn) -eq {params.n} ]]
        """


rule disc_cluster2:
    """GrandCanyon: isoseq cluster2 --num-threads 20 <fofn> <sample>.clustered.bam (isoseq 26.2.0)."""
    input:
        staging=f"{ddir()}/staging",
    output:
        temp(f"{ddir()}/temp/{{sample}}.clustered.bam"),
    threads: 20
    log:
        f"{LOGS}/02_discovery/cluster2/{{label}}/{{sample}}.log",
    conda:
        GC_ENV["isoseq"]
    container:
        GC_CONTAINER["isoseq"]
    shell:
        """
        cd $(dirname {output}) && isoseq cluster2 --num-threads {threads} \
          $OLDPWD/{input.staging}/{wildcards.sample}.fofn {wildcards.sample}.clustered.bam > $OLDPWD/{log} 2>&1
        """


rule disc_pbmm2:
    """GrandCanyon: pbmm2 align --preset ISOSEQ --sort to the donor's sex-matched genome (pbmm2 26.2.99)."""
    input:
        bam=f"{ddir()}/temp/{{sample}}.clustered.bam",
        fasta=lambda w: _native(w) or genome_fasta(w.sample),
    output:
        bam=f"{ddir()}/{{sample}}.pbmm2.bam",
        bai=f"{ddir()}/{{sample}}.pbmm2.bam.bai",
    params:
        args=DISC["pbmm2_args"],
    threads: 20
    log:
        f"{LOGS}/02_discovery/pbmm2/{{label}}/{{sample}}.log",
    conda:
        GC_ENV["pbmm2"]
    container:
        GC_CONTAINER["pbmm2"]
    shell:
        "pbmm2 align --num-threads {threads} {params.args} {input.bam} {input.fasta} {output.bam} > {log} 2>&1"


rule disc_collapse:
    """GrandCanyon: isoseq collapse --num-threads 1 --do-not-collapse-extra-5exons; flnc_count .txt -> .csv."""
    input:
        bam=f"{ddir()}/{{sample}}.pbmm2.bam",
        staging=f"{ddir()}/staging",
    output:
        gff=f"{ddir()}/{{sample}}.collapsed.gff",
        fl_txt=f"{ddir()}/{{sample}}.collapsed.flnc_count.txt",
        fl_csv=f"{ddir()}/{{sample}}.collapsed.flnc_count.csv",
    params:
        args=DISC["collapse_args"],
        threads=DISC["collapse_threads"],
    log:
        f"{LOGS}/02_discovery/collapse/{{label}}/{{sample}}.log",
    conda:
        GC_ENV["isoseq"]
    container:
        GC_CONTAINER["isoseq"]
    shell:
        """
        isoseq collapse --num-threads {params.threads} {params.args} {input.bam} \
          {input.staging}/{wildcards.sample}.fofn {output.gff} > {log} 2>&1
        cp {output.fl_txt} {output.fl_csv}
        """


def _sqanti3_input(w):
    _native(w)
    d = ddir(w.label, w.sample)
    return {"gff": f"{d}/{w.sample}.collapsed.gff", "fl": f"{d}/{w.sample}.collapsed.flnc_count.csv",
            "sj": sj_file(w.sample), "fasta": genome_fasta(w.sample), "gtf": GENCODE_GTF,
            "preflight": f"{R00}/sqanti3_container_check.txt"}


rule disc_sqanti3:
    """GrandCanyon: sqanti3 init + sqanti3 all (qc, filter rules, rescue automatic) in the TGen
    SQANTI3 container, with the donor's STAR junctions (coverage=) -> <sample>.sqanti3_with_sr_*."""
    input:
        unpack(_sqanti3_input),
    output:
        gtf=f"{ddir()}/{{sample}}{DISC_SUFFIX['gtf']}",
        classification=f"{ddir()}/{{sample}}{DISC_SUFFIX['classification']}",
        qc_params=f"{ddir()}/{{sample}}{DISC_SUFFIX['qc_params']}",
    params:
        dir=ddir(),
        res=SQ3["resources_dir"],
        gff3=SQ3["gff3"],
        cage=SQ3["cage_peak"],
        motifs=SQ3["polyA_motif_list"],
    threads: 20
    log:
        f"{LOGS}/02_discovery/sqanti3/{{label}}/{{sample}}.log",
    container:
        SQ3["container"]
    shell:
        """
        exec > {log} 2>&1
        conda run -n sqanti3 sqanti3 init -c {params.dir}/sqanti3_config.yaml -a cpus={threads} \
          dir={params.dir} refGTF={input.gtf} refFasta={input.fasta} isoforms={input.gff} \
          output={wildcards.sample}.sqanti3_with_sr gff3={params.res}/{params.gff3} \
          CAGE_peak={params.res}/{params.cage} polyA_motif_list={params.res}/{params.motifs} \
          isoAnnotLite=True fl_count={input.fl} coverage={input.sj} report=both
        conda run -n sqanti3 sqanti3 all -c {params.dir}/sqanti3_config.yaml
        """


rule sqanti3_container_check:
    """Preflight for native SQANTI3: the TGen container runs, reports the expected version, and the
    GrandCanyon resource files are readable from inside it."""
    output:
        f"{R00}/sqanti3_container_check.txt",
    params:
        res=SQ3["resources_dir"],
        files=" ".join([SQ3["gff3"], SQ3["cage_peak"], SQ3["polyA_motif_list"]]),
        version=SQ3["expected_version"],
    log:
        f"{LOGS}/sqanti3_container_check.log",
    container:
        SQ3["container"]
    shell:
        """
        exec 2> {log}
        for f in {params.files}; do [[ -s {params.res}/$f ]] || {{ echo "missing {params.res}/$f" >&2; exit 1; }}; done
        v=$(conda run -n sqanti3 sqanti3_qc.py --version 2>&1 | grep -o '[0-9]\\+\\.[0-9]\\+\\.[0-9]\\+' | head -1)
        [[ $v == {params.version} ]] || {{ echo "container SQANTI3 $v, expected {params.version}" >&2; exit 1; }}
        echo -e "sqanti3\\t$v\\nresources\\t{params.res}" > {output}
        """


# ------------------------------------------------------------------ discovery_source=grandcanyon_rerun
# A new GrandCanyon run on Jetstream, launched by hand. The workflow writes and checks the JSONs
# (after step 01 has produced each donor's junction file), stops until the outputs appear under
# discovery.grandcanyon_rerun, and then validates them like any other donor.
_RERUN = samples_where(discovery_source="grandcanyon_rerun")
GC_RERUN = "results/02_grandcanyon_discovery/grandcanyon_rerun"   # JSON checks
# Results of the rerun donors that predate the checked JSONs are from an earlier run
_stale = [s for s in _RERUN if os.path.exists(discovery_file(s, "gtf"))]
if _stale and not os.path.isfile(f"{GC_RERUN}/jsons.done"):
    raise WorkflowError(f"{len(_stale)} grandcanyon_rerun donors already have GrandCanyon results from an earlier "
                        f"run (e.g. {discovery_file(_stale[0], 'gtf')}); delete them first")
if _RERUN:

    localrules: grandcanyon_rerun_inputs, grandcanyon_rerun_jsons, grandcanyon_rerun_pending

    rule grandcanyon_rerun_inputs:
        """Rerun donors' rows of the cohort CSV (the generator's input) and what each JSON must name."""
        input:
            cohort=ancient("metadata/CWOW_full_long_read_cohort_n276.csv"),
        output:
            csv=f"{GC_RERUN}/cohort_rerun_donors.csv",
            expected=f"{GC_RERUN}/expected_jsons.tsv",
        params:
            donors=_RERUN,
        run:
            c = pd.read_csv(input.cohort, dtype=str)
            ids = {s.replace("CWOW_", "", 1) for s in params.donors}
            sub = c[c["Study-Subject-ID"].str.strip().str.upper().str.replace("_", "-").isin(ids)]
            if len(sub) != len(ids):
                raise WorkflowError(f"{len(sub)} of {len(ids)} rerun donors found in {input.cohort}")
            sub.to_csv(output.csv, index=False)
            pd.DataFrame([{"sample_id": s, "project_id": S.loc[s, "project_id"], "sex": S.loc[s, "sex"],
                           "reference_fasta": genome_fasta(s), "gtf": GENCODE_GTF, "sj_tab": sj_file(s),
                           "results_dir": f"{DISC['grandcanyon_rerun']}/{S.loc[s, 'project_id']}",
                           "ubams": ";".join(CELLS[s])} for s in params.donors]
                         ).to_csv(output.expected, sep="\t", index=False)

    rule grandcanyon_rerun_jsons:
        """02 01_create_grandcanyon_jsons.py for the rerun donors (JSONs only; Jetstream is launched by
        hand), then check_grandcanyon_jsons.py: each JSON names the donor's uBAMs, the sex-matched
        genome, GENCODE, the donor's new junction file and its results folder."""
        input:
            csv=rules.grandcanyon_rerun_inputs.output.csv,
            expected=rules.grandcanyon_rerun_inputs.output.expected,
            sj=[ancient(sj_file(s)) for s in _RERUN],
        output:
            check=f"{GC_RERUN}/jsons_check.tsv",
            done=f"{GC_RERUN}/jsons.done",
        params:
            jsons=DISC["grandcanyon_rerun_jsons"],
            results=DISC["grandcanyon_rerun"],
            xy=SXC_FASTA["XY"],
            xx=SXC_FASTA["XX"],
            sj_root=SR["STAR_SJ_DIR"],
        log:
            f"{LOGS}/02_discovery/grandcanyon_rerun_jsons.log",
        conda:
            conda_env("python")
        shell:
            """
            exec > {log} 2>&1
            top=$PWD
            ( cd scripts/02_grandcanyon_discovery && python 01_create_grandcanyon_jsons.py \
                --cohort-csv $top/{input.csv} --fastq-to-json fastq_to_json.py --template grandcanyon_template.json \
                --bam-base {LR_DIR} --output-dir $top/{params.jsons} --results-base $top/{params.results} \
                --male-reference {params.xy} --female-reference {params.xx} --gtf {GENCODE_GTF} \
                --sj-root {params.sj_root} --overwrite )
            python {WF_SCRIPTS}/check_grandcanyon_jsons.py --expected {input.expected} \
              --json-dir {params.jsons} --out {output.check}
            touch {output.done}
            """

    rule grandcanyon_rerun_pending:
        """Stops with instructions: these outputs come from a GrandCanyon run outside Snakemake."""
        input:
            ancient(rules.grandcanyon_rerun_jsons.output.done),
        output:
            f"{DISC['grandcanyon_rerun']}/{{project}}/{{project}}/rna/isoforms/isoseq/{{sample}}/{{sample}}{{suffix}}",
        wildcard_constraints:
            sample="|".join(re.escape(s) for s in _RERUN),
            suffix="|".join(re.escape(x) for x in DISC_SUFFIX.values()),
        shell:
            """
            echo "{wildcards.sample}: its GrandCanyon output is not there yet. Launch its JSON," \
                 "{DISC[grandcanyon_rerun_jsons]}/{wildcards.project}.json, on Jetstream; the outputs" \
                 "must appear under {DISC[grandcanyon_rerun]}/{wildcards.project}. Then run Snakemake again." >&2
            exit 1
            """


# ------------------------------------------------------------------ validation + view (all sources)
def check_file(s):
    return view_file(s, "gtf").replace(DISC_SUFFIX["gtf"], ".discovery_check.json")


def _validate_input(w):
    if w.project != S.loc[w.sample, "project_id"]:
        raise WorkflowError(f"{w.sample} belongs to project {S.loc[w.sample, 'project_id']}, not {w.project}")
    return {k: ancient(discovery_file(w.sample, k)) for k in DISC_SUFFIX} | {"sj": ancient(sj_file(w.sample))}


rule validate_discovery:
    """Checks one donor's discovery against its sex-matched genome and STAR junctions, then links its
    files into the checked view (results/02_grandcanyon_discovery/validated/<project>/...)."""
    input:
        unpack(_validate_input),
    output:
        check=f"{R02}/{{project}}/{{project}}/rna/isoforms/isoseq/{{sample}}/{{sample}}.discovery_check.json",
        gtf=f"{R02}/{{project}}/{{project}}/rna/isoforms/isoseq/{{sample}}/{{sample}}{DISC_SUFFIX['gtf']}",
        classification=f"{R02}/{{project}}/{{project}}/rna/isoforms/isoseq/{{sample}}/{{sample}}{DISC_SUFFIX['classification']}",
        qc_params=f"{R02}/{{project}}/{{project}}/rna/isoforms/isoseq/{{sample}}/{{sample}}{DISC_SUFFIX['qc_params']}",
    params:
        xc=lambda w: xc(w.sample),
        genome=lambda w: genome_fasta(w.sample),
        par=[PAR["PAR1_Y"], PAR["PAR2_Y"]],
        distal=config["chrY_distal"],
        version=SQ3["expected_version"],
        min_tx=DISC["min_transcripts"],
        allow=lambda w: "" if DISC.get("require_distal_chrY_model", True) else "--allow-no-distal-chrY",
    group:
        "validate_discovery"
    log:
        f"{LOGS}/02_discovery/validate/{{project}}/{{sample}}.log",
    conda:
        conda_env("python")
    shell:
        """
        python {WF_SCRIPTS}/validate_discovery.py --sample {wildcards.sample} --sex-chromosomes {params.xc} \
          --gtf {input.gtf} --classification {input.classification} --qc-params {input.qc_params} \
          --expect-genome {params.genome} --expect-annotation {GENCODE_GTF} --expect-junctions {input.sj} \
          --expect-version {params.version} --par-y {params.par} --distal-y {params.distal} \
          --min-transcripts {params.min_tx} {params.allow} \
          --view {output.gtf} {output.classification} {output.qc_params} --out {output.check} > {log} 2>&1
        """


localrules: discovery_complete


rule discovery_complete:
    """Cohort gate: every included donor validated. Writes the sample table that step 04 reads
    (SQANTI3_with_sr_completion_check layout) and a per-donor check summary."""
    input:
        checks=[check_file(s) for s in SAMPLES],
        gtfs=[view_file(s, "gtf") for s in SAMPLES],
    output:
        table=f"{R02}/SQANTI3_with_sr_completion_check/SQANTI3_with_sr_all_samples.tsv",
        summary=f"{R02}/discovery_checks.tsv",
    run:
        import json
        rows = [json.load(open(f)) for f in input.checks]
        got = [r["sample_id"] for r in rows]
        if got != SAMPLES or any(r["status"] != "pass" for r in rows):
            raise WorkflowError("discovery checks incomplete or failed")
        pd.DataFrame([{k: v for k, v in r.items() if k not in ("source", "errors")} | {"source_gtf": r["source"]["gtf"]}
                      for r in rows]).to_csv(output.summary, sep="\t", index=False)
        pd.DataFrame({"manifest_id": [s.replace("CWOW_", "", 1) for s in SAMPLES], "sample_id": SAMPLES,
                      "status": "Complete", "complete": "TRUE",
                      "file_size_bytes": [os.path.getsize(view_file(s, "gtf")) for s in SAMPLES],
                      "expected_gtf": [os.path.abspath(view_file(s, "gtf")) for s in SAMPLES]}
                     ).to_csv(output.table, sep="\t", index=False)
