# Step 04: IsoMatch 0.6.2 merge of all donors' validated with_sr rescued GTFs, post-merge QC
# (FL count matrix) and the cohort confidence filter. Commands are those of
# scripts/04_isomatch_merge/0[1-5]_*.slurm; the scripts read this build's discovery view
# (GC_RESULTS / GC_DIR) and write to results/04_isomatch_merge/<build>/ (ISO).

STEP04 = "scripts/04_isomatch_merge"
MCFG = config["merge"]
COHORT = MCFG["cohort_name"]
MERGE_OUT = f"{R04}/02_out_{COHORT}"
QC_OUT = f"{R04}/03_qc_results_{COHORT}_with_sr"
CONF_OUT = f"{R04}/04_confidence_filter_with_sr_n{N_SAMPLES}"
MERGED_GTF = f"{MERGE_OUT}/{COHORT}.merged.gtf.gz"
MERGED_CLASSIFICATION = f"{MERGE_OUT}/{COHORT}_post_merge_classified.classification.txt.gz"
FL_COUNTS = f"{QC_OUT}/with_sr_merged_raw_count_matrix_unfiltered.tsv"
MERGE_MANIFEST = f"{R04}/manifest_allSamples.txt"
CONF_SCEN = [s.split(":")[0] for s in MCFG["confidence_scenarios"]]
CONF_AUDIT = f"{CONF_OUT}/{MCFG['prefix']}.filter_audit.tsv.gz"
ISOMATCH_DIR = str(Path(SITE["isomatch"]).parent)


rule merge_sort_gtf:
    """04 01_GTFPreprocessing: gffread -T against the merge genome, sorted by chromosome/start."""
    input:
        gtf=lambda w: view_file(w.sample, "gtf"),
        classification=lambda w: view_file(w.sample, "classification"),
        ref=MERGE_FASTA,
        gate=f"{R02}/SQANTI3_with_sr_completion_check/SQANTI3_with_sr_all_samples.tsv",
    output:
        f"{R04}/01_sorted_gtfs/{{sample}}.sorted.gtf",
    group:
        "merge_sort_gtf"
    log:
        f"{LOGS}/04_merge/sort_gtf/{{sample}}.log",
    conda:
        conda_env("python")
    shell:
        """
        test -s {input.classification}
        gffread {input.gtf} -g {input.ref} -T -o - 2> {log} | sort -k1,1 -k4,4n > {output}.tmp
        test -s {output}.tmp && mv {output}.tmp {output}
        """


localrules: merge_manifest


rule merge_manifest:
    """04 01_GTFPreprocessing: manifest (sample, sorted GTF) of every included donor, in samples.tsv
    order, and skipped_samples.tsv (always empty here: a donor without outputs stops the workflow)."""
    input:
        [f"{R04}/01_sorted_gtfs/{s}.sorted.gtf" for s in SAMPLES],
    output:
        manifest=MERGE_MANIFEST,
        skipped=f"{R04}/skipped_samples.tsv",
    run:
        with open(output.manifest, "w") as fo:
            for s, f in zip(SAMPLES, input):
                fo.write(f"{s}\t{os.path.abspath(f)}\n")
        with open(output.skipped, "w") as fo:
            fo.write("sample_id\treason\n")


rule isomatch_merge:
    """04 02_Merging: isomatch merge --tss-wob 150 --tes-wob 150 of all sorted GTFs."""
    input:
        manifest=MERGE_MANIFEST,
        gtfs=[f"{R04}/01_sorted_gtfs/{s}.sorted.gtf" for s in SAMPLES],
        ref=MERGE_FASTA,
    output:
        gtf=MERGED_GTF,
        track=f"{MERGE_OUT}/{COHORT}.track.tsv.gz",
        present=f"{MERGE_OUT}/{COHORT}.present_absent.tsv.gz",
    params:
        prefix=f"{MERGE_OUT}/{COHORT}",
        tss=MCFG["tss_wobble"],
        tes=MCFG["tes_wobble"],
    log:
        f"{LOGS}/04_merge/isomatch_merge.log",
    conda:
        conda_env("python")
    shell:
        """
        export PATH={ISOMATCH_DIR}:$PATH
        /usr/bin/time -v isomatch merge --out {params.prefix} --ref-fa {input.ref} \
          --tss-wob {params.tss} --tes-wob {params.tes} $(awk '{{print $2}}' {input.manifest}) 2> {log}
        """


rule postmerge_qc:
    """04 03_PostMergeQC: isomatch classify + with_sr FL count matrix (04_Scalable_PostMergeQC_with_sr.py)."""
    input:
        gtf=MERGED_GTF,
        track=f"{MERGE_OUT}/{COHORT}.track.tsv.gz",
        manifest=MERGE_MANIFEST,
        skipped=f"{R04}/skipped_samples.tsv",
        table=f"{R02}/SQANTI3_with_sr_completion_check/SQANTI3_with_sr_all_samples.tsv",
        classifications=[view_file(s, "classification") for s in SAMPLES],
        ref=MERGE_FASTA,
    output:
        classification=MERGED_CLASSIFICATION,
        counts=FL_COUNTS,
        audit=f"{QC_OUT}/with_sr_FL_count_mapping_audit.tsv",
    log:
        f"{LOGS}/04_merge/postmerge_qc.log",
    conda:
        conda_env("python")
    shell:
        """
        export PATH={ISOMATCH_DIR}:$PATH GC_RESULTS=$PWD/{R02} GC_DIR=$PWD/{R02} ISO=$PWD/{R04} \
               MERGE_REF_FASTA={input.ref} GENCODE_GTF={GENCODE_GTF} SLURM_CPUS_PER_TASK={threads}
        cd {STEP04} && python 04_Scalable_PostMergeQC_with_sr.py > $OLDPWD/{log} 2>&1
        """


rule confidence_filter:
    """04 05_ConfidenceFilter: per-scenario FL-support filter (05_CohortConfidenceFilter_with_sr.py)."""
    input:
        gtf=MERGED_GTF,
        counts=FL_COUNTS,
        classification=MERGED_CLASSIFICATION,
        manifest=MERGE_MANIFEST,
    output:
        audit=CONF_AUDIT,
        summary=f"{CONF_OUT}/{MCFG['prefix']}.scenario_summary.tsv",
        gtfs=expand(f"{CONF_OUT}/{{scen}}/{MCFG['prefix']}.confidence_filtered.gtf.gz", scen=CONF_SCEN),
        counts=expand(f"{CONF_OUT}/{{scen}}/{MCFG['prefix']}.confidence_filtered.counts.tsv.gz", scen=CONF_SCEN),
    params:
        scen=" ".join(f"--scenario {s}" for s in MCFG["confidence_scenarios"]),
        prefix=MCFG["prefix"],
        n=N_SAMPLES,
    log:
        f"{LOGS}/04_merge/confidence_filter.log",
    conda:
        conda_env("python")
    shell:
        """
        python {STEP04}/05_CohortConfidenceFilter_with_sr.py --merged-gtf {input.gtf} --counts {input.counts} \
          --classification {input.classification} --sample-manifest {input.manifest} \
          --expected-samples {params.n} --outdir {CONF_OUT} --prefix {params.prefix} {params.scen} \
          --overwrite > {log} 2>&1
        """
