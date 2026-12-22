# Step 01: short-read RNA-seq of the same donors (SRA PRJNA1023207), aligned with STAR to the
# donor's sex-matched genome. Donors with sr_source=realign are downloaded and aligned by the
# step's own scripts, run unchanged (as bash, never sbatch); donors with sr_source=original keep
# the 2021 TGen run (XX genome, unchanged) but are still downloaded and trimmed (04a_Trim.slurm,
# same bbduk command and parameters as 04_TrimAlign.slurm), so every donor has trimmed FASTQ for
# transcript-level short-read quantification. Trimmed FASTQ are always kept (never temp()).
# BAMs and FASTQs live outside the repository (step-01 config.sh: NEW_STAR_DIR, RAW_FQ_DIR,
# TRIM_FQ_DIR); every donor's SJ.out.tab is in STAR_SJ_DIR.

STEP01 = "scripts/01_short_read_alignment"
SR_SAMPLES_DIR = f"{R01}/00_samples"        # RA_SAMPLES for the step-01 scripts
SR_TABLE = f"{SR_SAMPLES_DIR}/samples_all.tsv"
SR_TABLE_OK = f"{SR_SAMPLES_DIR}/samples_all.done"   # table holds every included donor (not only realign)
REALIGN = samples_where(sr_source="realign")
TRIM_ONLY = [s for s in SAMPLES if s not in REALIGN]   # original alignment kept; download + trim only
if SR["KEEP_TRIMMED_FASTQ"] != "1":
    raise WorkflowError(f"{config['short_reads']['step_config']}: KEEP_TRIMMED_FASTQ must be 1 (trimmed FASTQ are kept)")
if os.path.isfile(SR_TABLE) and "sj_file" not in open(SR_TABLE).readline().rstrip("\r\n").split("\t"):
    raise WorkflowError(f"{SR_TABLE} was written by an earlier version of step 01; delete it")
RUN2S = {S.loc[s, "sra_run"]: s for s in SAMPLES}
NPID2S = {S.loc[s, "NPID"]: s for s in SAMPLES}
# Run a step-01 SLURM script as a plain bash script: from its own folder (its cd), with this
# workflow's sample table and node-local scratch (the scripts default to /scratch/$USER).
# The scripts cd into their own folder, so every path handed to them must be absolute.
RUN_STEP01 = (f"env -u SLURM_SUBMIT_DIR RA_SAMPLES={os.path.abspath(SR_SAMPLES_DIR)} SET=all "
              f"TMPDIR={os.path.abspath(SCRATCH)} bash {os.path.abspath(STEP01)}")


def sr_prefix(s):
    return f"{SR['NEW_STAR_DIR']}/{S.loc[s, 'NPID']}_STAR_{star_tag(s)}"


def trimmed_fastq(s):
    """Trimmed pair of a donor (01_PrepareSamples.py trim_1 / trim_2) and its completion marker."""
    p = f"{SR['TRIM_FQ_DIR']}/{S.loc[s, 'NPID']}_trimmed"
    return f"{p}_R1.fastq.gz", f"{p}_R2.fastq.gz", f"{p}.done"


localrules: sr_donors, sr_samples, sr_manifest, sr_trimmed


rule sr_donors:
    """Every included donor in the form 01_PrepareSamples.py reads: sr_source=realign first, so
    their task_id (row number) is the one of the earlier realign-only table, then the trim-only donors."""
    output:
        f"{SR_SAMPLES_DIR}/donors_all.tsv",
    run:
        t = S.loc[REALIGN + TRIM_ONLY, ["sample_id", "sex", "NPID"]].rename(columns={"NPID": "npid"})
        t.to_csv(output[0], sep="\t", index=False)


rule sr_samples:
    """01 01_PrepareSamples.py: URLs, MD5s, read groups and output paths per donor (SET=all)."""
    input:
        donors=rules.sr_donors.output[0],
        ena=ancient(fmt(config["short_reads"]["ena_report"])),
    output:
        SR_TABLE,
        f"{SR_SAMPLES_DIR}/ENA_{SR['SRA_PROJECT']}_filereport.tsv",
        SR_TABLE_OK,
    log:
        f"{LOGS}/01_short_reads/sr_samples.log",
    conda:
        conda_env("short_reads")
    shell:
        """
        python {STEP01}/01_PrepareSamples.py --donors {input.donors} --set all \
          --project {SR[SRA_PROJECT]} --ena-api {SR[ENA_API]} --ena-report {input.ena} \
          --raw-dir {SR[RAW_FQ_DIR]} --trim-dir {SR[TRIM_FQ_DIR]} --new-star-dir {SR[NEW_STAR_DIR]} \
          --sj-dir {SR[STAR_SJ_DIR]} \
          --outdir {SR_SAMPLES_DIR} > {log} 2>&1
        touch {SR_TABLE_OK}
        """


def _download_input(w):
    # ancient: adding donors to the table must not redo finished work; the marker (trim-only donors
    # only, so jobs of the running male re-alignment are unchanged) waits for the rebuilt table
    i = {"table": ancient(SR_TABLE)}
    if RUN2S[w.run] in TRIM_ONLY:
        i["ok"] = ancient(SR_TABLE_OK)
    return i


rule sr_download:
    """01 03_DownloadSRA.slurm: one donor's .sra from NCBI's AWS copy, validated, to paired FASTQ (needs internet)."""
    input:
        unpack(_download_input),
    output:
        r1=temp(f"{SR['RAW_FQ_DIR']}/{{run}}_1.fastq.gz") if SR["KEEP_RAW_FASTQ"] != "1" else f"{SR['RAW_FQ_DIR']}/{{run}}_1.fastq.gz",
        r2=temp(f"{SR['RAW_FQ_DIR']}/{{run}}_2.fastq.gz") if SR["KEEP_RAW_FASTQ"] != "1" else f"{SR['RAW_FQ_DIR']}/{{run}}_2.fastq.gz",
        done=f"{SR['RAW_FQ_DIR']}/{{run}}.done",
    wildcard_constraints:
        run="|".join(RUN2S) or "NONE",
    log:
        f"{LOGS}/01_short_reads/download/{{run}}.log",
    conda:
        conda_env("sra_tools")
    threads: 8
    shell:
        """
        TID=$(awk -F'\\t' -v r={wildcards.run} 'NR==1{{for(k=1;k<=NF;k++)h[$k]=k}} NR>1 && $h["run"]==r{{print $h["task_id"]}}' {input.table})
        SLURM_ARRAY_TASK_ID=$TID SLURM_CPUS_PER_TASK={threads} {RUN_STEP01}/03_DownloadSRA.slurm > {log} 2>&1
        """


def _trim_align_input(w):
    s = NPID2S[w.npid]
    if s not in REALIGN or w.tag != star_tag(s):
        raise WorkflowError(f"{s}: no step-01 alignment with tag {w.tag} (sr_source={S.loc[s, 'sr_source']}, "
                            f"genome tag {star_tag(s)})")
    r = S.loc[s, "sra_run"]
    return {"table": ancient(SR_TABLE), "r1": f"{SR['RAW_FQ_DIR']}/{r}_1.fastq.gz", "r2": f"{SR['RAW_FQ_DIR']}/{r}_2.fastq.gz",
            "downloaded": f"{SR['RAW_FQ_DIR']}/{r}.done", "index": ancient(star_index(s))}


rule sr_trim_align:
    """01 04_TrimAlign.slurm: bbduk, STAR two-pass to the sex-matched index, Picard, checks."""
    input:
        unpack(_trim_align_input),
    output:
        bam=f"{SR['NEW_STAR_DIR']}/{{npid}}_STAR_sort_mkdup_rdgrp_{{tag}}.bam",
        bai=f"{SR['NEW_STAR_DIR']}/{{npid}}_STAR_sort_mkdup_rdgrp_{{tag}}.bam.bai",
        done=f"{SR['NEW_STAR_DIR']}/{{npid}}_STAR_sort_mkdup_rdgrp_{{tag}}.bam.done",
        sj=f"{SR['STAR_SJ_DIR']}/{{npid}}_STAR_{{tag}}.bamSJ.out.tab",
        genes=f"{SR['NEW_STAR_DIR']}/{{npid}}_STAR_{{tag}}.bamReadsPerGene.out.tab",
        log_final=f"{SR['NEW_STAR_DIR']}/{{npid}}_STAR_{{tag}}.bamLog.final.out",
        regions=f"{SR['NEW_STAR_DIR']}/{{npid}}_STAR_{{tag}}.region_counts.tsv",
        stats=f"{SR['NEW_STAR_DIR']}/{{npid}}_STAR_{{tag}}.realign_stats.json",
        # trimmed FASTQ (TRIM_FQ_DIR, kept) are not declared: the script re-uses a complete pair
    wildcard_constraints:
        npid="|".join(re.escape(S.loc[s, "NPID"]) for s in REALIGN) or "NONE",
        tag="|".join(v["star_tag"] for v in SXC.values()),
    log:
        f"{LOGS}/01_short_reads/trim_align/{{npid}}_{{tag}}.log",
    shell:
        """
        TID=$(awk -F'\\t' -v n={wildcards.npid} 'NR==1{{for(k=1;k<=NF;k++)h[$k]=k}} NR>1 && $h["npid"]==n{{print $h["task_id"]}}' {input.table})
        SLURM_ARRAY_TASK_ID=$TID {RUN_STEP01}/04_TrimAlign.slurm > {log} 2>&1
        """


def _trim_input(w):
    s = NPID2S[w.npid]
    r = S.loc[s, "sra_run"]
    return {"table": ancient(SR_TABLE), "ok": ancient(SR_TABLE_OK), "r1": f"{SR['RAW_FQ_DIR']}/{r}_1.fastq.gz",
            "r2": f"{SR['RAW_FQ_DIR']}/{r}_2.fastq.gz", "downloaded": f"{SR['RAW_FQ_DIR']}/{r}.done"}


rule sr_trim:
    """01 04a_Trim.slurm: bbduk only (same command as 04_TrimAlign.slurm), for donors not re-aligned.
    sr_source=realign donors are trimmed inside sr_trim_align, to the same files."""
    input:
        unpack(_trim_input),
    output:
        r1=f"{SR['TRIM_FQ_DIR']}/{{npid}}_trimmed_R1.fastq.gz",
        r2=f"{SR['TRIM_FQ_DIR']}/{{npid}}_trimmed_R2.fastq.gz",
        done=f"{SR['TRIM_FQ_DIR']}/{{npid}}_trimmed.done",
    wildcard_constraints:
        npid="|".join(re.escape(S.loc[s, "NPID"]) for s in TRIM_ONLY) or "NONE",
    log:
        f"{LOGS}/01_short_reads/trim/{{npid}}.log",
    threads: 8
    shell:
        """
        TID=$(awk -F'\\t' -v n={wildcards.npid} 'NR==1{{for(k=1;k<=NF;k++)h[$k]=k}} NR>1 && $h["npid"]==n{{print $h["task_id"]}}' {input.table})
        SLURM_ARRAY_TASK_ID=$TID SLURM_CPUS_PER_TASK={threads} {RUN_STEP01}/04a_Trim.slurm > {log} 2>&1
        """


rule sr_trimmed:
    """Every included donor's trimmed FASTQ pair (kept), checked: the short-read quantification input."""
    input:
        [trimmed_fastq(s)[2] for s in TRIM_ONLY] + [star_bam(s) + ".done" for s in REALIGN],
    output:
        f"{R01}/donor_trimmed_fastq.tsv",
    run:
        rows = []
        for s in SAMPLES:
            r1, r2, done = trimmed_fastq(s)
            for f in (r1, r2, done):
                if not os.path.isfile(f) or (f != done and os.path.getsize(f) == 0):
                    raise WorkflowError(f"{s}: missing or empty {f}")
            rows.append({"sample_id": s, "NPID": S.loc[s, "NPID"], "sex": S.loc[s, "sex"],
                         "sra_run": S.loc[s, "sra_run"], "sr_source": S.loc[s, "sr_source"],
                         "trim_1": r1, "trim_2": r2})
        pd.DataFrame(rows).to_csv(output[0], sep="\t", index=False)


rule sr_manifest:
    """Every included donor's STAR BAM and SJ file (05_Summarize.py manifest columns), checked."""
    input:
        bams=[ancient(star_bam(s)) for s in SAMPLES],
        sjs=[ancient(sj_file(s)) for s in SAMPLES],
    output:
        f"{R01}/donor_STAR_bams.tsv",
    run:
        rows = []
        for s in SAMPLES:
            b, j = star_bam(s), sj_file(s)
            for f in (b, b + ".bai", j):
                if not os.path.isfile(f) or os.path.getsize(f) == 0:
                    raise WorkflowError(f"{s}: missing or empty {f}")
            rows.append({"sample_id": s, "sex": S.loc[s, "sex"], "genome": star_tag(s), "star_bam": b,
                         "sj_file": j, "sr_source": S.loc[s, "sr_source"]})
        pd.DataFrame(rows).to_csv(output[0], sep="\t", index=False)
