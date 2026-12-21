# Step 00 and shared indexes: the sex-specific genomes and their indexes, checked before any donor
# is processed. Builders run the existing scripts unchanged (as bash, never sbatch). The shared
# GRCh38 folder is read-only unless config build_shared_references is true.

STEP00 = "scripts/00_reference_genome"
STAR_NAME_TO_SXC = {v["star_index"]: k for k, v in SXC.items()}
IQ_REF = config["isoquant"]["ref_dir"]
GENEDB = f"{IQ_REF}/gencode.v38.annotation.isoquant.db"
JUNC_BED = f"{IQ_REF}/gencode.v38.annotation.junctions.bed12"
MMI = {k: v["minimap2_index"] for k, v in SXC.items()}
# Step 08's scripts name their own index files: they must be the ones configured here
_IQV = shell_vars("scripts/08_isoquant_discovery/config.sh", ["MMI_XX", "MMI_XY", "GENEDB", "JUNC_BED", "XY_FASTA"])
for _name, _mine in (("MMI_XX", MMI["XX"]), ("MMI_XY", MMI["XY"]), ("GENEDB", GENEDB), ("JUNC_BED", JUNC_BED),
                     ("XY_FASTA", SXC_FASTA["XY"])):
    if os.path.abspath(_IQV[_name]) != os.path.abspath(_mine):
        raise WorkflowError(f"scripts/08_isoquant_discovery/config.sh {_name}={_IQV[_name]} differs from config.yaml ({_mine})")
RUN_SCRIPT = f"env -u SLURM_SUBMIT_DIR -u SLURM_ARRAY_TASK_ID TMPDIR={SCRATCH}"
MMI_NAME_TO_SXC = {Path(v["fasta"]).stem: k for k, v in SXC.items()}
for _k, _v in SXC.items():
    if Path(_v["minimap2_index"]).name != f"{Path(_v['fasta']).stem}.splice_k15w5.mmi":
        raise WorkflowError(f"minimap2_index of {_k} must be named <genome>.splice_k15w5.mmi")


rule check_references:
    """Both genomes have the primary assembly's contigs; XX: all of chrY masked; XY: only the chrY
    PARs masked, distal chrY intact; STAR indexes match their genome; GENCODE v38."""
    input:
        primary_fai=f"{PRIMARY_FASTA}.fai",
        fai=[f"{SXC_FASTA[k]}.fai" for k in SXC],
        star=[ancient(SXC_STAR[k]) for k in SXC],
        gtf=GENCODE_GTF,
    output:
        f"{R00}/reference_check.tsv",
    params:
        sxc=list(SXC),
        fasta=[SXC_FASTA[k] for k in SXC],
        names=[f"{SXC_STAR[k]}/chrNameLength.txt" for k in SXC],
        par_y=[PAR["PAR1_Y"], PAR["PAR2_Y"]],
    log:
        f"{LOGS}/check_references.log",
    conda:
        conda_env("python")
    shell:
        """
        python {WF_SCRIPTS}/check_references.py --primary-fai {input.primary_fai} --gtf {input.gtf} \
          --sxc {params.sxc} --fasta {params.fasta} --star-names {params.names} \
          --par-y {params.par_y} --out {output} > {log} 2>&1
        """


if config["build_shared_references"]:

    rule xy_parmasked_genome:
        """00 make_GRCh38_YPARmasked_XY.slurm: GRCh38 with only chrY PAR1 + PAR2 masked, .fai, .dict."""
        input:
            primary=PRIMARY_FASTA,
            xx=SXC_FASTA["XX"],
        output:
            fa=SXC_FASTA["XY"],
            fai=f"{SXC_FASTA['XY']}.fai",
        log:
            f"{LOGS}/xy_parmasked_genome.log",
        shell:
            "{RUN_SCRIPT} bash {STEP00}/make_GRCh38_YPARmasked_XY.slurm > {log} 2>&1"

    rule star_index:
        """01 02_BuildSTARIndex.slurm: STAR 2.7.10a index of a sex-specific genome, GENCODE v38."""
        input:
            fa=lambda w: SXC_FASTA[STAR_NAME_TO_SXC[w.index_name]],
            gtf=GENCODE_GTF,
        output:
            directory(f"{SITE['grch38_dir']}/{{index_name}}"),
        wildcard_constraints:
            index_name="|".join(re.escape(n) for n in STAR_NAME_TO_SXC),
        params:
            sxc=lambda w: STAR_NAME_TO_SXC[w.index_name],
        log:
            f"{LOGS}/star_index/{{index_name}}.log",
        shell:
            "{RUN_SCRIPT} GENOME={params.sxc} bash scripts/01_short_read_alignment/02_BuildSTARIndex.slurm > {log} 2>&1"


# ------------------------------------------------------------------ in-repository indexes (step 08)
rule minimap2_index:
    """08 02_BuildMinimap2Index.slurm tasks 1-2: minimap2 splice index (-k15 -w5) of a sex-specific genome."""
    input:
        fa=lambda w: SXC_FASTA[MMI_NAME_TO_SXC[w.name]],
    output:
        mmi=f"{IQ_REF}/{{name}}.splice_k15w5.mmi",
        done=f"{IQ_REF}/{{name}}.splice_k15w5.mmi.done",
    wildcard_constraints:
        name="|".join(re.escape(n) for n in MMI_NAME_TO_SXC),
    params:
        task=lambda w: {"XX": 1, "XY": 2}[MMI_NAME_TO_SXC[w.name]],
    log:
        f"{LOGS}/minimap2_index/{{name}}.log",
    shell:
        "{RUN_SCRIPT} SLURM_ARRAY_TASK_ID={params.task} bash scripts/08_isoquant_discovery/02_BuildMinimap2Index.slurm > {log} 2>&1"


rule isoquant_genedb:
    """08 02_BuildMinimap2Index.slurm task 3: GENCODE v38 as an IsoQuant gene database."""
    input:
        GENCODE_GTF,
    output:
        db=GENEDB,
        done=f"{GENEDB}.done",
    log:
        f"{LOGS}/isoquant_genedb.log",
    shell:
        "{RUN_SCRIPT} SLURM_ARRAY_TASK_ID=3 bash scripts/08_isoquant_discovery/02_BuildMinimap2Index.slurm > {log} 2>&1"


rule junction_bed:
    """08 01_PrepareInputs.gtf_to_bed12: GENCODE transcripts as BED12 for minimap2 --junc-bed."""
    input:
        GENCODE_GTF,
    output:
        JUNC_BED,
    log:
        f"{LOGS}/junction_bed.log",
    conda:
        conda_env("python")
    shell:
        "python {WF_SCRIPTS}/junction_bed.py {input} {output} > {log} 2>&1"
