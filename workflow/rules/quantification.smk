# Step 09 input: Oarfish 0.10.3 quantification of every donor's FLNC reads against the curated
# candidate transcriptome (07 step 08), on its sex-matched index (XX: no chrY transcripts; XY: all),
# with the commands of 07 11b_OarfishIndex.slurm / 11c_OarfishPilot.slurm; then transcript- and
# gene-level count matrices. DTE/DTU (scripts/09_*) stay stand-alone R.

QCFG = config["quantification"]
QCAND = QCFG["candidate"]
OIDX = f"{R09}/00_oarfish_index"
OQUANT = f"{R09}/01_oarfish_quant/{QCAND}"
OMAT = f"{R09}/02_count_matrices"


def oarfish_set(s):
    return SXC[xc(s)]["oarfish_index_set"]


rule oarfish_index:
    """07 11b_OarfishIndex.slurm: Oarfish index of one candidate FASTA (index set XX or XY)."""
    input:
        fa=cand_file(QCAND, "{iset}.transcripts.fa.gz"),
    output:
        index=f"{OIDX}/{QCAND}.{{iset}}.oarfish_index",
        done=f"{OIDX}/{QCAND}.{{iset}}.oarfish_index.done",
    wildcard_constraints:
        iset="XX|XY",
    params:
        scratch=f"{SCRATCH}/cwow09_oarfidx_{{iset}}",
    log:
        f"{LOGS}/09_quant/oarfish_index_{{iset}}.log",
    conda:
        conda_env("oarfish")
    shell:
        """
        exec > {log} 2>&1
        SCR={params.scratch}_$$; mkdir -p $SCR; trap 'rm -rf $SCR' EXIT
        PLAIN=$SCR/$(basename {input.fa} .gz)
        zcat -f {input.fa} > $PLAIN
        N_FA=$(grep -c '^>' $PLAIN)
        python {STEP07}/run_timed.py {output.index}.build_stats.json -- \
          oarfish --only-index --annotated $PLAIN --index-out {output.index} \
          --seq-tech pac-bio-hifi --threads {threads}
        N_IDX=$(grep -h "index contains" {log} | tail -1 | grep -o '[0-9,]* sequences' | tr -d ', sequences' || true)
        if [[ -n $N_IDX && $N_IDX != "$N_FA" ]]; then echo "Index holds $N_IDX sequences but the FASTA has $N_FA" >&2; exit 1; fi
        echo -e "fasta\\t{input.fa}\\nrecords\\t$N_FA\\nindex_sequences\\t${{N_IDX:-not_logged}}" > {output.index}.input.tsv
        oarfish --version > {output.index}.oarfish_version.txt
        touch {output.done}
        """


rule oarfish_quant:
    """07 11c_OarfishPilot.slurm: one donor's SMRT-cell uBAMs (samtools cat) -> Oarfish on its
    sex-matched index."""
    input:
        reads=lambda w: [ancient(b) for b in CELLS[w.sample]],
        index=lambda w: f"{OIDX}/{QCAND}.{oarfish_set(w.sample)}.oarfish_index",
        done=lambda w: f"{OIDX}/{QCAND}.{oarfish_set(w.sample)}.oarfish_index.done",
    output:
        quant=f"{OQUANT}/{{sample}}/{{sample}}.{QCAND}.quant",
        meta=f"{OQUANT}/{{sample}}/{{sample}}.{QCAND}.meta_info.json",
        stats=f"{OQUANT}/{{sample}}/{{sample}}.{QCAND}.task_stats.json",
        done=f"{OQUANT}/{{sample}}/{{sample}}.{QCAND}.done",
    params:
        args=QCFG["oarfish_args"],
        prefix=f"{OQUANT}/{{sample}}/{{sample}}.{QCAND}",
        sex=lambda w: S.loc[w.sample, "sex"],
        iset=lambda w: oarfish_set(w.sample),
        scratch=f"{SCRATCH}/cwow09_oarfish_{{sample}}",
    log:
        f"{LOGS}/09_quant/oarfish_quant/{{sample}}.log",
    conda:
        conda_env("oarfish")
    shell:
        """
        exec > {log} 2>&1
        SCR={params.scratch}_$$; mkdir -p $SCR; trap 'rm -rf $SCR' EXIT
        IN=$SCR/{wildcards.sample}.reads.bam
        samtools cat -o $IN {input.reads}
        N_READS=$(samtools view -c -@ 4 $IN)
        python {STEP07}/run_timed.py {params.prefix}.run_stats.json -- \
          oarfish --reads $IN --index {input.index} {params.args} --threads {threads} --output {params.prefix}
        python - {params.prefix} $N_READS {wildcards.sample} {params.sex} {QCAND} {params.iset} "$(oarfish --version)" <<'PY'
import json, os, sys
pre, n, s, sex, ref, iset, ver = sys.argv[1:]
st = json.load(open(pre + ".run_stats.json"))
st.update(sample_id=s, sex=sex, reference=ref, index_set=iset, input_reads=int(n), oarfish_version=ver,
          slurm_job=os.environ.get("SLURM_JOB_ID"))
mi = json.load(open(pre + ".meta_info.json"))
st["oarfish_meta_info"] = {{k: v for k, v in mi.items() if isinstance(v, (int, float, str)) or k.endswith("stats")}}
json.dump(st, open(pre + ".task_stats.json", "w"), indent=2)
PY
        test -s {output.quant}
        touch {output.done}
        """


localrules: oarfish_manifest


rule oarfish_manifest:
    """Every included donor's quant, with the index set it was quantified on."""
    input:
        [f"{OQUANT}/{s}/{s}.{QCAND}.done" for s in SAMPLES],
    output:
        f"{OMAT}/{QCAND}.quant_manifest.tsv",
    run:
        pd.DataFrame({"sample_id": SAMPLES, "sex_chromosomes": [xc(s) for s in SAMPLES],
                      "index_set": [oarfish_set(s) for s in SAMPLES],
                      "quant": [f"{OQUANT}/{s}/{s}.{QCAND}.quant" for s in SAMPLES]}
                     ).to_csv(output[0], sep="\t", index=False)


rule count_matrices:
    """Transcript- and gene-level matrices of Oarfish estimated reads (all included donors)."""
    input:
        manifest=f"{OMAT}/{QCAND}.quant_manifest.tsv",
        t2g=cand_file(QCAND, "transcript_to_gene.tsv.gz"),
    output:
        transcripts=f"{OMAT}/{QCAND}.oarfish_transcript_counts.tsv.gz",
        genes=f"{OMAT}/{QCAND}.oarfish_gene_counts.tsv.gz",
        summary=f"{OMAT}/{QCAND}.count_matrices.summary.json",
    log:
        f"{LOGS}/09_quant/count_matrices.log",
    conda:
        conda_env("python")
    shell:
        """
        python {WF_SCRIPTS}/oarfish_matrices.py --manifest {input.manifest} --t2g {input.t2g} \
          --out-transcripts {output.transcripts} --out-genes {output.genes} --out-summary {output.summary} > {log} 2>&1
        """
