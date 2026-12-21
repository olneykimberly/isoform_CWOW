# Step 08: IsoQuant 4.2.0, the independent second discovery arm that cross-validates the
# catalog's novel isoforms (scripts/08_isoquant_discovery, cohort set). Per-donor genome
# alignments are shared between builds (results/08_isoquant_discovery/01_genome_alignments);
# their genome is checked from align_stats.json before IsoQuant reads them.

STEP08 = "scripts/08_isoquant_discovery"
IQ = config["isoquant"]
IQ_SET = "cohort"
IQ_SAMPLES_DIR = f"{R08}/00_samples"
IQ_RUN_DIR = f"{R08}/02_isoquant/{IQ_SET}"
IQ_COMB = f"{R08}/03_combined/{IQ_SET}"
IQ_QC = f"{R08}/04_novel_qc/{IQ_SET}"
IQ_CMP = f"{R08}/05_catalog_comparison/{IQ_SET}"
IQ_LABEL = f"isoquant_{IQ_SET}"
CHUNKS = list(range(1, IQ["n_chunks"] + 1))


def iq_bam(s):
    return f"{IQ_ALN}/{s}/{s}.{xc(s)}.genome.bam"


def _align_input(w):
    if w.xc != xc(w.sample):
        raise WorkflowError(f"{w.sample} is {xc(w.sample)}; refusing an alignment to the {w.xc} genome")
    return {"reads": [ancient(b) for b in CELLS[w.sample]], "mmi": minimap2_index(w.sample),
            "junc": JUNC_BED}


rule isoquant_align:
    """08 03_AlignDonor.slurm: FLNC reads -> minimap2 (IsoQuant settings, GENCODE junctions) to the
    donor's sex-matched genome; sorted, indexed; primary + unmapped must equal the input reads."""
    input:
        unpack(_align_input),
    output:
        bam=f"{IQ_ALN}/{{sample}}/{{sample}}.{{xc}}.genome.bam",
        bai=f"{IQ_ALN}/{{sample}}/{{sample}}.{{xc}}.genome.bam.bai",
        stats=f"{IQ_ALN}/{{sample}}/{{sample}}.{{xc}}.genome.bam.align_stats.json",
        done=f"{IQ_ALN}/{{sample}}/{{sample}}.{{xc}}.genome.bam.done",
    wildcard_constraints:
        xc="XX|XY",
    params:
        args=IQ["mm2_map_args"],
        sex=lambda w: S.loc[w.sample, "sex"],
        fasta=lambda w: genome_fasta(w.sample),
        scratch=f"{SCRATCH}/cwow08_aln_{{sample}}",
    log:
        f"{LOGS}/08_isoquant/align/{{sample}}.{{xc}}.log",
    conda:
        conda_env("isoquant")
    shell:
        """
        exec > {log} 2>&1
        SCR={params.scratch}_$$; mkdir -p $SCR; trap 'rm -rf $SCR' EXIT
        N_IN=0
        for f in {input.reads}; do N_IN=$((N_IN + $(samtools view -c -@ 4 "$f"))); done
        python {STEP07}/run_timed.py {output.stats} -- bash -c "
          set -euo pipefail
          for f in {input.reads}; do samtools fastq -@ 2 \\"\\$f\\"; done \
          | minimap2 -t {threads} {params.args} --junc-bed '{input.junc}' \
              -R '@RG\\tID:{wildcards.sample}\\tSM:{wildcards.sample}' '{input.mmi}' - \
          | samtools sort -@ 4 -m 2G -T '$SCR/sort' -o '$SCR/out.bam' -"
        samtools index -@ 4 $SCR/out.bam
        samtools flagstat -@ 4 -O tsv $SCR/out.bam > $SCR/out.flagstat.tsv
        N_PRIM=$(samtools view -c -@ 4 -F 0x904 $SCR/out.bam)
        N_UNM=$(samtools view -c -@ 4 -f 0x4 $SCR/out.bam)
        [[ $((N_PRIM + N_UNM)) -eq $N_IN ]] || {{ echo "Read count mismatch: input $N_IN, primary $N_PRIM + unmapped $N_UNM" >&2; exit 1; }}
        mv $SCR/out.bam {output.bam}; mv $SCR/out.bam.bai {output.bai}; mv $SCR/out.flagstat.tsv {output.bam}.flagstat.tsv
        python - {output.bam} {wildcards.sample} {params.sex} {wildcards.xc} {params.fasta} $N_IN $N_PRIM $N_UNM "$(minimap2 --version)" <<'PY'
import json, sys
bam, s, sex, g, fa, n, p, u, mm = sys.argv[1:]
st = json.load(open(bam + ".align_stats.json"))
st.update(sample_id=s, sex=sex, genome=g, genome_fasta=fa, input_reads=int(n), primary_mapped=int(p),
          unmapped=int(u), mapping_rate=round(int(p) / int(n), 4), minimap2=mm)
json.dump(st, open(bam + ".align_stats.json", "w"), indent=2)
PY
        touch {output.done}
        """


localrules: isoquant_alignment_check


rule isoquant_alignment_check:
    """Every donor's genome BAM was made from its sex-matched genome (align_stats.json genome_fasta)."""
    input:
        stats=[f"{iq_bam(s)}.align_stats.json" for s in SAMPLES],
        done=[f"{iq_bam(s)}.done" for s in SAMPLES],
    output:
        f"{IQ_SAMPLES_DIR}/alignment_check.tsv",
    run:
        import json
        rows = []
        for s, f in zip(SAMPLES, input.stats):
            st = json.load(open(f))
            rows.append({"sample_id": s, "genome_fasta": st.get("genome_fasta"), "expected": genome_fasta(s),
                         "input_reads": st.get("input_reads"), "mapping_rate": st.get("mapping_rate")})
        t = pd.DataFrame(rows)
        bad = t[t.genome_fasta != t.expected]
        if len(bad):
            raise WorkflowError(f"{len(bad)} IsoQuant alignments were made with another genome, e.g. "
                                f"{bad.sample_id.tolist()[:3]}; delete them (and their .done) to realign")
        t.to_csv(output[0], sep="\t", index=False)


rule isoquant_prepare:
    """08 01_PrepareInputs.py --set cohort: donor table, chromosome chunks, IsoQuant dataset YAML."""
    input:
        meta=DONOR_META,
        donor_sj=DONOR_SJ_FILES,
        short_reads=f"{R01}/donor_STAR_bams.tsv",
        aln_check=f"{IQ_SAMPLES_DIR}/alignment_check.tsv",
        xx=SXC_FASTA["XX"],
        xy=SXC_FASTA["XY"],
        mmi_xx=SXC["XX"]["minimap2_index"],
        mmi_xy=SXC["XY"]["minimap2_index"],
        ref=PRIMARY_FASTA,
        junc=JUNC_BED,
    output:
        samples=f"{IQ_SAMPLES_DIR}/samples_{IQ_SET}.tsv",
        chunks=f"{IQ_SAMPLES_DIR}/chunks_{IQ_SET}.tsv",
        yaml=f"{IQ_SAMPLES_DIR}/{IQ_SET}.isoquant.yaml",
    params:
        n_chunks=IQ["n_chunks"],
        n=N_SAMPLES,
        no_sr="" if IQ["use_short_reads"] else "--no-short-reads",
        json_dir=DISC["grandcanyon_jsons"],
    log:
        f"{LOGS}/08_isoquant/prepare.log",
    conda:
        conda_env("python")
    shell:
        """
        python {STEP08}/01_PrepareInputs.py --set {IQ_SET} --metadata {input.meta} --pilot-donors {input.meta} \
          --json-dir {params.json_dir} --donor-sj-files {input.donor_sj} --star-bam-dir unused \
          --star-bam-pattern unused --short-read-manifest {input.short_reads} --xx-fasta {input.xx} \
          --xy-fasta {input.xy} --mmi-xx {input.mmi_xx} --mmi-xy {input.mmi_xy} --ref-fasta {input.ref} \
          --gencode-gtf {GENCODE_GTF} --junc-bed {input.junc} --aln-dir $PWD/{IQ_ALN} --n-chunks {params.n_chunks} \
          --expected-cohort {params.n} {params.no_sr} --outdir {IQ_SAMPLES_DIR} > {log} 2>&1
        """


rule isoquant_chunk:
    """08 04_RunIsoQuant.slurm: IsoQuant on one chromosome chunk (all donors = one experiment).
    An unfinished chunk is continued with --resume when the job is run again."""
    input:
        yaml=f"{IQ_SAMPLES_DIR}/{IQ_SET}.isoquant.yaml",
        samples=f"{IQ_SAMPLES_DIR}/samples_{IQ_SET}.tsv",
        chunks=f"{IQ_SAMPLES_DIR}/chunks_{IQ_SET}.tsv",
        ref=PRIMARY_FASTA,
        genedb=GENEDB,
    output:
        f"{IQ_RUN_DIR}/chunk_{{chunk}}/.done",
    params:
        args=IQ["args"],
        out=f"{IQ_RUN_DIR}/chunk_{{chunk}}",
    log:
        f"{LOGS}/08_isoquant/chunk_{{chunk}}.log",
    conda:
        conda_env("isoquant")
    shell:
        """
        exec > {log} 2>&1
        IQ_BIN=$(command -v isoquant || command -v isoquant.py)
        OUT={params.out}
        N_CHUNKS=$(($(wc -l < {input.chunks}) - 1))
        CHROMS=$(awk -F'\\t' -v i={wildcards.chunk} 'NR>1 && $1==i{{print $3}}' {input.chunks})
        [[ -n $CHROMS ]] || {{ echo "No chunk {wildcards.chunk} in {input.chunks}" >&2; exit 1; }}
        CHR_OPT=(); [[ $N_CHUNKS -gt 1 ]] && read -r -a CHR_OPT <<< "--process_only_chr $CHROMS"
        if [[ -n $(ls -A $OUT 2>/dev/null) ]]; then
          CMD=($IQ_BIN --resume -o $OUT -t {threads})
        else
          CMD=($IQ_BIN --yaml {input.yaml} --reference {input.ref} --genedb {input.genedb} \
               {params.args} "${{CHR_OPT[@]}}" -t {threads} -o $OUT)
        fi
        printf '%q ' "${{CMD[@]}}" > $OUT.command.txt
        python {STEP07}/run_timed.py $OUT.run_stats.json -- "${{CMD[@]}}"
        test -s $OUT/{IQ_SET}/{IQ_SET}.transcript_models.gtf
        $IQ_BIN --version > $OUT/isoquant_version.txt 2>&1 || true
        touch {output}
        """


rule isoquant_combine:
    """08 05_CombineChunks.py: one GTF / count table / audit of all chunks; novel models."""
    input:
        done=expand(f"{IQ_RUN_DIR}/chunk_{{chunk}}/.done", chunk=CHUNKS),
        chunks=f"{IQ_SAMPLES_DIR}/chunks_{IQ_SET}.tsv",
        samples=f"{IQ_SAMPLES_DIR}/samples_{IQ_SET}.tsv",
    output:
        gtf=f"{IQ_COMB}/isoquant.{IQ_SET}.transcript_models.gtf.gz",
        novel=f"{IQ_COMB}/isoquant.{IQ_SET}.novel.gtf",
        ids=f"{IQ_COMB}/isoquant.{IQ_SET}.novel.transcript_ids.txt",
        audit=f"{IQ_COMB}/isoquant.{IQ_SET}.audit.tsv.gz",
        summary=f"{IQ_COMB}/isoquant.{IQ_SET}.summary.json",
        done=f"{IQ_COMB}/.done",
    log:
        f"{LOGS}/08_isoquant/combine.log",
    conda:
        conda_env("python")
    shell:
        """
        python {STEP08}/05_CombineChunks.py --set {IQ_SET} --run-dir {IQ_RUN_DIR} --chunks {input.chunks} \
          --samples {input.samples} --gencode-gtf {GENCODE_GTF} --outdir {IQ_COMB} > {log} 2>&1
        touch {output.done}
        """


rule isoquant_novel_sqanti3:
    """08 06_NovelQC.slurm (part 1): SQANTI3 6.0.1 of the novel IsoQuant models, same evidence as 07."""
    input:
        gtf=f"{IQ_COMB}/isoquant.{IQ_SET}.novel.gtf",
        ids=f"{IQ_COMB}/isoquant.{IQ_SET}.novel.transcript_ids.txt",
        fasta=PRIMARY_FASTA,
        reftss=REFTSS,
        motifs=POLYA_MOTIFS,
        polyasite=POLYASITE_BED,
        sj=COMBINED_SJ,
    output:
        classification=f"{IQ_QC}/sqanti3/{IQ_LABEL}_classification.txt",
        junctions=f"{IQ_QC}/sqanti3/{IQ_LABEL}_junctions.txt",
        done=f"{IQ_QC}/sqanti3/.done",
    log:
        f"{LOGS}/08_isoquant/novel_sqanti3.log",
    conda:
        conda_env("sqanti3")
    shell:
        """
        exec > {log} 2>&1
        python {STEP07}/run_timed.py {IQ_QC}/sqanti3/run_stats.json -- \
          python {SQ3_SRC}/sqanti3_qc.py --isoforms {input.gtf} --refGTF {GENCODE_GTF} --refFasta {input.fasta} \
            --CAGE_peak {input.reftss} --polyA_motif_list {input.motifs} --polyA_peak {input.polyasite} \
            --coverage {input.sj} --sites ATAC,GCAG,GTAG --window 20 \
            --cpus {threads} --chunks {threads} --report skip -o {IQ_LABEL} -d {IQ_QC}/sqanti3
        test -s {output.classification}
        touch {output.done}
        """


rule isoquant_novel_filter:
    """08 06_NovelQC.slurm (part 2): the 07 structural filter (rules v1.1) on the novel models."""
    input:
        classification=f"{IQ_QC}/sqanti3/{IQ_LABEL}_classification.txt",
        junctions=f"{IQ_QC}/sqanti3/{IQ_LABEL}_junctions.txt",
        sj_support=SJ_SUPPORT,
        audit=f"{IQ_COMB}/isoquant.{IQ_SET}.audit.tsv.gz",
        ids=f"{IQ_COMB}/isoquant.{IQ_SET}.novel.transcript_ids.txt",
        gtf=f"{IQ_COMB}/isoquant.{IQ_SET}.novel.gtf",
        rules=CCFG["filter_rules"],
    output:
        decisions=f"{IQ_QC}/structural_filter/{IQ_LABEL}.structural_decisions.tsv.gz",
        done=f"{IQ_QC}/.done",
    log:
        f"{LOGS}/08_isoquant/novel_filter.log",
    conda:
        conda_env("python")
    shell:
        """
        python {STEP07}/07_StructuralFilter.py --classification {input.classification} \
          --junctions {input.junctions} --sj-support {input.sj_support} --audit {input.audit} \
          --input-ids {input.ids} --gtf {input.gtf} --rules {input.rules} --label {IQ_LABEL} \
          --outdir {IQ_QC}/structural_filter --overwrite > {log} 2>&1
        touch {output.done}
        """


rule isoquant_compare:
    """08 07_CompareToCatalog.py: IsoQuant models vs the curated candidate and the IsoMatch merge."""
    input:
        gtf=f"{IQ_COMB}/isoquant.{IQ_SET}.transcript_models.gtf.gz",
        audit=f"{IQ_COMB}/isoquant.{IQ_SET}.audit.tsv.gz",
        decisions=f"{IQ_QC}/structural_filter/{IQ_LABEL}.structural_decisions.tsv.gz",
        cat_gtf=cand_file(IQ["compare_candidate"], "gtf.gz"),
        cat_class=cand_file(IQ["compare_candidate"], "sqanti3_classification.tsv.gz"),
        inclusion=cand_file(IQ["compare_candidate"], "inclusion_table.tsv.gz"),
        cand_done=f"{CAND_DIR}/{IQ['compare_candidate']}/.done",
        merged=MERGED_GTF,
    output:
        summary=f"{IQ_CMP}/isoquant.{IQ_SET}.summary.json",
        done=f"{IQ_CMP}/.done",
    log:
        f"{LOGS}/08_isoquant/compare.log",
    conda:
        conda_env("python")
    shell:
        """
        python {STEP08}/07_CompareToCatalog.py --set {IQ_SET} --isoquant-gtf {input.gtf} --audit {input.audit} \
          --decisions {input.decisions} --catalog-gtf {input.cat_gtf} --catalog-classification {input.cat_class} \
          --inclusion {input.inclusion} --merged-gtf {input.merged} --gencode-gtf {GENCODE_GTF} \
          --outdir {IQ_CMP} > {log} 2>&1
        touch {output.done}
        """
