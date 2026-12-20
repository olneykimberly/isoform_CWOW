#!/usr/bin/env python3
"""CWOW 08 step 01: inputs for the IsoQuant arm (light; seconds to minutes).

For a read set (pilot = the 12 Oarfish pilot donors from 07 step 10; cohort = all 276
donors) this writes, in --outdir:

  samples_<set>.tsv   task_id, sample_id, sex, genome (XX/XY), genome_fasta, mmi, reads
                      (delivered FLNC hifi.u.bam, comma-separated; same files as Oarfish),
                      short_read_bam (sorted STAR BAM of the same donor), aligned_bam
  chunks_<set>.tsv    chunk_id, n_bp, chromosomes: --process_only_chr lists, balanced by
                      chromosome length (chrM and unplaced contigs ride with the smallest chunk)
  <set>.isoquant.yaml IsoQuant dataset file: ONE experiment named <set> with one aligned BAM
                      per donor (labels = sample_id) and, unless --no-short-reads, every
                      donor's STAR BAM under "illumina bam" (splice-site correction only)

and, once, --junc-bed: GENCODE transcripts as BED12 for minimap2 --junc-bed (what IsoQuant
would generate itself with paftools gff2bed).

Checks: sex agrees between metadata, pilot table and the short-read junction manifest; every
read file, STAR BAM and .bai exists; the sex-matched genome and REF_FASTA have identical
contig names and lengths (IsoQuant reads REF_FASTA, the BAMs were made on XX / XY).
"""
import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "07_reference_curation"))
from curation_lib import atomic_df, run_info, setup_logging, write_json  # noqa: E402


def fai(path):
    t = pd.read_csv(str(path) + ".fai", sep="\t", header=None, usecols=[0, 1], names=["chrom", "length"])
    return list(zip(t.chrom, t.length))


def gtf_to_bed12(gtf, out, log):
    tx = {}
    with open(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            i = f[8].index('transcript_id "') + 15
            t = f[8][i:f[8].index('"', i)]
            rec = tx.setdefault(t, [f[0], f[6], []])
            rec[2].append((int(f[3]) - 1, int(f[4])))
    tmp = Path(str(out) + ".tmp")
    with open(tmp, "w") as fo:
        for t, (c, s, ex) in tx.items():
            ex.sort()
            a, b = ex[0][0], ex[-1][1]
            fo.write("\t".join(map(str, [c, a, b, t, 0, s, a, b, 0, len(ex),
                                          ",".join(str(e - x) for x, e in ex) + ",",
                                          ",".join(str(x - a) for x, _ in ex) + ","])) + "\n")
    tmp.replace(out)
    log.info("Junction BED12: %s transcripts -> %s", f"{len(tx):,}", out)


def chunks(contigs, n):
    main = [c for c in contigs if c[0].startswith("chr") and "_" not in c[0] and c[0] != "chrM"]
    other = [c for c in contigs if c not in main]
    bins = [[0, []] for _ in range(max(1, n))]
    for name, ln in sorted(main, key=lambda x: -x[1]):        # greedy longest-first
        b = min(bins, key=lambda x: x[0]); b[0] += ln; b[1].append(name)
    b = min(bins, key=lambda x: x[0])
    for name, ln in other:
        b[0] += ln; b[1].append(name)
    order = {c: i for i, (c, _) in enumerate(contigs)}
    return [(i + 1, tot, sorted(names, key=order.get)) for i, (tot, names) in enumerate(bins) if names]


def yaml_text(name, bams, labels, short):
    q = lambda xs: ",\n".join(f'      "{x}"' for x in xs)  # noqa: E731
    parts = ['[\n  data format: "bam",\n  {', f'    name: "{name}",',
             f"    long read files: [\n{q(bams)}\n    ],", f"    labels: [\n{q(labels)}\n    ]"]
    if short:
        parts[-1] += ","
        parts.append(f"    illumina bam: [\n{q(short)}\n    ]")
    parts.append("  }\n]")
    return "\n".join(parts) + "\n"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--set", required=True, choices=["pilot", "cohort"])
    p.add_argument("--metadata", required=True)
    p.add_argument("--pilot-donors", required=True)
    p.add_argument("--json-dir", required=True)
    p.add_argument("--donor-sj-files", required=True, help="07/00b manifest (sample_id, sex, sj_file, star_genome)")
    p.add_argument("--star-bam-dir", required=True)
    p.add_argument("--star-bam-pattern", required=True)
    p.add_argument("--xx-fasta", required=True)
    p.add_argument("--xy-fasta", required=True)
    p.add_argument("--mmi-xx", required=True)
    p.add_argument("--mmi-xy", required=True)
    p.add_argument("--ref-fasta", required=True)
    p.add_argument("--gencode-gtf", required=True)
    p.add_argument("--junc-bed", required=True)
    p.add_argument("--aln-dir", required=True)
    p.add_argument("--n-chunks", type=int, required=True)
    p.add_argument("--expected-cohort", type=int, default=276)
    p.add_argument("--no-short-reads", action="store_true")
    p.add_argument("--short-read-manifest", default="",
                   help="01 donor_STAR_bams_XYv2.tsv (sample_id, star_bam, genome); overrides --star-bam-dir/pattern")
    p.add_argument("--outdir", required=True, type=Path)
    a = p.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    log = setup_logging("isoquant_prepare", a.outdir / f"01_PrepareInputs.{a.set}.log")

    meta = pd.read_csv(a.metadata, sep="\t", dtype=str)
    meta["sex"] = meta.sex.str.title()
    if a.set == "pilot":
        ids = pd.read_csv(a.pilot_donors, sep="\t", dtype=str).sample_id.tolist()
    else:
        ids = meta.sample_id.tolist()
        if len(ids) != a.expected_cohort:
            raise ValueError(f"Metadata has {len(ids)} donors, expected {a.expected_cohort}")
    if len(set(ids)) != len(ids):
        raise ValueError("Duplicate sample_id")
    sex = meta.set_index("sample_id").sex.reindex(ids)
    if sex.isna().any() or not sex.isin(["Female", "Male"]).all():
        raise ValueError(f"Sex missing for {sex[sex.isna()].index.tolist()[:5]}")

    sj = pd.read_csv(a.donor_sj_files, sep="\t", dtype=str).set_index("sample_id")
    man = pd.read_csv(a.short_read_manifest, sep="\t", dtype=str).set_index("sample_id") if a.short_read_manifest else None
    if man is not None:
        log.info("short-read BAMs from %s (%s)", a.short_read_manifest, man.genome.value_counts().to_dict())
    rows = []
    for i, s in enumerate(ids, 1):
        g = "XX" if sex[s] == "Female" else "XY"
        project = s.split("-")[0]
        j = json.loads((Path(a.json_dir) / f"{project}.json").read_text())
        reads = [f["path"] for f in j["dataFiles"] if f.get("glType", "RNA") == "RNA"]
        if not reads or not all(Path(x).is_file() for x in reads):
            raise FileNotFoundError(f"{s}: long-read files missing: {reads}")
        if s not in sj.index:
            raise ValueError(f"{s}: not in {a.donor_sj_files}")
        r = sj.loc[s]
        if r.sex.title() != sex[s] or r.star_genome != g:
            raise ValueError(f"{s}: sex/genome disagree (metadata {sex[s]}, SJ manifest {r.sex}/{r.star_genome})")
        sid = Path(r.sj_file).name.split("_STAR_")[0]
        if man is None:
            sbam = Path(a.star_bam_dir) / a.star_bam_pattern.format(id=sid, genome=g)
        else:
            if s not in man.index or not man.loc[s, "genome"].startswith(g):
                raise ValueError(f"{s}: missing from the short-read manifest or wrong genome")
            sbam = Path(man.loc[s, "star_bam"])
        if not (sbam.is_file() and Path(str(sbam) + ".bai").is_file()):
            raise FileNotFoundError(f"{s}: STAR BAM or index missing: {sbam}")
        rows.append({"task_id": i, "sample_id": s, "sex": sex[s], "genome": g,
                     "genome_fasta": a.xx_fasta if g == "XX" else a.xy_fasta,
                     "mmi": a.mmi_xx if g == "XX" else a.mmi_xy,
                     "reads": ",".join(reads), "short_read_bam": str(sbam),
                     "aligned_bam": str(Path(a.aln_dir) / s / f"{s}.{g}.genome.bam")})
    t = pd.DataFrame(rows)
    atomic_df(t, a.outdir / f"samples_{a.set}.tsv")
    log.info("%s: %d donors (%s)", a.set, len(t), t.sex.value_counts().to_dict())

    ref = fai(a.ref_fasta)
    for gname, fa in (("XX", a.xx_fasta), ("XY", a.xy_fasta)):
        if fai(fa) != ref:
            raise ValueError(f"{gname} genome contigs differ from REF_FASTA: {fa}")
    ch = chunks(ref, a.n_chunks)
    atomic_df(pd.DataFrame([{"chunk_id": i, "n_bp": n, "chromosomes": " ".join(c)} for i, n, c in ch]),
              a.outdir / f"chunks_{a.set}.tsv")
    log.info("%d chromosome chunk(s); largest %s bp", len(ch), f"{max(n for _, n, _ in ch):,}")

    short = [] if a.no_short_reads else t.short_read_bam.tolist()
    (a.outdir / f"{a.set}.isoquant.yaml").write_text(yaml_text(a.set, t.aligned_bam.tolist(), t.sample_id.tolist(), short))

    if not Path(a.junc_bed).is_file():
        Path(a.junc_bed).parent.mkdir(parents=True, exist_ok=True)
        gtf_to_bed12(a.gencode_gtf, a.junc_bed, log)
    write_json(a.outdir / f"01_PrepareInputs.{a.set}.json",
               run_info({"set": a.set, "donors": len(t), "sex": t.sex.value_counts().to_dict(),
                         "chunks": len(ch), "short_reads": not a.no_short_reads,
                         "short_read_manifest": a.short_read_manifest or None}))


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        setup_logging("isoquant_prepare").exception("Failed: %s", e)
        sys.exit(1)
