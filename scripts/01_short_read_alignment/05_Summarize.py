#!/usr/bin/env python3
"""CWOW step 01 / 05: summarize the short-read alignment and write the STAR BAM manifest for 07 / 08 (light).

Per donor (from 04): trimmed pairs, STAR mapping statistics (Log.final.out), uniquely mapped reads
in chrX / chrY regions (PARs, distal chrY), and STAR gene counts (ReadsPerGene, unstranded column)
for distal chrY genes and their X partners, plus intact X-Y pairs as controls.

Outputs (--outdir):
  realign_summary.tsv            one row per aligned donor
  gene_counts.tsv                long format: donor, gene, group, count
  --manifest (donor_STAR_bams.tsv)
                                 ALL donors in --donor-sj-files: sample_id, sex, genome, star_bam, sj_file
                                 (donors aligned by 04: new files; others: original starAligned_SCC BAM)
                                 -> used by 08 (IsoQuant short-read correction) and 07 00b
  realign_summary.json
"""
import argparse
import json
import sys
from pathlib import Path

import pandas as pd

GENES_DISTAL_Y = ["KDM5D", "EIF1AY", "TXLNGY", "RPS4Y2", "OFD1P6Y", "BCORP1", "PRORY", "CDY1", "DAZ1", "RBMY1A1"]
GENES_X_PARTNER = ["KDM5C", "EIF1AX", "TXLNG", "RPS4X", "OFD1", "BCOR"]
GENES_CONTROL = ["DDX3Y", "DDX3X", "UTY", "KDM6A", "USP9Y", "USP9X", "ZFY", "ZFX", "NLGN4Y", "NLGN4X"]
STAR_FIELDS = {"Uniquely mapped reads %": "unique_pct", "% of reads mapped to multiple loci": "multi_pct",
               "% of reads unmapped: too short": "unmapped_too_short_pct", "% of reads unmapped: other": "unmapped_other_pct",
               "Number of splices: Total": "splices"}


def star_log(path):
    out = {}
    for line in open(path):
        if "|" in line:
            k, v = (x.strip() for x in line.split("|", 1))
            if k in STAR_FIELDS:
                out[STAR_FIELDS[k]] = float(v.rstrip("%"))
    return out


def gene_ids(gtf, names):
    want, res = set(names), {}
    with open(gtf) as fh:
        for line in fh:
            if "\tgene\t" not in line:
                continue
            a = line.split("\t")[8]
            n = a.split('gene_name "')[1].split('"')[0]
            if n in want:
                res[a.split('gene_id "')[1].split('"')[0]] = n
    return res


def reads_per_gene(path, ids):
    t = pd.read_csv(path, sep="\t", header=None, skiprows=4, usecols=[0, 1], names=["gene_id", "count"])
    t = t[t.gene_id.isin(ids)]
    return dict(zip(t.gene_id.map(ids), t["count"]))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--samples", required=True, help="samples_<set>.tsv (01)")
    p.add_argument("--donor-sj-files", required=True, help="07 donor_SJ_files.tsv (all 276)")
    p.add_argument("--old-star-dir", default=None, help="original STAR BAMs, for donors not aligned by 04 (XX)")
    p.add_argument("--manifest", required=True, type=Path, help="output manifest of all donors' STAR BAM / SJ files")
    p.add_argument("--gencode-gtf", required=True)
    p.add_argument("--allow-incomplete", action="store_true")
    p.add_argument("--outdir", required=True, type=Path)
    a = p.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    s = pd.read_csv(a.samples, sep="\t", dtype=str)
    done = s.final_bam.map(lambda b: Path(b + ".done").exists())
    if not done.all() and not a.allow_incomplete:
        sys.exit(f"{(~done).sum()} of {len(s)} donors not finished (04); use --allow-incomplete for a partial summary")
    s = s[done]
    ids = gene_ids(a.gencode_gtf, GENES_DISTAL_Y + GENES_X_PARTNER + GENES_CONTROL)

    rows, genes = [], []
    for r in s.itertuples():
        pre = r.prefix                                   # <new-star-dir>/<NPID>_STAR_<genome tag>
        st = json.loads(Path(f"{pre}.realign_stats.json").read_text())
        reg = pd.read_csv(f"{pre}.region_counts.tsv", sep="\t").set_index("region")["reads"]
        row = {"sample_id": r.sample_id, "npid": r.npid, "sex": r.sex, "sra_run": r.run,
               "genome": Path(pre).name.split("_STAR_")[-1], "trimmed_pairs": st["trimmed_pairs"],
               "wall_hours": round(st.get("wall_seconds", 0) / 3600, 2), "peak_rss_gb": st.get("peak_rss_gb")}
        row.update(star_log(f"{pre}.bamLog.final.out"))
        row.update({f"{k}_reads": int(v) for k, v in reg.items()})
        rows.append(row)
        gn = reads_per_gene(f"{pre}.bamReadsPerGene.out.tab", ids)
        for g in GENES_DISTAL_Y + GENES_X_PARTNER + GENES_CONTROL:
            grp = "distal_chrY" if g in GENES_DISTAL_Y else ("X_partner" if g in GENES_X_PARTNER else "control_pair")
            genes.append({"sample_id": r.sample_id, "gene": g, "group": grp, "count": gn.get(g)})
    summ = pd.DataFrame(rows)
    summ.to_csv(a.outdir / "realign_summary.tsv", sep="\t", index=False)
    gc = pd.DataFrame(genes, columns=["sample_id", "gene", "group", "count"])
    gc.to_csv(a.outdir / "gene_counts.tsv", sep="\t", index=False)

    sj = pd.read_csv(a.donor_sj_files, sep="\t", dtype=str)
    sj["npid"] = sj.sj_file.map(lambda f: Path(f).name.split("_STAR_")[0])
    sj["genome"] = sj.sj_file.map(lambda f: Path(f).name.split("_STAR_")[1].split(".")[0])
    aligned = s.set_index("sample_id")
    man = []
    for r in sj.itertuples():
        if r.sample_id in aligned.index:                 # aligned by 04 (sex-matched genome)
            x = aligned.loc[r.sample_id]
            man.append({"sample_id": r.sample_id, "sex": r.sex, "genome": Path(x.prefix).name.split("_STAR_")[-1],
                        "star_bam": x.final_bam, "sj_file": x.sj_file})
        else:                                            # original TGen run (XX donors)
            old = Path(a.old_star_dir) if a.old_star_dir else None
            man.append({"sample_id": r.sample_id, "sex": r.sex, "genome": r.genome,
                        "star_bam": str(old / f"{r.npid}_STAR_sort_mkdup_rdgrp_{r.genome}.bam") if old else "",
                        "sj_file": r.sj_file})
    man = pd.DataFrame(man)
    a.manifest.parent.mkdir(parents=True, exist_ok=True)
    man.to_csv(a.manifest, sep="\t", index=False)

    med = gc.astype({"count": float}).groupby(["group", "gene"])["count"].median().reset_index()
    out = {"donors_summarized": len(summ), "donors_expected": int(len(done)), "complete": bool(done.all()),
           "donors_realigned_in_manifest": int(man.sample_id.isin(aligned.index).sum()),
           "median_unique_pct": summ.unique_pct.median() if len(summ) else None,
           "median_chrY_distal_reads": summ.chrY_distal_reads.median() if len(summ) else None,
           "median_chrY_PAR1_reads": summ.chrY_PAR1_reads.median() if len(summ) else None,
           "median_gene_counts": med.to_dict(orient="records")}
    (a.outdir / "realign_summary.json").write_text(json.dumps(out, indent=2, default=float))
    print(json.dumps({k: v for k, v in out.items() if k != "median_gene_counts"}, indent=2, default=float))
    print(med.to_string(index=False))


if __name__ == "__main__":
    main()
