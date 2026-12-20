#!/usr/bin/env python3
"""CWOW step 01 / 05: summarize the short-read alignment and write the STAR BAM manifest for 07 / 08 (light).

Per donor (from 04): trimmed pairs vs the original run, STAR mapping statistics old vs new
(Log.final.out), uniquely mapped reads in chrY / PAR regions old vs new, and STAR gene counts
(ReadsPerGene, unstranded column) for chrY genes that the legacy XY genome hid and for their X
partners, plus intact X-Y pairs as controls. "old" values are empty when the original TGen run
is not available (no --old-star-dir in 01).

Outputs (--outdir):
  realign_summary.tsv            one row per aligned donor
  gene_counts_old_vs_new.tsv     long format: donor, gene, old, new
  --manifest (donor_STAR_bams_XYv2.tsv)
                                 ALL donors in --donor-sj-files: sample_id, sex, genome, star_bam, sj_file
                                 (donors aligned by 04: new files; others: original starAligned_SCC files)
                                 -> used by 08 (IsoQuant short-read correction) and, in the
                                 planned re-run, by 07 00b to rebuild the cohort junction table
  realign_summary.json
"""
import argparse
import json
import sys
from pathlib import Path

import pandas as pd

GENES_HIDDEN = ["KDM5D", "EIF1AY", "TXLNGY", "RPS4Y2", "OFD1P6Y", "BCORP1", "PRORY", "CDY1", "DAZ1", "RBMY1A1"]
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
    p.add_argument("--old-star-dir", default=None, help="original STAR outputs, for donors not aligned by 04")
    p.add_argument("--manifest", required=True, type=Path, help="output manifest of all donors' STAR BAM / SJ files")
    p.add_argument("--new-star-dir", required=True)
    p.add_argument("--gencode-gtf", required=True)
    p.add_argument("--allow-incomplete", action="store_true")
    p.add_argument("--outdir", required=True, type=Path)
    a = p.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    s = pd.read_csv(a.samples, sep="\t", dtype=str)
    new = Path(a.new_star_dir)
    done = s.final_bam.map(lambda b: Path(b + ".done").exists())
    if not done.all() and not a.allow_incomplete:
        sys.exit(f"{(~done).sum()} of {len(s)} donors not finished (04); use --allow-incomplete for a partial summary")
    s = s[done]
    ids = gene_ids(a.gencode_gtf, GENES_HIDDEN + GENES_X_PARTNER + GENES_CONTROL)

    has = lambda x: isinstance(x, str) and x != ""
    rows, genes = [], []
    for r in s.itertuples():
        pre = r.prefix                                   # <new-star-dir>/<NPID>_STAR_<genome tag>
        st = json.loads(Path(f"{pre}.realign_stats.json").read_text())
        old_log = star_log(r.old_log_final) if has(r.old_log_final) else {}
        new_log = star_log(f"{pre}.bamLog.final.out")
        reg = pd.read_csv(f"{pre}.region_counts.tsv", sep="\t", dtype=str).set_index("region")
        num = lambda v: int(v) if has(v) and v != "NA" else None
        row = {"sample_id": r.sample_id, "npid": r.npid, "sex": r.sex, "sra_run": r.run,
               "genome": Path(pre).name.split("_STAR_")[-1],
               "trimmed_pairs": st["trimmed_pairs"], "original_pairs": st["original_star_input_pairs"],
               "trim_matches_original": st["trim_matches_original"],
               "wall_hours": round(st.get("wall_seconds", 0) / 3600, 2), "peak_rss_gb": st.get("peak_rss_gb")}
        for k in STAR_FIELDS.values():
            row[f"{k}_old"], row[f"{k}_new"] = old_log.get(k), new_log.get(k)
        for reg_name in reg.index:
            row[f"{reg_name}_old"], row[f"{reg_name}_new"] = num(reg.loc[reg_name, "old"]), num(reg.loc[reg_name, "new"])
        rows.append(row)
        go = reads_per_gene(r.old_reads_per_gene, ids) if has(r.old_reads_per_gene) else {}
        gn = reads_per_gene(f"{pre}.bamReadsPerGene.out.tab", ids)
        for g in GENES_HIDDEN + GENES_X_PARTNER + GENES_CONTROL:
            grp = "hidden_chrY" if g in GENES_HIDDEN else ("X_partner" if g in GENES_X_PARTNER else "control_pair")
            genes.append({"sample_id": r.sample_id, "gene": g, "group": grp, "old": go.get(g), "new": gn.get(g)})
    summ = pd.DataFrame(rows)
    summ.to_csv(a.outdir / "realign_summary.tsv", sep="\t", index=False)
    gc = pd.DataFrame(genes, columns=["sample_id", "gene", "group", "old", "new"])
    gc.to_csv(a.outdir / "gene_counts_old_vs_new.tsv", sep="\t", index=False)

    sj = pd.read_csv(a.donor_sj_files, sep="\t", dtype=str)
    sj["npid"] = sj.sj_file.map(lambda f: Path(f).name.split("_STAR_")[0])
    aligned = s.set_index("sample_id")
    man = []
    for r in sj.itertuples():
        if r.sample_id in aligned.index:                 # aligned by 04 (sex-matched genome)
            pre = aligned.loc[r.sample_id, "prefix"]
            man.append({"sample_id": r.sample_id, "sex": r.sex, "genome": Path(pre).name.split("_STAR_")[-1],
                        "star_bam": aligned.loc[r.sample_id, "final_bam"], "sj_file": f"{pre}.bamSJ.out.tab"})
        else:                                            # original TGen run
            old = Path(a.old_star_dir) if a.old_star_dir else None
            man.append({"sample_id": r.sample_id, "sex": r.sex, "genome": r.star_genome,
                        "star_bam": str(old / f"{r.npid}_STAR_sort_mkdup_rdgrp_{r.star_genome}.bam") if old else "",
                        "sj_file": r.sj_file})
    man = pd.DataFrame(man)
    a.manifest.parent.mkdir(parents=True, exist_ok=True)
    man.to_csv(a.manifest, sep="\t", index=False)

    med = gc.astype({"old": float, "new": float}).groupby(["group", "gene"])[["old", "new"]].median().reset_index()
    out = {"donors_summarized": len(summ), "donors_expected": int(len(done)),
           "complete": bool(done.all()), "donors_realigned_in_manifest": int(man.sample_id.isin(aligned.index).sum()),
           "trim_matches_original": int((summ.trim_matches_original == True).sum()) if len(summ) else 0,
           "median_unique_pct_old_new": [summ.unique_pct_old.median(), summ.unique_pct_new.median()] if len(summ) else None,
           "median_chrY_hidden_reads_old_new": [summ.chrY_hidden_in_old_genome_old.median(),
                                                summ.chrY_hidden_in_old_genome_new.median()] if len(summ) else None,
           "median_chrY_PAR1_reads_old_new": [summ.chrY_PAR1_old.median(), summ.chrY_PAR1_new.median()] if len(summ) else None,
           "median_gene_counts_old_new": med.to_dict(orient="records")}
    (a.outdir / "realign_summary.json").write_text(json.dumps(out, indent=2, default=float))
    print(json.dumps({k: v for k, v in out.items() if k != "median_gene_counts_old_new"}, indent=2, default=float))
    print(med.to_string(index=False))


if __name__ == "__main__":
    main()
