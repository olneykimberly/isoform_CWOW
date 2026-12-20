#!/usr/bin/env python3
"""CWOW step 01: sample table for downloading and aligning the short-read RNA-seq
(login node; needs internet unless --ena-report is given).

Joins these sources and checks that they agree:
  - the donor table (--donors): CWOW sample_id, sex, and the NPID used by the bulk RNA-seq
    run (e.g. NA19-060), either as an `npid` column or from the file name of `sj_file`
    (07 00b donor_SJ_files.tsv); optional `star_genome` (XX / XY) of the original run
  - the ENA file report of SRA project PRJNA1023207: run accession, sample_alias (= NPID),
    FASTQ URLs, MD5 checksums, sizes and read counts
  - optional (--old-star-dir, the original TGen run): Log.final.out (input read pairs after the
    original trimming) and the BAM read group, which is then copied to the new BAM. Without it
    the read group is ID=SM=LB=NPID, PU=SRA run, PL=ILLUMINA and no old-vs-new comparison is made.

Writes --outdir/samples_<set>.tsv (one row per donor, task_id = SLURM array index) and the raw
ENA report. --set males (default) selects the 185 male donors; --set all keeps all 276.
Males are aligned to the chrY-PAR-masked XY genome (output tag --xy-tag), females to the XX genome.
"""
import argparse
import re
import subprocess
import sys
import urllib.request
from io import StringIO
from pathlib import Path

import pandas as pd

FIELDS = "run_accession,sample_alias,sample_title,library_layout,instrument_model,read_count,fastq_ftp,fastq_md5,fastq_bytes"


def old_input_pairs(log_final):
    for line in open(log_final):
        if "Number of input reads" in line:
            return int(line.split("|")[1])
    raise ValueError(f"No input read count in {log_final}")


def read_group(bam, samtools):
    h = subprocess.run([samtools, "view", "-H", bam], capture_output=True, text=True, check=True).stdout
    rg = [l for l in h.splitlines() if l.startswith("@RG")]
    if len(rg) != 1:
        raise ValueError(f"{bam}: expected one @RG line, found {len(rg)}")
    return dict(x.split(":", 1) for x in rg[0].split("\t")[1:])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--donors", "--donor-sj-files", dest="donors", required=True,
                   help="sample_id, sex, and npid or sj_file (e.g. 07 donor_SJ_files.tsv)")
    p.add_argument("--project", required=True)
    p.add_argument("--ena-api", required=True)
    p.add_argument("--ena-report", default=None, help="saved ENA file report (TSV); skips the download")
    p.add_argument("--old-star-dir", default=None, help="original STAR outputs (optional)")
    p.add_argument("--xy-tag", default="XYv2",
                   help="file-name tag of the chrY-PAR-masked XY genome (on-disk name kept as XYv2)")
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--trim-dir", required=True)
    p.add_argument("--new-star-dir", required=True)
    p.add_argument("--samtools", default="samtools")
    p.add_argument("--set", default="males", choices=["males", "all"])
    p.add_argument("--outdir", required=True, type=Path)
    a = p.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)

    if a.ena_report:
        txt = Path(a.ena_report).read_text()
    else:
        url = f"{a.ena_api}?accession={a.project}&result=read_run&fields={FIELDS}&format=tsv"
        with urllib.request.urlopen(url, timeout=120) as r:
            txt = r.read().decode()
    (a.outdir / f"ENA_{a.project}_filereport.tsv").write_text(txt)
    ena = pd.read_csv(StringIO(txt), sep="\t", dtype=str)
    if ena.sample_alias.duplicated().any():
        raise ValueError("More than one SRA run per sample_alias; resolve before continuing")
    ena = ena.set_index("sample_alias")

    sj = pd.read_csv(a.donors, sep="\t", dtype=str)
    if "npid" not in sj.columns:
        sj["npid"] = sj.sj_file.map(lambda f: Path(f).name.split("_STAR_")[0])
    default_genome = sj.sex.str.title().map({"Male": "XY", "Female": "XX"})
    sj["old_genome"] = sj.star_genome if "star_genome" in sj.columns else default_genome
    if a.set == "males":
        sj = sj[sj.sex.str.title() == "Male"]
    rows = []
    for i, r in enumerate(sj.itertuples(), 1):
        if r.npid not in ena.index:
            raise ValueError(f"{r.sample_id}: NPID {r.npid} not in {a.project}")
        e = ena.loc[r.npid]
        if e.library_layout != "PAIRED":
            raise ValueError(f"{r.npid}: library layout {e.library_layout}")
        urls, md5s, sizes = e.fastq_ftp.split(";"), e.fastq_md5.split(";"), e.fastq_bytes.split(";")
        if len(urls) != 2 or not (urls[0].endswith("_1.fastq.gz") and urls[1].endswith("_2.fastq.gz")):
            raise ValueError(f"{r.npid}: unexpected FASTQ files {urls}")
        sex_tag = r.sex.lower()
        if sex_tag not in e.sample_title.lower():
            raise ValueError(f"{r.npid}: SRA title '{e.sample_title}' does not state sex {r.sex}")
        run = e.run_accession
        tag = a.xy_tag if r.sex.title() == "Male" else "XX"
        old = Path(a.old_star_dir) if a.old_star_dir else None
        log_final = old / f"{r.npid}_STAR_{r.old_genome}.bamLog.final.out" if old else None
        old_bam = old / f"{r.npid}_STAR_sort_mkdup_rdgrp_{r.old_genome}.bam" if old else None
        has_old = bool(old) and log_final.exists() and old_bam.exists()
        rg = read_group(str(old_bam), a.samtools) if has_old else {"ID": r.npid, "SM": r.npid, "LB": r.npid, "PU": run}
        rows.append({
            "task_id": i, "sample_id": r.sample_id, "npid": r.npid, "sex": r.sex, "run": run,
            "url_1": "https://" + urls[0], "url_2": "https://" + urls[1], "md5_1": md5s[0], "md5_2": md5s[1],
            "bytes": int(sizes[0]) + int(sizes[1]), "sra_read_pairs": int(e.read_count),
            "old_genome": r.old_genome, "old_input_pairs": old_input_pairs(log_final) if has_old else "",
            "old_log_final": str(log_final) if has_old else "", "old_bam": str(old_bam) if has_old else "",
            "old_reads_per_gene": str(old / f"{r.npid}_STAR_{r.old_genome}.bamReadsPerGene.out.tab") if has_old else "",
            "rg_id": rg.get("ID", r.npid), "rg_sm": rg.get("SM", r.npid), "rg_lb": rg.get("LB", "NA"),
            "rg_pu": rg.get("PU", "NA"), "rg_pl": rg.get("PL", "ILLUMINA"),
            "raw_1": f"{a.raw_dir}/{run}_1.fastq.gz", "raw_2": f"{a.raw_dir}/{run}_2.fastq.gz",
            "trim_1": f"{a.trim_dir}/{r.npid}_trimmed_R1.fastq.gz", "trim_2": f"{a.trim_dir}/{r.npid}_trimmed_R2.fastq.gz",
            "prefix": f"{a.new_star_dir}/{r.npid}_STAR_{tag}",
            "final_bam": f"{a.new_star_dir}/{r.npid}_STAR_sort_mkdup_rdgrp_{tag}.bam"})
    t = pd.DataFrame(rows)
    out = a.outdir / f"samples_{a.set}.tsv"
    t.to_csv(out, sep="\t", index=False)
    print(f"{len(t)} donors ({t.sex.value_counts().to_dict()}); {t.bytes.sum() / 1e9:.0f} GB to download")
    o = t[t.old_input_pairs != ""].astype({"old_input_pairs": int})
    if len(o):
        lost = (o.sra_read_pairs - o.old_input_pairs) / o.sra_read_pairs
        print(f"SRA read pairs vs original STAR input (after trimming), {len(o)} donors: median "
              f"{100 * lost.median():.2f}% removed by trimming, range {100 * lost.min():.2f}-{100 * lost.max():.2f}%")
        if (o.old_input_pairs > o.sra_read_pairs).any():
            print("WARNING: some donors had MORE input pairs originally than SRA holds:",
                  o.npid[o.old_input_pairs > o.sra_read_pairs].tolist(), file=sys.stderr)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
