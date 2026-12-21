#!/usr/bin/env python3
"""CWOW step 01: sample table for downloading and aligning the short-read RNA-seq
(login node; needs internet unless --ena-report is given).

Joins these sources and checks that they agree:
  - the donor table (--donors): CWOW sample_id, sex, and the NPID used by the bulk RNA-seq
    run (e.g. NA19-060), either as an `npid` column or from the file name of `sj_file`
  - the ENA file report of SRA project PRJNA1023207: run accession, sample_alias (= NPID),
    FASTQ URLs, MD5 checksums, sizes and read counts
Read group of the new BAM: ID=SM=LB=NPID, PU=SRA run, PL=ILLUMINA.

Writes --outdir/samples_<set>.tsv (one row per donor, task_id = SLURM array index) and the raw
ENA report. --set males (default) selects the 185 male donors; --set all keeps all 276.
Males are aligned to the chrY-PAR-masked XY genome, females to the chrY-masked XX genome; files
are named <NPID>_STAR_<XY|XX>, and each donor's SJ.out.tab goes to --sj-dir.
"""
import argparse
import urllib.request
from io import StringIO
from pathlib import Path

import pandas as pd

FIELDS = "run_accession,sample_alias,sample_title,library_layout,instrument_model,read_count,fastq_ftp,fastq_md5,fastq_bytes"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--donors", "--donor-sj-files", dest="donors", required=True,
                   help="sample_id, sex, and npid or sj_file (e.g. 07 donor_SJ_files.tsv)")
    p.add_argument("--project", required=True)
    p.add_argument("--ena-api", required=True)
    p.add_argument("--ena-report", default=None, help="saved ENA file report (TSV); skips the download")
    p.add_argument("--raw-dir", required=True)
    p.add_argument("--trim-dir", required=True)
    p.add_argument("--new-star-dir", required=True)
    p.add_argument("--sj-dir", required=True, help="folder of every donor's SJ.out.tab (STAR_SJ)")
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
        tag = "XY" if r.sex.title() == "Male" else "XX"
        rows.append({
            "task_id": i, "sample_id": r.sample_id, "npid": r.npid, "sex": r.sex, "run": run,
            "url_1": "https://" + urls[0], "url_2": "https://" + urls[1], "md5_1": md5s[0], "md5_2": md5s[1],
            "bytes": int(sizes[0]) + int(sizes[1]), "sra_read_pairs": int(e.read_count),
            "rg_id": r.npid, "rg_sm": r.npid, "rg_lb": r.npid, "rg_pu": run, "rg_pl": "ILLUMINA",
            "raw_1": f"{a.raw_dir}/{run}_1.fastq.gz", "raw_2": f"{a.raw_dir}/{run}_2.fastq.gz",
            "trim_1": f"{a.trim_dir}/{r.npid}_trimmed_R1.fastq.gz", "trim_2": f"{a.trim_dir}/{r.npid}_trimmed_R2.fastq.gz",
            "prefix": f"{a.new_star_dir}/{r.npid}_STAR_{tag}",
            "final_bam": f"{a.new_star_dir}/{r.npid}_STAR_sort_mkdup_rdgrp_{tag}.bam",
            "sj_file": f"{a.sj_dir}/{r.npid}_STAR_{tag}.bamSJ.out.tab"})
    t = pd.DataFrame(rows)
    out = a.outdir / f"samples_{a.set}.tsv"
    t.to_csv(out, sep="\t", index=False)
    print(f"{len(t)} donors ({t.sex.value_counts().to_dict()}); {t.bytes.sum() / 1e9:.0f} GB to download")
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
