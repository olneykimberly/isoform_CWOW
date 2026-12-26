#!/usr/bin/env python3
"""Check the GrandCanyon JSONs written for a rerun before they are launched on Jetstream.

01_create_grandcanyon_jsons.py only warns about a missing junction file or uBAM, and it keeps a
JSON that already exists. This check reads every JSON and compares it with what the workflow
expects for that donor (one row per donor in --expected):
  project, sex, genome FASTA, annotation GTF, short-read junction file (sj_tab),
  results folder (isilonPath), the donor's uBAMs (dataFiles), and the isoform tasks enabled.
Paths are compared after resolving links. Writes one row per donor to --out; exits 1 on any
mismatch.
"""
import argparse
import json
import os
import sys

import pandas as pd

ISOFORM_TASKS = ["RNA_transcriptome_isoform_discovery_isoseq", "RNA_transcriptome_isoform_discovery_sqanti3"]


def real(p):
    return os.path.realpath(p) if p else ""


def check(row, json_dir):
    f = os.path.join(json_dir, f"{row.project_id}.json")
    if not os.path.isfile(f):
        return f, [f"no JSON {f}"]
    d = json.load(open(f))
    err = []
    want = {
        "project": (d.get("project"), row.project_id, str),
        "sex": (d.get("sex"), row.sex, str),
        "isilonPath": (d.get("isilonPath"), row.results_dir, real),
    }
    g = d.get("constants", {}).get("grandcanyon", {}).get("grch38", {})
    want["reference_fasta"] = (g.get("reference_fasta"), row.reference_fasta, real)
    want["reference_fasta_no_alt"] = (g.get("reference_fasta_no_alt"), row.reference_fasta, real)
    want["gtf"] = (g.get("gtf"), row.gtf, real)
    # GrandCanyon looks the SJ file up by sample name (dataFiles sampleName), not by project
    names = {x.get("sampleName") for x in d.get("dataFiles", [])}
    if names != {row.sample_id}:
        err.append(f"dataFiles sampleName: {sorted(map(str, names))}, expected {row.sample_id!r}")
    if set(d.get("external_data", {})) - {row.sample_id}:
        err.append(f"external_data keys {sorted(d['external_data'])}: GrandCanyon only reads {row.sample_id!r}")
    want["sj_tab"] = (d.get("external_data", {}).get(row.sample_id, {}).get("sj_tab"), row.sj_tab, real)
    for k, (got, exp, norm) in want.items():
        if got is None or norm(got) != norm(exp):
            err.append(f"{k}: {got!r}, expected {norm(exp)!r}")
    got_bams = sorted(real(x.get("path")) for x in d.get("dataFiles", []))
    exp_bams = sorted(real(x) for x in row.ubams.split(";"))
    if got_bams != exp_bams:
        err.append(f"dataFiles: {got_bams}, expected {exp_bams}")
    off = [t for t in ISOFORM_TASKS if d.get("tasks", {}).get(t) is not True]
    if off:
        err.append(f"tasks not enabled: {off}")
    return f, err


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--expected", required=True, help="TSV: sample_id, project_id, sex, reference_fasta, gtf, "
                                                     "sj_tab, results_dir, ubams (';'-separated)")
    p.add_argument("--json-dir", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args()

    exp = pd.read_csv(a.expected, sep="\t", dtype=str)
    rows, n_bad = [], 0
    for r in exp.itertuples(index=False):
        f, err = check(r, a.json_dir)
        n_bad += bool(err)
        rows.append({"sample_id": r.sample_id, "json": f, "status": "fail" if err else "pass",
                     "errors": " | ".join(err)})
        for e in err:
            print(f"{r.sample_id}: {e}", file=sys.stderr)
    pd.DataFrame(rows).to_csv(a.out, sep="\t", index=False)
    print(f"{len(rows) - n_bad} of {len(rows)} JSONs match the workflow's expectations", file=sys.stderr)
    if n_bad:
        print("Fix the inputs, delete the failing JSONs (the generator keeps existing ones) and run again.",
              file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
