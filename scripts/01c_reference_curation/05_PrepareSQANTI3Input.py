#!/usr/bin/env python3
"""CWOW 01c step 05: write PAR-resolved GTF inputs for cohort-level SQANTI3 QC.

One pass over the IsoMatch merged GTF writes, for each requested label, the transcripts that
pass that scenario in the PAR-adjusted audit (03): chrY PAR copies merged into chrX are
dropped, relocated chrY PAR transcripts are written on chrX (ISOMT IDs unchanged; gene
reassigned per the PAR map). ISOMT/ISOMG identifiers are otherwise untouched. Only gene_id and transcript_id attributes are
written (structure unchanged; the large IsoMatch provenance attributes are dropped).

  --set LABEL:SCENARIO        e.g. fl3_s3:fl3_s3 (main QC) and fl10_s10:fl10_s10 (check)
  --smoke LABEL:SCENARIO:N    deterministic subset of N transcripts (seed 2026) plus every
                              relocated PAR transcript, for the timing/memory smoke test
Outputs: <outdir>/<label>.gtf, <label>.transcript_ids.txt, inputs_summary.json
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from curation_lib import GENE_RE, TX_RE, ParMap, open_text, run_info, setup_logging, write_json  # noqa: E402


def slim_gtf_line(line):
    """Keep columns 1-8 and only gene_id + transcript_id: the IsoMatch ISOM_SRC attribute lists
    every contributing donor isoform (4.4 GB GTF for fl3_s3) and SQANTI3 does not use it."""
    f = line.rstrip("\n").split("\t")
    g = GENE_RE.search(f[8]).group(1)
    t = TX_RE.search(f[8]).group(1)
    f[8] = f'gene_id "{g}"; transcript_id "{t}";'
    return "\t".join(f) + "\n"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--merged-gtf", required=True)
    p.add_argument("--par-map", required=True)
    p.add_argument("--audit", required=True, help="PAR-adjusted audit from 03")
    p.add_argument("--set", action="append", default=[])
    p.add_argument("--smoke", action="append", default=[])
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    log = setup_logging("prep_sq3", a.outdir / "05_PrepareSQANTI3Input.log")
    par = ParMap(a.par_map)

    pass_cols = sorted({s.split(":")[1] for s in a.set + a.smoke})
    au = pd.read_csv(a.audit, sep="\t", usecols=["transcript_id", "structural_category"] +
                     [f"pass_{c}" for c in pass_cols], dtype={"transcript_id": str})
    if au.transcript_id.duplicated().any():
        raise ValueError("Duplicate IDs in audit")
    wanted = {}
    for s in a.set:
        label, scen = s.split(":")
        wanted[label] = set(au.transcript_id[au[f"pass_{scen}"] == 1])
    relocated = set(par.relocate)
    for s in a.smoke:
        label, scen, n = s.split(":")
        pool = au.transcript_id[au[f"pass_{scen}"] == 1].sort_values().to_numpy()
        rng = np.random.default_rng(2026)
        pick = set(rng.choice(pool, size=min(int(n), len(pool)), replace=False))
        wanted[label] = pick | (relocated & set(pool))
    for label, ids in wanted.items():
        merged_in = ids & set(par.merge)
        if merged_in:
            raise ValueError(f"{label}: audit still lists merged chrY transcripts, e.g. {sorted(merged_in)[:3]}")
        log.info("%s: %s transcripts requested", label, f"{len(ids):,}")

    outs = {l: a.outdir / f"{l}.gtf" for l in wanted}
    existing = [str(o) for o in outs.values() if o.exists()]
    if existing and not a.overwrite:
        log.info("Inputs exist (%s); use --overwrite to rebuild", existing)
        return
    tmp = {l: open(str(o) + ".tmp", "w") for l, o in outs.items()}
    seen = {l: set() for l in wanted}
    member = {}
    for l, ids in wanted.items():
        for t in ids:
            member.setdefault(t, []).append(l)
    try:
        with open_text(a.merged_gtf) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                m = TX_RE.search(line)
                if not m:
                    continue
                labels = member.get(m.group(1))
                if not labels:
                    continue
                new = par.rewrite_gtf_line(line, m.group(1))
                if new is None:
                    continue
                new = slim_gtf_line(new)
                for l in labels:
                    tmp[l].write(new)
                    seen[l].add(m.group(1))
    finally:
        for f in tmp.values():
            f.close()
    summary = {}
    for l, ids in wanted.items():
        if seen[l] != ids:
            raise RuntimeError(f"{l}: {len(ids - seen[l])} requested transcripts missing from the GTF")
        Path(str(outs[l]) + ".tmp").replace(outs[l])
        (a.outdir / f"{l}.transcript_ids.txt").write_text("\n".join(sorted(ids)) + "\n")
        summary[l] = {"transcripts": len(ids), "relocated_PAR": len(ids & relocated)}
    write_json(a.outdir / "inputs_summary.json", run_info({"sets": summary}))
    log.info("Done: %s", summary)


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        setup_logging("prep_sq3").exception("Failed: %s", e)
        sys.exit(1)
