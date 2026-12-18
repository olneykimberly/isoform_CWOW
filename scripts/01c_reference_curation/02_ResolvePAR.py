#!/usr/bin/env python3
"""CWOW 01c step 02: resolve chrY pseudoautosomal (PAR) transcripts in the IsoMatch merge.

Why: male donors were aligned to GRCh38_YPARsmasked_XY.fa, whose chrY PAR1 was NOT masked
(masking was applied by FASTA line number), so male PAR1 reads were split between chrX and
chrY and IsoMatch produced chrY PAR1 copies of chrX PAR1 transcripts. Female donors (Y fully
masked) contribute only chrX copies. The final reference represents PARs on chrX only.

For every chrY transcript lying fully inside PAR1 or PAR2, its exons are moved to the
equivalent chrX coordinates (PAR1: identical coordinates; PAR2: fixed offset) and compared
with the chrX PAR transcripts on the same strand:

  merge_into_chrX   identical intron chain (multi-exon) and TSS and TES each within the
                    IsoMatch wobble (default 150 bp, = merge --tss-wob/--tes-wob); for
                    mono-exon transcripts, both ends within the wobble. The chrY ID is
                    retired and its FL counts are added to the chrX transcript (03).
  relocate_to_chrX  no such chrX equivalent. The transcript keeps its ISOMT ID and is
                    represented on chrX (the PAR sequence is identical). Gene: the chrX
                    gene with the largest same-strand exonic overlap; otherwise its own
                    ISOMG ID (suffix _chrXPAR if that gene keeps other members on chrY).
  retain_chrY_nonPAR             male-specific chrY transcript, unchanged.
  retain_chrY_spans_PAR_boundary partly inside a PAR; kept, flagged (see 08 N check).
chrX PAR transcripts are listed as retain_chrX_PAR (or retain_chrX_merge_target).

Outputs (--outdir): par_transcript_map.tsv (every chrY and chrX-PAR transcript, with match
evidence), par_summary.json.
"""
import argparse
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from curation_lib import (PAR_MAP_COLUMNS, atomic_df, check_outputs, iter_gtf_transcripts,  # noqa: E402
                          par_region, run_info, setup_logging, write_json, y_to_x_offset)


def structure(exons):
    exons = sorted(exons)
    introns = tuple((exons[i][1] + 1, exons[i + 1][0] - 1) for i in range(len(exons) - 1))
    return exons, introns


def ends(strand, start, end):
    return (start, end) if strand == "+" else (end, start)   # (TSS, TES)


def exonic_overlap(a, b):
    i = j = tot = 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if hi >= lo:
            tot += hi - lo + 1
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return tot


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--merged-gtf", required=True)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--wobble", type=int, default=150)
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    log = setup_logging("resolve_par", a.outdir / "02_ResolvePAR.log")
    out_map, out_json = a.outdir / "par_transcript_map.tsv", a.outdir / "par_summary.json"
    check_outputs([out_map, out_json], a.overwrite)

    tx = {}
    for tid, gid, chrom, strand, exons in iter_gtf_transcripts(a.merged_gtf, chroms={"chrX", "chrY"}):
        if tid in tx:
            raise ValueError(f"Transcript {tid} is not contiguous in the GTF")
        ex, introns = structure(exons)
        tx[tid] = dict(tid=tid, gid=gid, chrom=chrom, strand=strand, exons=ex, introns=introns,
                       start=ex[0][0], end=ex[-1][1], region=par_region(chrom, ex[0][0], ex[-1][1]))
    log.info("chrX/chrY transcripts: %s", f"{len(tx):,}")

    # chrX PAR indexes
    chain_idx, junc_idx, mono_idx, xpar = defaultdict(list), defaultdict(set), defaultdict(list), defaultdict(list)
    for t in tx.values():
        if t["chrom"] != "chrX" or t["region"] not in ("PAR1", "PAR2"):
            continue
        key = (t["region"], t["strand"])
        xpar[key].append(t)
        if t["introns"]:
            chain_idx[key + (t["introns"],)].append(t)
            for j in t["introns"]:
                junc_idx[key + (j,)].add(t["tid"])
        else:
            mono_idx[key].append(t)

    rows, gene_remaining_on_y = [], defaultdict(int)
    decisions = {}
    for t in tx.values():
        if t["chrom"] != "chrY":
            continue
        r = t["region"]
        if r not in ("PAR1", "PAR2"):
            decisions[t["tid"]] = dict(action="retain_chrY_nonPAR" if r == "nonPAR" else "retain_chrY_spans_PAR_boundary")
            gene_remaining_on_y[t["gid"]] += 1
            continue
        sh = y_to_x_offset(r)
        yex = [(s + sh, e + sh) for s, e in t["exons"]]
        yint = tuple((s + sh, e + sh) for s, e in t["introns"])
        ytss, ytes = ends(t["strand"], yex[0][0], yex[-1][1])
        key = (r, t["strand"])
        best, match = None, "none"
        cands = chain_idx.get(key + (yint,), []) if yint else [
            x for x in mono_idx.get(key, []) if x["start"] <= yex[-1][1] and x["end"] >= yex[0][0]]

        def dist(x):
            xt, xe = ends(x["strand"], x["start"], x["end"])
            return ytss - xt, ytes - xe

        if cands:
            best = min(cands, key=lambda x: (abs(dist(x)[0]) + abs(dist(x)[1]), x["tid"]))
            dt, de = dist(best)
            within = abs(dt) <= a.wobble and abs(de) <= a.wobble
            if yint:
                match = "identical_intron_chain" if within else "identical_intron_chain_ends_beyond_wobble"
            else:
                match = "monoexon_ends_within_wobble" if within else "monoexon_overlap_ends_beyond_wobble"
            action = "merge_into_chrX" if within else "relocate_to_chrX"
            n_shared = len(yint)
        else:
            within, action, n_shared = False, "relocate_to_chrX", 0
            if yint:   # partial: chrX transcript sharing the most junctions
                shared = defaultdict(int)
                for j in yint:
                    for xid in junc_idx.get(key + (j,), ()):
                        shared[xid] += 1
                if shared:
                    xid = max(shared, key=lambda k: (shared[k], k))
                    best, n_shared, match = tx[xid], shared[xid], "partial_junction_match"
        d = dict(action=action, match_type=match, n_shared=n_shared, yex=yex, shift=sh,
                 target=best["tid"] if best is not None else "",
                 delta=dist(best) if best is not None else ("", ""))
        if action == "merge_into_chrX":
            d["target_gene"], d["note"] = best["gid"], "counts added to chrX target"
        else:
            # gene: chrX PAR gene with the largest same-strand exonic overlap
            ov = [(exonic_overlap(yex, x["exons"]), x["gid"]) for x in xpar.get(key, ())
                  if x["start"] <= yex[-1][1] and x["end"] >= yex[0][0]]
            ov = [o for o in ov if o[0] > 0]
            if ov:
                d["target_gene"] = max(ov)[1]
                d["note"] = "gene: chrX gene by exonic overlap"
            else:
                d["target_gene"], d["note"] = None, "gene: original (no overlapping chrX gene)"
            if best is None:
                d["target"] = ""
        decisions[t["tid"]] = d

    for tid, d in decisions.items():   # own-gene fallback needs the remaining-on-chrY tally
        if d.get("action") == "relocate_to_chrX" and d["target_gene"] is None:
            g = tx[tid]["gid"]
            d["target_gene"] = g + "_chrXPAR" if gene_remaining_on_y[g] else g
            if gene_remaining_on_y[g]:
                d["note"] += "; gene renamed because it keeps members on chrY"

    targets = {d["target"] for d in decisions.values() if d.get("action") == "merge_into_chrX"}
    for t in tx.values():
        base = dict(transcript_id=t["tid"], gene_id=t["gid"], chrom=t["chrom"], start=t["start"],
                    end=t["end"], strand=t["strand"], n_exons=len(t["exons"]), par_region=t["region"],
                    target_transcript_id="", target_gene_id="", new_chrom="", new_start="", new_end="",
                    match_type="", n_junctions=len(t["introns"]), n_shared_junctions="",
                    delta_tss="", delta_tes="", notes="")
        if t["chrom"] == "chrX":
            if t["region"] not in ("PAR1", "PAR2", "spans_PAR_boundary"):
                continue
            base["action"] = "retain_chrX_merge_target" if t["tid"] in targets else "retain_chrX_PAR"
        else:
            d = decisions[t["tid"]]
            base["action"] = d["action"]
            if d["action"] in ("merge_into_chrX", "relocate_to_chrX"):
                base.update(target_transcript_id=d["target"], target_gene_id=d["target_gene"],
                            new_chrom="chrX", new_start=d["yex"][0][0], new_end=d["yex"][-1][1],
                            match_type=d["match_type"], n_shared_junctions=d["n_shared"],
                            delta_tss=d["delta"][0], delta_tes=d["delta"][1], notes=d["note"])
        rows.append(base)
    df = pd.DataFrame(rows, columns=PAR_MAP_COLUMNS).sort_values(["chrom", "start", "transcript_id"])
    atomic_df(df, out_map)

    summary = {
        "wobble_bp": a.wobble,
        "chrY_transcripts": int((df.chrom == "chrY").sum()),
        "chrY_by_region": df[df.chrom == "chrY"].par_region.value_counts().to_dict(),
        "chrX_PAR_transcripts_by_region": df[df.chrom == "chrX"].par_region.value_counts().to_dict(),
        "actions": df.action.value_counts().to_dict(),
        "chrY_PAR_match_types": df[df.action.isin(["merge_into_chrX", "relocate_to_chrX"])]
            .groupby(["action", "match_type"]).size().rename("n").reset_index().to_dict("records"),
        "relocated_gene_assignment": df[df.action == "relocate_to_chrX"].notes.value_counts().to_dict(),
        "distinct_chrX_merge_targets": len(targets),
    }
    write_json(out_json, run_info({"summary": summary, "merged_gtf": a.merged_gtf}))
    log.info("Summary: %s", summary)


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        setup_logging("resolve_par").exception("Failed: %s", e)
        sys.exit(1)
