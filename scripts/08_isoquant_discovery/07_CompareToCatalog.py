#!/usr/bin/env python3
"""CWOW 08 step 07: cross-validate novel isoforms between the two discovery arms.

Arm A = GrandCanyon (per donor) -> IsoMatch merge (7.88 M models) -> 07 curation
        (fl3_s3 cohort threshold + structural filter v1.1) = curated CWOW catalog.
Arm B = IsoQuant 4.2.0 (all donors pooled, GENCODE-guided) -> 06 structural filter
        (same SQANTI3 evidence, same short-read junctions, same rules as arm A).

Matching: multi-exon models by identical intron chain (chrom, strand, every junction);
mono-exon models by same-strand reciprocal overlap >= --mono-overlap (default 0.5).
Ends are not compared (TSS/TES differ by design between the tools).

For every NOVEL IsoQuant model (transcript_id not in GENCODE):
  arm_a_status  curated         intron chain is in the curated catalog (both arms; strongest)
                merge_filtered  in the IsoMatch merge but removed by 07 (reason recorded:
                                below_cohort_threshold, structural:<checks>, par_merged, ...)
                isoquant_only   never assembled by arm A
For every curated-catalog model that is not a GENCODE full-splice match: found_by_isoquant
(any IsoQuant model, known or novel, with the same intron chain / overlapping mono-exon).

Outputs (--outdir, prefix isoquant.<set>):
  .novel_comparison.tsv.gz        one row per novel IsoQuant model (status, matched ISOMT,
                                  07 reason, SQANTI3 category, structural pass, reads, donors)
  .catalog_validation.tsv.gz      one row per non-FSM curated model (category, found_by_isoquant)
  .summary_novel.tsv              novel IsoQuant models by status x structural category x pass
  .summary_catalog.tsv            validation rate of curated non-FSM models by category
  .high_confidence_novel.tsv      novel in BOTH arms and passing the structural filter in both
  .candidates_to_add.gtf          IsoQuant-only / merge_filtered novel models that pass the
                                  structural filter with >= 3 reads in >= --min-donors donors
                                  (for review; NOT added to the Oarfish reference automatically)
  .summary.json
"""
import argparse
import bisect
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "07_reference_curation"))
from curation_lib import atomic_df, run_info, setup_logging, write_json  # noqa: E402

TID = re.compile(r'transcript_id "([^"]+)"')
GID = re.compile(r'gene_id "([^"]+)"')


def op(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def iter_models(path, keep=None):
    """Yield (transcript_id, gene_id, chrom, strand, sorted exons) from a GTF whose exon lines
    are grouped by transcript (true for IsoMatch, IsoQuant and 08 outputs; checked)."""
    cur, seen = None, set()
    with op(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if len(f) < 9 or f[2] != "exon":
                continue
            t = TID.search(f[8]).group(1)
            if cur is None or t != cur[0]:
                if cur is not None:
                    yield cur[0], cur[1], cur[2], cur[3], sorted(cur[4])
                if t in seen:
                    raise ValueError(f"{path}: exons of {t} are not contiguous")
                seen.add(t)
                cur = (t, GID.search(f[8]).group(1), f[0], f[6], [])
            if keep is None or t in keep:
                cur[4].append((int(f[3]), int(f[4])))
    if cur is not None:
        yield cur[0], cur[1], cur[2], cur[3], sorted(cur[4])


def chain(c, s, ex):
    return (c, s, tuple((ex[i][1], ex[i + 1][0]) for i in range(len(ex) - 1)))


class MonoIndex:
    """Same-strand reciprocal-overlap lookup for mono-exon models."""
    def __init__(self):
        self.d = defaultdict(list)

    def add(self, c, s, a, b, t):
        self.d[(c, s)].append((a, b, t))

    def freeze(self):
        for k in self.d:
            self.d[k].sort()
            self.d[k] = (self.d[k], [x[0] for x in self.d[k]], max((x[1] - x[0] for x in self.d[k]), default=0))

    def hit(self, c, s, a, b, frac):
        if (c, s) not in self.d:
            return ""
        items, starts, maxlen = self.d[(c, s)]
        i = bisect.bisect_left(starts, a - maxlen)
        best, bt = 0.0, ""
        while i < len(items) and items[i][0] <= b:
            x, y, t = items[i]
            ov = min(b, y) - max(a, x) + 1
            if ov > 0:
                r = min(ov / (b - a + 1), ov / (y - x + 1))
                if r > best:
                    best, bt = r, t
            i += 1
        return bt if best >= frac else ""


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--set", required=True)
    p.add_argument("--isoquant-gtf", required=True, help="05 transcript_models.gtf.gz (known + novel)")
    p.add_argument("--audit", required=True, help="05 audit.tsv.gz")
    p.add_argument("--decisions", required=True, help="06 structural_decisions.tsv.gz (novel models)")
    p.add_argument("--catalog-gtf", required=True, help="07/08 <candidate>.gtf.gz")
    p.add_argument("--catalog-classification", required=True, help="07/08 sqanti3_classification.tsv.gz")
    p.add_argument("--inclusion", required=True, help="07/08 inclusion_table.tsv.gz")
    p.add_argument("--merged-gtf", required=True, help="IsoMatch merge (04)")
    p.add_argument("--gencode-gtf", required=True)
    p.add_argument("--mono-overlap", type=float, default=0.5)
    p.add_argument("--min-donors", type=int, default=3)
    p.add_argument("--outdir", required=True, type=Path)
    a = p.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    log = setup_logging("isoquant_compare", a.outdir / "07_CompareToCatalog.log")
    pre = a.outdir / f"isoquant.{a.set}"

    gname = {}
    with open(a.gencode_gtf) as fh:
        for line in fh:
            if "\tgene\t" in line:
                gname[GID.search(line).group(1)] = re.search(r'gene_name "([^"]+)"', line).group(1)

    au = pd.read_csv(a.audit, sep="\t").set_index("transcript_id")
    dec = pd.read_csv(a.decisions, sep="\t", low_memory=False,
                      usecols=["transcript_id", "structural_category", "subcategory", "structural_pass",
                               "failed_checks", "associated_gene"]).set_index("transcript_id")
    dec["structural_pass"] = dec.structural_pass.astype(str).str.upper().eq("TRUE")

    # ---- IsoQuant models (known + novel)
    iq, iq_chain, iq_mono = {}, {}, MonoIndex()
    for t, g, c, s, ex in iter_models(a.isoquant_gtf):
        iq[t] = (g, c, s, ex)
        if len(ex) > 1:
            iq_chain.setdefault(chain(c, s, ex), t)
        else:
            iq_mono.add(c, s, ex[0][0], ex[0][1], t)
    iq_mono.freeze()
    novel = [t for t in iq if bool(au.is_novel.get(t, False))]
    log.info("IsoQuant: %s models, %s novel", f"{len(iq):,}", f"{len(novel):,}")
    want = {chain(iq[t][1], iq[t][2], iq[t][3]): t for t in novel if len(iq[t][3]) > 1}

    # ---- arm A: curated catalog
    cls = pd.read_csv(a.catalog_classification, sep="\t", low_memory=False,
                      usecols=["isoform", "structural_category", "subcategory", "associated_gene"]).set_index("isoform")
    cat_chain, cat_mono, cat_rows = {}, MonoIndex(), []
    for t, g, c, s, ex in iter_models(a.catalog_gtf):
        if len(ex) > 1:
            k = chain(c, s, ex)
            cat_chain.setdefault(k, t)
            found = k in iq_chain
        else:
            cat_mono.add(c, s, ex[0][0], ex[0][1], t)
            found = bool(iq_mono.hit(c, s, ex[0][0], ex[0][1], a.mono_overlap))
        cat = cls.structural_category.get(t, "")
        if cat != "full-splice_match":
            cat_rows.append((t, g, c, s, len(ex), cat, cls.subcategory.get(t, ""), found))
    cat_mono.freeze()
    catv = pd.DataFrame(cat_rows, columns=["transcript_id", "gene_id", "chrom", "strand", "n_exons",
                                           "structural_category", "subcategory", "found_by_isoquant"])
    atomic_df(catv, Path(f"{pre}.catalog_validation.tsv.gz"))
    log.info("Curated non-FSM models: %s, found by IsoQuant %.1f%%", f"{len(catv):,}", 100 * catv.found_by_isoquant.mean())

    # ---- arm A: full IsoMatch merge (only multi-exon chains of novel IsoQuant models are looked up)
    merge_hit = {}
    n = 0
    for t, g, c, s, ex in iter_models(a.merged_gtf):
        n += 1
        if len(ex) > 1:
            k = chain(c, s, ex)
            if k in want and k not in merge_hit:
                merge_hit[k] = t
    log.info("IsoMatch merge: %s models scanned; %s novel IsoQuant chains present", f"{n:,}", f"{len(merge_hit):,}")
    inc = pd.read_csv(a.inclusion, sep="\t", usecols=["transcript_id", "reason"], dtype=str).set_index("transcript_id").reason

    rows = []
    for t in novel:
        g, c, s, ex = iq[t]
        if len(ex) > 1:
            k = chain(c, s, ex)
            cur, mrg = cat_chain.get(k, ""), merge_hit.get(k, "")
        else:
            cur, mrg = cat_mono.hit(c, s, ex[0][0], ex[0][1], a.mono_overlap), ""
        if cur:
            status, reason = "curated", ""
        elif mrg:
            r = inc.get(mrg)
            status, reason = "merge_filtered", ("below_cohort_threshold" if r is None or pd.isna(r) else
                                                 r.split(":")[0] if r.startswith("par_merged") else r)
        else:
            status, reason = "isoquant_only", ""
        d = dec.loc[t] if t in dec.index else None
        rows.append({"transcript_id": t, "gene_id": g, "gene_name": gname.get(g, ""), "chrom": c, "strand": s,
                     "n_exons": len(ex), "start": ex[0][0], "end": ex[-1][1],
                     "structural_category": d.structural_category if d is not None else "",
                     "subcategory": d.subcategory if d is not None else "",
                     "structural_pass": bool(d.structural_pass) if d is not None else False,
                     "failed_checks": d.failed_checks if d is not None else "not_in_06",
                     "reads": au.total_fl_reads.get(t, 0), "n_donors_ge1": au.n_donors_fl_ge1.get(t, 0),
                     "n_donors_ge3": au.n_donors_fl_ge3.get(t, 0),
                     "arm_a_status": status, "catalog_match": cur, "merge_match": mrg or cur,
                     "arm_a_reason": reason})
    nv = pd.DataFrame(rows)
    nv["failed_checks"] = nv.failed_checks.fillna("")
    atomic_df(nv, Path(f"{pre}.novel_comparison.tsv.gz"))

    sm = (nv.groupby(["arm_a_status", "structural_category", "structural_pass"], dropna=False)
          .agg(models=("transcript_id", "size"), reads=("reads", "sum"),
               median_donors=("n_donors_ge1", "median")).reset_index())
    atomic_df(sm, Path(f"{pre}.summary_novel.tsv"))
    sc = (catv.groupby(["structural_category", "subcategory"], dropna=False)
          .agg(models=("transcript_id", "size"), found_by_isoquant=("found_by_isoquant", "sum")).reset_index())
    sc["pct_found"] = (100 * sc.found_by_isoquant / sc.models).round(1)
    atomic_df(sc, Path(f"{pre}.summary_catalog.tsv"))

    hc = nv[(nv.arm_a_status == "curated") & nv.structural_pass]
    atomic_df(hc, Path(f"{pre}.high_confidence_novel.tsv"))
    add = nv[nv.arm_a_status.isin(["isoquant_only", "merge_filtered"]) & nv.structural_pass
             & (nv.n_donors_ge3 >= a.min_donors)]
    keep = set(add.transcript_id)
    with op(a.isoquant_gtf) as fh, open(f"{pre}.candidates_to_add.gtf", "w") as fo:
        for line in fh:
            if not line.startswith("#") and "\tgene\t" not in line:
                m = TID.search(line)
                if m and m.group(1) in keep:
                    fo.write(line)

    vc = nv.arm_a_status.value_counts().to_dict()
    write_json(Path(f"{pre}.summary.json"), run_info({
        "set": a.set, "isoquant_models": len(iq), "isoquant_novel": len(nv),
        "novel_by_arm_a_status": vc,
        "novel_structural_pass": int(nv.structural_pass.sum()),
        "high_confidence_novel_both_arms": len(hc),
        "candidates_to_add": len(add),
        "candidates_to_add_by_status": add.arm_a_status.value_counts().to_dict(),
        "curated_non_fsm_models": len(catv),
        "curated_non_fsm_found_by_isoquant": int(catv.found_by_isoquant.sum()),
        "matching": {"multi_exon": "identical intron chain", "mono_exon_reciprocal_overlap": a.mono_overlap}}))
    log.info("Novel IsoQuant models by arm-A status: %s; high-confidence (both arms, pass): %s; "
             "candidates to add: %s", vc, f"{len(hc):,}", f"{len(add):,}")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        setup_logging("isoquant_compare").exception("Failed: %s", e)
        sys.exit(1)
