#!/usr/bin/env python3
"""CWOW 01c step 03: evaluate cohort confidence scenarios in ONE pass over the FL matrix.

A transcript passes NAME:MIN_FL:MIN_DONORS when it has >= MIN_FL full-length reads in each of
>= MIN_DONORS donors (276 samples = 276 independent donors; verified in README). This is
per-donor support, not a cohort total.

chrY PAR transcripts are handled first (02_ResolvePAR.py): a chrY copy that is structurally
identical to a chrX PAR transcript is merged into it, i.e. its per-donor FL counts are ADDED
to the chrX transcript before thresholds are applied (male PAR1 reads had been split between
X and Y). Relocated chrY PAR transcripts keep their ID and counts; their gene may change.

The 01b audit file (same row order as the matrix) supplies gene and IsoMatch structural
category; IDs are checked row by row.

Outputs (--outdir):
  scenario_summary.tsv          transcripts / genes / FL reads retained per scenario (+ %)
  scenario_by_category.tsv      the same per structural category, % of scenario and % of the
                                category's unfiltered total
  transcripts_per_gene.tsv      histogram of transcripts per gene per scenario
  per_donor_retention.tsv       per donor: total FL, retained FL, %, transcripts detected
  per_donor_category.tsv        per donor x scenario x category FL (ISM abundance etc.)
  chrY_fl_by_donor.tsv          FL on male-specific chrY and on chrY PAR transcripts per donor
  par_count_merges.tsv          every chrY->chrX count merge with before/after support
  <prefix>.par_adjusted_audit.tsv.gz         per transcript after PAR merging
  <prefix>.par_adjusted.<scenario>.counts.tsv.gz  FL matrix of --write-counts scenario
"""
import argparse
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from curation_lib import ParMap, atomic_df, open_text, run_info, setup_logging, write_json  # noqa: E402


def parse_scenario(text):
    n, fl, s = text.split(":")
    return n, int(fl), int(s)


class Acc:
    """Accumulators for one scenario."""

    def __init__(self, n_samples):
        self.n_tx = 0
        self.fl = 0
        self.genes = Counter()
        self.cat_tx = Counter()
        self.cat_fl = Counter()
        self.sample_fl = np.zeros(n_samples, np.int64)
        self.sample_det = np.zeros(n_samples, np.int64)
        self.sample_cat_fl = defaultdict(lambda: np.zeros(n_samples, np.int64))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--counts", required=True)
    p.add_argument("--audit", required=True)
    p.add_argument("--par-map", required=True)
    p.add_argument("--metadata", required=True)
    p.add_argument("--manifest", required=True)
    p.add_argument("--expected-samples", type=int, required=True)
    p.add_argument("--scenario", action="append", required=True, type=parse_scenario)
    p.add_argument("--write-counts", required=True, help="Scenario whose FL matrix is written")
    p.add_argument("--prefix", default="CWOW_with_sr_n276")
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--chunksize", type=int, default=100000)
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    log = setup_logging("scenario_eval", a.outdir / "03_ScenarioEvaluation.log")
    done = a.outdir / ".done"
    if done.exists() and not a.overwrite:
        log.info("Already complete (%s); use --overwrite to redo", done)
        return
    scen = a.scenario
    names = ["unfiltered"] + [s[0] for s in scen]
    if a.write_counts not in names[1:]:
        raise ValueError("--write-counts must be one of the scenarios")
    thresholds = sorted({1, 2, 3, 5, 10, 20} | {s[1] for s in scen})

    par = ParMap(a.par_map)
    buffer_ids = set(par.merge) | par.merge_targets
    pmap = par.df.set_index("transcript_id")
    chrY_par_ids = set(pmap.index[(pmap.chrom == "chrY") & pmap.par_region.isin(["PAR1", "PAR2"])])

    with open_text(a.counts) as fh:
        header = fh.readline().rstrip("\n").split("\t")
    samples = header[1:]
    manifest = pd.read_csv(a.manifest, sep="\t", header=None, dtype=str).iloc[:, 0].str.strip()
    if len(samples) != a.expected_samples or set(samples) != set(manifest):
        raise ValueError(f"Count matrix samples ({len(samples)}) differ from the manifest")
    meta = pd.read_csv(a.metadata, sep="\t", dtype=str).set_index("sample_id")
    missing = set(samples) - set(meta.index)
    if missing:
        raise ValueError(f"Samples missing from metadata: {sorted(missing)[:5]}")
    if meta["NPID"].loc[samples].duplicated().any():
        raise ValueError("Duplicate NPID among count-matrix samples: prevalence would not equal donors")
    sex = meta["sex"].loc[samples].str.capitalize().to_numpy()
    n = len(samples)
    acc = {k: Acc(n) for k in names}
    chrY_nonpar_fl = np.zeros(n, np.int64)
    chrY_par_fl = np.zeros(n, np.int64)
    chrY_nonpar_tx_female = 0

    audit_out = a.outdir / f"{a.prefix}.par_adjusted_audit.tsv.gz"
    counts_out = a.outdir / f"{a.prefix}.par_adjusted.{a.write_counts}.counts.tsv.gz"
    tmp_audit = audit_out.with_name(audit_out.name + ".tmp.gz")
    tmp_counts = counts_out.with_name(counts_out.name + ".tmp.gz")
    audit_cols = (["transcript_id", "gene_id", "structural_category", "total_fl_reads"]
                  + [f"n_donors_fl_ge{t}" for t in thresholds] + [f"pass_{s[0]}" for s in scen])

    def process(ids, genes, cats, arr, fa, fc):
        totals = arr.sum(axis=1)
        support = {t: (arr >= t).sum(axis=1) for t in thresholds}
        masks = {"unfiltered": np.ones(len(ids), bool)}
        for nm, fl, nd in scen:
            masks[nm] = support[fl] >= nd
        for nm, m in masks.items():
            if not m.any():
                continue
            A, sub = acc[nm], arr[m]
            A.n_tx += int(m.sum())
            A.fl += int(totals[m].sum())
            A.genes.update(genes[m])
            A.sample_fl += sub.sum(axis=0)
            A.sample_det += (sub > 0).sum(axis=0)
            cm = cats[m]
            for c in np.unique(cm):
                cc = cm == c
                A.cat_tx[c] += int(cc.sum())
                A.cat_fl[c] += int(totals[m][cc].sum())
                A.sample_cat_fl[c] += sub[cc].sum(axis=0)
        out = pd.DataFrame({"transcript_id": ids, "gene_id": genes, "structural_category": cats,
                            "total_fl_reads": totals})
        for t in thresholds:
            out[f"n_donors_fl_ge{t}"] = support[t]
        for nm, _, _ in scen:
            out[f"pass_{nm}"] = masks[nm].astype(np.int8)
        out.to_csv(fa, sep="\t", header=False, index=False)
        w = masks[a.write_counts]
        if w.any():
            pd.DataFrame(arr[w], columns=samples).assign(transcript_id=ids[w])[["transcript_id"] + samples] \
                .to_csv(fc, sep="\t", header=False, index=False)
        return support, masks

    buf = {}
    n_rows = 0
    reader = pd.read_csv(a.counts, sep="\t", chunksize=a.chunksize, dtype={header[0]: str}, engine="c")
    audit_reader = pd.read_csv(a.audit, sep="\t", chunksize=a.chunksize, usecols=[0, 1, 2], dtype=str,
                               keep_default_na=False)
    with open_text(tmp_audit, "wt") as fa, open_text(tmp_counts, "wt") as fc:
        fa.write("\t".join(audit_cols) + "\n")
        fc.write("transcript_id\t" + "\t".join(samples) + "\n")
        for chunk, au in zip(reader, audit_reader):
            ids = chunk.iloc[:, 0].to_numpy(dtype=str)
            if not np.array_equal(ids, au.iloc[:, 0].to_numpy(dtype=str)):
                raise ValueError(f"Audit and count matrix rows differ near row {n_rows:,}")
            if list(chunk.columns[1:]) != samples:
                raise ValueError("Unexpected sample columns")
            arr = chunk.iloc[:, 1:].to_numpy(dtype=np.int64)
            if (arr < 0).any():
                raise ValueError("Negative counts")
            genes = np.array([par.gene_for(t, g) for t, g in zip(ids, au.iloc[:, 1].to_numpy(dtype=str))],
                             dtype=object)
            cats = au.iloc[:, 2].to_numpy(dtype=str).astype(object)
            # chrY bookkeeping on raw (pre-merge) rows
            ynp = np.fromiter((t in par.chrY_nonpar for t in ids), bool, len(ids))
            if ynp.any():
                chrY_nonpar_fl += arr[ynp].sum(axis=0)
                chrY_nonpar_tx_female += int(((arr[ynp][:, sex == "Female"]) > 0).any(axis=1).sum())
            ypar = np.fromiter((t in chrY_par_ids for t in ids), bool, len(ids))
            if ypar.any():
                chrY_par_fl += arr[ypar].sum(axis=0)
            hold = np.fromiter((t in buffer_ids for t in ids), bool, len(ids))
            for i in np.flatnonzero(hold):
                buf[ids[i]] = (genes[i], cats[i], arr[i].copy())
            keep = ~hold
            process(ids[keep], genes[keep], cats[keep], arr[keep], fa, fc)
            n_rows += len(ids)
            if n_rows % (10 * a.chunksize) == 0:
                log.info("Processed %s rows", f"{n_rows:,}")
        if next(audit_reader, None) is not None:
            raise ValueError("Audit has more rows than the count matrix")

        # chrY PAR -> chrX merges
        # GTF transcripts without a count row (rescued reference models carry no FL reads;
        # 01b reports ~36k) contribute zero counts.
        missing = buffer_ids - set(buf)
        if missing:
            log.warning("%d PAR-map transcripts have no count row (zero FL), e.g. %s",
                        len(missing), sorted(missing)[:5])
        sources = defaultdict(list)
        for y, x in par.merge.items():
            sources[x].append(y)
        zeros = np.zeros(n, np.int64)
        merge_rows, ids_l, genes_l, cats_l, arr_l = [], [], [], [], []
        for x, ys in sorted(sources.items()):
            present_y = [y for y in ys if y in buf]
            if x not in buf and not present_y:
                continue                      # neither copy has FL reads
            if x in buf:
                gx, cx, ax = buf[x]
            else:                             # chrX target lacks counts: inherit from chrY copy
                gx = pmap.at[ys[0], "target_gene_id"]
                cx, ax = buf[present_y[0]][1], zeros
            combined = ax + sum((buf[y][2] for y in present_y), zeros)
            for y in ys:
                ay = buf[y][2] if y in buf else zeros
                merge_rows.append({"chrY_transcript_id": y, "chrX_transcript_id": x,
                                   "chrY_total_fl": int(ay.sum()), "chrX_total_fl_before": int(ax.sum()),
                                   "chrX_total_fl_after": int(combined.sum()),
                                   "chrY_female_fl": int(ay[sex == "Female"].sum()),
                                   **{f"chrX_n_donors_fl_ge3_{w}": int((v >= 3).sum())
                                      for w, v in (("before", ax), ("after", combined))}})
            ids_l.append(x), genes_l.append(gx), cats_l.append(cx), arr_l.append(combined)
        if ids_l:
            process(np.array(ids_l, dtype=object), np.array(genes_l, dtype=object),
                    np.array(cats_l, dtype=object), np.vstack(arr_l), fa, fc)
    tmp_audit.replace(audit_out)
    tmp_counts.replace(counts_out)
    log.info("Rows read: %s; chrY->chrX merges: %d into %d targets", f"{n_rows:,}", len(par.merge), len(sources))

    # ---------------- summaries
    base = acc["unfiltered"]
    total_genes = len(base.genes)
    rule = {s[0]: s[1:] for s in scen}
    rows, crows, grows, drows, dcrows = [], [], [], [], []
    for nm in names:
        A = acc[nm]
        fl_req, nd_req = rule.get(nm, (0, 0))
        rows.append({"scenario": nm, "min_fl_per_donor": fl_req, "min_donors": nd_req,
                     "transcripts": A.n_tx, "pct_transcripts": 100 * A.n_tx / base.n_tx,
                     "genes": len(A.genes), "pct_genes": 100 * len(A.genes) / total_genes,
                     "fl_reads": A.fl, "pct_fl_reads": 100 * A.fl / base.fl,
                     "median_tx_per_gene": float(np.median(list(A.genes.values()))) if A.genes else 0})
        for c in sorted(base.cat_tx):
            crows.append({"scenario": nm, "structural_category": c, "transcripts": A.cat_tx[c],
                          "pct_of_scenario_transcripts": 100 * A.cat_tx[c] / max(1, A.n_tx),
                          "pct_of_category_unfiltered": 100 * A.cat_tx[c] / base.cat_tx[c],
                          "fl_reads": A.cat_fl[c], "pct_of_scenario_fl": 100 * A.cat_fl[c] / max(1, A.fl),
                          "pct_of_category_fl_unfiltered": 100 * A.cat_fl[c] / max(1, base.cat_fl[c])})
        for k, v in sorted(Counter(A.genes.values()).items()):
            grows.append({"scenario": nm, "transcripts_per_gene": k, "genes": v})
        for i, s in enumerate(samples):
            drows.append({"sample_id": s, "scenario": nm, "total_fl": int(base.sample_fl[i]),
                          "retained_fl": int(A.sample_fl[i]),
                          "pct_fl_retained": 100 * A.sample_fl[i] / max(1, base.sample_fl[i]),
                          "transcripts_detected": int(A.sample_det[i]),
                          "transcripts_detected_unfiltered": int(base.sample_det[i])})
        for c, v in A.sample_cat_fl.items():
            for i, s in enumerate(samples):
                dcrows.append({"sample_id": s, "scenario": nm, "structural_category": c, "fl_reads": int(v[i])})
    atomic_df(pd.DataFrame(rows), a.outdir / "scenario_summary.tsv")
    atomic_df(pd.DataFrame(crows), a.outdir / "scenario_by_category.tsv")
    atomic_df(pd.DataFrame(grows), a.outdir / "transcripts_per_gene.tsv")
    atomic_df(pd.DataFrame(drows), a.outdir / "per_donor_retention.tsv")
    atomic_df(pd.DataFrame(dcrows), a.outdir / "per_donor_category.tsv.gz")
    atomic_df(pd.DataFrame({"sample_id": samples, "sex": sex, "chrY_nonPAR_fl": chrY_nonpar_fl,
                            "chrY_PAR_fl_before_merge": chrY_par_fl, "total_fl": base.sample_fl}),
              a.outdir / "chrY_fl_by_donor.tsv")
    atomic_df(pd.DataFrame(merge_rows), a.outdir / "par_count_merges.tsv")
    write_json(a.outdir / "run_info.json", run_info({
        "rows_in_matrix": n_rows, "transcripts_after_par_merge": base.n_tx,
        "chrY_par_merged_away": len(par.merge), "scenarios": scen, "thresholds": thresholds,
        "female_fl_on_chrY_nonPAR": int(chrY_nonpar_fl[sex == "Female"].sum()),
        "chrY_nonPAR_transcripts_with_female_fl": chrY_nonpar_tx_female,
        "female_fl_on_chrY_PAR": int(chrY_par_fl[sex == "Female"].sum()),
        "inputs": {"counts": a.counts, "audit": a.audit, "par_map": a.par_map}}))
    done.write_text("ok\n")
    log.info("Done: %s", pd.DataFrame(rows)[["scenario", "transcripts", "genes", "pct_fl_reads"]].to_string())


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        setup_logging("scenario_eval").exception("Failed: %s", e)
        sys.exit(1)
