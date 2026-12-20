#!/usr/bin/env python3
"""CWOW with_sr cohort confidence filter (Step 4), several scenarios in one pass.

Ported from OLD_without_sr/PreSR_pass1_Scalable_CohortConfidenceFilter_rescuedLR_274_v1.py.
A transcript passes a scenario when it has >= min_fl FL reads in >= min_samples
samples (optionally also a minimum cohort FL total and allowed structural
categories). The merged GTF and the count matrix are each read once; every
scenario is evaluated in the same pass.

Outputs, under --outdir (prefix defaults to CWOW_with_sr_n276):
  <scenario>/<prefix>.confidence_filtered.gtf.gz
  <scenario>/<prefix>.confidence_filtered.counts.tsv.gz
  <scenario>/<prefix>.transcript_to_gene.tsv.gz
  <scenario>/<prefix>.filter_summary.json
  <prefix>.filter_audit.tsv.gz      one row per count-matrix transcript: gene,
                                    structural category, total FL, samples with
                                    >= N FL for every threshold used, pass flag
                                    per scenario
  <prefix>.scenario_summary.tsv     retained transcripts/genes per scenario

Scenarios are given as --scenario NAME:MIN_FL:MIN_SAMPLES (repeatable).
"""
import argparse
import gzip
import json
import logging
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd

LOG = logging.getLogger("cohort_filter_with_sr")
TX_RE = re.compile(r'transcript_id "([^"]+)"')
GENE_RE = re.compile(r'gene_id "([^"]+)"')


def open_text(path, mode="rt", level=4):
    if str(path).endswith(".gz"):
        return gzip.open(path, mode, compresslevel=level) if "w" in mode else gzip.open(path, mode)
    return open(path, mode)


def parse_scenario(text):
    parts = text.split(":")
    if len(parts) != 3 or not re.fullmatch(r"[A-Za-z0-9_.-]+", parts[0]):
        raise argparse.ArgumentTypeError(f"Scenario must be NAME:MIN_FL:MIN_SAMPLES, got {text!r}")
    name, min_fl, min_samples = parts[0], int(parts[1]), int(parts[2])
    if min_fl < 1 or min_samples < 1:
        raise argparse.ArgumentTypeError(f"Thresholds must be >= 1 in {text!r}")
    return {"name": name, "min_fl_reads": min_fl, "min_samples": min_samples}


def get_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--merged-gtf", required=True, type=Path)
    p.add_argument("--counts", required=True, type=Path,
                   help="Unfiltered FL count matrix (rows = merged transcripts, columns = samples)")
    p.add_argument("--classification", type=Path,
                   help="IsoMatch post-merge classification; adds structural_category to the audit "
                        "and is required for --allowed-categories")
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--prefix", default="CWOW_with_sr_n276")
    p.add_argument("--scenario", dest="scenarios", type=parse_scenario, action="append", required=True)
    p.add_argument("--min-total-reads", type=int, default=0, help="Applied to every scenario")
    p.add_argument("--allowed-categories", nargs="+",
                   help="Exact structural_category labels to retain in every scenario; omit to retain all")
    p.add_argument("--expected-samples", type=int, required=True)
    p.add_argument("--sample-manifest", type=Path,
                   help="Sample IDs in the first column (TSV, no header); must equal the matrix columns")
    p.add_argument("--chunksize", type=int, default=100000)
    p.add_argument("--allow-unmapped-counts", action="store_true",
                   help="Allow count IDs absent from the GTF (excluded, reason not_in_gtf)")
    p.add_argument("--overwrite", action="store_true")
    return p.parse_args()


def read_gtf_genes(path):
    """transcript_id -> gene_id from transcript features (IsoMatch writes one per transcript)."""
    tx, genes = [], []
    with open_text(path) as fh:
        for lineno, line in enumerate(fh, 1):
            if line.startswith("#"):
                continue
            fields = line.split("\t", 9)
            if len(fields) < 9:
                if line.strip():
                    raise ValueError(f"Malformed GTF line {lineno}")
                continue
            if fields[2] != "transcript":
                continue
            t, g = TX_RE.search(fields[8]), GENE_RE.search(fields[8])
            if not t or not g:
                raise ValueError(f"Missing transcript_id/gene_id on GTF line {lineno}")
            tx.append(t.group(1))
            genes.append(g.group(1))
    gene_map = pd.Series(genes, index=pd.Index(tx, name="transcript_id"), dtype=object)
    if gene_map.index.has_duplicates:
        raise ValueError(f"Duplicate transcript features in GTF, e.g. {gene_map.index[gene_map.index.duplicated()][:5].tolist()}")
    LOG.info("GTF: %s transcripts in %s genes", f"{len(gene_map):,}", f"{gene_map.nunique():,}")
    return gene_map


def read_classification(path):
    header = pd.read_csv(path, sep="\t", comment="#", nrows=0).columns.tolist()
    id_col = next((c for c in ("isoform_id", "isoform", "transcript_id", "p_id") if c in header), None)
    if not id_col or "structural_category" not in header:
        raise ValueError(f"Classification needs an ID and structural_category column; got {header[:20]}")
    df = pd.read_csv(path, sep="\t", comment="#", usecols=[id_col, "structural_category"], dtype=str)
    df = df.drop_duplicates()
    if df[id_col].duplicated().any():
        raise ValueError(f"Conflicting structural_category for {df.loc[df[id_col].duplicated(), id_col].iloc[0]}")
    LOG.info("Classification: %s transcripts", f"{len(df):,}")
    return df.set_index(id_col)["structural_category"]


def main():
    a = get_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    scen = a.scenarios
    names = [s["name"] for s in scen]
    if len(set(names)) != len(names):
        raise ValueError(f"Duplicate scenario names: {names}")
    if a.min_total_reads < 0 or a.chunksize < 1:
        raise ValueError("Invalid --min-total-reads or --chunksize")
    if a.allowed_categories and not a.classification:
        raise ValueError("--allowed-categories requires --classification")
    for f in [a.merged_gtf, a.counts] + ([a.classification] if a.classification else []):
        if not f.is_file():
            raise FileNotFoundError(f)

    files = ("confidence_filtered.gtf.gz", "confidence_filtered.counts.tsv.gz",
             "transcript_to_gene.tsv.gz", "filter_summary.json")
    out = {s["name"]: {f: a.outdir / s["name"] / f"{a.prefix}.{f}" for f in files} for s in scen}
    audit_path = a.outdir / f"{a.prefix}.filter_audit.tsv.gz"
    table_path = a.outdir / f"{a.prefix}.scenario_summary.tsv"
    all_paths = [p for d in out.values() for p in d.values()] + [audit_path, table_path]
    if not a.overwrite and any(p.exists() for p in all_paths):
        raise FileExistsError("Outputs already exist; use --overwrite to replace")
    for s in scen:
        (a.outdir / s["name"]).mkdir(parents=True, exist_ok=True)

    LOG.info("Scenarios: %s", ", ".join(f"{s['name']} (>= {s['min_fl_reads']} FL in >= {s['min_samples']} samples)" for s in scen))
    gene_map = read_gtf_genes(a.merged_gtf)
    categories = read_classification(a.classification) if a.classification else None
    if categories is not None:
        missing = gene_map.index.difference(categories.index)
        if len(missing):
            msg = f"{len(missing):,} GTF transcripts lack a structural_category (e.g. {missing[:5].tolist()})"
            if a.allowed_categories:
                raise ValueError(msg)
            LOG.warning("%s; reported as NA in the audit", msg)

    # ---- Sample checks ------------------------------------------------------
    with open_text(a.counts) as fh:
        header = fh.readline().rstrip("\n").split("\t")
    samples = header[1:]
    if not samples or any(not s for s in samples) or len(samples) != len(set(samples)):
        raise ValueError("Missing or duplicate sample names in count matrix header")
    if len(samples) != a.expected_samples:
        raise ValueError(f"Count matrix has {len(samples)} samples; expected {a.expected_samples}")
    if a.sample_manifest:
        expected = set(pd.read_csv(a.sample_manifest, sep="\t", header=None, dtype=str).iloc[:, 0].str.strip())
        if set(samples) != expected:
            raise ValueError(f"Manifest mismatch: missing={sorted(expected - set(samples))[:10]}, "
                             f"extra={sorted(set(samples) - expected)[:10]}")
    LOG.info("Count matrix: %s samples", len(samples))

    # ---- Count matrix: one streaming pass for all scenarios -----------------
    thresholds = sorted({s["min_fl_reads"] for s in scen} | {1})
    keep_mask = {}                      # transcript_id -> bitmask of passing scenarios
    n_total, n_in_gtf, seen = 0, 0, set()
    reasons = {s["name"]: {"not_in_gtf": 0, "category": 0, "sample_support": 0, "total_reads": 0, "pass": 0} for s in scen}
    count_fh = {s["name"]: open_text(out[s["name"]]["confidence_filtered.counts.tsv.gz"], "wt") for s in scen}
    try:
        for fh in count_fh.values():
            fh.write("transcript_id\t" + "\t".join(samples) + "\n")
        with open_text(audit_path, "wt") as audit:
            audit.write("\t".join(["transcript_id", "gene_id", "structural_category", "total_fl_reads"]
                                  + [f"n_samples_fl_ge{t}" for t in thresholds]
                                  + [f"pass_{n}" for n in names]) + "\n")
            reader = pd.read_csv(a.counts, sep="\t", chunksize=a.chunksize, dtype={header[0]: str},
                                 engine="c", low_memory=False)
            for chunk in reader:
                if list(chunk.columns[1:]) != samples:
                    raise ValueError("Unexpected sample columns in count matrix chunk")
                ids = chunk.iloc[:, 0].astype(str)
                if ids.duplicated().any() or not seen.isdisjoint(ids):
                    raise ValueError("Duplicate transcript IDs in count matrix")
                seen.update(ids)
                vals = chunk.iloc[:, 1:]
                if not all(np.issubdtype(t, np.integer) for t in vals.dtypes):
                    raise ValueError("Counts must be integers (non-integer or missing values found)")
                arr = vals.to_numpy(dtype=np.int64)
                if (arr < 0).any():
                    raise ValueError("Negative counts found")

                totals = arr.sum(axis=1)
                support = {t: (arr >= t).sum(axis=1) for t in thresholds}
                genes = gene_map.reindex(ids.to_numpy())
                in_gtf = genes.notna().to_numpy()
                if not in_gtf.all() and not a.allow_unmapped_counts:
                    raise ValueError(f"Count transcripts missing from GTF, e.g. {ids[~in_gtf].iloc[:5].tolist()}")
                cats = categories.reindex(ids.to_numpy()) if categories is not None else pd.Series(np.nan, index=ids.to_numpy())
                cat_ok = cats.isin(a.allowed_categories).to_numpy() if a.allowed_categories else np.ones(len(ids), bool)
                tot_ok = totals >= a.min_total_reads

                pass_cols, bitmask = [], np.zeros(len(ids), dtype=np.int64)
                for k, s in enumerate(scen):
                    sup_ok = support[s["min_fl_reads"]] >= s["min_samples"]
                    passed = in_gtf & cat_ok & tot_ok & sup_ok
                    r = reasons[s["name"]]
                    r["not_in_gtf"] += int((~in_gtf).sum())
                    r["category"] += int((~cat_ok).sum())
                    r["sample_support"] += int((~sup_ok).sum())
                    r["total_reads"] += int((~tot_ok).sum())
                    r["pass"] += int(passed.sum())
                    if passed.any():
                        chunk.loc[passed].to_csv(count_fh[s["name"]], sep="\t", header=False, index=False)
                    bitmask[passed] |= 1 << k
                    pass_cols.append(passed.astype(np.int8))
                for tid, m in zip(ids[bitmask > 0], bitmask[bitmask > 0]):
                    keep_mask[tid] = int(m)

                audit_df = pd.DataFrame({"transcript_id": ids.to_numpy(),
                                         "gene_id": genes.fillna("NA").to_numpy(),
                                         "structural_category": cats.fillna("NA").to_numpy(),
                                         "total_fl_reads": totals})
                for t in thresholds:
                    audit_df[f"n_samples_fl_ge{t}"] = support[t]
                for n, pc in zip(names, pass_cols):
                    audit_df[f"pass_{n}"] = pc
                audit_df.to_csv(audit, sep="\t", header=False, index=False)
                n_total += len(ids)
                n_in_gtf += int(in_gtf.sum())
                LOG.info("Processed %s count rows", f"{n_total:,}")
    finally:
        for fh in count_fh.values():
            fh.close()
    del seen

    # ---- GTF: one streaming pass for all scenarios --------------------------
    LOG.info("Writing filtered GTFs")
    gtf_fh = {s["name"]: open_text(out[s["name"]]["confidence_filtered.gtf.gz"], "wt") for s in scen}
    gtf_ids = {s["name"]: set() for s in scen}
    try:
        with open_text(a.merged_gtf) as fin:
            for line in fin:
                if line.startswith("#"):
                    for fh in gtf_fh.values():
                        fh.write(line)
                    continue
                if not line.strip():
                    continue
                t = TX_RE.search(line)
                m = keep_mask.get(t.group(1), 0) if t else 0
                if not m:
                    continue
                for k, s in enumerate(scen):
                    if m >> k & 1:
                        gtf_fh[s["name"]].write(line)
                        gtf_ids[s["name"]].add(t.group(1))
    finally:
        for fh in gtf_fh.values():
            fh.close()

    # ---- Per-scenario maps, checks and summaries ----------------------------
    rows = []
    for k, s in enumerate(scen):
        n = s["name"]
        kept = sorted(t for t, m in keep_mask.items() if m >> k & 1)
        if gtf_ids[n] != set(kept):
            raise RuntimeError(f"[{n}] filtered GTF and count matrix transcript IDs differ")
        del gtf_ids[n]
        t2g = pd.DataFrame({"transcript_id": kept, "gene_id": gene_map.reindex(kept).to_numpy()})
        with open_text(out[n]["transcript_to_gene.tsv.gz"], "wt") as fh:
            t2g.to_csv(fh, sep="\t", index=False)
        cat_counts = (categories.reindex(kept).fillna("NA").value_counts().to_dict()
                      if categories is not None else None)
        summary = {
            "scenario": n,
            "input_count_rows": n_total,
            "gtf_transcripts": int(len(gene_map)),
            "gtf_transcripts_without_count_rows": int(len(gene_map) - n_in_gtf),
            "retained_transcripts": len(kept),
            "retained_genes": int(t2g["gene_id"].nunique()),
            "count_matrix_samples": len(samples),
            "thresholds": {"min_fl_reads": s["min_fl_reads"], "min_samples": s["min_samples"],
                           "min_total_reads": a.min_total_reads, "allowed_categories": a.allowed_categories},
            "reason_counts_nonexclusive": reasons[n],
            "retained_by_structural_category": cat_counts,
            "inputs": {"merged_gtf": str(a.merged_gtf), "counts": str(a.counts),
                       "classification": str(a.classification) if a.classification else None},
            "note": "Cohort catalog QC, not DE-specific independent filtering.",
        }
        out[n]["filter_summary.json"].write_text(json.dumps(summary, indent=2) + "\n")
        rows.append({"scenario": n, "min_fl_reads": s["min_fl_reads"], "min_samples": s["min_samples"],
                     "min_total_reads": a.min_total_reads, "retained_transcripts": len(kept),
                     "retained_genes": summary["retained_genes"],
                     "pct_of_count_rows": round(100 * len(kept) / n_total, 2) if n_total else 0})
        LOG.info("[%s] retained %s of %s transcripts (%s genes)", n, f"{len(kept):,}", f"{n_total:,}",
                 f"{summary['retained_genes']:,}")
    pd.DataFrame(rows).to_csv(table_path, sep="\t", index=False)
    LOG.info("Scenario summary: %s", table_path)
    LOG.info("Audit: %s", audit_path)


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        LOG.exception("Filtering failed: %s", e)
        sys.exit(1)
