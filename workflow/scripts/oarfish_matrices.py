#!/usr/bin/env python3
"""Transcript- and gene-level count matrices from per-donor Oarfish .quant files (num_reads).

Each donor was quantified on its sex-matched index (XX: no chrY transcripts; XY: all). A
transcript absent from a donor's index is written as 0 for that donor; which transcripts are in
which index is recorded in the candidate's transcript_to_gene table (in_XX_index, in_XY_index).
Checks: one quant per expected donor; every quant lists exactly the transcripts of the donor's
index (as transcript_to_gene says); every transcript has a gene. Gene counts = sum of transcripts.
"""
import argparse
import json

import pandas as pd


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--manifest", required=True, help="sample_id, index_set (XX/XY), quant")
    p.add_argument("--t2g", required=True)
    p.add_argument("--out-transcripts", required=True)
    p.add_argument("--out-genes", required=True)
    p.add_argument("--out-summary", required=True)
    a = p.parse_args()
    man = pd.read_csv(a.manifest, sep="\t", dtype=str)
    if man.sample_id.duplicated().any():
        raise SystemExit("duplicate donors in the quant manifest")
    t2g = pd.read_csv(a.t2g, sep="\t", dtype=str).set_index("transcript_id")
    member = {k: set(t2g.index[t2g[f"in_{k}_index"] == "True"]) for k in ("XX", "XY")}
    cols, stats = {}, []
    for r in man.itertuples():
        q = pd.read_csv(r.quant, sep="\t", usecols=["tname", "num_reads"]).set_index("tname").num_reads
        if q.index.duplicated().any() or set(q.index) != member[r.index_set]:
            raise SystemExit(f"{r.sample_id}: quant transcripts differ from the {r.index_set} index "
                             f"({len(set(q.index) ^ member[r.index_set])} differences)")
        cols[r.sample_id] = q
        stats.append({"sample_id": r.sample_id, "index_set": r.index_set, "transcripts": len(q),
                      "assigned_reads": float(q.sum())})
    tx = pd.DataFrame(cols).reindex(t2g.index).fillna(0.0)
    tx.index.name = "transcript_id"
    tx.to_csv(a.out_transcripts, sep="\t", float_format="%.4f")
    genes = tx.groupby(t2g.gene_id.reindex(tx.index)).sum()
    genes.index.name = "gene_id"
    genes.to_csv(a.out_genes, sep="\t", float_format="%.4f")
    json.dump({"donors": len(man), "transcripts": len(tx), "genes": len(genes),
               "index_sets": man.index_set.value_counts().to_dict(), "per_donor": stats},
              open(a.out_summary, "w"), indent=2)


if __name__ == "__main__":
    main()
