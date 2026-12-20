#!/usr/bin/env python3
"""CWOW 08 step 05: combine IsoQuant chromosome chunks of one read set (light).

Inputs: <run-dir>/chunk_<k>/<set>/ for every chunk in chunks_<set>.tsv (each chunk must have
.done). Each chromosome is in exactly one chunk, so the outputs are concatenated; transcript
and gene IDs must be unique across chunks (checked; the run stops otherwise).

Outputs (--outdir, prefix isoquant.<set>):
  .transcript_models.gtf.gz          all discovered expressed models (known GENCODE + novel)
  .novel.gtf                         novel models only (transcript_id not in GENCODE v38);
                                     input of 06 (SQANTI3 + 07 structural filter)
  .novel.transcript_ids.txt
  .discovered_transcript_counts.tsv.gz / .discovered_gene_counts.tsv.gz
                                     per-donor read counts of the discovered models
  .reference_transcript_counts.tsv.gz / .reference_gene_counts.tsv.gz
                                     per-donor counts of GENCODE transcripts / genes
  .novel_vs_known.SQANTI-like.tsv.gz IsoQuant's own novel-vs-known comparison
  .audit.tsv.gz                      one row per discovered model: transcript_id, gene_id,
                                     is_novel, n_exons, total_fl_reads (= IsoQuant read count,
                                     summed over donors), n_donors_fl_ge1, n_donors_fl_ge3.
                                     Column names match the 07 audit so 07_StructuralFilter.py can read it.
  .summary.json                      models, novel models/genes, reads, per-chunk run stats
"""
import argparse
import glob
import gzip
import json
import re
import shutil
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "07_reference_curation"))
from curation_lib import atomic_df, run_info, setup_logging, write_json  # noqa: E402

TID = re.compile(r'transcript_id "([^"]+)"')
GID = re.compile(r'gene_id "([^"]+)"')


def read_matrix(path):
    m = pd.read_csv(path, sep="\t", low_memory=False)
    m = m.rename(columns={m.columns[0]: "feature_id"})
    return m


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--set", required=True)
    p.add_argument("--run-dir", required=True, type=Path, help="02_isoquant/<set>")
    p.add_argument("--chunks", required=True, help="chunks_<set>.tsv")
    p.add_argument("--samples", required=True, help="samples_<set>.tsv")
    p.add_argument("--gencode-gtf", required=True)
    p.add_argument("--outdir", required=True, type=Path)
    a = p.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    log = setup_logging("isoquant_combine", a.outdir / "05_CombineChunks.log")
    pre = a.outdir / f"isoquant.{a.set}"
    S = a.set

    chunks = pd.read_csv(a.chunks, sep="\t")
    donors = pd.read_csv(a.samples, sep="\t").sample_id.tolist()
    dirs = []
    for k in chunks.chunk_id:
        d = a.run_dir / f"chunk_{k}"
        if not (d / ".done").exists():
            raise FileNotFoundError(f"Chunk {k} not finished (04): {d}")
        dirs.append(d / S)

    gencode_tx = set()
    with open(a.gencode_gtf) as fh:
        for line in fh:
            if "\ttranscript\t" in line:
                gencode_tx.add(TID.search(line).group(1))
    log.info("GENCODE transcripts: %s", f"{len(gencode_tx):,}")

    # ---- GTF
    tx_gene, tx_exons, seen_g = {}, {}, {}
    with gzip.open(f"{pre}.transcript_models.gtf.gz", "wt") as fo, open(f"{pre}.novel.gtf.tmp", "w") as fn:
        for k, d in zip(chunks.chunk_id, dirs):
            gtf = d / f"{S}.transcript_models.gtf"
            local = set()
            with open(gtf) as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    f = line.split("\t")
                    if len(f) < 9 or f[2] == "gene":
                        fo.write(line)
                        if len(f) >= 9:
                            g = GID.search(f[8]).group(1)
                            if seen_g.setdefault(g, k) != k:
                                raise ValueError(f"Gene {g} in chunks {seen_g[g]} and {k}")
                        continue
                    t = TID.search(f[8]).group(1)
                    if f[2] == "transcript":
                        if t in tx_gene and t not in local:
                            raise ValueError(f"Transcript {t} appears in more than one chunk")
                        local.add(t)
                        tx_gene[t] = GID.search(f[8]).group(1)
                        tx_exons[t] = 0
                    elif f[2] == "exon":
                        tx_exons[t] = tx_exons.get(t, 0) + 1
                    fo.write(line)
                    if t not in gencode_tx:
                        fn.write(line)
    Path(f"{pre}.novel.gtf.tmp").replace(f"{pre}.novel.gtf")
    novel = sorted(t for t in tx_gene if t not in gencode_tx)
    Path(f"{pre}.novel.transcript_ids.txt").write_text("\n".join(novel) + "\n")
    log.info("Models: %s (%s novel)", f"{len(tx_gene):,}", f"{len(novel):,}")

    # ---- counts
    out_counts = {}
    for key, pat in {"discovered_transcript": "discovered_transcript_grouped_*counts.tsv",
                     "discovered_gene": "discovered_gene_grouped_*counts.tsv",
                     "reference_transcript": "transcript_grouped_*counts.tsv",
                     "reference_gene": "gene_grouped_*counts.tsv"}.items():
        parts = []
        for d in dirs:
            hits = [h for h in glob.glob(str(d / f"{S}.{pat}"))
                    if not h.endswith(".linear.tsv")
                    and (Path(h).name.startswith(f"{S}.discovered_") == key.startswith("discovered"))]
            if len(hits) != 1:
                raise FileNotFoundError(f"Expected one {key} counts file in {d}, found {hits}")
            parts.append(read_matrix(hits[0]))
        cols = [list(x.columns) for x in parts]
        if any(c != cols[0] for c in cols):
            raise ValueError(f"{key}: chunks have different columns")
        m = pd.concat(parts, ignore_index=True)
        if key.startswith("discovered"):
            dup = m.feature_id[m.feature_id.duplicated()]
            if len(dup):
                raise ValueError(f"{key}: {len(dup)} duplicated IDs across chunks, e.g. {dup.iloc[0]}")
        else:   # GENCODE features may be listed (with zeros) in every chunk: sum over chunks
            m = m.groupby("feature_id", sort=False).sum().reset_index()
        missing = [x for x in donors if x not in m.columns]
        if missing:
            raise ValueError(f"{key}: donor columns missing, e.g. {missing[:3]}; columns {list(m.columns)[:5]}")
        m = m[["feature_id"] + donors]
        atomic_df(m, Path(f"{pre}.{key}_counts.tsv.gz"))
        out_counts[key] = m
        log.info("%s counts: %s features x %d donors", key, f"{len(m):,}", len(donors))

    sq = [d / f"{S}.novel_vs_known.SQANTI-like.tsv" for d in dirs]
    if all(x.exists() for x in sq):
        atomic_df(pd.concat([pd.read_csv(x, sep="\t", low_memory=False) for x in sq], ignore_index=True),
                  Path(f"{pre}.novel_vs_known.SQANTI-like.tsv.gz"))

    # ---- audit (07 column names)
    dt = out_counts["discovered_transcript"].set_index("feature_id")
    au = pd.DataFrame({"transcript_id": list(tx_gene)})
    au["gene_id"] = au.transcript_id.map(tx_gene)
    au["is_novel"] = ~au.transcript_id.isin(gencode_tx)
    au["n_exons"] = au.transcript_id.map(tx_exons)
    x = dt.reindex(au.transcript_id).fillna(0)
    au["total_fl_reads"] = x.sum(axis=1).round(2).to_numpy()
    au["n_donors_fl_ge1"] = (x >= 1).sum(axis=1).to_numpy()
    au["n_donors_fl_ge3"] = (x >= 3).sum(axis=1).to_numpy()
    nocount = int((~au.transcript_id.isin(dt.index)).sum())
    if nocount:
        log.warning("%d GTF models have no row in the discovered counts", nocount)
    atomic_df(au, Path(f"{pre}.audit.tsv.gz"))

    stats = []
    for k, d in zip(chunks.chunk_id, dirs):
        js = d / f"{S}.summary_stats.json"
        rs = d.parent.parent / f"chunk_{k}.run_stats.json"
        stats.append({"chunk": int(k), "summary_stats": json.loads(js.read_text()) if js.exists() else None,
                      "run_stats": json.loads(rs.read_text()) if rs.exists() else None})
        for f in ("isoquant.log",):
            src = d.parent / f
            if src.exists():
                shutil.copy(src, a.outdir / f"chunk_{k}.{f}")
    nv = au[au.is_novel]
    write_json(Path(f"{pre}.summary.json"), run_info({
        "set": S, "donors": len(donors), "chunks": len(dirs),
        "models": len(au), "known_models": int((~au.is_novel).sum()), "novel_models": len(nv),
        "novel_multi_exon": int((nv.n_exons > 1).sum()), "novel_mono_exon": int((nv.n_exons == 1).sum()),
        "genes_with_novel_models": int(nv.gene_id.nunique()),
        "novel_genes": int(nv.gene_id[~nv.gene_id.str.startswith("ENSG")].nunique()),
        "reads_in_discovered_models": float(au.total_fl_reads.sum()),
        "reads_in_novel_models": float(nv.total_fl_reads.sum()),
        "novel_models_ge3_reads_in_ge3_donors": int((nv.n_donors_fl_ge3 >= 3).sum()),
        "per_chunk": stats}))
    log.info("Novel: %s models (%s multi-exon) in %s genes; %.1f%% of model reads",
             f"{len(nv):,}", f"{int((nv.n_exons > 1).sum()):,}", f"{nv.gene_id.nunique():,}",
             100 * nv.total_fl_reads.sum() / max(au.total_fl_reads.sum(), 1))


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        setup_logging("isoquant_combine").exception("Failed: %s", e)
        sys.exit(1)
