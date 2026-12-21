#!/usr/bin/env python3
"""CWOW 07 step 08: build candidate Oarfish reference transcriptomes.

candidate = cohort confidence (scenario pass in the PAR-adjusted audit, 03)
          AND structural confidence (07 decisions on the SQANTI3_SCENARIO set)
          AND valid coordinates (IsoMatch wrote 3 single-exon models with end < start; excluded,
              reason invalid_coordinates; overlapping valid models cover their loci)
          AND an extractable sequence (N fraction <= --max-n-fraction).
Every candidate scenario must be a subset of the scenario SQANTI3 was run on; the structural
decisions are reused for the stricter scenarios only after 09 has shown that they do not
depend on transcriptome composition.

Per candidate (<outdir>/<name>/<prefix>.<name>.*):
  gtf.gz                    IsoMatch structures; ISOMT/ISOMG IDs kept; chrY PAR changes applied
  transcripts.fa.gz         all catalog transcripts, gffread -w from the unmasked primary assembly
  XY.transcripts.fa.gz      Oarfish FASTA for male donors: catalog + chrY GENCODE supplement
  XX.transcripts.fa.gz      Oarfish FASTA for female donors: catalog without chrY transcripts
  gencode_supplement.gtf.gz the chrY GENCODE models in the XY FASTA (genes hidden from male
                            discovery by the XY-genome masking; built by 00b)
  transcript_to_gene.tsv.gz transcript_id, gene_id (ISOMG; ENSG for the supplement), gene_name
                            (SQANTI3 associated_gene translated from
                            GENCODE gene_id to gene_name; GENCODE name for the supplement), chrom,
                            source (catalog / gencode_supplement), in_XX_index, in_XY_index
Sequences shared by the XX and XY FASTAs are identical (same IDs, same genome), so X-linked and
autosomal counts are comparable between sexes; chrY transcripts are structural zeros in females.
  counts.tsv.gz             PAR-adjusted IsoMatch FL counts (276 donors)
  sqanti3_classification.tsv.gz  cohort SQANTI3 rows (+ ISOMG gene_id)
  inclusion_table.tsv.gz    every transcript of the SQANTI3 set + PAR-merged chrY IDs:
                            cohort_pass, structural_pass, failed checks, final decision, reason
  summary.json, sha256sums.txt, .done
"""
import argparse
import gzip
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from curation_lib import (GENE_RE, TX_RE, ParMap, atomic_df, open_text, run_info, setup_logging,  # noqa: E402
                          sha256sum, write_json)


def read_fasta_stats(path):
    """transcript -> (length, n_N); also checks for duplicate records."""
    stats, name, ln, nn = {}, None, 0, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    stats[name] = (ln, nn)
                name, ln, nn = line[1:].split()[0], 0, 0
                if name in stats:
                    raise ValueError(f"Duplicate FASTA record {name}")
            else:
                s = line.strip()
                ln += len(s)
                nn += s.upper().count("N")
    if name is not None:
        stats[name] = (ln, nn)
    return stats


def load_y_supplement(gtf, fa, genes_tsv, max_n, log):
    """chrY GENCODE supplement: transcript -> gene, name, span; sequences validated vs exons."""
    genes = pd.read_csv(genes_tsv, sep="\t", dtype=str).set_index("gene_id")
    tx, exon_len, lines = {}, defaultdict(int), defaultdict(list)
    with open_text(gtf) as fh:
        for line in fh:
            f = line.split("\t")
            t = TX_RE.search(line).group(1)
            g = GENE_RE.search(f[8]).group(1)
            if f[0] != "chrY":
                raise ValueError(f"supplement transcript {t} is not on chrY")
            tx.setdefault(t, {"gene_id": g, "start": int(f[3]), "end": int(f[4]), "strand": f[6]})
            if f[2] == "exon":
                exon_len[t] += int(f[4]) - int(f[3]) + 1
            lines[t].append(line)
    st = read_fasta_stats(fa)
    if set(st) != set(tx):
        raise RuntimeError(f"supplement FASTA and GTF disagree: {len(set(tx) ^ set(st))} IDs")
    bad = [t for t in tx if st[t][0] != exon_len[t]]
    if bad:
        raise RuntimeError(f"supplement sequences differ in length from their exons: {bad[:3]}")
    nfail = {t for t in tx if st[t][1] / st[t][0] > max_n}
    if nfail:
        log.warning("chrY supplement: %d transcripts exceed the N fraction; excluded", len(nfail))
    # explicit columns: the supplement is empty with the chrY-PAR-masked XY genome
    df = pd.DataFrame.from_dict(tx, orient="index", columns=["gene_id", "start", "end", "strand"])
    df["gene_name"] = df.gene_id.map(genes.gene_name)
    df["length"] = [st[t][0] for t in df.index]
    df = df.drop(index=list(nfail))
    log.info("chrY supplement: %d transcripts of %d genes", len(df), df.gene_id.nunique())
    return {"df": df, "lines": lines, "fa": fa}


def gencode_gene_names(gtf):
    """GENCODE gene_id (versioned and unversioned) -> gene_name."""
    names = {}
    with open_text(gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            if f[2] != "gene":
                continue
            g = GENE_RE.search(f[8]).group(1)
            i = f[8].find('gene_name "')
            if i >= 0:
                n = f[8][i + 11:f[8].index('"', i + 11)]
                names[g] = n
                names[g.split(".")[0]] = n
    return names


def to_gene_names(assoc, names):
    """SQANTI3 associated_gene -> gene names. Cohort SQANTI3 reports GENCODE gene_ids; fusions
    are '<id>_<id>'. Only ENSG tokens are translated; novelGene_* etc. are kept as they are."""
    if not isinstance(assoc, str):
        return assoc
    return "_".join(names.get(x, x) if x.startswith("ENSG") else x for x in assoc.split("_"))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--merged-gtf", required=True)
    p.add_argument("--par-map", required=True)
    p.add_argument("--audit", required=True)
    p.add_argument("--counts", required=True, help="PAR-adjusted counts of the SQANTI3 scenario (03)")
    p.add_argument("--decisions", required=True, help="07 structural_decisions.tsv.gz")
    p.add_argument("--classification", required=True, help="cohort SQANTI3 classification")
    p.add_argument("--genome", required=True)
    p.add_argument("--gffread", default="gffread")
    p.add_argument("--candidate", action="append", required=True, help="NAME:SCENARIO")
    p.add_argument("--gencode-gtf", required=True, help="GENCODE GTF given to SQANTI3 (gene_id -> gene_name)")
    p.add_argument("--y-supplement-gtf", required=True, help="00b chrY GENCODE supplement GTF")
    p.add_argument("--y-supplement-fa", required=True, help="00b chrY GENCODE supplement FASTA")
    p.add_argument("--y-supplement-genes", required=True, help="00b chrY supplement gene table")
    p.add_argument("--max-n-fraction", type=float, default=0.01)
    p.add_argument("--prefix", default="CWOW_with_sr_n276")
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    log = setup_logging("build_candidates", a.outdir / "08_BuildCandidates.log")
    cands = dict(c.split(":") for c in a.candidate)
    todo = {n: s for n, s in cands.items() if a.overwrite or not (a.outdir / n / ".done").exists()}
    if not todo:
        log.info("All candidates complete")
        return
    par = ParMap(a.par_map)
    supp = load_y_supplement(a.y_supplement_gtf, a.y_supplement_fa, a.y_supplement_genes, a.max_n_fraction, log)

    dec = pd.read_csv(a.decisions, sep="\t", usecols=["transcript_id", "structural_category", "subcategory",
                                                      "structural_pass", "failed_checks", "flags"],
                      dtype={"transcript_id": str}, keep_default_na=False).set_index("transcript_id")
    dec["structural_pass"] = dec["structural_pass"].astype(str).str.upper().eq("TRUE")
    universe = set(dec.index)
    au_cols = ["transcript_id", "gene_id", "total_fl_reads"] + [f"pass_{s}" for s in set(todo.values())]
    au = pd.concat(ch[ch.transcript_id.isin(universe) | ch[[f"pass_{s}" for s in set(todo.values())]].any(axis=1)]
                   for ch in pd.read_csv(a.audit, sep="\t", usecols=au_cols, dtype={"transcript_id": str},
                                         chunksize=1_000_000)).set_index("transcript_id")
    for n, s in todo.items():
        outside = set(au.index[au[f"pass_{s}"] == 1]) - universe
        if outside:
            raise ValueError(f"{n}: {len(outside)} transcripts pass {s} but were not given to SQANTI3; "
                             f"the candidate scenario must be a subset of the SQANTI3 scenario")
    sel = {n: set(au.index[(au[f"pass_{s}"] == 1)]) & set(dec.index[dec.structural_pass]) for n, s in todo.items()}

    # ---- GTF (one pass for all candidates)
    for n in todo:
        (a.outdir / n).mkdir(exist_ok=True)
    pre = {n: a.outdir / n / f"{a.prefix}.{n}" for n in todo}
    member = defaultdict(list)
    for n, ids in sel.items():
        for t in ids:
            member[t].append(n)
    raw_gtf = {n: open(f"{pre[n]}.unfiltered.gtf", "w") for n in todo}
    exon_len, tx_gene, tx_chrom, tx_span = defaultdict(int), {}, {}, {}
    invalid = set()   # IsoMatch records with end < start (gffread refuses them; coordinates unusable)
    try:
        with open_text(a.merged_gtf) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                m = TX_RE.search(line)
                if not m or m.group(1) not in member:
                    continue
                t = m.group(1)
                new = par.rewrite_gtf_line(line, t)
                if new is None:
                    raise RuntimeError(f"{t} is merged away in the PAR map but selected")
                f = new.split("\t")
                if int(f[4]) < int(f[3]):
                    invalid.add(t)
                    continue
                g = GENE_RE.search(f[8]).group(1)
                if tx_gene.setdefault(t, g) != g:
                    raise ValueError(f"{t} has inconsistent gene_id in the GTF")
                tx_chrom[t] = f[0]
                s0, e0 = tx_span.get(t, (int(f[3]), int(f[4]), f[6]))[:2]
                tx_span[t] = (min(s0, int(f[3])), max(e0, int(f[4])), f[6])
                if f[2] == "exon":
                    exon_len[t] += int(f[4]) - int(f[3]) + 1
                for n in member[t]:
                    raw_gtf[n].write(new)
    finally:
        for fh in raw_gtf.values():
            fh.close()
    if invalid:
        log.warning("%d selected transcripts have end < start in the IsoMatch GTF; excluded "
                    "(reason invalid_coordinates): %s", len(invalid), sorted(invalid))
        for n in todo:   # drop any of their lines written before the bad line was seen
            src = Path(f"{pre[n]}.unfiltered.gtf")
            tmp = src.with_name(src.name + ".tmp")
            with open(src) as fi, open(tmp, "w") as fo:
                fo.writelines(l for l in fi if TX_RE.search(l).group(1) not in invalid)
            tmp.replace(src)

    counts_hdr = open_text(a.counts).readline()
    cls = pd.read_csv(a.classification, sep="\t", dtype={"isoform": str}, low_memory=False)
    gnames = gencode_gene_names(a.gencode_gtf)
    if "associated_gene" in cls:
        named = cls.associated_gene.astype(str).str.startswith("ENSG").mean()
        log.info("associated_gene: %.1f%% GENCODE gene IDs -> gene_name (%d GENCODE genes)", 100 * named, len(gnames) // 2)
    for n, s in todo.items():
        ids = sel[n] - invalid
        log.info("[%s] %s transcripts after cohort + structural filters (%d with invalid coordinates removed)",
                 n, f"{len(ids):,}", len(sel[n] & invalid))
        missing = ids - set(exon_len)
        if missing:
            raise ValueError(f"[{n}] {len(missing)} selected transcripts lack exons in the GTF")
        if any(tx_chrom[t] == "chrY" and t in par.relocate for t in ids):
            raise RuntimeError(f"[{n}] relocated PAR transcript still on chrY")
        fa_raw = Path(f"{pre[n]}.unfiltered.fa")
        subprocess.run([a.gffread, "-w", str(fa_raw), "-g", a.genome, f"{pre[n]}.unfiltered.gtf"], check=True)
        st = read_fasta_stats(fa_raw)
        if set(st) != ids:
            raise RuntimeError(f"[{n}] FASTA IDs differ from GTF: {len(ids - set(st))} missing, {len(set(st) - ids)} extra")
        bad_len = [t for t in ids if st[t][0] != exon_len[t]]
        if bad_len:
            raise RuntimeError(f"[{n}] {len(bad_len)} sequences differ in length from their exons, e.g. {bad_len[:3]}")
        masked = {t for t in ids if st[t][1] / st[t][0] > a.max_n_fraction}
        if masked:
            log.warning("[%s] %d transcripts exceed N fraction %.3f; excluded", n, len(masked), a.max_n_fraction)
        final = ids - masked

        with open(f"{pre[n]}.unfiltered.gtf") as fi, gzip.open(f"{pre[n]}.gtf.gz.tmp", "wt", compresslevel=4) as fo:
            for line in fi:
                if TX_RE.search(line).group(1) in final:
                    fo.write(line)
        # chrY supplement genes must not duplicate a discovered chrY model (masking makes this
        # impossible in practice; checked anyway, same strand, any overlap)
        sdf = supp["df"]
        y_cat = [tx_span[t] for t in final if tx_chrom[t] == "chrY"]
        gsp = sdf.groupby("gene_id").agg(start=("start", "min"), end=("end", "max"), strand=("strand", "first"))
        dup_genes = {g for g, r in gsp.iterrows()
                     if any(s0 <= r.end and e0 >= r.start and sd == r.strand for s0, e0, sd in y_cat)}
        if dup_genes:
            log.warning("[%s] %d supplement genes overlap discovered chrY models; not added: %s",
                        n, len(dup_genes), sorted(sdf[sdf.gene_id.isin(dup_genes)].gene_name.unique()))
        supp_ids = set(sdf.index[~sdf.gene_id.isin(dup_genes)])
        if supp_ids & final:
            raise RuntimeError(f"[{n}] supplement IDs collide with catalog IDs")
        xx_ids = {t for t in final if tx_chrom[t] != "chrY"}

        outs = {k: gzip.open(f"{pre[n]}.{k}transcripts.fa.gz.tmp", "wt", compresslevel=4) for k in ("", "XX.", "XY.")}
        try:
            keep = None
            with open(fa_raw) as fi:
                for line in fi:
                    if line.startswith(">"):
                        t = line[1:].split()[0]
                        keep = t if t in final else None
                        line = f">{t}\n"
                    if keep:
                        outs[""].write(line)
                        outs["XY."].write(line)
                        if keep in xx_ids:
                            outs["XX."].write(line)
            keep = None
            with open(supp["fa"]) as fi:
                for line in fi:
                    if line.startswith(">"):
                        t = line[1:].split()[0]
                        keep = t if t in supp_ids else None
                        line = f">{t}\n"
                    if keep:
                        outs["XY."].write(line)
        finally:
            for fh in outs.values():
                fh.close()
        with gzip.open(f"{pre[n]}.gencode_supplement.gtf.gz.tmp", "wt", compresslevel=4) as fo:
            for t in sorted(supp_ids, key=lambda x: (sdf.at[x, "start"], x)):
                fo.writelines(supp["lines"][t])
        assoc = (dict(zip(cls.isoform, cls.associated_gene.map(lambda x: to_gene_names(x, gnames))))
                 if "associated_gene" in cls else {})
        t2g = pd.DataFrame({"transcript_id": sorted(final)})
        t2g["gene_id"] = t2g.transcript_id.map(tx_gene)
        t2g["gene_name"] = t2g.transcript_id.map(assoc)
        t2g["chrom"] = t2g.transcript_id.map(tx_chrom)
        t2g["source"] = "catalog"
        s2g = sdf.loc[sorted(supp_ids), ["gene_id", "gene_name"]].rename_axis("transcript_id").reset_index()
        s2g["chrom"], s2g["source"] = "chrY", "gencode_supplement"
        t2g = pd.concat([t2g, s2g], ignore_index=True)
        t2g["in_XX_index"] = t2g.transcript_id.isin(xx_ids)
        t2g["in_XY_index"] = True
        atomic_df(t2g, f"{pre[n]}.transcript_to_gene.tsv.gz")
        n_counts = 0
        with open_text(a.counts) as fi, gzip.open(f"{pre[n]}.counts.tsv.gz.tmp", "wt", compresslevel=4) as fo:
            fo.write(fi.readline())
            for line in fi:
                if line.split("\t", 1)[0] in final:
                    fo.write(line)
                    n_counts += 1
        sub = cls[cls.isoform.isin(final)].copy()
        sub.insert(1, "gene_id", sub.isoform.map(tx_gene))
        atomic_df(sub, f"{pre[n]}.sqanti3_classification.tsv.gz")

        inc = dec.join(au[[f"pass_{s}", "gene_id", "total_fl_reads"]], how="left").reset_index()
        inc = inc.rename(columns={f"pass_{s}": "cohort_pass"})
        inc["cohort_pass"] = inc.cohort_pass.fillna(0).astype(int).astype(bool)
        inc["sequence_ok"] = ~inc.transcript_id.isin(masked)
        inc["included"] = inc.transcript_id.isin(final)
        inc["par_action"] = inc.transcript_id.map(dict(zip(par.df.transcript_id, par.df.action))).fillna("")
        inc["reason"] = ""
        inc.loc[~inc.cohort_pass, "reason"] = f"cohort_confidence_{s}"
        st_fail = inc.cohort_pass & ~inc.structural_pass
        inc.loc[st_fail, "reason"] = "structural:" + inc.loc[st_fail, "failed_checks"]
        inc.loc[inc.cohort_pass & inc.structural_pass & ~inc.sequence_ok, "reason"] = "masked_or_gap_sequence"
        inc.loc[inc.cohort_pass & inc.structural_pass & inc.transcript_id.isin(invalid), "reason"] = "invalid_coordinates"
        merged = par.df[par.df.action == "merge_into_chrX"]
        inc = pd.concat([inc, pd.DataFrame({"transcript_id": merged.transcript_id, "gene_id": merged.gene_id,
                                            "included": False, "par_action": "merge_into_chrX",
                                            "reason": "par_merged_into:" + merged.target_transcript_id})])
        atomic_df(inc, f"{pre[n]}.inclusion_table.tsv.gz")

        # ---- cross-file validation
        if n_counts != len(final) or set(sub.isoform) != final or len(t2g) != len(final) + len(supp_ids):
            raise RuntimeError(f"[{n}] counts ({n_counts}) / classification ({len(sub)}) / tx2gene ({len(t2g)}) "
                               f"disagree with {len(final)} transcripts + {len(supp_ids)} supplement")
        if counts_hdr.count("\t") != 276:
            log.warning("[%s] count matrix has %d sample columns", n, counts_hdr.count("\t"))
        fa_ext = ("transcripts.fa.gz", "XX.transcripts.fa.gz", "XY.transcripts.fa.gz")
        n_fa = {ext: sum(1 for l in gzip.open(f"{pre[n]}.{ext}.tmp", "rt") if l.startswith(">")) for ext in fa_ext}
        expect = {"transcripts.fa.gz": len(final), "XX.transcripts.fa.gz": len(xx_ids),
                  "XY.transcripts.fa.gz": len(final) + len(supp_ids)}
        if n_fa != expect:
            raise RuntimeError(f"[{n}] FASTA record counts {n_fa} != expected {expect}")
        for ext in ("gtf.gz", "counts.tsv.gz", "gencode_supplement.gtf.gz") + fa_ext:
            Path(f"{pre[n]}.{ext}.tmp").replace(f"{pre[n]}.{ext}")
        Path(f"{pre[n]}.unfiltered.gtf").unlink()
        fa_raw.unlink()
        Path(str(fa_raw) + ".fai").unlink(missing_ok=True)
        cats = sub.structural_category.value_counts().to_dict()
        summ = {"candidate": n, "scenario": s, "transcripts": len(final), "genes": int(t2g.loc[t2g.source == "catalog", "gene_id"].nunique()),
                "excluded_masked_sequence": len(masked),
                "excluded_invalid_coordinates": sorted(sel[n] & invalid),
                "cohort_pass": int(inc.cohort_pass.sum()), "structural_pass_within_cohort": int((inc.cohort_pass & inc.structural_pass).sum()),
                "structural_categories": cats,
                "chrX_relocated_PAR": len(final & set(par.relocate)), "chrY_nonPAR": len(final & par.chrY_nonpar),
                "total_fl_reads": int(au.loc[list(final), "total_fl_reads"].sum()),
                "median_length": int(pd.Series([st[t][0] for t in final]).median()),
                "XX_index_transcripts": len(xx_ids), "XY_index_transcripts": len(final) + len(supp_ids),
                "chrY_catalog_transcripts": len(final) - len(xx_ids),
                "gencode_supplement_transcripts": len(supp_ids),
                "gencode_supplement_genes": sorted(sdf.loc[sorted(supp_ids), "gene_name"].unique()),
                "gencode_supplement_not_added_overlap": sorted(dup_genes),
                "genome": a.genome}
        write_json(f"{pre[n]}.summary.json", run_info(summ))
        with open(a.outdir / n / "sha256sums.txt", "w") as fh:
            for ext in ("gtf.gz", "transcripts.fa.gz", "XX.transcripts.fa.gz", "XY.transcripts.fa.gz",
                        "gencode_supplement.gtf.gz", "transcript_to_gene.tsv.gz", "counts.tsv.gz",
                        "sqanti3_classification.tsv.gz", "inclusion_table.tsv.gz", "summary.json"):
                fh.write(f"{sha256sum(f'{pre[n]}.{ext}')}  {Path(f'{pre[n]}.{ext}').name}\n")
        (a.outdir / n / ".done").write_text("ok\n")
        log.info("[%s] %s", n, {k: summ[k] for k in ("transcripts", "genes", "excluded_masked_sequence",
                                                     "XX_index_transcripts", "XY_index_transcripts")})


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        setup_logging("build_candidates").exception("Failed: %s", e)
        sys.exit(1)
