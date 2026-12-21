#!/usr/bin/env python3
"""CWOW 07 step 00b helpers: reference genome, evidence files and short-read junctions.

Subcommands
  y-supplement     GENCODE chrY genes hidden from discovery by the XY-genome masking (exonic bp
                   N in the discovery XY genome but not in the primary assembly) -> GTF of
                   their transcript/exon lines + a per-gene table (added to the XY index, 08)
  contig-report    per-contig length/N/MD5 for several FASTAs + N fraction of PAR/chrY regions
  polyasite        PolyASite 2.0 atlas (Ensembl chrom names) -> BED6 with GENCODE chrom names
  combine-sj       sum the 276 donors' STAR SJ.out.tab files (the exact files used by donor
                   SQANTI3, read from each donor's qc_params) into one STAR-format file plus a
                   per-junction donor-support table (n donors, n female, n male)
"""
import argparse
import gzip
import hashlib
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from curation_lib import PAR, atomic_df, open_text, setup_logging, write_json, run_info  # noqa: E402

LOG = setup_logging("reference_tools")


# ---------------------------------------------------------------- y-supplement
def fetch_contig(fasta, contig):
    """Uppercase sequence of one contig via the .fai index (any line width)."""
    for line in open(f"{fasta}.fai"):
        f = line.rstrip("\n").split("\t")
        if f[0] == contig:
            length, offset, line_bases, line_bytes = map(int, f[1:5])
            with open(fasta, "rb") as fh:
                fh.seek(offset)
                raw = fh.read(((length + line_bases - 1) // line_bases) * line_bytes)
            seq = raw.replace(b"\n", b"").replace(b"\r", b"")[:length].upper()
            if len(seq) != length:
                raise RuntimeError(f"{fasta}:{contig} read {len(seq)} of {length} bp")
            return seq
    raise KeyError(f"{contig} not in {fasta}.fai")


def gtf_attr(attrs, key):
    i = attrs.find(f'{key} "')
    return attrs[i + len(key) + 2:attrs.index('"', i + len(key) + 2)] if i >= 0 else ""


def y_supplement(a):
    out_gtf = Path(a.out_gtf)
    if out_gtf.exists() and not a.overwrite:
        raise FileExistsError(out_gtf)
    disc = np.frombuffer(fetch_contig(a.discovery_fasta, "chrY"), dtype=np.uint8) == ord("N")
    prim = np.frombuffer(fetch_contig(a.primary_fasta, "chrY"), dtype=np.uint8) == ord("N")
    if disc.size != prim.size:
        raise RuntimeError("chrY length differs between the discovery and primary genomes")
    hidden_cs = np.concatenate([[0], np.cumsum(disc & ~prim)])   # 1-based prefix sums
    types = set(a.gene_types.split(","))
    par_y = [PAR[r]["chrY"] for r in ("PAR1", "PAR2")]

    genes, exons, lines = {}, defaultdict(list), defaultdict(list)
    with open_text(a.gencode_gtf) as fh:
        for line in fh:
            if line.startswith("#") or not line.startswith("chrY\t"):
                continue
            f = line.split("\t")
            g = gtf_attr(f[8], "gene_id")
            if f[2] == "gene":
                genes[g] = {"gene_id": g, "gene_name": gtf_attr(f[8], "gene_name"),
                            "gene_type": gtf_attr(f[8], "gene_type"), "start": int(f[3]),
                            "end": int(f[4]), "strand": f[6]}
            elif f[2] == "exon":
                exons[g].append((int(f[3]), int(f[4])))
            if f[2] in ("transcript", "exon"):
                lines[g].append(line.rstrip("\n") + ' cwow_source "gencode_supplement";\n')
    rows = []
    for g, d in genes.items():
        iv = sorted(exons[g])
        merged = []
        for s0, e0 in iv:
            if merged and s0 <= merged[-1][1] + 1:
                merged[-1][1] = max(merged[-1][1], e0)
            else:
                merged.append([s0, e0])
        bp = sum(e0 - s0 + 1 for s0, e0 in merged)
        hid = sum(int(hidden_cs[e0] - hidden_cs[s0 - 1]) for s0, e0 in merged)
        in_par = any(d["start"] <= pe and d["end"] >= ps for ps, pe in par_y)
        frac = hid / bp if bp else 0.0
        reason = ("par_gene" if in_par else
                  "not_hidden_in_discovery_genome" if frac < a.min_hidden else
                  f"gene_type_{d['gene_type']}" if d["gene_type"] not in types else "added")
        rows.append({**d, "exonic_bp": bp, "hidden_fraction": round(frac, 4),
                     "n_transcripts": sum(1 for x in lines[g] if x.split("\t")[2] == "transcript"),
                     "included": reason == "added", "reason": reason})
    tab = pd.DataFrame(rows).sort_values("start")
    keep = tab[tab.included]
    tmp = out_gtf.with_name(out_gtf.name + ".tmp")
    with open(tmp, "w") as fo:
        for g in keep.gene_id:
            fo.writelines(lines[g])
    tmp.replace(out_gtf)
    atomic_df(tab, a.out_genes)
    write_json(a.out_summary, run_info({
        "discovery_fasta": a.discovery_fasta, "primary_fasta": a.primary_fasta, "gencode_gtf": a.gencode_gtf,
        "gene_types": sorted(types), "min_hidden_fraction": a.min_hidden,
        "chrY_bp_hidden_in_discovery": int(hidden_cs[-1]),
        "first_hidden_position": int(np.argmax(disc & ~prim)) + 1 if hidden_cs[-1] else None,
        "genes_added": int(len(keep)), "transcripts_added": int(keep.n_transcripts.sum()),
        "genes_added_by_type": keep.gene_type.value_counts().to_dict(),
        "gene_names_added": keep.gene_name.tolist(),
        "hidden_genes_not_added_by_type": tab[tab.reason.str.startswith("gene_type_")].gene_type.value_counts().to_dict()}))
    LOG.info("chrY supplement: %d genes, %d transcripts (%s)", len(keep), keep.n_transcripts.sum(),
             ", ".join(keep.gene_name.head(30)))


# ---------------------------------------------------------------- contig-report
def read_fasta_contigs(path):
    name, chunks = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.rstrip("\n"))
    if name:
        yield name, "".join(chunks)


def contig_report(a):
    regions = {
        "chrY_PAR1": ("chrY",) + PAR["PAR1"]["chrY"],
        "chrY_PAR2": ("chrY",) + PAR["PAR2"]["chrY"],
        "chrY_nonPAR": ("chrY", PAR["PAR1"]["chrY"][1] + 1, PAR["PAR2"]["chrY"][0] - 1),
        "chrX_PAR1": ("chrX",) + PAR["PAR1"]["chrX"],
        "chrX_PAR2": ("chrX",) + PAR["PAR2"]["chrX"],
    }
    rows, reg_rows = [], []
    for label, path in (x.split("=", 1) for x in a.fasta):
        LOG.info("Scanning %s", path)
        for name, seq in read_fasta_contigs(path):
            up = seq.upper()
            rows.append({"genome": label, "contig": name, "length": len(seq),
                         "n_N": up.count("N"), "md5_upper": hashlib.md5(up.encode()).hexdigest()})
            for rname, (c, s, e) in regions.items():
                if c == name:
                    sub = up[s - 1:e]
                    reg_rows.append({"genome": label, "region": rname, "start": s, "end": e,
                                     "N_fraction": round(sub.count("N") / max(1, len(sub)), 4)})
            if name == "chrY":   # 1-Mb bins show where masking starts/ends
                for s in range(0, len(up), 1_000_000):
                    sub = up[s:s + 1_000_000]
                    reg_rows.append({"genome": label, "region": "chrY_1Mb_bin", "start": s + 1,
                                     "end": s + len(sub),
                                     "N_fraction": round(sub.count("N") / len(sub), 4)})
    df = pd.DataFrame(rows)
    atomic_df(df, a.out_contigs)
    atomic_df(pd.DataFrame(reg_rows), a.out_regions)
    wide = df.pivot(index="contig", columns="genome", values="md5_upper")
    labels = list(wide.columns)
    ref = labels[0]
    for other in labels[1:]:
        diff = wide.index[wide[ref] != wide[other]].tolist()
        LOG.info("%s vs %s: %d contigs differ: %s", ref, other, len(diff), diff[:10])


# ---------------------------------------------------------------- polyasite
def polyasite(a):
    fai = pd.read_csv(a.fai, sep="\t", header=None, usecols=[0], names=["c"])["c"]
    valid = set(fai)
    n_in, n_out, dropped = 0, 0, defaultdict(int)
    rows = []
    with open_text(a.atlas) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 6 or not f[1].isdigit():
                continue
            n_in += 1
            c = f[0]
            if not c.startswith("chr"):
                c = "chrM" if c in ("MT", "M") else ("chr" + c if (c.isdigit() or c in ("X", "Y")) else c)
            if c not in valid or f[5] not in ("+", "-"):
                dropped[f[0]] += 1
                continue
            rows.append((c, int(f[1]), int(f[2]), f[3], f[4], f[5]))
            n_out += 1
    df = pd.DataFrame(rows, columns=["chrom", "start", "end", "name", "score", "strand"])
    df = df.sort_values(["chrom", "start", "end"])
    out = Path(a.out)
    tmp = out.with_name(out.name + ".tmp")
    df.to_csv(tmp, sep="\t", header=False, index=False)
    tmp.replace(out)
    write_json(str(out) + ".json", run_info({"atlas": a.atlas, "clusters_in": n_in, "clusters_out": n_out,
                                             "dropped_by_chrom": dict(dropped)}))
    LOG.info("PolyASite: %d clusters in, %d written; dropped contigs: %s", n_in, n_out, dict(dropped))


# ---------------------------------------------------------------- combine-sj
def junction_file_for(sample, premerge_dir):
    project = sample.split("-")[0]
    qc = (Path(premerge_dir) / project / project / "rna/isoforms/isoseq" / sample /
          f"{sample}.sqanti3_with_sr.qc_params.txt")
    if not qc.is_file():
        raise FileNotFoundError(qc)
    for line in open(qc):
        k, _, v = line.rstrip("\n").partition("\t")
        if k == "Junction":
            if v in ("", "NA"):
                raise ValueError(f"{sample}: donor SQANTI3 ran without junctions")
            return v
    raise ValueError(f"No Junction entry in {qc}")


def combine_sj(a):
    samples = pd.read_csv(a.manifest, sep="\t", header=None, dtype=str).iloc[:, 0].str.strip().tolist()
    meta = pd.read_csv(a.metadata, sep="\t", dtype=str)
    sex = dict(zip(meta["sample_id"], meta["sex"].str.capitalize()))
    if set(samples) - set(sex):
        raise ValueError(f"Samples without sex in metadata: {sorted(set(samples) - set(sex))[:5]}")
    if len(samples) != a.expected_samples:
        raise ValueError(f"{len(samples)} samples in manifest; expected {a.expected_samples}")
    files = []
    for s in samples:
        f = junction_file_for(s, a.premerge_dir)
        if not Path(f).is_file():
            raise FileNotFoundError(f"{s}: {f}")
        # <NPID>_STAR_<tag>.bamSJ.out.tab; tag XX or XY
        tag = Path(f).name.rsplit("_STAR_", 1)[-1].split(".", 1)[0]
        genome_tag = tag if tag in ("XX", "XY") else "?"
        files.append({"sample_id": s, "sex": sex[s], "sj_file": f, "star_genome": genome_tag})
    fm = pd.DataFrame(files)
    if fm["sj_file"].duplicated().any():
        raise ValueError("Two donors point to the same SJ file")
    bad = fm[((fm.sex == "Female") & (fm.star_genome != "XX")) | ((fm.sex == "Male") & (fm.star_genome != "XY"))]
    if len(bad):
        LOG.warning("%d donors whose STAR genome does not match sex: %s", len(bad), bad.sample_id.tolist()[:5])
    atomic_df(fm, a.out_manifest)

    # key -> [unique, multi, max_overhang, motif, annotated, n_donors, n_female, n_male]
    acc = {}
    for i, r in enumerate(fm.itertuples(), 1):
        df = pd.read_csv(r.sj_file, sep="\t", header=None, dtype={0: str},
                         names=["chrom", "start", "end", "strand", "motif", "annot", "uniq", "multi", "ovh"])
        is_f = r.sex == "Female"
        for c, s, e, st, mo, an, u, m, o in df.itertuples(index=False, name=None):
            k = (c, s, e, st)
            v = acc.get(k)
            if v is None:
                v = acc[k] = [0, 0, 0, mo, an, 0, 0, 0]
            v[0] += u
            v[1] += m
            if o > v[2]:
                v[2] = o
            if an > v[4]:
                v[4] = an
            if u > 0:
                v[5] += 1
                v[6 + (0 if is_f else 1)] += 1
        if i % 25 == 0 or i == len(fm):
            LOG.info("Read %d/%d SJ files; %s distinct junctions", i, len(fm), f"{len(acc):,}")
    keys = list(acc.keys())
    vals = np.array([v for v in acc.values()], dtype=object)
    out = pd.DataFrame({"chrom": [k[0] for k in keys], "start": [k[1] for k in keys],
                        "end": [k[2] for k in keys], "strand": [k[3] for k in keys],
                        "motif": vals[:, 3].astype(int), "annotated": vals[:, 4].astype(int),
                        "unique": vals[:, 0].astype(np.int64), "multi": vals[:, 1].astype(np.int64),
                        "max_overhang": vals[:, 2].astype(int), "n_donors_unique": vals[:, 5].astype(int),
                        "n_female_unique": vals[:, 6].astype(int), "n_male_unique": vals[:, 7].astype(int)})
    out = out.sort_values(["chrom", "start", "end", "strand"])
    sj = Path(a.out_sj)
    tmp = sj.with_name(sj.name + ".tmp")
    out[["chrom", "start", "end", "strand", "motif", "annotated", "unique", "multi", "max_overhang"]].to_csv(
        tmp, sep="\t", header=False, index=False)
    tmp.replace(sj)
    atomic_df(out, a.out_support)
    write_json(str(sj) + ".json", run_info({"n_donors": len(fm), "n_junctions": len(out),
                                            "note": "unique/multi summed over donors; STAR strand code kept"}))
    LOG.info("Wrote %s junctions to %s", f"{len(out):,}", sj)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    y = sub.add_parser("y-supplement")
    y.add_argument("--discovery-fasta", required=True, help="XY genome used for male discovery (indexed)")
    y.add_argument("--primary-fasta", required=True, help="unmasked primary assembly (indexed)")
    y.add_argument("--gencode-gtf", required=True)
    y.add_argument("--gene-types", default="protein_coding,lncRNA,transcribed_unprocessed_pseudogene,transcribed_processed_pseudogene")
    y.add_argument("--min-hidden", type=float, default=0.5)
    y.add_argument("--out-gtf", required=True)
    y.add_argument("--out-genes", required=True)
    y.add_argument("--out-summary", required=True)
    y.add_argument("--overwrite", action="store_true")
    c = sub.add_parser("contig-report")
    c.add_argument("--fasta", action="append", required=True, help="LABEL=path; first is the reference")
    c.add_argument("--out-contigs", required=True)
    c.add_argument("--out-regions", required=True)
    pa = sub.add_parser("polyasite")
    pa.add_argument("--atlas", required=True)
    pa.add_argument("--fai", required=True)
    pa.add_argument("--out", required=True)
    s = sub.add_parser("combine-sj")
    s.add_argument("--manifest", required=True)
    s.add_argument("--metadata", required=True)
    s.add_argument("--premerge-dir", required=True)
    s.add_argument("--expected-samples", type=int, required=True)
    s.add_argument("--out-sj", required=True)
    s.add_argument("--out-support", required=True)
    s.add_argument("--out-manifest", required=True)
    a = p.parse_args()
    {"y-supplement": y_supplement, "contig-report": contig_report,
     "polyasite": polyasite, "combine-sj": combine_sj}[a.cmd](a)


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        LOG.exception("Failed: %s", e)
        sys.exit(1)
