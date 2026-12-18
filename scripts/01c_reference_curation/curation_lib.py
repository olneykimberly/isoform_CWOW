"""Shared helpers for the CWOW 01c reference-curation scripts.

GTF streaming, the chrY PAR transcript map, and small I/O utilities. Imported by
02_ResolvePAR.py, 03_ScenarioEvaluation.py, 05_PrepareSQANTI3Input.py and
08_BuildCandidates.py so that every step applies PAR changes identically.
"""
import gzip
import hashlib
import json
import logging
import os
import platform
import re
import sys
import time
from pathlib import Path

import pandas as pd

TX_RE = re.compile(r'transcript_id "([^"]+)"')
GENE_RE = re.compile(r'gene_id "([^"]+)"')

# GRCh38 pseudoautosomal regions, 1-based inclusive
PAR = {
    "PAR1": {"chrX": (10001, 2781479), "chrY": (10001, 2781479)},
    "PAR2": {"chrX": (155701383, 156030895), "chrY": (56887903, 57217415)},
}


def setup_logging(name, log_file=None):
    handlers = [logging.StreamHandler(sys.stderr)]
    if log_file:
        Path(log_file).parent.mkdir(parents=True, exist_ok=True)
        handlers.append(logging.FileHandler(log_file))
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        handlers=handlers, force=True)
    return logging.getLogger(name)


def open_text(path, mode="rt", level=4):
    path = str(path)
    if path.endswith(".gz"):
        return gzip.open(path, mode, compresslevel=level) if "w" in mode else gzip.open(path, mode)
    return open(path, mode)


def sha256sum(path, block=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(block), b""):
            h.update(b)
    return h.hexdigest()


def run_info(extra=None):
    """Provenance block written into every summary JSON."""
    info = {"time": time.strftime("%Y-%m-%d %H:%M:%S"), "host": platform.node(),
            "python": sys.version.split()[0], "pandas": pd.__version__,
            "argv": sys.argv, "slurm_job_id": os.environ.get("SLURM_JOB_ID")}
    if extra:
        info.update(extra)
    return info


def write_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(str(path) + ".tmp")
    tmp.write_text(json.dumps(obj, indent=2, default=str) + "\n")
    tmp.replace(path)


def atomic_df(df, path, **kw):
    """Write a TSV via a temp file so a crash never leaves a truncated output."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp" + ("".join(path.suffixes[-1:]) if str(path).endswith(".gz") else ""))
    with open_text(tmp, "wt") as fh:
        df.to_csv(fh, sep="\t", index=False, **kw)
    tmp.replace(path)


def check_outputs(paths, overwrite=False):
    existing = [str(p) for p in paths if Path(p).exists()]
    if existing and not overwrite:
        raise FileExistsError("Outputs already exist (use --overwrite to replace): " + ", ".join(existing[:5]))


def par_region(chrom, start, end):
    """Return 'PAR1'/'PAR2' if [start,end] lies fully in a PAR of chrom, 'spans_PAR_boundary'
    if it overlaps a PAR only partly, otherwise 'nonPAR'."""
    for name, d in PAR.items():
        if chrom in d:
            ps, pe = d[chrom]
            if start >= ps and end <= pe:
                return name
            if start <= pe and end >= ps:
                return "spans_PAR_boundary"
    return "nonPAR"


def y_to_x_offset(region):
    """Coordinate shift that moves a chrY PAR position onto chrX."""
    return PAR[region]["chrX"][0] - PAR[region]["chrY"][0]


def iter_gtf_transcripts(path, chroms=None):
    """Yield (transcript_id, gene_id, chrom, strand, [(start, end), ...] exons) from a GTF whose
    lines are grouped by transcript (IsoMatch output). Only exon lines define structure."""
    cur, rec = None, None
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split("\t", 9)
            if chroms is not None and f[0] not in chroms:
                continue
            if f[2] != "exon":
                continue
            t = TX_RE.search(f[8]).group(1)
            if t != cur:
                if rec:
                    yield rec
                g = GENE_RE.search(f[8]).group(1)
                cur, rec = t, (t, g, f[0], f[6], [])
            rec[4].append((int(f[3]), int(f[4])))
    if rec:
        yield rec


# ---------------------------------------------------------------- PAR map
PAR_MAP_COLUMNS = [
    "transcript_id", "gene_id", "chrom", "start", "end", "strand", "n_exons", "par_region",
    "action", "target_transcript_id", "target_gene_id", "new_chrom", "new_start", "new_end",
    "match_type", "n_junctions", "n_shared_junctions", "delta_tss", "delta_tes", "notes",
]


class ParMap:
    """chrY PAR decisions from 02_ResolvePAR.py.

    merge_into_chrX: the chrY transcript is dropped; its FL counts are added to the chrX
                     target (same intron chain, ends within the IsoMatch wobble).
    relocate_to_chrX: the chrY transcript keeps its ISOMT ID and is moved to the equivalent
                     chrX PAR coordinates (sequence identical); gene may be reassigned.
    other actions (retain_*) leave the transcript unchanged.
    """

    def __init__(self, path):
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        missing = set(PAR_MAP_COLUMNS) - set(df.columns)
        if missing:
            raise ValueError(f"PAR map {path} lacks columns {sorted(missing)}")
        if df["transcript_id"].duplicated().any():
            raise ValueError("Duplicate transcript IDs in PAR map")
        self.df = df
        m = df[df["action"] == "merge_into_chrX"]
        self.merge = dict(zip(m["transcript_id"], m["target_transcript_id"]))
        r = df[df["action"] == "relocate_to_chrX"]
        self.relocate = {t: (int(s) - int(os_), gid) for t, s, os_, gid in
                         zip(r["transcript_id"], r["new_start"], r["start"], r["target_gene_id"])}
        self.gene_change = {t: g for t, g, a, og in zip(df["transcript_id"], df["target_gene_id"],
                                                         df["action"], df["gene_id"])
                            if a == "relocate_to_chrX" and g and g != og}
        self.merge_targets = set(self.merge.values())
        yn = df[df["action"].str.startswith("retain_chrY")]
        self.chrY_nonpar = set(yn["transcript_id"])

    def rewrite_gtf_line(self, line, tid):
        """Return the GTF line after PAR changes, or None if the transcript was merged away."""
        if tid in self.merge:
            return None
        if tid in self.relocate:
            shift, new_gene = self.relocate[tid]
            f = line.split("\t")
            f[0] = "chrX"
            f[3] = str(int(f[3]) + shift)
            f[4] = str(int(f[4]) + shift)
            if new_gene:
                f[8] = GENE_RE.sub(f'gene_id "{new_gene}"', f[8], count=1)
            return "\t".join(f)
        return line

    def gene_for(self, tid, gene):
        return self.gene_change.get(tid, gene)
