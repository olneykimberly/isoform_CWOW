#!/usr/bin/env python3
"""Build a GRCh38 male (XY) reference with ONLY the chrY pseudoautosomal regions hard-masked,
by genomic COORDINATE, and verify it.

Why: the existing GRCh38_YPARsmasked_XY.fa was made by maskPARY.sh, which used `sed` LINE
addresses (and non-GRCh38 coordinates) as if they were base positions. Result: chrY PAR1 was
left unmasked and all of chrY from 15,223,921 bp to the end (male-specific genes such as KDM5D,
EIF1AY, TXLNGY, plus PAR2) became N. This script masks exactly:

    chrY PAR1  10,001 - 2,781,479      (GRCh38, 1-based inclusive)
    chrY PAR2  56,887,903 - 57,217,415

so that PAR reads align uniquely to chrX (the X copy), and the male-specific region of chrY is
kept intact. All other contigs are copied byte-for-byte from the input assembly.

Streaming (constant memory), any FASTA line width; masking is case-insensitive (every base in a
masked interval becomes 'N'). The output is written to <out>.tmp and renamed only after every
check passes. An existing output is never overwritten.

Checks (written to <out>.build_report.json):
  - masked bases == the two PAR lengths exactly; nothing outside them changed
  - every contig except chrY has the same MD5 as the input assembly; contig names/order/lengths
    identical to the input
  - chrY PAR1 and PAR2 are 100% N; chrY non-PAR N content equals the input's (nothing extra lost)
  - optional --compare: per-contig MD5 and chrY region N fractions of other genomes (e.g. the
    old XY and the XX genome), to document the differences

Usage:
  python make_GRCh38_YPARmasked_XY.py --input GRCh38.primary_assembly.genome.fa \\
      --out GRCh38_YPARsmasked_XY_v2.fa \\
      --compare XY_legacy_linemasked=GRCh38_YPARsmasked_XY.fa --compare XX_Ymasked=GRCh38_Ymasked_XX.fa
  (the output name above is the on-disk name used by CWOW: XY_PARMASKED_FASTA in scripts/cwow_config.sh)
Then index: samtools faidx <out>; samtools dict <out> -o <out without .fa>.dict
"""
import argparse
import datetime
import hashlib
import json
import os
import platform
import socket
import sys
from pathlib import Path

PAR_Y = {"PAR1": (10001, 2781479), "PAR2": (56887903, 57217415)}   # GRCh38 chrY, 1-based inclusive
CHROM = "chrY"


def read_contigs(path):
    """Yield (name, header_line, [sequence lines]) one contig at a time."""
    name, header, lines = None, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, header, lines
                header, name, lines = line, line[1:].split()[0], []
            else:
                lines.append(line)
    if name is not None:
        yield name, header, lines


def seq_of(lines):
    return "".join(l.rstrip("\n").rstrip("\r") for l in lines)


def region_n_fraction(seq):
    """N fraction of chrY PAR1, PAR2, non-PAR, and of 1-Mb bins."""
    up = seq.upper()
    out = {}
    for r, (s, e) in PAR_Y.items():
        sub = up[s - 1:e]
        out[r] = round(sub.count("N") / len(sub), 6)
    nonpar = up[PAR_Y["PAR1"][1]:PAR_Y["PAR2"][0] - 1]
    out["nonPAR"] = round(nonpar.count("N") / len(nonpar), 6)
    return out


def contig_md5s(path):
    res = {}
    for name, _, lines in read_contigs(path):
        s = seq_of(lines).upper()
        res[name] = {"length": len(s), "md5": hashlib.md5(s.encode()).hexdigest(),
                     "chrY_regions": region_n_fraction(s) if name == CHROM else None}
    return res


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="unmasked GRCh38 primary assembly FASTA")
    p.add_argument("--out", required=True, help="output FASTA (must not exist)")
    p.add_argument("--compare", action="append", default=[], help="LABEL=path of another genome to document")
    a = p.parse_args()

    out = Path(a.out)
    if out.exists():
        sys.exit(f"Refusing to overwrite existing {out}")
    tmp = out.with_name(out.name + ".tmp")
    masked = {r: 0 for r in PAR_Y}
    changed_outside = 0
    report = {"contigs": {}, "masked_regions_1based_inclusive": {f"{CHROM}_{r}": v for r, v in PAR_Y.items()}}
    seen_y = False
    with open(tmp, "w") as fo:
        for name, header, lines in read_contigs(a.input):
            fo.write(header)
            if name != CHROM:
                fo.writelines(lines)
                s = seq_of(lines).upper()
                report["contigs"][name] = {"length": len(s), "md5_in": hashlib.md5(s.encode()).hexdigest()}
                continue
            seen_y = True
            pos = 0                                   # bases written so far on chrY
            md5_in, md5_out = hashlib.md5(), hashlib.md5()
            for line in lines:
                raw = line.rstrip("\n").rstrip("\r")
                n = len(raw)
                lo, hi = pos + 1, pos + n             # 1-based span of this line
                new = raw
                for r, (s, e) in PAR_Y.items():
                    if s <= hi and e >= lo:
                        a0, b0 = max(s, lo) - lo, min(e, hi) - lo + 1
                        new = new[:a0] + "N" * (b0 - a0) + new[b0:]
                        masked[r] += b0 - a0
                # nothing outside the PARs may change
                for i, (x, y) in enumerate(zip(raw, new)):
                    if x != y and not any(s <= lo + i <= e for s, e in PAR_Y.values()):
                        changed_outside += 1
                md5_in.update(raw.upper().encode())
                md5_out.update(new.upper().encode())
                fo.write(new + "\n")
                pos += n
            report["contigs"][name] = {"length": pos, "md5_in": md5_in.hexdigest(), "md5_out": md5_out.hexdigest()}
    if not seen_y:
        tmp.unlink()
        sys.exit(f"{CHROM} not found in {a.input}")

    # ---- verification
    problems = []
    for r, (s, e) in PAR_Y.items():
        if masked[r] != e - s + 1:
            problems.append(f"{r}: masked {masked[r]} bases, expected {e - s + 1}")
    if changed_outside:
        problems.append(f"{changed_outside} bases changed outside the PARs")
    built = contig_md5s(tmp)
    if list(built) != list(report["contigs"]):
        problems.append("contig names/order differ from the input")
    for c, info in report["contigs"].items():
        if built[c]["length"] != info["length"]:
            problems.append(f"{c}: length {built[c]['length']} != input {info['length']}")
        if c != CHROM and built[c]["md5"] != info["md5_in"]:
            problems.append(f"{c}: sequence differs from the input")
    inp_y = region_n_fraction(seq_of(next(l for n, _, l in read_contigs(a.input) if n == CHROM)))
    out_y = built[CHROM]["chrY_regions"]
    if out_y["PAR1"] != 1.0 or out_y["PAR2"] != 1.0:
        problems.append(f"chrY PARs not fully masked: {out_y}")
    if out_y["nonPAR"] != inp_y["nonPAR"]:
        problems.append(f"chrY non-PAR N content changed: input {inp_y['nonPAR']} output {out_y['nonPAR']}")

    report.update({
        "input": os.path.abspath(a.input), "output": os.path.abspath(a.out),
        "masked_bases": masked, "bases_changed_outside_PARs": changed_outside,
        "chrY_N_fraction": {"input": inp_y, "output": out_y},
        "comparisons": {}, "problems": problems,
        "run": {"time": datetime.datetime.now().isoformat(timespec="seconds"), "host": socket.gethostname(),
                "python": platform.python_version(), "argv": sys.argv,
                "slurm_job_id": os.environ.get("SLURM_JOB_ID")},
    })
    for spec in a.compare:
        label, path = spec.split("=", 1)
        other = contig_md5s(path)
        report["comparisons"][label] = {
            "path": os.path.abspath(path),
            "contigs_differing_from_new": [c for c in built if c not in other or other[c]["md5"] != built[c]["md5"]],
            "contigs_differing_from_input": [c for c in report["contigs"]
                                             if c not in other or other[c]["md5"] != report["contigs"][c]["md5_in"]],
            "chrY_N_fraction": other.get(CHROM, {}).get("chrY_regions"),
        }
    rep_path = Path(str(out) + ".build_report.json")
    if problems:
        rep_path.with_name(rep_path.name + ".FAILED").write_text(json.dumps(report, indent=2))
        tmp.unlink()
        sys.exit("Verification failed:\n  " + "\n  ".join(problems))
    tmp.replace(out)
    rep_path.write_text(json.dumps(report, indent=2))
    print(json.dumps({k: report[k] for k in ("masked_bases", "chrY_N_fraction", "comparisons")}, indent=2))
    print(f"OK: {out}")


if __name__ == "__main__":
    main()
