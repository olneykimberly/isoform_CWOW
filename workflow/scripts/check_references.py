#!/usr/bin/env python3
"""Check the sex-specific genomes and their STAR indexes before any donor is processed (light).

For each sex chromosome complement (--sxc, same order as --fasta and --star-names):
  - contig names and lengths identical to the primary assembly (.fai)
  - STAR chrNameLength.txt identical to the genome's .fai
  - chrY masking: XX = every base of chrY outside the assembly gaps is N;
    XY = both chrY PARs entirely N and the distal Yq region (chrY:15,223,921 to PAR2) NOT masked
  - GENCODE GTF header names release 38
Writes one row per check; exits non-zero on the first failure.
"""
import argparse
import sys

DISTAL_Y = (15223921, 56887902)   # male-specific distal Yq, up to PAR2


def read_fai(path):
    return [tuple(l.rstrip("\r\n").split("\t")[:2]) for l in open(path) if l.strip()]


def fetch(fasta, fai, chrom, start, end):
    """1-based inclusive sequence from an indexed FASTA (no external tools)."""
    rec = {l.split("\t")[0]: l.split("\t") for l in open(fai)}[chrom]
    offset, line_bases, line_bytes = int(rec[2]), int(rec[3]), int(rec[4])
    def pos(p):
        return offset + (p // line_bases) * line_bytes + p % line_bases
    with open(fasta, "rb") as fh:
        fh.seek(pos(start - 1))
        raw = fh.read(pos(end - 1) - pos(start - 1) + 1)
    return raw.replace(b"\n", b"").replace(b"\r", b"").upper()


def region(r):
    c, se = r.split(":")
    s, e = se.replace(",", "").split("-")
    return c, int(s), int(e)


class ReferenceError_(Exception):
    pass


def run_checks(primary_fai, gtf, sxc, fasta, star_names, par_y):
    """Rows (check, path, result); raises ReferenceError_ on the first failure."""
    rows = []

    def fail(msg):
        raise ReferenceError_(f"REFERENCE CHECK FAILED: {msg}")

    primary = read_fai(primary_fai)
    for k, fa, star in zip(sxc, fasta, star_names):
        fai = fa + ".fai"
        if read_fai(fai) != primary:
            fail(f"{fa}: contigs/lengths differ from the primary assembly")
        rows.append((f"{k}_contigs", fa, "identical_to_primary"))
        if read_fai(star) != primary:
            fail(f"{star}: STAR index contigs differ from {fa}")
        rows.append((f"{k}_star_index", star.rsplit("/", 1)[0], "matches_genome"))
        y_len = int(dict(primary)["chrY"])
        if k == "XX":
            seq = fetch(fa, fai, "chrY", 1, y_len)
            n_acgt = sum(seq.count(b) for b in (b"A", b"C", b"G", b"T"))
            if n_acgt:
                fail(f"{fa}: chrY has {n_acgt} unmasked bases; the XX genome must mask all of chrY")
            rows.append(("XX_chrY", fa, "all_N"))
        elif k == "XY":
            for r in par_y:
                c, s, e = region(r)
                seq = fetch(fa, fai, c, s, e)
                if seq.count(b"N") != len(seq):
                    fail(f"{fa}: {r} is not fully masked")
                rows.append(("XY_" + r, fa, "all_N"))
            seq = fetch(fa, fai, "chrY", *DISTAL_Y)
            frac = seq.count(b"N") / len(seq)
            if frac > 0.9:
                fail(f"{fa}: chrY:{DISTAL_Y[0]}-{DISTAL_Y[1]} is {frac:.1%} N: not the chrY-PAR-masked XY genome "
                     "(male-specific chrY must be unmasked)")
            rows.append(("XY_distal_chrY", fa, f"N_fraction_{frac:.3f}"))
    with open(gtf) as fh:
        head = "".join(next(fh) for _ in range(5))
    if "version 38" not in head:
        fail(f"{gtf}: header does not name GENCODE release 38")
    rows.append(("annotation", gtf, "GENCODE_release_38"))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--primary-fai", required=True)
    p.add_argument("--gtf", required=True)
    p.add_argument("--sxc", nargs="+", required=True)
    p.add_argument("--fasta", nargs="+", required=True)
    p.add_argument("--star-names", nargs="+", required=True)
    p.add_argument("--par-y", nargs=2, required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args()
    try:
        rows = run_checks(a.primary_fai, a.gtf, a.sxc, a.fasta, a.star_names, a.par_y)
    except ReferenceError_ as e:
        sys.exit(str(e))
    for r in rows:
        print(*r)
    with open(a.out, "w") as fo:
        fo.write("check\tpath\tresult\n" + "".join("\t".join(r) + "\n" for r in rows))


if __name__ == "__main__":
    main()
