#!/usr/bin/env python3
"""Check one donor's per-donor discovery (SQANTI3 with short reads, rescued) before the merge,
then link its files into the build's GrandCanyon-layout view (read by steps 04 and 07).

Fails (exit 1, no links written) when:
  - qc_params: SQANTI3 version, genome, annotation or junction file differ from what this donor
    must use (genome chosen by sex chromosome complement; junctions from its STAR run)
  - the rescued GTF has fewer than --min-transcripts models, or the classification does not
    cover every GTF transcript (rescued GENCODE references excepted), or no FL reads are recorded
  - XX donor: any model on chrY
  - XY donor: any model overlapping a chrY PAR (masked in the XY genome); and, unless
    --allow-no-distal-chrY, no model in distal chrY (chrY:15,223,921-56,887,902; male-specific
    genes such as KDM5D and EIF1AY: a male without one there was not run on the XY genome)
"""
import argparse
import json
import os
import sys
from pathlib import Path


def qc_params(path):
    out = {}
    for line in open(path):
        k, _, v = line.rstrip("\n").partition("\t")
        out.setdefault(k, v)
    return out


def region(r):
    c, se = r.split(":")
    s, e = se.replace(",", "").split("-")
    return c, int(s), int(e)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--sample", required=True)
    p.add_argument("--sex-chromosomes", required=True, choices=["XX", "XY"])
    p.add_argument("--gtf", required=True)
    p.add_argument("--classification", required=True)
    p.add_argument("--qc-params", required=True)
    p.add_argument("--expect-genome", required=True)
    p.add_argument("--expect-annotation", required=True)
    p.add_argument("--expect-junctions", required=True)
    p.add_argument("--expect-version", required=True)
    p.add_argument("--par-y", nargs=2, required=True)
    p.add_argument("--distal-y", required=True)
    p.add_argument("--min-transcripts", type=int, required=True)
    p.add_argument("--allow-no-distal-chrY", action="store_true")
    p.add_argument("--view", nargs=3, required=True, metavar=("GTF", "CLASSIFICATION", "QC_PARAMS"))
    p.add_argument("--out", required=True)
    a = p.parse_args()
    errors, res = [], {"sample_id": a.sample, "sex_chromosomes": a.sex_chromosomes}

    q = qc_params(a.qc_params)
    junction = q.get("Junction") if q.get("Junction") not in (None, "", "NA") else q.get("Coverage", "NA")
    for key, got, want in (("Version", q.get("Version"), a.expect_version),
                           ("Genome", Path(q.get("Genome", "")).name, Path(a.expect_genome).name),
                           ("Annotation", Path(q.get("Annotation", "")).name, Path(a.expect_annotation).name),
                           ("Junction", Path(junction or "").name, Path(a.expect_junctions).name)):
        res[f"qc_{key.lower()}"] = got
        if got != want:
            errors.append(f"qc_params {key} is {got!r}, expected {want!r}")
    res["junction_path"] = junction
    if junction and junction != "NA" and Path(junction).is_file() and \
            os.path.realpath(junction) != os.path.realpath(a.expect_junctions):
        errors.append(f"junction file {junction} is not {a.expect_junctions}")

    pars = [region(r) for r in a.par_y]
    dc, ds, de = region(a.distal_y)
    tx, n_y, n_par, n_distal = {}, 0, 0, 0
    with open(a.gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if len(f) < 9 or f[2] != "exon":
                continue
            i = f[8].index('transcript_id "') + 15
            t = f[8][i:f[8].index('"', i)]
            c, s, e = f[0], int(f[3]), int(f[4])
            r = tx.get(t)
            tx[t] = (c, min(s, r[1]), max(e, r[2])) if r else (c, s, e)
    for c, s, e in tx.values():
        if c == "chrY":
            n_y += 1
            n_par += any(s <= pe and e >= ps for _, ps, pe in pars)
            n_distal += c == dc and s <= de and e >= ds
    res.update(n_transcripts=len(tx), n_chrY=n_y, n_chrY_PAR=n_par, n_chrY_distal=n_distal)
    if len(tx) < a.min_transcripts:
        errors.append(f"only {len(tx)} transcripts in the rescued GTF")
    if a.sex_chromosomes == "XX" and n_y:
        errors.append(f"{n_y} models on chrY in an XX donor (chrY is masked in its genome)")
    if a.sex_chromosomes == "XY":
        if n_par:
            errors.append(f"{n_par} models overlap a chrY PAR (masked in the XY genome)")
        if not n_distal and not a.allow_no_distal_chrY:
            errors.append(f"no model in {a.distal_y}: distal chrY was masked in the genome used")

    with open(a.classification) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        iso, fl = head.index("isoform"), head.index("FL") if "FL" in head else None
        ids, fl_sum = set(), 0
        for line in fh:
            f = line.rstrip("\n").split("\t")
            ids.add(f[iso])
            if fl is not None and f[fl] not in ("", "NA"):
                fl_sum += float(f[fl])
    # SQANTI3 rescue adds GENCODE reference transcripts (ENST...) to the GTF but not to the
    # rescued classification; every other model must be classified.
    missing = set(tx) - ids
    rescued_ref = {t for t in missing if t.startswith("ENST")}
    missing -= rescued_ref
    res.update(n_classified=len(ids), n_rescued_reference=len(rescued_ref),
               n_gtf_not_classified=len(missing), total_FL=fl_sum)
    if missing:
        errors.append(f"{len(missing)} GTF transcripts missing from the classification, e.g. {sorted(missing)[:3]}")
    if fl is None or fl_sum <= 0:
        errors.append("no full-length read counts (FL) in the classification")

    res["errors"] = errors
    res["status"] = "fail" if errors else "pass"
    if errors:
        print(json.dumps(res, indent=2), file=sys.stderr)
        sys.exit(f"{a.sample}: discovery check failed: " + "; ".join(errors))
    for src, dst in zip((a.gtf, a.classification, a.qc_params), a.view):
        Path(dst).parent.mkdir(parents=True, exist_ok=True)
        if os.path.lexists(dst):
            os.remove(dst)
        os.symlink(os.path.relpath(os.path.realpath(src), Path(dst).parent), dst)
    res["source"] = {"gtf": a.gtf, "classification": a.classification, "qc_params": a.qc_params}
    Path(a.out).write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res))


if __name__ == "__main__":
    main()
