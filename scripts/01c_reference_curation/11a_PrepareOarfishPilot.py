#!/usr/bin/env python3
"""CWOW 01c step 11a: Oarfish pilot task table and read-input provenance.

Indexes (references.tsv): per candidate an XX index (female donors: no chrY transcripts) and an
XY index (male donors: all transcripts + chrY GENCODE supplement); for --sexcheck-reference also
XY_catalog_only (all catalog transcripts, no supplement).

Tasks (tasks.tsv), all on the delivered FLNC reads, same Oarfish version/parameters:
  design=primary                      every pilot donor x every candidate, sex-matched index
  design=female_on_XY_index           female donors on the XY index of --sexcheck-reference:
                                      how many female reads land on chrY, and what that does
                                      to their X partners (cost of one shared index)
  design=male_without_Y_supplement    male donors on XY_catalog_only of --sexcheck-reference:
                                      how many reads move from KDM5C/EIF1AX/TXLNG/... to their
                                      Y partners when the supplement is present

Read-input provenance: the @PG chain of every input BAM is parsed to record which steps were
applied (skera split, lima --isoseq primer removal, isoseq refine and --require-polya). The
delivered *.hifi.u.bam files are FLNC reads (skera -> lima --isoseq -> refine --require-polya).

Outputs (--outdir): tasks.tsv, read_input_provenance.tsv, references.tsv
"""
import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from curation_lib import atomic_df, setup_logging  # noqa: E402


def bam_provenance(path, samtools):
    if not str(path).endswith(".bam"):
        return {"format": "fastx"}
    hdr = subprocess.run([samtools, "view", "--no-PG", "-H", str(path)], check=True, capture_output=True, text=True).stdout
    pg = [l for l in hdr.splitlines() if l.startswith("@PG")]
    ids = [re.search(r"\tID:([^\t]+)", l).group(1) for l in pg]
    cl = {i: (re.search(r"\tCL:(.*)", l) or re.search(r"$", l)).group(0) for i, l in zip(ids, pg)}
    ver = {i: (re.search(r"\tVN:([^\t ]+)", l).group(1) if re.search(r"\tVN:", l) else "") for i, l in zip(ids, pg)}
    rt = re.search(r"READTYPE=([^;\t]+)", hdr)
    lima_iso = [i for i in ids if i.startswith("lima") and "--isoseq" in cl[i]]
    refine = [i for i in ids if i.startswith("refine")]
    return {"format": "uBAM", "read_type": rt.group(1) if rt else "",
            "pg_chain": ">".join(ids),
            "skera_split": any(i.startswith("skera") for i in ids),
            "lima_isoseq_primer_removal": bool(lima_iso),
            "isoseq_refine": bool(refine),
            "refine_version": ver[refine[0]] if refine else "",
            "require_polya": bool(refine) and "--require-polya" in cl[refine[0]],
            "primer_fasta": (re.search(r"(\S+primers\S*\.fasta)", cl[lima_iso[-1]]).group(1)
                             if lima_iso and re.search(r"(\S+primers\S*\.fasta)", cl[lima_iso[-1]]) else "")}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pilot-donors", required=True)
    p.add_argument("--metadata", required=True, help="cohort metadata (sample_id, sex) to cross-check")
    p.add_argument("--json-dir", required=True)
    p.add_argument("--candidate-dir", required=True)
    p.add_argument("--candidates", nargs="+", required=True)
    p.add_argument("--prefix", default="CWOW_with_sr_n276")
    p.add_argument("--sexcheck-reference", default="permissive")
    p.add_argument("--samtools", default="samtools")
    p.add_argument("--outdir", required=True, type=Path)
    a = p.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    log = setup_logging("oarfish_pilot_prep", a.outdir / "11a_PrepareOarfishPilot.log")
    donors = pd.read_csv(a.pilot_donors, sep="\t", dtype=str)
    if donors.NPID.duplicated().any():
        raise ValueError("Pilot donors are not independent (duplicate NPID)")
    meta = pd.read_csv(a.metadata, sep="\t", dtype=str).set_index("sample_id")
    donors["sex"] = donors.sex.str.title()
    mism = donors[donors.sex != donors.sample_id.map(meta.sex.str.title())]
    if len(mism) or not donors.sex.isin(["Female", "Male"]).all():
        raise ValueError(f"Pilot donor sex missing or disagrees with metadata: {mism.sample_id.tolist()}")
    if a.sexcheck_reference not in a.candidates:
        raise ValueError("--sexcheck-reference must be one of --candidates")

    refs = []
    for c in a.candidates:
        cdir = Path(a.candidate_dir) / c
        if not (cdir / ".done").exists():
            raise FileNotFoundError(f"Candidate {c} not built (run 08): {cdir}")
        sets = {"XX": "XX.transcripts.fa.gz", "XY": "XY.transcripts.fa.gz"}
        if c == a.sexcheck_reference:
            sets["XY_catalog_only"] = "transcripts.fa.gz"
        for iset, fa in sets.items():
            path = cdir / f"{a.prefix}.{c}.{fa}"
            if not path.is_file():
                raise FileNotFoundError(path)
            refs.append({"reference": c, "index_set": iset, "fasta": str(path),
                         "index": str(a.outdir / "index" / f"{c}.{iset}.oarfish_index")})
    refs = pd.DataFrame(refs)
    atomic_df(refs, a.outdir / "references.tsv")
    ref_index = {(r.reference, r.index_set): r.index for r in refs.itertuples()}

    reads = {}
    for s in donors.sample_id:
        project = s.split("-")[0]
        j = json.loads((Path(a.json_dir) / f"{project}.json").read_text())
        paths = [f["path"] for f in j["dataFiles"] if f.get("glType", "RNA") == "RNA"]
        if not paths or not all(Path(x).is_file() for x in paths):
            raise FileNotFoundError(f"{s}: input reads missing: {paths}")
        reads[s] = paths

    prov = pd.DataFrame([{"sample_id": s, "path": path, **bam_provenance(path, a.samtools)}
                         for s, paths in reads.items() for path in paths])
    atomic_df(prov, a.outdir / "read_input_provenance.tsv")
    flags = [c for c in ("skera_split", "lima_isoseq_primer_removal", "isoseq_refine", "require_polya") if c in prov]
    log.info("Read-input processing (fraction of BAMs):\n%s", prov[flags].mean().to_string())
    if flags and not prov[flags].all().all():
        log.warning("Not every input BAM is refined FLNC with --require-polya; see read_input_provenance.tsv")

    tasks = []
    for d in donors.itertuples():
        own = "XX" if d.sex == "Female" else "XY"
        plan = [(c, own, "primary") for c in a.candidates]
        plan.append((a.sexcheck_reference, "XY", "female_on_XY_index") if d.sex == "Female"
                    else (a.sexcheck_reference, "XY_catalog_only", "male_without_Y_supplement"))
        for ref, iset, design in plan:
            tasks.append({"sample_id": d.sample_id, "sex": d.sex, "reference": ref, "index_set": iset,
                          "design": design, "reads": ",".join(reads[d.sample_id]),
                          "index": ref_index[(ref, iset)],
                          "outprefix": str(a.outdir / "quant" / ref / iset / d.sample_id / d.sample_id)})
    t = pd.DataFrame(tasks)
    t.insert(0, "task_id", range(1, len(t) + 1))
    atomic_df(t, a.outdir / "tasks.tsv")
    log.info("%d indexes (11b --array=1-%d); %d tasks (11c --array=1-%d): %s",
             len(refs), len(refs), len(t), len(t), t.design.value_counts().to_dict())


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        setup_logging("oarfish_pilot_prep").exception("Failed: %s", e)
        sys.exit(1)
