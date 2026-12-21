#!/usr/bin/env python3
"""Build the centralized sample manifests of the CWOW Snakemake workflow (run once; light).

Every value comes from an existing record; nothing is inferred:
  --cohort-csv   metadata/CWOW_full_long_read_cohort_n276.csv   donor ID, NPID, sex, group
  --sra-runs     metadata/CWOW_n276_short_read_SRA_runs.tsv     SRA run of each donor (+ sex in SRA)
  --json-dir     results/02_grandcanyon_discovery/grandcanyon_jsons   the PacBio uBAMs (SMRT cells)
                 and read groups that GrandCanyon actually processed for each donor

Writes:
  config/samples.tsv     one row per DONOR (donor-level processing)
  config/smrt_cells.tsv  one row per SMRT-cell uBAM (sequencing-level records): movie (@RG PU of
                         the uBAM = the SMRT-cell run), PacBio run folder, well, library, barcode
                         pair (@RG BC; one movie carries ~12 multiplexed donors),
                         lane, the JSON read-group ID as recorded; uBAM path relative to
                         config site.long_read_bam_dir

Per-donor processing sources (the only processing decisions recorded here; see README):
  sr_source         original  = the 2021 TGen STAR run (STAR_SJ/<NPID>_STAR_XX...): valid for XX donors,
                                whose genome (XX chrY-masked) is unchanged
                    realign   = step 01 re-alignment to the sex-matched genome
  discovery_source  grandcanyon_existing = existing GrandCanyon outputs (XX donors only; XX genome unchanged)
                    snakemake            = native Snakemake Iso-Seq/SQANTI3 rules
                    grandcanyon_rerun    = new GrandCanyon (Jetstream) run, launched outside Snakemake
Default (decision 2026-12-20): XX donors reuse existing outputs; XY donors are re-run with the
chrY-PAR-masked genome (--xy-discovery chooses snakemake or grandcanyon_rerun).
--all-from-raw: every donor starts from raw reads (sr_source=realign, discovery_source=--xy-discovery),
nothing is reused; for a new site or a complete re-analysis.
"""
import argparse
import json
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd

SEX = {"M": "Male", "MALE": "Male", "F": "Female", "FEMALE": "Female"}


def bam_read_group(path, samtools):
    """The single @RG of a PacBio uBAM: ID, PU (= movie name, the SMRT-cell run), BC (Kinnex barcode pair)."""
    hdr = subprocess.run([samtools, "view", "-H", str(path)], check=True, capture_output=True, text=True).stdout
    rg = [l for l in hdr.splitlines() if l.startswith("@RG")]
    if len(rg) != 1:
        sys.exit(f"{path}: expected one @RG line, found {len(rg)}")
    return dict(x.split(":", 1) for x in rg[0].split("\t")[1:])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--cohort-csv", required=True)
    p.add_argument("--sra-runs", required=True)
    p.add_argument("--json-dir", required=True, type=Path)
    p.add_argument("--long-read-bam-dir", required=True, type=Path)
    p.add_argument("--xy-discovery", default="snakemake", choices=["snakemake", "grandcanyon_rerun"],
                   help="discovery source of XY donors (of every donor with --all-from-raw)")
    p.add_argument("--all-from-raw", action="store_true",
                   help="every donor: short reads downloaded and aligned (step 01) and discovery re-run; reuse nothing")
    p.add_argument("--expected-smrt-cells", type=int, default=2)
    p.add_argument("--samtools", default="samtools", help="reads the @RG of each uBAM")
    p.add_argument("--out-samples", required=True, type=Path)
    p.add_argument("--out-smrt-cells", required=True, type=Path)
    a = p.parse_args()

    c = pd.read_csv(a.cohort_csv, dtype=str)
    c.columns = c.columns.str.strip()
    c["sample_id"] = "CWOW_" + c["Study-Subject-ID"].str.strip().str.replace(r"^CWOW_", "", regex=True)
    if c.sample_id.duplicated().any():
        sys.exit(f"Duplicate sample IDs: {c.sample_id[c.sample_id.duplicated()].tolist()}")
    if c.NPID.duplicated().any():
        sys.exit(f"Duplicate NPIDs: {c.NPID[c.NPID.duplicated()].tolist()}")
    c["sex"] = c.Gender.str.strip().str.upper().map(SEX)
    frac = c.Specimen_Fraction.str.strip().str.upper().map(SEX)
    if c.sex.isna().any():
        sys.exit(f"Unrecognised Gender values: {c.Gender[c.sex.isna()].unique().tolist()}")
    if (frac.notna() & (frac != c.sex)).any():
        sys.exit(f"Gender and Specimen_Fraction disagree: {c.sample_id[frac.notna() & (frac != c.sex)].tolist()}")

    sra = pd.read_csv(a.sra_runs, sep="\t", dtype=str).set_index("sample_id")
    missing = sorted(set(c.sample_id) - set(sra.index))
    if missing:
        sys.exit(f"Donors without an SRA run: {missing[:5]}")
    bad = c[(sra.loc[c.sample_id, "sex"].str.title().values != c.sex.values) |
            (sra.loc[c.sample_id, "npid"].values != c.NPID.values)]
    if len(bad):
        sys.exit(f"Sex or NPID differs between the cohort sheet and the SRA table: {bad.sample_id.tolist()}")

    cells = []
    for s in c.sample_id:
        project = s.split("-")[0]
        j = json.loads((a.json_dir / f"{project}.json").read_text())
        files = [f for f in j["dataFiles"] if f.get("glType", "RNA") == "RNA"]
        if len(files) != a.expected_smrt_cells:
            sys.exit(f"{s}: {len(files)} uBAMs in {project}.json, expected {a.expected_smrt_cells}")
        for i, f in enumerate(sorted(files, key=lambda x: x["path"]), 1):
            path = Path(f["path"])
            if f.get("rgsm") != s or f.get("sampleName") != s:
                sys.exit(f"{s}: read group sample {f.get('rgsm')} in {project}.json")
            try:
                rel = path.relative_to(a.long_read_bam_dir)
            except ValueError:
                sys.exit(f"{s}: {path} is not under {a.long_read_bam_dir}")
            run_dir, well = rel.parts[0], rel.parts[1]
            m = re.search(r"_(A\d+)_(SMRT\d+)_([ACGT]+)_(L\d+)\.hifi\.u\.bam$", path.name)
            if not m:
                sys.exit(f"{s}: unexpected uBAM name {path.name}")
            rg = bam_read_group(path, a.samtools)
            cells.append({"sample_id": s, "cell": i, "movie": rg["PU"], "pacbio_run": run_dir, "well": well,
                          "library": m.group(1), "smrt_cell": m.group(2), "barcode": rg.get("BC", ""),
                          "lane": m.group(4), "bam_rg_id": rg["ID"], "json_rgid": f["rgid"],
                          "ubam": str(rel)})
    cells = pd.DataFrame(cells)
    if cells.ubam.duplicated().any():
        sys.exit(f"A uBAM is assigned to two donors: {cells.ubam[cells.ubam.duplicated()].tolist()}")
    # Kinnex libraries are barcoded and multiplexed: one SMRT-cell movie carries several donors.
    # Each donor's uBAMs must come from distinct movies, and each (movie, barcode) is one uBAM.
    dup = cells.duplicated(["sample_id", "movie"], keep=False)
    if dup.any():
        sys.exit(f"Donor with two uBAMs from the same movie: {cells.sample_id[dup].unique().tolist()}")
    dup = cells.duplicated(["movie", "barcode"], keep=False)
    if dup.any():
        sys.exit(f"(movie, barcode) listed twice: {cells.loc[dup, ['movie', 'barcode']].values.tolist()[:4]}")
    # Recorded as found: the GrandCanyon JSON read-group ID is not unique for every donor
    cells["json_rgid_duplicated"] = cells.json_rgid.duplicated(keep=False).map({True: "yes", False: "no"})
    if (cells.json_rgid_duplicated == "yes").any():
        print("NOTE: GrandCanyon JSON read-group IDs shared by two uBAMs (movies differ): "
              f"{cells.loc[cells.json_rgid_duplicated == 'yes', 'sample_id'].unique().tolist()}", file=sys.stderr)

    xx = c.sex == "Female"
    reuse = xx & (not a.all_from_raw)            # donors whose existing (XX genome) outputs are reused
    s = pd.DataFrame({
        "sample_id": c.sample_id,
        "project_id": c.sample_id.str.split("-").str[0],
        "NPID": c.NPID,
        "sex": c.sex,
        "sex_chromosomes": xx.map({True: "XX", False: "XY"}),
        "group": c.group.str.strip(),
        "include": "yes",
        "exclusion_reason": "",
        "sra_run": sra.loc[c.sample_id, "sra_run"].values,
        "n_smrt_cells": cells.groupby("sample_id").size().reindex(c.sample_id).values,
        "sr_source": reuse.map({True: "original", False: "realign"}),
        "discovery_source": reuse.map({True: "grandcanyon_existing", False: a.xy_discovery}),
    })
    a.out_samples.parent.mkdir(parents=True, exist_ok=True)
    s.to_csv(a.out_samples, sep="\t", index=False)
    cells.to_csv(a.out_smrt_cells, sep="\t", index=False)
    print(f"{len(s)} donors ({s.sex.value_counts().to_dict()}), {len(cells)} SMRT-cell uBAMs; "
          f"groups {s.group.value_counts().to_dict()}; sr_source {s.sr_source.value_counts().to_dict()}; "
          f"discovery_source {s.discovery_source.value_counts().to_dict()}")


if __name__ == "__main__":
    main()
