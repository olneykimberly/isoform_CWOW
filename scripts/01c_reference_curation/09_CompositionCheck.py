#!/usr/bin/env python3
"""CWOW 01c step 09: can SQANTI3 results from the larger set be reused for stricter sets?

SQANTI3 is run independently on the stricter scenario (e.g. fl10_s10) and on the larger set
(fl3_s3). For the shared transcripts this compares every classification column and the 07
structural decisions. Reuse is justified when the decisions agree; columns known to depend on
which other transcripts are present (FSM_class, novel gene IDs, isoform/gene expression
ratios) are reported but not used by the 07 rules.

Outputs: composition_check_columns.tsv (agreement per column), composition_check_decisions.tsv
(discordant transcripts), composition_check.json (verdict).
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from curation_lib import atomic_df, run_info, setup_logging, write_json  # noqa: E402

COMPOSITION_DEPENDENT = {"FSM_class", "iso_exp", "gene_exp", "ratio_exp", "ratio_TSS"}
USED_BY_RULES = {"structural_category", "subcategory", "exons", "RTS_stage", "all_canonical", "min_cov",
                 "perc_A_downstream_TTS", "dist_to_CAGE_peak", "within_CAGE_peak", "dist_to_polyA_site",
                 "within_polyA_site", "polyA_motif_found"}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--large-classification", required=True)
    p.add_argument("--small-classification", required=True)
    p.add_argument("--large-decisions", required=True)
    p.add_argument("--small-decisions", required=True)
    p.add_argument("--outdir", required=True, type=Path)
    a = p.parse_args()
    log = setup_logging("composition_check", a.outdir / "09_CompositionCheck.log")
    L = pd.read_csv(a.large_classification, sep="\t", dtype=str, keep_default_na=False).set_index("isoform")
    S = pd.read_csv(a.small_classification, sep="\t", dtype=str, keep_default_na=False).set_index("isoform")
    shared = S.index.intersection(L.index)
    not_in_large = S.index.difference(L.index)
    log.info("Small set %s, shared %s, small-only %s", f"{len(S):,}", f"{len(shared):,}", len(not_in_large))
    L, S = L.loc[shared], S.loc[shared]
    rows = []
    for col in sorted(set(L.columns) & set(S.columns)):
        x, y = L[col], S[col]
        eq = x.eq(y)
        xn, yn = pd.to_numeric(x, errors="coerce"), pd.to_numeric(y, errors="coerce")
        num = xn.notna() & yn.notna()
        eq = eq | (num & np.isclose(xn.fillna(0), yn.fillna(0), rtol=1e-6, atol=1e-6))
        if col == "associated_gene":   # novel gene IDs are numbered per run
            eq = eq | (x.str.startswith("novel") & y.str.startswith("novel"))
        rows.append({"column": col, "agreement": float(eq.mean()), "n_discordant": int((~eq).sum()),
                     "used_by_structural_rules": col in USED_BY_RULES,
                     "known_composition_dependent": col in COMPOSITION_DEPENDENT,
                     "example_discordant": ",".join(eq.index[~eq][:3])})
    cols = pd.DataFrame(rows).sort_values("agreement")
    atomic_df(cols, a.outdir / "composition_check_columns.tsv")

    dl = pd.read_csv(a.large_decisions, sep="\t", usecols=["transcript_id", "structural_pass", "failed_checks"],
                     dtype=str, keep_default_na=False).set_index("transcript_id").loc[shared]
    ds = pd.read_csv(a.small_decisions, sep="\t", usecols=["transcript_id", "structural_pass", "failed_checks"],
                     dtype=str, keep_default_na=False).set_index("transcript_id").loc[shared]
    disc = (dl.structural_pass != ds.structural_pass) | (dl.failed_checks != ds.failed_checks)
    out = dl.add_suffix("_large").join(ds.add_suffix("_small"))[disc].reset_index()
    atomic_df(out, a.outdir / "composition_check_decisions.tsv")
    rule_cols = cols[cols.used_by_structural_rules]
    verdict = {
        "shared_transcripts": int(len(shared)), "small_only_transcripts": int(len(not_in_large)),
        "decision_agreement": float(1 - disc.mean()), "discordant_decisions": int(disc.sum()),
        "discordant_pass_flag": int((dl.structural_pass != ds.structural_pass).sum()),
        "min_agreement_rule_columns": float(rule_cols.agreement.min()) if len(rule_cols) else None,
        "reuse_justified": bool(len(not_in_large) == 0 and (dl.structural_pass == ds.structural_pass).all()),
    }
    write_json(a.outdir / "composition_check.json", run_info(verdict))
    log.info("Verdict: %s", verdict)
    log.info("Least concordant columns:\n%s", cols.head(10).to_string(index=False))


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        setup_logging("composition_check").exception("Failed: %s", e)
        sys.exit(1)
