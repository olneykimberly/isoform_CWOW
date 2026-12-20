#!/usr/bin/env python3
"""CWOW 07 step 07: category-specific structural filtering of cohort-level SQANTI3 QC.

Evidence per transcript (tri-state: True / False / NA = evidence unavailable):
  intrapriming   perc_A_downstream_TTS >= threshold (genome sequence; always available)
  TTS support    polyA motif found, or a PolyASite 2.0 cluster at the 3' end
  TSS support    refTSS v3.1 (CAGE) peak at the 5' end
  SR support     per junction: cohort-summed STAR unique reads and number of donors
  RTS            SQANTI3 RT-switching call
  LR strong      >= N FL reads in >= M donors (PAR-adjusted cohort counts, 03)
Checks and their use per structural category / subcategory come from the rules JSON. A check
removes a transcript only when it FAILS on available evidence; unavailable evidence is
recorded, never penalised. SQANTI3 rescue is not run (done per donor before merging).

Containment rescue (rules "containment_rescue"; needs --gtf). Missing end support (no CAGE TSS,
no polyA TTS) is absence of evidence, not artifact evidence. Removing such a transcript is safe
for quantification only when a kept transcript contains it, because Oarfish then assigns its
reads to that transcript. Otherwise its reads are stranded (e.g. a long 3' UTR fragment that
extends beyond every kept model) and whole genes can disappear from the reference. So, within
the listed categories, a transcript that failed ONLY the listed rescuable checks is kept
unless a kept transcript on the same strand contains it: >= min_exonic_fraction of its exonic
bases inside the kept transcript's exons and, if spliced, its junctions a contiguous sub-chain
of the kept transcript's junctions. Candidates are processed longest first, and each rescued
transcript can contain later (shorter) candidates, so a few long fragments stand in for many
short ones. Artifact checks (intrapriming, RTS, unsupported non-canonical or novel junctions)
are never rescued.
The SQANTI3 filter_default.json decision is computed alongside for comparison.
SQANTI3 gene assignments are compared with IsoMatch ISOMG genes; ISOMG IDs are kept.

Outputs (--outdir, prefix <label>):
  .structural_decisions.tsv.gz   one row per input transcript: evidence, checks applied,
                                 failed / unavailable checks, structural_pass, default_pass
  .summary_by_category.tsv       pass/fail per category x subcategory (vs SQANTI3 default)
  .summary_by_check.tsv          transcripts failing each check per category (non-exclusive)
  .gene_assignment_comparison.tsv  ISOMG gene vs SQANTI3 associated_gene
  .filter_summary.json           thresholds, rules (with sha256), evidence availability, counts
  Decision columns: structural_pass (final), pass_before_rescue, containment_rescued,
  contained_in (kept transcript that contains a removed candidate), containment_fraction.
"""
import argparse
import bisect
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from curation_lib import atomic_df, check_outputs, run_info, setup_logging, sha256sum, write_json  # noqa: E402

CLASS_COLS = ["isoform", "chrom", "strand", "length", "exons", "structural_category", "subcategory",
              "associated_gene", "associated_transcript", "diff_to_TSS", "diff_to_TTS", "RTS_stage",
              "all_canonical", "min_cov", "perc_A_downstream_TTS", "dist_to_CAGE_peak", "within_CAGE_peak",
              "dist_to_polyA_site", "within_polyA_site", "polyA_motif", "polyA_dist", "polyA_motif_found"]
JUNC_COLS = ["isoform", "chrom", "genomic_start_coord", "genomic_end_coord", "junction_category",
             "canonical", "RTS_junction"]


def tf(s):
    """SQANTI3 TRUE/FALSE/NA text -> pandas nullable boolean."""
    return s.astype(str).str.upper().map({"TRUE": True, "FALSE": False}).astype("boolean")


def junction_evidence(path, sj_support, thr, chunksize, log):
    sj = pd.read_csv(sj_support, sep="\t", usecols=["chrom", "start", "end", "unique", "n_donors_unique"],
                     dtype={"chrom": str})
    # Strand-agnostic per coordinate (STAR strand codes 0/1/2 for the same intron are pooled by max)
    sj = sj.groupby(["chrom", "start", "end"], sort=False).max().reset_index()
    parts = []
    for i, ch in enumerate(pd.read_csv(path, sep="\t", usecols=JUNC_COLS, chunksize=chunksize,
                                       dtype={"chrom": str, "isoform": str})):
        ch = ch.merge(sj, how="left", left_on=["chrom", "genomic_start_coord", "genomic_end_coord"],
                      right_on=["chrom", "start", "end"])
        ch[["unique", "n_donors_unique"]] = ch[["unique", "n_donors_unique"]].fillna(0)
        sup = (ch["unique"] >= thr["sr_min_unique_reads"]) & (ch["n_donors_unique"] >= thr["sr_min_donors"])
        novel = ch["junction_category"].eq("novel")
        nonc = ch["canonical"].eq("non_canonical")
        g = pd.DataFrame({"isoform": ch["isoform"], "n_junctions": 1, "n_novel_junctions": novel.astype(int),
                          "n_noncanonical": nonc.astype(int), "n_sr_supported": sup.astype(int),
                          "n_novel_unsupported": (novel & ~sup).astype(int),
                          "n_noncanonical_unsupported": (nonc & ~sup).astype(int),
                          "n_rts_junctions": ch["RTS_junction"].astype(str).str.upper().eq("TRUE").astype(int),
                          "min_sr_unique_reads": ch["unique"],
                          "min_sr_unique_reads_novel": ch["unique"].where(novel)})
        agg = {c: "sum" for c in g.columns if c.startswith("n_")}
        agg.update(min_sr_unique_reads="min", min_sr_unique_reads_novel="min")
        parts.append(g.groupby("isoform", sort=False).agg(agg))
        if (i + 1) % 20 == 0:
            log.info("Junction rows read: %s", f"{(i + 1) * chunksize:,}")
    if not parts:
        return pd.DataFrame()
    allp = pd.concat(parts)
    agg = {c: "sum" for c in allp.columns if c.startswith("n_")}
    agg.update(min_sr_unique_reads="min", min_sr_unique_reads_novel="min")
    return allp.groupby(level=0).agg(agg)


def read_exons(gtf, wanted):
    """{transcript_id: sorted [(start, end)]} for the wanted transcripts (exon lines of a GTF)."""
    ex = defaultdict(list)
    with open(gtf) as fh:
        for line in fh:
            f = line.split("\t", 9)
            if len(f) < 9 or f[2] != "exon":
                continue
            i = f[8].find('transcript_id "')
            if i < 0:
                continue
            i += 15
            t = f[8][i:f[8].index('"', i)]
            if t in wanted:
                ex[t].append((int(f[3]), int(f[4])))
    return {t: sorted(v) for t, v in ex.items()}


def _juncs(e):
    return tuple((e[i][1], e[i + 1][0]) for i in range(len(e) - 1))


def _covered(r, k):
    """Bases of exon list r inside exon list k (both sorted, non-overlapping)."""
    ov = 0
    for a, b in r:
        for c, d in k:
            if c > b:
                break
            if d >= a:
                ov += min(b, d) - max(a, c) + 1
    return ov


def containment_rescue(d, exons, cand, min_frac, log):
    """Greedy containment test (see module docstring).
    Returns (rescued set, {candidate: (best kept id, best fraction)})."""
    kept = d.index[d["pass_before_rescue"]]
    info = {}
    for t in list(kept) + list(cand):
        e = exons.get(t)
        if e:
            info[t] = (d.at[t, "chrom"], d.at[t, "strand"], e[0][0], e[-1][1])
    missing = [t for t in cand if t not in info]
    if missing:
        log.warning("%d rescue candidates have no exons in the GTF; left removed", len(missing))
    candset = set(cand)
    by_cs = defaultdict(list)
    for t, (c, s, a, b) in info.items():
        by_cs[(c, s)].append((a, b, t))
    rescued, best_of = set(), {}
    fl = d["total_fl_reads"].fillna(0)
    for items in by_cs.values():
        items.sort()
        cluster, cmax = [], -1
        for a, b, t in items + [(float("inf"), 0, None)]:
            if a > cmax and cluster:                    # close the overlap cluster
                K = [x for x in cluster if x not in candset]
                C = [x for x in cluster if x in candset]
                if C:
                    C.sort(key=lambda x: (-sum(q - p + 1 for p, q in exons[x]), -fl[x]))
                    kj = {k: _juncs(exons[k]) for k in K}
                    ks = {k: set(v) for k, v in kj.items()}
                    for x in C:
                        r = exons[x]; rj = _juncs(r); tot = sum(q - p + 1 for p, q in r)
                        best, bk = 0.0, ""
                        for k in K:
                            if info[k][2] > r[-1][1] or info[k][3] < r[0][0]:
                                continue
                            if rj:
                                if not set(rj) <= ks[k]:
                                    continue
                                i = kj[k].index(rj[0])
                                if kj[k][i:i + len(rj)] != rj:
                                    continue
                            f = _covered(r, exons[k]) / tot
                            if f > best:
                                best, bk = f, k
                                if best >= 1.0:
                                    break
                        best_of[x] = (bk, best)
                        if best < min_frac:
                            rescued.add(x)
                            K.append(x); kj[x] = rj; ks[x] = set(rj)
                cluster, cmax = [], -1
            if t is None:
                break
            cluster.append(t)
            cmax = max(cmax, b)
    return rescued, best_of


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--classification", required=True)
    p.add_argument("--junctions", required=True)
    p.add_argument("--sj-support", required=True)
    p.add_argument("--audit", required=True, help="PAR-adjusted audit (03)")
    p.add_argument("--input-ids", required=True, help="Transcript IDs given to SQANTI3")
    p.add_argument("--rules", required=True)
    p.add_argument("--gtf", help="GTF given to SQANTI3 (exon coordinates; needed for containment rescue)")
    p.add_argument("--label", required=True)
    p.add_argument("--outdir", required=True, type=Path)
    p.add_argument("--chunksize", type=int, default=2_000_000)
    p.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    log = setup_logging("structural_filter", a.outdir / f"{a.label}.07_StructuralFilter.log")
    pre = a.outdir / a.label
    outs = {k: Path(f"{pre}.{k}") for k in ("structural_decisions.tsv.gz", "summary_by_category.tsv",
                                            "summary_by_check.tsv", "gene_assignment_comparison.tsv",
                                            "filter_summary.json")}
    check_outputs(outs.values(), a.overwrite)
    R = json.loads(Path(a.rules).read_text())
    thr = R["thresholds"]
    rescues = set(R.get("lr_strong_rescues", []))

    # ---- inputs
    hdr = pd.read_csv(a.classification, sep="\t", nrows=0).columns
    miss = [c for c in CLASS_COLS if c not in hdr]
    if miss:
        raise ValueError(f"Classification lacks columns {miss}")
    c = pd.read_csv(a.classification, sep="\t", usecols=CLASS_COLS, dtype={"isoform": str, "chrom": str},
                    low_memory=False).set_index("isoform")
    if c.index.duplicated().any():
        raise ValueError("Duplicate isoforms in classification")
    ids = pd.Index(pd.read_csv(a.input_ids, header=None, dtype=str)[0])
    unclassified = ids.difference(c.index)
    extra = c.index.difference(ids)
    if len(extra):
        raise ValueError(f"{len(extra)} classified transcripts were not in the input, e.g. {list(extra[:3])}")
    log.info("Classified %s of %s input transcripts", f"{len(c):,}", f"{len(ids):,}")

    lr_col = f"n_donors_fl_ge{thr['lr_strong_min_fl']}"
    au_parts = []
    for ch in pd.read_csv(a.audit, sep="\t", usecols=["transcript_id", "gene_id", "total_fl_reads", lr_col],
                          dtype={"transcript_id": str, "gene_id": str}, chunksize=1_000_000):
        au_parts.append(ch[ch.transcript_id.isin(ids)])
    au = pd.concat(au_parts).set_index("transcript_id")
    if not ids.isin(au.index).all():
        raise ValueError("Input transcripts missing from the PAR-adjusted audit")

    j = junction_evidence(a.junctions, a.sj_support, thr, a.chunksize, log)
    d = c.join(j, how="left").join(au, how="left")
    ncols = [x for x in j.columns if x.startswith("n_")]
    d[ncols] = d[ncols].fillna(0).astype(int)

    # ---- evidence
    avail = {"cage": d["within_CAGE_peak"].notna().any(),
             "polyA_motif": d["polyA_motif_found"].notna().any(),
             "polyA_site": d["within_polyA_site"].notna().any() or d["dist_to_polyA_site"].notna().any()}
    log.info("Evidence available: %s", avail)
    na = pd.Series(pd.NA, index=d.index, dtype="boolean")
    d["intrapriming"] = (d["perc_A_downstream_TTS"] >= thr["intrapriming_min_pct_A"]).astype("boolean")
    motif = tf(d["polyA_motif_found"]).fillna(False) if avail["polyA_motif"] else None
    site = ((tf(d["within_polyA_site"]).fillna(False)) |
            (d["dist_to_polyA_site"].abs() <= thr["polyA_site_max_dist"]).fillna(False)) if avail["polyA_site"] else None
    if motif is None and site is None:
        d["tts_support"] = na
    else:
        d["tts_support"] = ((motif if motif is not None else False) | (site if site is not None else False)).astype("boolean")
    d["tts_polyA_site"] = site.astype("boolean") if site is not None else na
    d["tss_support"] = ((tf(d["within_CAGE_peak"]).fillna(False)) |
                        (d["dist_to_CAGE_peak"].abs() <= thr["cage_max_dist"]).fillna(False)).astype("boolean") \
        if avail["cage"] else na
    d["lr_strong"] = (d[lr_col] >= thr["lr_strong_min_donors"]).astype("boolean")
    rts = tf(d["RTS_stage"]).fillna(False)

    def check(name):
        """True = fails, False = passes, NA = evidence unavailable."""
        if name == "no_unsupported_intrapriming":
            out = d["intrapriming"] & ~d["tts_support"]
            return out.where(~(d["intrapriming"] == False), False)  # noqa: E712  (not intrapriming -> pass)
        if name == "no_rts":
            return rts.astype("boolean")
        if name == "canonical_or_sr_supported":
            return (d["n_noncanonical_unsupported"] > 0).astype("boolean")
        if name == "all_canonical":
            return (d["n_noncanonical"] > 0).astype("boolean")
        if name == "novel_junctions_sr_supported":
            f = (d["n_novel_unsupported"] > 0).astype("boolean")
            return f & ~d["lr_strong"] if name in rescues else f
        if name == "tss_support":
            return ~d["tss_support"]
        if name == "tts_support":
            return ~d["tts_support"]
        if name == "tss_or_lr_strong":
            f = ~d["tss_support"]
            if name in rescues:
                f = f.where(~d["lr_strong"], False)
            return f
        if name == "exclude":
            return pd.Series(True, index=d.index, dtype="boolean")
        raise ValueError(f"Unknown check {name}")

    names = sorted({x for r in R["rules"].values() for k, v in r.items() if not k.startswith("_") for x in v})
    results = {n: check(n) for n in names}
    fallback = {"default": ["no_unsupported_intrapriming", "no_rts", "canonical_or_sr_supported"]}
    applied = pd.Series("", index=d.index)
    failed = pd.Series("", index=d.index)
    unavailable = pd.Series("", index=d.index)
    flags = pd.Series("", index=d.index)
    for (cat, sub), idx in d.groupby(["structural_category", "subcategory"], dropna=False).groups.items():
        rule = R["rules"].get(cat)
        if rule is None:
            flags[idx] += "category_not_in_rules;"
            rule = fallback
        chks = list(dict.fromkeys(rule.get("default", []) + rule.get(str(sub), [])))
        applied[idx] = ";".join(chks)
        for ck in chks:
            r = results[ck].loc[idx]
            failed[idx[r.fillna(False).to_numpy()]] += ck + ";"
            unavailable[idx[r.isna().to_numpy()]] += ck + ";"
    flags[d.structural_category.eq("fusion")] += "fusion_review;"
    flags[(d.exons == 1) & d.structural_category.eq("full-splice_match")] += "monoexonic_FSM;"
    d["checks_applied"] = applied
    d["failed_checks"] = failed.str.rstrip(";")
    d["unavailable_checks"] = unavailable.str.rstrip(";")
    d["flags"] = flags.str.rstrip(";")
    d["pass_before_rescue"] = d["failed_checks"].eq("")

    # ---- containment rescue
    cr = R.get("containment_rescue", {})
    d["containment_rescued"] = False
    d["contained_in"] = ""
    d["containment_fraction"] = np.nan
    if cr.get("enabled", False):
        if not a.gtf:
            raise ValueError("containment_rescue is enabled in the rules but --gtf was not given")
        okchk = set(cr["rescuable_checks"])
        fc = d["failed_checks"]
        only_soft = fc.ne("") & fc.str.split(";").apply(lambda xs: set(xs) <= okchk)
        cand = d.index[only_soft & d["structural_category"].isin(cr["categories"])]
        log.info("Containment rescue: %s candidates (failed only %s in %s)", f"{len(cand):,}",
                 sorted(okchk), cr["categories"])
        wanted = set(d.index[d["pass_before_rescue"]]) | set(cand)
        exons = read_exons(a.gtf, wanted)
        log.info("Exons read for %s transcripts", f"{len(exons):,}")
        rescued, best_of = containment_rescue(d, exons, cand, cr["min_exonic_fraction"], log)
        bo = pd.DataFrame.from_dict(best_of, orient="index", columns=["k", "f"])
        d.loc[bo.index, "containment_fraction"] = bo["f"].round(4)
        cont = bo.index[~bo.index.isin(list(rescued))]
        d.loc[cont, "contained_in"] = bo.loc[cont, "k"]
        d.loc[list(rescued), "containment_rescued"] = True
        flags[list(rescued)] += "containment_rescue;"
        d["flags"] = flags.str.rstrip(";")
        log.info("Containment rescue: %s kept (not contained in any kept transcript), %s stay removed",
                 f"{len(rescued):,}", f"{len(cand) - len(rescued):,}")
    d["structural_pass"] = d["pass_before_rescue"] | d["containment_rescued"]

    # SQANTI3 filter_default.json (FSM: perc_A 0-59; rest: perc_A 0-59, RTS FALSE and
    # (all_canonical canonical OR min_cov >= 3)); mono-exon all_canonical is NA in SQANTI3.
    lowA = d["perc_A_downstream_TTS"] < 60
    rest_ok = lowA & ~rts & (d["all_canonical"].eq("canonical") | (d["min_cov"] >= 3).fillna(False))
    d["sqanti3_default_pass"] = np.where(d.structural_category.eq("full-splice_match"), lowA, rest_ok)

    if len(unclassified):
        log.warning("%d input transcripts were not classified by SQANTI3; excluded", len(unclassified))
        u = pd.DataFrame(index=unclassified)
        u["failed_checks"] = "sqanti3_unclassified"
        u["structural_pass"] = False
        u["pass_before_rescue"] = False
        u["containment_rescued"] = False
        d = pd.concat([d, u])
    d.index.name = "transcript_id"
    out = d.reset_index()
    first = ["transcript_id", "gene_id", "structural_category", "subcategory", "exons", "length",
             "structural_pass", "failed_checks", "unavailable_checks", "flags", "checks_applied",
             "pass_before_rescue", "containment_rescued", "contained_in", "containment_fraction",
             "sqanti3_default_pass"]
    out = out[first + [x for x in out.columns if x not in first]]
    atomic_df(out, outs["structural_decisions.tsv.gz"])

    # ---- summaries
    sc = (out.groupby(["structural_category", "subcategory"], dropna=False)
          .agg(transcripts=("transcript_id", "size"), cwow_pass=("structural_pass", "sum"),
               pass_before_rescue=("pass_before_rescue", "sum"),
               containment_rescued=("containment_rescued", "sum"),
               sqanti3_default_pass=("sqanti3_default_pass", "sum"),
               fl_reads=("total_fl_reads", "sum"),
               fl_reads_pass=("total_fl_reads", lambda s: s[out.loc[s.index, "structural_pass"]].sum()),
               fl_reads_removed_contained=("total_fl_reads", lambda s: s[out.loc[s.index, "contained_in"].fillna("").ne("")].sum()))
          .reset_index())
    sc["pct_cwow_pass"] = 100 * sc.cwow_pass / sc.transcripts
    sc["pct_default_pass"] = 100 * sc.sqanti3_default_pass / sc.transcripts
    atomic_df(sc, outs["summary_by_category.tsv"])
    # Evidence rates per category: FSM (annotated ends) is the positive control that
    # calibrates how often real TSS/TTS are detected by refTSS / polyA evidence.
    ev = out[out.structural_category.notna()].copy()
    ev["sr_all_junctions"] = (ev["n_junctions"] > 0) & (ev["n_sr_supported"] == ev["n_junctions"])
    rates = (ev.groupby(["structural_category", "subcategory"], dropna=False)
             .agg(transcripts=("transcript_id", "size"),
                  tss_support=("tss_support", lambda s: s.astype(float).mean()),
                  tts_support=("tts_support", lambda s: s.astype(float).mean()),
                  tts_polyA_site=("tts_polyA_site", lambda s: s.astype(float).mean()),
                  intrapriming=("intrapriming", lambda s: s.astype(float).mean()),
                  all_junctions_sr_supported=("sr_all_junctions", "mean"),
                  lr_strong=("lr_strong", lambda s: s.astype(float).mean()),
                  median_diff_to_TSS=("diff_to_TSS", "median"), median_diff_to_TTS=("diff_to_TTS", "median"))
             .reset_index())
    atomic_df(rates, Path(f"{pre}.evidence_rates_by_category.tsv"))
    ex = out[["structural_category", "failed_checks"]].assign(check=out.failed_checks.str.split(";")).explode("check")
    ex = ex[ex.check.fillna("").ne("")]
    atomic_df(ex.groupby(["structural_category", "check"]).size().rename("transcripts_failing").reset_index(),
              outs["summary_by_check.tsv"])

    gm = out[out.associated_gene.notna()][["gene_id", "associated_gene", "structural_category"]]
    # fusion associated_gene is "GENEA_GENEB"; other names (e.g. Y_RNA) may contain "_"
    gm = gm.assign(ref=[g.split("_") if cat == "fusion" else [g]
                        for g, cat in zip(gm.associated_gene.astype(str), gm.structural_category)])
    gm = gm.explode("ref")
    known = gm[~gm.ref.str.startswith("novel")]
    per_isomg = known.groupby("gene_id").ref.nunique().rename("n_reference_genes")
    per_ref = known.groupby("ref").gene_id.nunique().rename("n_isomg_genes")
    comp = pd.DataFrame({"gene_id": out.gene_id.dropna().unique()}).set_index("gene_id").join(per_isomg)
    comp["n_reference_genes"] = comp.n_reference_genes.fillna(0).astype(int)
    comp["reference_genes"] = known.groupby("gene_id").ref.apply(lambda s: ",".join(sorted(set(s))))
    comp["isomg_split_reference_genes"] = comp.reference_genes.fillna("").apply(
        lambda s: ",".join(g for g in s.split(",") if g and per_ref.get(g, 0) > 1))
    atomic_df(comp.reset_index(), outs["gene_assignment_comparison.tsv"])

    write_json(outs["filter_summary.json"], run_info({
        "label": a.label, "rules_file": a.rules, "rules_sha256": sha256sum(a.rules), "rules": R,
        "evidence_available": {k: bool(v) for k, v in avail.items()},
        "input_transcripts": len(ids), "classified": int(len(c)), "unclassified": int(len(unclassified)),
        "structural_pass": int(out.structural_pass.sum()),
        "pass_before_rescue": int(out.pass_before_rescue.sum()),
        "containment_rescued": int(out.containment_rescued.sum()),
        "fl_reads_input": int(out.total_fl_reads.fillna(0).sum()),
        "fl_reads_pass": int(out.total_fl_reads[out.structural_pass].fillna(0).sum()),
        "fl_reads_removed_contained": int(out.total_fl_reads[out.contained_in.fillna("").ne("")].fillna(0).sum()),
        "fl_reads_removed_not_contained": int(out.total_fl_reads[~out.structural_pass & out.contained_in.fillna("").eq("")].fillna(0).sum()),
        "gtf": a.gtf, "sqanti3_default_pass": int(out.sqanti3_default_pass.fillna(False).sum()),
        "isomg_genes_spanning_multiple_reference_genes": int((comp.n_reference_genes > 1).sum()),
        "reference_genes_split_across_isomg_genes": int((per_ref > 1).sum()),
        "inputs": {"classification": a.classification, "junctions": a.junctions, "sj_support": a.sj_support,
                   "audit": a.audit}}))
    log.info("Structural pass: %s / %s (%s before containment rescue; SQANTI3 default would pass %s)",
             f"{int(out.structural_pass.sum()):,}", f"{len(out):,}", f"{int(out.pass_before_rescue.sum()):,}",
             f"{int(out.sqanti3_default_pass.fillna(False).sum()):,}")
    log.info("\n%s", sc.groupby("structural_category")[["transcripts", "pass_before_rescue", "cwow_pass",
                                                          "sqanti3_default_pass"]].sum().to_string())


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        setup_logging("structural_filter").exception("Failed: %s", e)
        sys.exit(1)
