# Shared definitions: configuration, the validated sample manifests, sex-chromosome-matched
# reference selection and the input functions used by every rule file.
import os
import re
import subprocess
from pathlib import Path

import pandas as pd

ROOT = Path(workflow.basedir).parent.resolve()
if Path.cwd().resolve() != ROOT:
    raise WorkflowError(f"Run Snakemake from the repository root ({ROOT}), not {Path.cwd()}")

# ------------------------------------------------------------------ site paths
SITE = {k: str(v) for k, v in config["site"].items()}
SITE["user"] = os.environ.get("USER", "unknown")
SITE["scratch"] = SITE["scratch"].format(**SITE)


def fmt(x):
    """Fill {bulkrna_dir}, {tools_dir}, ... from config site."""
    return str(x).format(**SITE)


def gref(name):
    """A file in the shared GRCh38 reference folder."""
    return f"{SITE['grch38_dir']}/{name}"


BUILD = config["build"]
PRIMARY_FASTA = gref(config["reference"]["primary_fasta"])
GENCODE_GTF = gref(config["reference"]["gtf"])
SXC = config["sex_chromosome_references"]
SXC_FASTA = {k: gref(v["fasta"]) for k, v in SXC.items()}
SXC_STAR = {k: gref(v["star_index"]) for k, v in SXC.items()}
PAR = config["par"]
LR_DIR = SITE["long_read_bam_dir"]
SCRATCH = SITE["scratch"]
PY_SCRIPTS = "scripts"            # step scripts reused by the rules (scripts/NN_*/)
WF_SCRIPTS = "workflow/scripts"   # small helpers of the workflow itself

# Result folders: per-donor outputs are shared between builds (their path names the genome);
# cohort-level outputs are per build.
R00 = f"results/00_workflow/{BUILD}"                   # manifest checks, reference checks
R01 = f"results/01_short_read_alignment/{BUILD}"
R02 = f"results/02_grandcanyon_discovery/{BUILD}"      # validated per-donor discovery view
R04 = f"results/04_isomatch_merge/{BUILD}"
R07 = f"results/07_reference_curation/{BUILD}"
R08 = f"results/08_isoquant_discovery/{BUILD}"
R09 = f"results/09_oarfish_DTE_DTU/{BUILD}"
LOGS = f"logs/{BUILD}"
DISC = config["discovery"]
IQ_ALN = "results/08_isoquant_discovery/01_genome_alignments"   # per donor, shared between builds


def conda_env(key):
    """Named existing conda env, or a .yaml spec (path relative to the repository)."""
    v = config["conda_envs"][key]
    return str(ROOT / v) if v.endswith((".yaml", ".yml")) else v


# ------------------------------------------------------------------ sample manifest (donor level)
def _fail(msg):
    raise WorkflowError(f"Sample manifest check failed: {msg}")


_REQUIRED = ["sample_id", "project_id", "NPID", "sex", "sex_chromosomes", "group", "include",
             "exclusion_reason", "sra_run", "n_smrt_cells", "sr_source", "discovery_source"]
_S_ALL = pd.read_csv(config["samples"], sep="\t", dtype=str, keep_default_na=False)
if missing := [c for c in _REQUIRED if c not in _S_ALL.columns]:
    _fail(f"missing columns {missing}")
for col in ("sample_id", "NPID", "sra_run"):
    if (_S_ALL[col] == "").any() or _S_ALL[col].duplicated().any():
        _fail(f"empty or duplicated {col}: {_S_ALL[col][_S_ALL[col].duplicated()].tolist()[:5]}")
if not _S_ALL.sample_id.str.fullmatch(r"CWOW_NA\d+-[A-Z_]+(-[A-Z_]+)*").all():
    _fail(f"unexpected sample IDs: {_S_ALL.sample_id[~_S_ALL.sample_id.str.fullmatch(r'CWOW_NA[0-9]+-[A-Z_]+(-[A-Z_]+)*')].tolist()}")
if (_S_ALL.project_id != _S_ALL.sample_id.str.split("-").str[0]).any():
    _fail("project_id must be the sample_id up to the first '-'")
if not _S_ALL.include.isin(["yes", "no"]).all():
    _fail("include must be yes or no")
if ((_S_ALL.include == "no") & (_S_ALL.exclusion_reason == "")).any():
    _fail("excluded donors need an exclusion_reason")
_sex_xc = {"Female": "XX", "Male": "XY"}
if not _S_ALL.sex.isin(_sex_xc).all() or (_S_ALL.sex.map(_sex_xc) != _S_ALL.sex_chromosomes).any():
    _fail("sex must be Female/Male and agree with sex_chromosomes (XX/XY)")
if set(_S_ALL.sex_chromosomes) - set(SXC):
    _fail(f"no reference configured for {set(_S_ALL.sex_chromosomes) - set(SXC)}")
_SOURCES = {"sr_source": {"original", "realign"},
            "discovery_source": {"grandcanyon_existing", "snakemake", "grandcanyon_rerun"}}
for col, ok in _SOURCES.items():
    if bad := sorted(set(_S_ALL[col]) - ok):
        _fail(f"{col} values {bad}; allowed {sorted(ok)}")
    # A reused output must have been made with the genome this donor is assigned now
    for src, made_with in config["reusable_sources"].items():
        _use = _S_ALL[(_S_ALL[col] == src) & (_S_ALL.include == "yes")]
        wrong = _use[_use.sex_chromosomes.map(lambda x: SXC[x]["label"]) != made_with]
        if len(wrong):
            _fail(f"{len(wrong)} donors reuse {col}={src}, made with {made_with}, but are assigned "
                  f"another genome (e.g. {wrong.sample_id.tolist()[:3]}); re-run them instead")

S = _S_ALL[_S_ALL.include == "yes"].set_index("sample_id", drop=False)
SAMPLES = S.sample_id.tolist()
EXCLUDED = _S_ALL[_S_ALL.include == "no"].sample_id.tolist()
N_SAMPLES = len(SAMPLES)

# ------------------------------------------------------------------ SMRT-cell manifest (sequencing level)
_C = pd.read_csv(config["smrt_cells"], sep="\t", dtype=str, keep_default_na=False)
if unknown := sorted(set(_C.sample_id) - set(_S_ALL.sample_id)):
    _fail(f"smrt_cells.tsv has donors not in samples.tsv: {unknown[:5]}")
if _C.ubam.duplicated().any() or _C.duplicated(["sample_id", "movie"]).any():
    _fail("a uBAM is listed twice, or a donor has two uBAMs from one movie")
_n = _C[_C.sample_id.isin(SAMPLES)].groupby("sample_id").size().reindex(SAMPLES).fillna(0).astype(int)
_bad = _n[(_n != config["expected_smrt_cells_per_donor"]) | (_n.astype(str) != S.n_smrt_cells)]
if len(_bad):
    _fail(f"uBAMs in smrt_cells.tsv vs n_smrt_cells (samples.tsv) / expected "
          f"{config['expected_smrt_cells_per_donor']}: "
          f"{ {s: (int(_bad[s]), S.loc[s, 'n_smrt_cells']) for s in _bad.index[:5]} }")
CELLS = {s: [f"{LR_DIR}/{u}" for u in g.sort_values("cell").ubam]
         for s, g in _C[_C.sample_id.isin(SAMPLES)].groupby("sample_id")}


def samples_where(**kw):
    m = pd.Series(True, index=S.index)
    for k, v in kw.items():
        m &= S[k].isin([v] if isinstance(v, str) else v)
    return S.sample_id[m].tolist()


# ------------------------------------------------------------------ sex-chromosome-matched references
def xc(s):
    return S.loc[s, "sex_chromosomes"]


def genome_label(s):
    return SXC[xc(s)]["label"]


def genome_fasta(s):
    return SXC_FASTA[xc(s)]


def star_index(s):
    return SXC_STAR[xc(s)]


def minimap2_index(s):
    return SXC[xc(s)]["minimap2_index"]


def star_tag(s):
    return SXC[xc(s)]["star_tag"]


MERGE_FASTA = SXC_FASTA[config["merge"]["reference"]]


def check_label(s, label):
    """Wildcard label of a per-donor path must be the donor's genome: refuses mismatches."""
    if label != genome_label(s):
        raise WorkflowError(f"{s} is {xc(s)} (genome {genome_label(s)}); refusing path with genome {label}")


# ------------------------------------------------------------------ step 01 settings (its config.sh)
def shell_vars(script, names):
    """Values of shell variables after sourcing a step's config.sh (with this config's site paths)."""
    env = {**os.environ, "GRCH38_DIR": SITE["grch38_dir"], "BULKRNA_DIR": SITE["bulkrna_dir"],
           "TOOLS_DIR": SITE["tools_dir"], "LONG_READ_BAM_DIR": SITE["long_read_bam_dir"],
           "ADAPTERS": SITE["adapters"]}
    env.pop("RA_SAMPLES", None)
    code = f'source "{script}" >/dev/null; ' + "; ".join(f'printf "%s\\0" "${{{n}}}"' for n in names)
    out = subprocess.run(["bash", "-c", code], env=env, capture_output=True, text=True, check=True).stdout
    return dict(zip(names, out.split("\0")[:len(names)]))


SR = shell_vars(config["short_reads"]["step_config"],
                ["STAR_SJ_DIR", "OLD_STAR_DIR", "RAW_FQ_DIR", "TRIM_FQ_DIR", "NEW_STAR_DIR", "XY_TAG",
                 "KEEP_RAW_FASTQ", "KEEP_TRIMMED_FASTQ", "KEEP_TRANSCRIPTOME_BAM", "SRA_PROJECT", "ENA_API",
                 "XX_FASTA", "XY_FASTA", "STAR_INDEX_XX", "STAR_INDEX_XY"])
# The step-01 scripts choose the genome by sex themselves: they must agree with this config
for _k, _fa, _idx in (("XX", "XX_FASTA", "STAR_INDEX_XX"), ("XY", "XY_FASTA", "STAR_INDEX_XY")):
    if (SR[_fa], SR[_idx]) != (SXC_FASTA[_k], SXC_STAR[_k]):
        raise WorkflowError(f"{config['short_reads']['step_config']} aligns {_k} donors to {SR[_fa]} / {SR[_idx]}, "
                            f"but config.yaml assigns {SXC_FASTA[_k]} / {SXC_STAR[_k]}")
if SR["XY_TAG"] != SXC["XY"]["star_tag"]:
    raise WorkflowError(f"step-01 XY_TAG {SR['XY_TAG']} differs from config.yaml star_tag {SXC['XY']['star_tag']}")


# ------------------------------------------------------------------ reference check (before any job)
def _check_references():
    """check_references.py on the configured genomes, at parse time: a wrong genome stops the
    workflow before anything runs. Cached (by size/mtime of the files) in .snakemake/."""
    import importlib.util, json
    files = {"primary_fai": f"{PRIMARY_FASTA}.fai", "gtf": GENCODE_GTF}
    for k in SXC:
        files[f"{k}_fai"] = f"{SXC_FASTA[k]}.fai"
        files[f"{k}_fasta"] = SXC_FASTA[k]
        files[f"{k}_star"] = f"{SXC_STAR[k]}/chrNameLength.txt"
    missing = [f for f in files.values() if not os.path.isfile(f)]
    if missing:
        if config.get("build_shared_references"):
            return   # to be built by the workflow; check_references runs after the build
        raise WorkflowError(f"Reference files missing: {missing}")
    key = {k: [os.path.getsize(f), os.path.getmtime(f)] for k, f in files.items()} | {"par": PAR}
    cache = ROOT / ".snakemake" / f"cwow_reference_check.{BUILD}.json"
    if cache.is_file() and json.loads(cache.read_text()).get("key") == key:
        return
    spec = importlib.util.spec_from_file_location("check_references", ROOT / WF_SCRIPTS / "check_references.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    try:
        rows = mod.run_checks(files["primary_fai"], GENCODE_GTF, list(SXC), [SXC_FASTA[k] for k in SXC],
                              [files[f"{k}_star"] for k in SXC], [PAR["PAR1_Y"], PAR["PAR2_Y"]])
    except mod.ReferenceError_ as e:
        raise WorkflowError(str(e))
    cache.parent.mkdir(exist_ok=True)
    cache.write_text(json.dumps({"key": key, "rows": rows}))


_check_references()


# ------------------------------------------------------------------ short-read inputs per donor
def sj_file(s):
    """Every donor's STAR junctions, in one folder (step 01 moves the re-aligned donors' there)."""
    return f"{SR['STAR_SJ_DIR']}/{S.loc[s, 'NPID']}_STAR_{star_tag(s)}.bamSJ.out.tab"


def star_bam(s):
    n = S.loc[s, "NPID"]
    d = SR["OLD_STAR_DIR"] if S.loc[s, "sr_source"] == "original" else SR["NEW_STAR_DIR"]
    return f"{d}/{n}_STAR_sort_mkdup_rdgrp_{star_tag(s)}.bam"


# ------------------------------------------------------------------ per-donor discovery outputs
DISC_SUFFIX = {"gtf": ".sqanti3_with_sr_rescued.gtf",
               "classification": ".sqanti3_with_sr_rescued_classification.txt",
               "qc_params": ".sqanti3_with_sr.qc_params.txt"}


def discovery_file(s, kind):
    """Where a donor's discovery output is, by discovery_source (samples.tsv)."""
    src = S.loc[s, "discovery_source"]
    if src == "snakemake":
        d = f"{DISC['outdir']}/{genome_label(s)}/{s}"
    else:
        base = DISC["grandcanyon_existing"] if src == "grandcanyon_existing" else DISC["grandcanyon_rerun"]
        p = S.loc[s, "project_id"]
        d = f"{base}/{p}/{p}/rna/isoforms/isoseq/{s}"
    return f"{d}/{s}{DISC_SUFFIX[kind]}"


def view_file(s, kind):
    """Validated per-donor file in this build's GrandCanyon-layout view (read by steps 04 and 07)."""
    p = S.loc[s, "project_id"]
    return f"{R02}/{p}/{p}/rna/isoforms/isoseq/{s}/{s}{DISC_SUFFIX[kind]}"


wildcard_constraints:
    sample="|".join(re.escape(s) for s in SAMPLES),
    project="CWOW_NA[0-9]+",
    label="|".join(v["label"] for v in SXC.values()),
    sxc="|".join(SXC),
    cell="[0-9]+",
    chunk="[0-9]+",
