# 10 — Annotation of DTE / DTU results

**Purpose.** This step adds structural categories and GENCODE v38 gene names to the DTE and DTU results. Models are not refitted.

**Depends on:** 09b (DTE snapshot), 09c (DTU results), 05e (structural categories) and GENCODE v38.

## Run order (R, Posit Workbench; paths from `../cwow_plot_functions.R`)

| Script | What it does | Output |
|---|---|---|
| `10a_DTE_Oarfish_structural_categories.R` | structural categories of the transcripts retained for DTE, inherited from 05e (not reclassified) | `<DTE snapshot>/Structural_Category_QC/` |
| `10b_post_DTE_GENCODE_StructureAware_Annotation.R` | structure-aware GENCODE gene IDs and symbols for IsoMatch transcript IDs | `<DTE snapshot>/DTE_with_gene_names/` |
| `10c_DTU_satuRn_GENCODE_annotation.R` | GENCODE symbols for the DTU results; reuses 10b for the same snapshot | `<DTU_DIR>/GENCODE_annotated/` |

`<DTE snapshot>` is the newest finished `results/09_oarfish_DTE_DTU/09b_.../snapshot_<time>/`, or the one named in each script's settings. Run 10b before 10c and before the figures in 11.
