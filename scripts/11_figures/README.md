# 11 — Figures for DTE / DTU results

**Purpose.** This step makes the figures from the annotated DTE and DTU results. Models are not refitted, and the original results are never modified. Each script writes inside the DTE snapshot or the DTU folder it reads.

**Depends on:** 09b/09c (results), 10b/10c (annotation) and the fitted DESeq2 objects saved in the DTE snapshot.

## Run order (R, Posit Workbench; paths from `../cwow_plot_functions.R`)

| Script | What it does | Needs first |
|---|---|---|
| `11a_DTE_Oarfish_Heatmaps.R` | DTE heatmaps (10 contrasts + disease vs control) | 10b |
| `11b_DTE_Oarfish_Volcano_Plots.R` | volcano plot per contrast | 10b |
| `11c_DTE_Oarfish_Opposite_Isoform_Heatmaps.R` | genes with significant isoforms changing in opposite directions | 10b |
| `11d_DTE_Oarfish_AShr_Shrunken_Plots.R` | ashr-shrunken log2FC tables and figures | 10b |
| `11e_DTE_Poster_Heatmap_UpSet_Shrunken.R` | disease-vs-control count heatmap, Up/Down UpSet | 11d |
| `11f_UpSetHeatmaps.R` | target genes (ITPKB, HSPA5): direct LBD-vs-AD tests and heatmaps | 11d, 11e |
| `11g_DTE_Oarfish_Sensitivity_Diagnostics.R` | Cook's distance, independent filtering and boundary sensitivity | 09b |
| `11h_isoform_structure.R` | MAPT, SNCA, ITPKB: DTE, abundance, usage and exon structures | 11d |
| `11i_DTE_poster_mean_normalized_counts.R` | mean normalized counts by group for those genes | 11h |
| `11j_isoform_consequences.R` | ORF / NMD / domain triage (predictions only) | 11h |
| `11k_DTU_SATURN_figures.R` | DTU heatmaps, volcano and UpSet plots | 10c |
| `11l_DTU_SATURN_POSTER_FIGURES.R` | DTU disease-vs-control heatmap and UpSet | 10c |
| `11m_DTU_Saturn_stacked_usage_plots.R` | isoform usage and structures for selected DTU genes | 09c, 10c |

Outputs go to `<DTE snapshot>/DTE_Figures/...` and `<DTU_DIR>/DTU_Figures_GENCODE/...`. These are final figures.
