# ============================================================
# CWOW shared plotting style: colors, labels, theme, savers,
# and figure-assembly helpers for manuscript figures.
#
# Usage (after loading ggplot2 / scales):
#   source("/tgen_labs/jfryer/kolney/LBD_CWOW/isoform_CWOW/scripts/cwow_plot_functions.R")
#
# Optional globals you may set BEFORE sourcing (defaults shown):
#   font_size <- 8      base font size (pt) for all text
#   dpi       <- 300    PNG resolution used by save_plot()
#
# Figures are built as small single panels for later assembly into
# multi-panel main or supplemental figures:
#   - one short title per plot, no subtitles, no figure/table numbers
#   - saved as small vector PDFs (PNG optional)
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

if (!exists("font_size", inherits = FALSE)) font_size <- 8
if (!exists("dpi", inherits = FALSE)) dpi <- 300

# ============================================================
# Neuropathological groups: codes, display labels, colors
# ============================================================

# Internal codes (metadata 'group' column) in plotting order
group_levels <- c("CONTROL", "AD", "LBD_S", "LBD_AS", "LBD_ATS")

# Display labels for manuscript figures
group_labels <- c(
  CONTROL = "Control",
  AD      = "AD(AT)",
  LBD_S   = "LBD(S)",
  LBD_AS  = "LBD(AS)",
  LBD_ATS = "LBD(ATS)"
)

# Group colors keyed by code
group_colors <- c(
  CONTROL = "#377EB8",
  AD      = "#E41A1C",
  LBD_S   = "#6A3D9A",
  LBD_AS  = "#9E9AC8",
  LBD_ATS = "#636363"
)

# Same colors keyed by display label
group_label_colors <- setNames(unname(group_colors), unname(group_labels))

# Convert any group spelling (CONTROL, Control, AD, AD_AT, AD(AT), LBD-S,
# LBD(S), ...) to a factor of display labels in plotting order.
as_group_factor <- function(x) {
  key <- toupper(trimws(as.character(x)))
  key <- gsub("[()]", "", key)
  key <- gsub("[- ]", "_", key)
  key <- sub("^(LBD)(S|AS|ATS)$", "\\1_\\2", key)
  key[key %in% c("AD_AT", "ADAT")] <- "AD"
  key[key == "CTRL"] <- "CONTROL"
  bad <- unique(x[!is.na(x) & !key %in% group_levels])
  if (length(bad)) stop("Unrecognized group labels: ", paste(bad, collapse = ", "))
  factor(unname(group_labels[key]), levels = unname(group_labels))
}

# Scales accept either codes or display labels in the data
scale_fill_group <- function(...) {
  scale_fill_manual(values = c(group_label_colors, group_colors), ...)
}
scale_color_group <- function(...) {
  scale_color_manual(values = c(group_label_colors, group_colors), ...)
}

# ============================================================
# Sex
# ============================================================

sex_colors <- c(
  Female = "#7B3294", Male = "#E69F00",
  XX     = "#7B3294", XY   = "#E69F00"
)
scale_fill_sex <- function(...) scale_fill_manual(values = sex_colors, ...)
scale_color_sex <- function(...) scale_color_manual(values = sex_colors, ...)

# ============================================================
# SQANTI3 structural categories
# ============================================================

category_levels <- c(
  "FSM", "ISM", "NIC", "NNC", "Fusion", "Genic", "Genic intron",
  "Antisense", "Intergenic", "More junctions", "Other"
)

category_colors <- c(
  "FSM"            = "#4F83B6",
  "ISM"            = "#E99545",
  "NIC"            = "#F5C342",
  "NNC"            = "#9D9FA1",
  "Fusion"         = "#75B1D0",
  "Genic"          = "#79AA5B",
  "Genic intron"   = "#B99A73",
  "Antisense"      = "#29496C",
  "Intergenic"     = "#963B20",
  "More junctions" = "#C65C91",
  "Other"          = "#B8B8B8"
)

scale_fill_category <- function(name = "Structural category", ...) {
  # Legend shows only categories present in the data, in standard order
  scale_fill_manual(values = category_colors, breaks = category_levels,
                    drop = TRUE, name = name, ...)
}

# ============================================================
# Differential results (up / down / not significant)
# ============================================================

up_color   <- "#B2182B"
down_color <- "#2166AC"
ns_color   <- "grey75"

# ============================================================
# Geometry defaults
# ============================================================

point_size  <- 0.7
point_alpha <- 0.8
box_width   <- 0.65
line_width  <- 0.4

# ============================================================
# Theme
# ============================================================

# Base manuscript theme: theme_bw, light major grid, compact margins,
# plain (non-bold) titles at the base font size.
theme_cwow <- function(base_size = font_size, legend_position = "bottom") {
  theme_bw(base_size = base_size) +
    theme(
      axis.title = element_text(size = base_size),
      axis.title.x = element_text(margin = margin(t = 2)),
      axis.title.y = element_text(margin = margin(r = 2)),
      axis.text = element_text(size = base_size),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.25),
      plot.title = element_text(size = base_size, hjust = 0,
                                margin = margin(b = 2)),
      plot.title.position = "plot",
      # No subtitles: details belong in the figure legend
      plot.subtitle = element_blank(),
      strip.background = element_rect(fill = "grey95", color = "grey70",
                                       linewidth = 0.25),
      strip.text = element_text(size = base_size, margin = margin(2, 2, 2, 2)),
      legend.position = legend_position,
      legend.title = element_text(size = base_size),
      legend.text = element_text(size = base_size - 1,
                                 margin = margin(l = 1, r = 4)),
      legend.key.size = unit(0.25, "cm"),
      legend.key.spacing.x = unit(1, "pt"),
      legend.key.spacing.y = unit(1, "pt"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      legend.box.spacing = unit(2, "pt"),
      plot.margin = margin(2, 3, 2, 3)
    )
}

# Rotated x-axis labels (e.g. many categories)
theme_rotate_x <- function(angle = 35) {
  theme(axis.text.x = element_text(angle = angle, hjust = 1, vjust = 1))
}

# Hide x-axis text/ticks (e.g. one bar per sample)
theme_blank_x <- function() {
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.grid.major.x = element_blank())
}

# Shrink legend keys and text on an existing plot
add_small_legend <- function(plot, pointSize = 3, textSize = font_size - 1,
                             spaceLegend = 0.5, position = "right") {
  plot +
    guides(shape = guide_legend(override.aes = list(size = pointSize)),
           color = guide_legend(override.aes = list(size = pointSize))) +
    theme(legend.title = element_text(size = textSize),
          legend.position = position,
          legend.text = element_text(size = textSize),
          legend.key.size = unit(spaceLegend, "lines"))
}

# ============================================================
# Reusable plot builders
# ============================================================

# Per-individual values by group: group-colored boxplot with jittered points.
# data must contain a 'group' column (codes or display labels).
# facet: optional column name for facet_wrap (free y scales).
make_group_boxplot <- function(data, y, y_label, facet = NULL, ncol = NULL,
                               y_labels = label_comma(), title = NULL,
                               show_points = TRUE) {
  data <- as.data.frame(data)
  data$group <- as_group_factor(data$group)
  p <- ggplot(data, aes(x = group, y = .data[[y]])) +
    geom_boxplot(aes(fill = group), width = box_width, outlier.shape = NA,
                 linewidth = 0.3, alpha = 0.6)
  if (show_points) {
    p <- p + geom_jitter(aes(color = group), width = 0.15, height = 0,
                         size = point_size, alpha = point_alpha)
  }
  if (show_points) p <- p + scale_color_group()
  p <- p +
    scale_fill_group() +
    scale_y_continuous(labels = y_labels) +
    labs(x = NULL, y = y_label, title = title) +
    theme_cwow() +
    theme(legend.position = "none")
  if (!is.null(facet)) {
    p <- p + facet_wrap(facet, scales = "free_y", ncol = ncol,
                        labeller = label_wrap_gen(width = 22))
  }
  p
}

# ============================================================
# Saving
# ============================================================

# Writes <stem>.pdf (vector, for panel assembly) into out_dir.
# Keep panels small; sizes in inches:
#   single panel 2.5-3.5 wide x 2-2.5 high; full-width panel <= 7.2 wide.
# png = TRUE also writes a <stem>.png preview.
save_plot <- function(plot, stem, width = 3, height = 2.3, png = FALSE,
                      out_dir = get("OUT", envir = parent.frame())) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  pdf_device <- if (capabilities("cairo")) cairo_pdf else "pdf"
  ggsave(file.path(out_dir, paste0(stem, ".pdf")), plot, width = width,
         height = height, bg = "white", device = pdf_device, limitsize = FALSE)
  if (png) {
    ggsave(file.path(out_dir, paste0(stem, ".png")), plot, width = width,
           height = height, dpi = dpi, bg = "white", limitsize = FALSE)
  }
  message("Saved: ", stem)
  invisible(plot)
}

# ============================================================
# Figure assembly helpers (require cowplot and ggpubr)
# ============================================================

# Panel titles are drawn as each panel's own ggplot title, so ggplot reserves
# exactly the height the title needs. The bold panel letter sits at the
# top-left, level with the first title line.

panel_letter_size <- 9
# Left indent of the title, leaving room for the panel letter
title_indent_pt <- 10
# White space above the panel letters and below each row (points)
row_top_pad_pt <- 4
row_gap_pt <- 2

add_panel_title <- function(plot, title) {
  if (is.null(plot)) {
    plot <- ggplot() + theme_void()
  } else if (!inherits(plot, "ggplot")) {
    plot <- cowplot::ggdraw(plot)   # e.g. ggarrange / grob objects
  }
  plot +
    labs(title = title) +
    theme(
      plot.title.position = "plot",
      plot.title = element_text(
        size = font_size,
        hjust = 0,
        lineheight = 1.1,
        margin = margin(t = 0, b = 2, l = title_indent_pt)
      )
    )
}

add_panel_letters <- function(plot, letters, widths) {
  positions <- c(0, head(cumsum(widths), -1)) / sum(widths)
  result <- cowplot::ggdraw(plot)
  for (i in seq_along(letters)) {
    result <- result +
      cowplot::draw_label(
        letters[i],
        x = positions[i] + 0.003,
        y = 1,
        hjust = 0,
        vjust = 1,
        fontface = "bold",
        size = panel_letter_size
      )
  }
  # Padding is outside the letters' coordinate space, so letters are never clipped
  result + theme(plot.margin = margin(t = row_top_pad_pt, r = 0,
                                      b = row_gap_pt, l = 0))
}

# Generic row: any number of panels, each with its own title
make_panel_row <- function(titles, plots, letters, widths = rep(1, length(plots))) {
  stopifnot(length(titles) == length(plots),
            length(letters) == length(plots),
            length(widths) == length(plots))
  panels <- Map(add_panel_title, plots, titles)
  row <- ggpubr::ggarrange(plotlist = panels, ncol = length(panels),
                           widths = widths)
  add_panel_letters(row, letters, widths)
}

make_row_2c <- function(title_left, title_right, plot_left, plot_right,
                        letters, widths = c(1, 1)) {
  make_panel_row(list(title_left, title_right),
                 list(plot_left, plot_right), letters, widths)
}

make_row_3c <- function(title_left, title_middle, title_right,
                        plot_left, plot_middle, plot_right,
                        letters, widths = c(1, 1, 1)) {
  make_panel_row(list(title_left, title_middle, title_right),
                 list(plot_left, plot_middle, plot_right), letters, widths)
}
