## plotting_helpers.R -------------------------------------------------------
## Shared plotting helpers for the CHH methylation and transcriptome analyses.
##
## Usage, near the top of each notebook:
##   source("R/plotting_helpers.R")
##   ggplot2::theme_set(theme_pub())
##
## Sizing: ggplot text is in points, an absolute unit. theme_pub() is set for
## the printed size, so plots must be exported at their final width (mm) with
## save_pub(); do not judge type size from the RStudio Plots pane.
##
## Colours follow one system across all notebooks and figures:
##   - red / blue mean direction only (hypermethylated or up / hypomethylated or down);
##   - groups: control grey, sibling amber, patient purple.
## --------------------------------------------------------------------------

suppressPackageStartupMessages(library(ggplot2))

## --- 1. Theme -------------------------------------------------------------
## 7 pt text (6 pt tick labels), 0.3 pt lines: the type and line weights of the
## manuscript figures (85 mm single, 170 mm double column).

theme_pub <- function(base_size = 7, base_family = "sans") {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      axis.line        = ggplot2::element_line(linewidth = 0.3, colour = "black"),
      axis.ticks       = ggplot2::element_line(linewidth = 0.3, colour = "black"),
      axis.ticks.length = grid::unit(1, "mm"),
      axis.text        = ggplot2::element_text(size = base_size - 1, colour = "black"),
      axis.title       = ggplot2::element_text(size = base_size),
      plot.title       = ggplot2::element_text(size = base_size, face = "bold", hjust = 0),
      plot.subtitle    = ggplot2::element_text(size = base_size - 1, colour = "grey30", hjust = 0),
      legend.text      = ggplot2::element_text(size = base_size - 1),
      legend.title     = ggplot2::element_text(size = base_size - 1),
      legend.key.size  = grid::unit(2.5, "mm"),
      strip.background = ggplot2::element_blank(),
      strip.text       = ggplot2::element_text(size = base_size - 0.5, face = "bold"),
      plot.margin      = ggplot2::margin(3, 3, 3, 3)
    )
}

## --- 2. Colour system -----------------------------------------------------
## Both label variants are included because the DMA notebooks use the raw
## phenotype labels and the clocks notebook uses short ones; unused names in a
## named vector are ignored.

group_colors <- c(
  control           = "#7F7F7F",   # unrelated control: grey
  `healthy sibling` = "#E08E0B",   # sibling: amber (DMA notebook label)
  sibling           = "#E08E0B",   #                (clocks notebook label)
  patient           = "#6A3D9A"    # patient: purple
)

direction_cols <- c(Hyper = "#B2182B", Hypo = "#2166AC", No = "grey85")

## --- 3. Export ------------------------------------------------------------
## Vector PDF plus a 600 dpi raster (PNG via ragg if available, else TIFF).
## Sizes are in mm at the final printed size.

save_pub <- function(plot, file, width = 170, height = 120, units = "mm",
                     dpi = 600, raster = c("png", "tiff", "none")) {
  raster <- match.arg(raster)
  ggplot2::ggsave(file, plot, width = width, height = height,
                  units = units, device = grDevices::cairo_pdf)
  if (raster != "none") {
    rfile <- sub("\\.pdf$", paste0(".", raster), file)
    if (raster == "png" && requireNamespace("ragg", quietly = TRUE)) {
      ggplot2::ggsave(rfile, plot, width = width, height = height,
                      units = units, dpi = dpi, device = ragg::agg_png)
    } else {
      ggplot2::ggsave(rfile, plot, width = width, height = height,
                      units = units, dpi = dpi, device = "tiff",
                      compression = "lzw", type = "cairo")
    }
  }
  invisible(file)
}

## --- 4. Volcano labels ----------------------------------------------------
## The n_each most significant genes in EACH direction (one label per gene),
## so hyper/up and hypo/down hits are labelled equally.

pick_labels <- function(d, dir_col, p_col, gene_col, n_each = 6, up = "Hyper", down = "Hypo") {
  d <- d[!is.na(d[[gene_col]]) & d[[gene_col]] != "" & d[[dir_col]] %in% c(up, down), , drop = FALSE]
  d <- d[order(d[[p_col]]), , drop = FALSE]
  d <- d[!duplicated(d[[gene_col]]), , drop = FALSE]
  rbind(utils::head(d[d[[dir_col]] == up, , drop = FALSE], n_each),
        utils::head(d[d[[dir_col]] == down, , drop = FALSE], n_each))
}

## --- 5. QQ plot -----------------------------------------------------------

qq_pub <- function(pvals, lambda = NULL, title = "", point_col = "grey20", base_size = 7) {
  obs <- sort(-log10(pvals))
  exp <- sort(-log10(stats::ppoints(length(pvals))))
  d <- data.frame(expected = exp, observed = obs)
  ttl <- if (!is.null(lambda)) paste0(title, " (\u03bb = ", round(lambda, 2), ")") else title
  ggplot2::ggplot(d, ggplot2::aes(expected, observed)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = "grey50", linewidth = 0.3) +
    ggplot2::geom_point(colour = point_col, size = 0.4, alpha = 0.6) +
    ggplot2::labs(x = expression(Expected~-log[10](P)),
                  y = expression(Observed~-log[10](P)), title = ttl) +
    theme_pub(base_size)
}

## --- end ------------------------------------------------------------------
