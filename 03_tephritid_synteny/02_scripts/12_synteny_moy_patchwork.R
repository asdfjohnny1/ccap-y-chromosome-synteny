#!/usr/bin/env Rscript
# Synteny figure (A) combined with the MoY alignment panels (B). "side" puts B
# to the right with the EGII and Deschepper panels centred on the EGII and
# Deschepper genome bars; "stacked" puts B below A.
# Usage: Rscript 12_synteny_moy_patchwork.R <synteny .svg> <synteny .png> <MoY alignment dir> <output prefix> <side|stacked>
# Output: <output prefix>.pdf and .png
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(patchwork); library(grid); library(png)
})

script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "05_moy_alignment_data.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5 || !args[5] %in% c("side", "stacked")) {
  stop("Usage: Rscript 12_synteny_moy_patchwork.R <synteny.svg> <synteny.png> <MoY dir> <output prefix> <side|stacked>",
       call. = FALSE)
}
svg_file <- args[1]; png_file <- args[2]; moy_dir <- args[3]; out_prefix <- args[4]
layout <- args[5]
for (f in c(svg_file, png_file)) if (!file.exists(f)) stop("Missing input: ", f, call. = FALSE)

moy_w     <- 2.7   # MoY panel width, side layout (in)
moy_h     <- 2.5   # MoY block height, stacked layout (in)
panel_h   <- 0.56  # MoY panel height (in)
label_pt  <- 7.5
margin_in <- 0.2   # outer margin (in)
gap_in    <- 0.25  # space between A and B (in)
margin_pt <- margin_in * 72

# Genome bar centres in SVG units: each genome-name label baseline sits 0.35 em below the bar centre.
svg_txt   <- paste(readLines(svg_file, warn = FALSE), collapse = "\n")
vb        <- as.numeric(strsplit(sub('.*viewBox="([^"]+)".*', "\\1", svg_txt), " ")[[1]])
svg_w_in  <- as.numeric(sub('.*width="([0-9.]+)in".*', "\\1", svg_txt))
svg_h_in  <- as.numeric(sub('.*height="([0-9.]+)in".*', "\\1", svg_txt))
names_tab <- regmatches(svg_txt, gregexpr('<text[^>]*text-anchor="end"[^>]*>(Ccap|EGII|Deschepper)[^<]*</text>', svg_txt))[[1]]
if (length(names_tab) != 3) stop("Expected three genome-name labels in ", svg_file, call. = FALSE)
label_y <- as.numeric(sub('.* y="([0-9.]+)".*', "\\1", names_tab))
label_f <- as.numeric(sub('.*font-size="([0-9.]+)".*', "\\1", names_tab))
bar_in  <- ((label_y - 0.35 * label_f) - vb[2]) / vb[4] * svg_h_in
names(bar_in) <- c("Ccap", "EGII", "Deschepper")

paf <- load_moy_alignments(moy_dir)
id_lim <- range(paf$identity)
row_labels <- setNames(paf$row_label, as.character(paf$tname))

moy_theme <- theme_bw(base_size = 8) +
  theme(axis.text = element_text(size = label_pt, colour = "black"),
        axis.title = element_text(size = 8),
        legend.text = element_text(size = label_pt), legend.title = element_text(size = label_pt),
        legend.position = "bottom", legend.key.width = unit(0.35, "in"),
        legend.key.height = unit(0.1, "in"), legend.margin = margin(0, 0, 0, 0),
        strip.text = element_text(size = 8, face = "bold"),
        panel.grid.minor = element_blank(),
        plot.margin = margin(0, 4, 0, 0))

moy_panel <- function(genome_names, show_x) {
  d <- paf %>% filter(genome %in% genome_names) %>% mutate(tname = droplevels(tname))
  p <- ggplot(d, aes(x = qstart, xend = qend, y = tname, yend = tname,
                     colour = identity, linewidth = alen)) +
    geom_segment(alpha = 0.9) +
    geom_point(aes(x = qstart), size = 1.5, alpha = 0.7) +
    geom_point(aes(x = qend),   size = 1.5, alpha = 0.7) +
    scale_colour_gradient(low = "#DDDDDD", high = "#D55E00", name = "Identity (%)", limits = id_lim) +
    scale_linewidth_continuous(range = c(1, 3.5), limits = range(paf$alen), guide = "none") +
    scale_x_continuous(limits = c(0, max(paf$qlen)), breaks = seq(0, 12000, 4000),
                       labels = function(x) x / 1000) +
    scale_y_discrete(labels = row_labels) +
    facet_wrap(~ genome, ncol = 1, scales = "free_y") +
    labs(x = if (show_x) "MoY query position (kb)" else NULL, y = NULL) +
    moy_theme
  if (!show_x) {
    p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  }
  p
}
p_egii <- moy_panel(moy_genome_levels[1], FALSE)
p_desc <- moy_panel(moy_genome_levels[2], TRUE)

# Space around the panel of a ggplot (in): above, below and the y-label width on the left.
decor_in <- function(p) {
  g <- ggplotGrob(p + theme(legend.position = "none"))
  i <- g$layout$t[grepl("^panel", g$layout$name)]
  j <- g$layout$l[grepl("^panel", g$layout$name)]
  h <- function(x, idx) if (length(idx)) sum(convertUnit(x[idx], "in", valueOnly = TRUE)) else 0
  c(above = h(g$heights, seq_len(i - 1)), below = h(g$heights, seq(i + 1, length(g$heights))),
    left = h(g$widths, seq_len(j - 1)), right = h(g$widths, seq(j + 1, length(g$widths))))
}
d_egii <- decor_in(p_egii); d_desc <- decor_in(p_desc)
moy_left <- max(d_egii["left"], d_desc["left"])

img <- readPNG(png_file)
panel_tag <- function(label, x, vjust = 1) {
  textGrob(label, x = x, y = unit(1, "npc"), hjust = 0, vjust = vjust,
           gp = gpar(fontsize = 9, fontface = "bold"))
}
left <- wrap_elements(full = grobTree(
  rasterGrob(img, width = unit(1, "npc"), height = unit(1, "npc")),
  panel_tag("A)", unit(0, "in"))))
tag_b <- ggplot() + theme_void() + coord_cartesian(clip = "off") +
  annotation_custom(panel_tag("B)", unit(-moy_left, "in")))

if (layout == "side") {
  # Cell heights place each panel centre on its genome bar.
  total_h <- svg_h_in
  top_h   <- bar_in["EGII"] - panel_h / 2 - d_egii["above"]
  gap_h   <- (bar_in["Deschepper"] - bar_in["EGII"]) - panel_h - d_egii["below"] - d_desc["above"]
  cell_egii <- panel_h + d_egii["above"] + d_egii["below"]
  cell_desc <- panel_h + d_desc["above"] + d_desc["below"]
  bottom_h  <- total_h - top_h - cell_egii - gap_h - cell_desc
  if (min(top_h, gap_h, bottom_h) < 0) {
    stop("MoY panels do not fit between the genome bars; reduce panel_h.", call. = FALSE)
  }

  design <- "
  ASB
  ASC
  ASD
  ASE
  ASF
  "
  fig <- wrap_plots(A = left, S = plot_spacer(), B = tag_b, C = p_egii, D = plot_spacer(),
                    E = p_desc, F = guide_area(), design = design, guides = "collect") +
    plot_layout(widths = unit(c(svg_w_in, gap_in, moy_w), "in"),
                heights = unit(c(top_h, panel_h, gap_h, panel_h, bottom_h), "in")) +
    plot_annotation(theme = theme(plot.margin = margin(margin_pt, margin_pt, margin_pt, margin_pt))) &
    theme(legend.position = "bottom", plot.margin = margin(0, 0, 0, 0))

  fig_w <- svg_w_in + gap_in + moy_left + moy_w + 2 * margin_in
  total_h <- total_h + 2 * margin_in
} else {
  p_moy <- moy_panel(moy_genome_levels, TRUE) +
    labs(tag = "B)") +
    theme(plot.tag = element_text(size = 9, face = "bold", hjust = 0, vjust = 1),
          plot.tag.position = c(0, 1), plot.margin = margin(0, 4, 0, 0))
  fig <- (left / plot_spacer() / p_moy) +
    plot_layout(heights = unit.c(unit(svg_h_in, "in"), unit(gap_in, "in"), unit(1, "null"))) +
    plot_annotation(theme = theme(plot.margin = margin(margin_pt, margin_pt, margin_pt, margin_pt)))
  fig_w <- svg_w_in + 2 * margin_in
  total_h <- svg_h_in + gap_in + moy_h + 2 * margin_in
}

ggsave(paste0(out_prefix, ".pdf"), fig, width = fig_w, height = total_h)
ggsave(paste0(out_prefix, ".png"), fig, width = fig_w, height = total_h, dpi = 300)
cat("[OK] Combined figure saved to", out_prefix, "(.pdf, .png)\n")
