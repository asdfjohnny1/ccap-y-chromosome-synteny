#!/usr/bin/env Rscript
# Figures of normalised pair density on Y, X and matched autosomal contigs.
# Usage: Rscript plot_y_expression.R <results_dir> <hybrid_scaffold> <moy_region>
#        <min_usable_bp> <shared_ratio>

suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5) stop("Five arguments are required; see the top of this script")
results <- args[1]
hybrid <- args[2]
moy_mid <- mean(as.numeric(strsplit(sub(".*:", "", args[3]), "-")[[1]])) / 1e6
min_usable <- as.numeric(args[4])
shared_ratio <- as.numeric(args[5])

d <- read.delim(file.path(results, "contig_summary.tsv"))
d <- d[d$usable_bp >= min_usable, ]
if (nrow(d) == 0) stop("No contigs with enough usable length")
d$class <- factor(d$class, levels = c("A", "X", "Y"),
                  labels = c("Autosomal\n(matched)", "X", "Y"))
class_cols <- setNames(c("#C8C8C8", "#56B4E9", "#E69F00"), levels(d$class))

# Zero densities are drawn on a "0" line below the smallest positive value
positive <- c(d$male_mean, d$female_mean)
positive <- positive[positive > 0]
zero_at <- if (length(positive)) min(positive) / 3 else 1e-3
top <- if (length(positive)) max(positive) else 1
on_axis <- function(v) ifelse(v > 0, v, zero_at)
density_label <- "Pairs per usable kb\nper million autosomal pairs"

long <- rbind(data.frame(d, sex = "Male", density = on_axis(d$male_mean)),
              data.frame(d, sex = "Female", density = on_axis(d$female_mean)))
long$sex <- factor(long$sex, levels = c("Male", "Female"))

style <- theme_bw(base_size = 12) +
  theme(axis.text = element_text(size = 11), strip.text = element_text(size = 11),
        legend.text = element_text(size = 11), panel.grid.minor = element_blank())

# "0" plus up to five ticks inside the range of the plotted values
density_axis <- function(values) {
  upper <- max(c(values, zero_at * 10))
  decades <- floor(log10(zero_at)):ceiling(log10(upper))
  inside <- function(t) t[t >= zero_at * 2 & t <= upper]
  ticks <- inside(10^decades)
  if (length(ticks) < 3) ticks <- inside(sort(c(10^decades, 3 * 10^decades)))
  if (length(ticks) > 5) ticks <- ticks[seq(1, length(ticks), by = ceiling(length(ticks) / 5))]
  list(breaks = c(zero_at, ticks),
       labels = c("0", vapply(ticks, format, "", scientific = FALSE, drop0trailing = TRUE)))
}

out <- file.path(results, "figures")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
save_plot <- function(name, plot, width, height) {
  ggsave(file.path(out, paste0(name, ".png")), plot, width = width, height = height, dpi = 300)
  ggsave(file.path(out, paste0(name, ".pdf")), plot, width = width, height = height)
}

all_axis <- density_axis(long$density)
set.seed(1)
by_class <- ggplot(long, aes(class, density)) +
  geom_jitter(aes(colour = class), width = 0.25, height = 0, size = 1.3, alpha = 0.7) +
  geom_boxplot(outlier.shape = NA, fill = NA, width = 0.55) +
  facet_wrap(~sex) +
  scale_y_log10(breaks = all_axis$breaks, labels = all_axis$labels) +
  scale_colour_manual(values = class_cols, guide = "none") +
  labs(x = NULL, y = density_label) + style
save_plot("density_by_class", by_class, 8, 4.8)

# Dashed line: equal density; dotted line: the shared-signal threshold
by_sex <- ggplot(d, aes(on_axis(male_mean), on_axis(female_mean), colour = class)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_abline(slope = 1, intercept = log10(shared_ratio), linetype = "dotted") +
  geom_point(size = 1.6, alpha = 0.8) +
  scale_x_log10(breaks = all_axis$breaks, labels = all_axis$labels) +
  scale_y_log10(breaks = all_axis$breaks, labels = all_axis$labels) +
  scale_colour_manual(values = class_cols, name = NULL) +
  coord_equal(xlim = c(zero_at, top), ylim = c(zero_at, top)) +
  labs(x = "Male density", y = "Female density") + style
save_plot("male_vs_female", by_sex, 6.2, 5)

# X and Y contigs by position; the dashed line marks MoY
along <- long[long$scaffold == hybrid & long$class %in% c("X", "Y"), ]
if (nrow(along) > 0) {
  along_axis <- density_axis(along$density)
  position <- ggplot(along, aes((start + end) / 2e6, density, colour = class)) +
    geom_vline(xintercept = moy_mid, linetype = "dashed") +
    geom_point(size = 1.6) +
    facet_wrap(~sex, ncol = 1) +
    scale_y_log10(breaks = along_axis$breaks, labels = along_axis$labels) +
    scale_colour_manual(values = class_cols, name = NULL) +
    labs(x = paste0("Position on ", hybrid, " (Mb)"), y = density_label) + style
  save_plot("hybrid_scaffold_positions", position, 10, 5.2)
}
