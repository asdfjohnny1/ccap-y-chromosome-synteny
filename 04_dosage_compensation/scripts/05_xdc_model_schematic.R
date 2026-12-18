# 05_xdc_model_schematic.R
#
# Tile schematic of predicted X-linked vs autosomal expression under three X
# dosage compensation models, for WT and sex-converted animals.
# Predicted expression = X copies x boost; autosomes are always 2 copies.
# No input data. Run from the repository root.
# Output: 04_dosage_compensation/results/xdc_model_schematic.{png,pdf,svg}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

OI <- c(autosome = "#009E73", sky = "#56B4E9", vermillion = "#D55E00")
TILE_FILL <- c(equal = OI[["autosome"]], lower = OI[["sky"]], higher = OI[["vermillion"]])

pt <- function(size_pt) size_pt / .pt

MODELS <- c("Incomplete compensation", "Complete, set by X count", "Complete, set by sex")
ANIMALS <- tribble(
  ~animal,       ~karyotype, ~phenotype, ~group,
  "XX female",   "XX",       "Female",   "WT",
  "XY male",     "XY",       "Male",     "WT",
  "XX male",     "XX",       "Male",     "Sex conversion",
  "XY female",   "XY",       "Female",   "Sex conversion"
)

# Predictions: copies x boost per model and animal
tiles <- expand_grid(model = MODELS, animal = ANIMALS$animal) %>%
  left_join(ANIMALS, by = "animal") %>%
  mutate(
    x_copies = if_else(karyotype == "XX", 2, 1),
    boost = case_when(
      model == MODELS[1] ~ 1,
      model == MODELS[2] ~ if_else(x_copies == 1, 2, 1),
      model == MODELS[3] ~ if_else(phenotype == "Male", 2, 1)
    ),
    x_expr  = x_copies * boost,
    outcome = case_when(x_expr < 2 ~ "lower", x_expr > 2 ~ "higher", TRUE ~ "equal"),
    notation = paste(
      karyotype %>% sub("XY", "X", .),
      case_when(x_expr < 2 ~ "<", x_expr > 2 ~ ">", TRUE ~ "="),
      "AA"
    )
  )

# Layout (inches, y measured from the top)
W <- 9; H <- 4.1
LABEL_W <- 2.5; TILE_W <- 1.2; TILE_H <- 0.8; GAP <- 0.08; GROUP_GAP <- 0.3
TOP <- 1.05

tiles <- tiles %>%
  mutate(
    col = match(animal, ANIMALS$animal),
    row = match(model, MODELS),
    xl  = LABEL_W + (col - 1) * (TILE_W + GAP) + (col > 2) * (GROUP_GAP - GAP),
    xr  = xl + TILE_W,
    yt  = TOP + (row - 1) * (TILE_H + GAP),
    yb  = yt + TILE_H
  )

group_head <- tiles %>%
  group_by(group) %>%
  summarise(xmin = min(xl), xmax = max(xr), .groups = "drop") %>%
  mutate(xc = (xmin + xmax) / 2)

animal_head <- tiles %>% distinct(animal, xl, xr) %>% mutate(xc = (xl + xr) / 2)
row_head <- tiles %>% distinct(model, yt, yb) %>% mutate(yc = (yt + yb) / 2)
y_bottom <- max(tiles$yb)

p <- ggplot() +
  geom_rect(data = tiles,
            aes(xmin = xl, xmax = xr, ymin = yt, ymax = yb, fill = outcome)) +
  scale_fill_manual(values = TILE_FILL, guide = "none") +
  geom_text(data = tiles, aes(x = (xl + xr) / 2, y = (yt + yb) / 2 - 0.12, label = outcome),
            size = pt(12), fontface = "bold") +
  geom_text(data = tiles, aes(x = (xl + xr) / 2, y = (yt + yb) / 2 + 0.17, label = notation),
            size = pt(11)) +
  geom_segment(data = group_head, aes(x = xmin, xend = xmax, y = 0.52, yend = 0.52),
               linewidth = 0.6) +
  geom_text(data = group_head, aes(x = xc, y = 0.3, label = group),
            size = pt(13), fontface = "bold") +
  geom_text(data = animal_head, aes(x = xc, y = 0.8, label = animal), size = pt(11)) +
  geom_text(data = row_head, aes(x = LABEL_W - 0.15, y = yc, label = model),
            size = pt(12), hjust = 1) +
  annotate("text", x = LABEL_W, y = y_bottom + 0.3, hjust = 0, size = pt(11),
           label = "Tiles: predicted X-linked expression compared with autosomes (AA = two autosomal copies)") +
  scale_x_continuous(limits = c(0, W), expand = c(0, 0)) +
  scale_y_reverse(limits = c(H, 0), expand = c(0, 0)) +
  coord_fixed() +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(0, 0, 0, 0))

dir.create("04_dosage_compensation/results", showWarnings = FALSE)
ggsave("04_dosage_compensation/results/xdc_model_schematic.png", p, width = W, height = H, dpi = 250,
       device = ragg::agg_png)
ggsave("04_dosage_compensation/results/xdc_model_schematic.pdf", p, width = W, height = H,
       device = cairo_pdf)
ggsave("04_dosage_compensation/results/xdc_model_schematic.svg", p, width = W, height = H,
       device = svglite::svglite)
