# m02_fig6_conceptual_section.R -- Fig. 6 of the merged Zion + Navajo model
# paper: schematic north-south section from the plateau north of Zion Canyon
# to the canyon, with the local and regional flow paths of the groundwater
# model and the conductivity flow paths (A and B) of the springs.
#
# Everything in this figure is schematic and hard-coded: layer surfaces, the
# water table, flow paths, spring positions on the canyon wall and label
# positions. No numbers are plotted from data. The spring groups come from
# two sources:
#   - local / regional: the groundwater model's particle tracking (merged
#     paper, section 5.5; supplied by the merged-paper session)
#   - path A / B: conductivity (PATH_A in 00_setup.R; table3_synthesis.csv)
# The age wording in the labels ("hundreds of years", "~1,000 to several
# thousand years") and the Navajo thickness range come from the merged-paper
# session and must match the final model results before submission.
#
# Not part of run_all.R. Writes only to paper/outputs/figures/merged/.
#
# Outputs
#   paper/outputs/figures/merged/fig6_merged_conceptual_section.png (600 dpi)
#   paper/outputs/figures/merged/fig6_merged_conceptual_section.pdf
#
# Run from the repository root:
#   Rscript paper/scripts/merged/m02_fig6_conceptual_section.R

source("paper/scripts/00_setup.R")
suppressPackageStartupMessages(library(patchwork))

FIG_M <- file.path(FIG, "merged")
dir.create(FIG_M, recursive = TRUE, showWarnings = FALSE)
MM <- 1 / 25.4            # inches per mm
PT <- 1 / ggplot2::.pt    # ggplot text size (mm) per point

# hard-coded label wording supplied by the merged-paper session (update when
# the model is recalibrated)
NAVAJO_THICK <- "~600 m thick at Zion"
AGE_LOCAL <- "hundreds of years"
AGE_REGIONAL <- "~700 to 2,900 years"


# ---- Schematic geometry -----------------------------------------------------
# x: schematic distance (km) from the northern plateau (left, north) to Zion
# Canyon (right, south). y: elevation (m), schematic. All hard-coded.

X_SCARP <- 11.0   # south edge of the plateau cover (Temple Cap / Carmel)
X_RIM <- 18.0     # canyon rim
X_FLOOR <- 18.5   # foot of the canyon wall
X_END <- 25.0
xs <- seq(0, X_END, by = 0.01)

nk <- function(x) 1300 + 100 * x / X_END       # Navajo-Kayenta contact
nav_top <- function(x) nk(x) + 610              # top of the Navajo
# land surface: plateau on cover, scarp, mesa of exposed Navajo, canyon wall,
# canyon floor
surf <- function(x) {
  case_when(
    x <= X_SCARP ~ 2300 - 10 * x,
    x <= X_SCARP + 0.6 ~ 2190 - (x - X_SCARP) / 0.6 * 220,
    x <= X_RIM ~ 1970 - 4 * (x - X_SCARP - 0.6),
    x <= X_FLOOR ~ 1940 - (x - X_RIM) / (X_FLOOR - X_RIM) * 600,
    TRUE ~ 1340
  )
}
# water table: near the top of the buried Navajo under the cover, falling
# under the mesa to the seepage face on the canyon wall
wt <- function(x) {
  approx(c(0, 8, 12, 15, 17, X_RIM + 0.05, X_FLOOR, X_END),
         c(1890, 1875, 1855, 1835, 1815, 1790, 1340, 1340), xout = x)$y
}
top <- surf(xs)

# Polygon between two curves (lo, hi), clipped at the land surface
band <- function(lo, hi, unit) {
  yl <- pmin(lo, top)
  yh <- pmin(hi, top)
  tibble(x = c(xs, rev(xs)), y = c(yl, rev(yh)), unit = unit)
}
YMIN <- 1180
layers <- bind_rows(
  band(rep(YMIN, length(xs)), nk(xs), "Kayenta"),
  band(nk(xs), pmin(wt(xs), nav_top(xs)), "Navajo, saturated"),
  band(pmin(wt(xs), nav_top(xs)), nav_top(xs), "Navajo, unsaturated"),
  band(nav_top(xs), rep(2400, length(xs)), "Cover")
)
UC <- c("Cover" = "#a8b4d0", "Navajo, unsaturated" = "#f6e3cf",
        "Navajo, saturated" = "#efc9a4", "Kayenta" = "#b5654d")


# ---- Springs on the canyon wall ---------------------------------------------
# Schematic, evenly spaced positions on the seepage face; not measured
# elevations (in the field all of these springs lie near the base of the
# Navajo). Regional springs are drawn lowest, local ones above.
# model: source in the model particle tracking (local, regional or both)
# chem:  conductivity flow path (A, B) or not sampled
springs <- tribble(
  ~name,             ~model,     ~chem,
  "Wylie",           "both",     "Not sampled",
  "Lower Grotto",    "regional", "Path B",
  "ZION-6",          "regional", "Not sampled",
  "The Grotto",      "both",     "Path B",
  "Weeping Rock",    "regional", "Path A",
  "Larry's Grotto",  "regional", "Path A",
  "ZION-11",         "local",    "Not sampled",
  "Refrigerator",    "local",    "Path B",
  "ZION-1",          "local",    "Not sampled",
  "Birch",           "local",    "Path B",
  "ZION-9",          "local",    "Not sampled"
) %>%
  mutate(y = 1388 + 38 * (row_number() - 1),   # all above the contact
         # x on the canyon wall at that height
         x = X_RIM + (1940 - y) / 600 * (X_FLOOR - X_RIM),
         lab_x = X_FLOOR + 0.9,
         lab = case_when(model == "both" ~ paste0(name, " (regional + local)"),
                         TRUE ~ paste0(name, " (", model, ")")),
         lab_col = case_when(model == "regional" ~ "#1f4e9a",
                             model == "local" ~ "#b5651d",
                             TRUE ~ "#4d4d4d"))
sp <- function(n) springs %>% filter(name == n)


# ---- Flow paths -------------------------------------------------------------

# Smooth path through control points with increasing x (monotone spline, so
# no overshoot), as a data frame for geom_path
mpath <- function(x, y, id, kind) {
  f <- splinefun(x, y, method = "monoH.FC")
  xx <- seq(min(x), max(x), length.out = 150)
  tibble(x = xx, y = f(xx), id = id, kind = kind)
}

# Regional: recharge through the cover on the plateau (and some on exposed
# Navajo), down to the lower Navajo, then south to the springs at the base
reg <- tibble(name = c("Wylie", "Lower Grotto", "ZION-6",
                       "The Grotto", "Weeping Rock", "Larry's Grotto"),
              x0 = c(1.2, 3.4, 5.6, 7.8, 10.0, 12.6))
regional <- map_dfr(seq_len(nrow(reg)), function(i) {
  x0 <- reg$x0[i]
  e <- sp(reg$name[i])
  deep <- nk(16) + 12 + 9 * (i - 1)   # stacked just above the contact
  mpath(c(x0, x0 + 0.5, x0 + 3.2, 16.5, e$x - 0.04),
        c(wt(x0) - 6, wt(x0) - 110, deep + 30, deep, e$y),
        paste0("r", i), "Regional flow path (model)")
})
regional$y <- pmax(regional$y, nk(regional$x) + 10)   # keep the paths above the contact
# Infiltration through the cover above the regional paths (short, dashed)
reg_recharge <- tibble(x = reg$x0[1:5], y = surf(reg$x0[1:5]) - 15,
                       xend = reg$x0[1:5], yend = wt(reg$x0[1:5]) + 12)

# Local: recharge on the mesa of exposed Navajo next to the canyon, through
# the unsaturated zone, short paths to the springs; thin branches to the two
# springs that also take regional water
loc <- tibble(name = c("ZION-9", "Birch", "ZION-1", "Refrigerator", "ZION-11",
                       "The Grotto", "Wylie"),
              x0 = c(13.6, 14.4, 15.2, 16.0, 16.8, 14.0, 15.6),
              lw = c(rep(0.6, 5), 0.35, 0.35))
local <- map_dfr(seq_len(nrow(loc)), function(i) {
  x0 <- loc$x0[i]
  e <- sp(loc$name[i])
  mpath(c(x0, x0 + 0.3, e$x - 0.45, e$x - 0.03),
        c(wt(x0) - 5, wt(x0) - 45, e$y + 12, e$y),
        paste0("l", i), "Local flow path (model)") %>%
    mutate(lw = loc$lw[i])
})
loc_recharge <- tibble(x = loc$x0[1:5], y = surf(loc$x0[1:5]) - 10,
                       xend = loc$x0[1:5], yend = wt(loc$x0[1:5]) + 12)

# Young water joining at the spring face (rim runoff, Echo Canyon drainage);
# not resolved by the model. Drawn just in front of the wall.
young <- map_dfr(c("Weeping Rock", "The Grotto"), function(n) {
  e <- sp(n)
  tibble(x = c(X_RIM + 0.08, X_RIM + 0.34, e$x + 0.06),
         y = c(1930, (1930 + e$y) / 2, e$y + 4), id = n,
         kind = "Young water at the spring face (not in model)")
})

FC <- c("Regional flow path (model)" = "#1f4e9a",
        "Local flow path (model)" = "#d9822b",
        "Young water at the spring face (not in model)" = "#3fa0d8")
FL <- c("Regional flow path (model)" = "solid",
        "Local flow path (model)" = "solid",
        "Young water at the spring face (not in model)" = "22")
CHEM <- c("Path A" = "#8040cc", "Path B" = "#208040", "Not sampled" = "white")

arr <- arrow(length = unit(0.11, "cm"), type = "closed")


# ---- Plot -------------------------------------------------------------------

lab <- function(x, y, label, col = "black", hjust = 0, size = 7,
                face = "plain", ...) {
  annotate("text", x = x, y = y, label = label, color = col, hjust = hjust,
           size = size * PT, family = "Arial", fontface = face,
           lineheight = 0.95, ...)
}

sec <- ggplot() +
  geom_polygon(data = layers, aes(x, y, group = unit), fill = UC[layers$unit],
               color = NA) +
  geom_line(data = tibble(x = xs, y = top), aes(x, y), color = "#333333",
            linewidth = 0.35) +
  # water table (saturated part of the Navajo only)
  geom_line(data = tibble(x = xs, y = wt(xs)) %>%
              filter(y < nav_top(x), x <= X_RIM + 0.05),
            aes(x, y), color = "#2060cc", linewidth = 0.35,
            linetype = "42") +
  geom_line(data = tibble(x = xs, y = nk(xs)) %>% filter(x <= X_FLOOR),
            aes(x, y), color = "#cc3030", linewidth = 0.5) +
  # river at the canyon floor
  annotate("rect", xmin = 23.9, xmax = 24.9, ymin = 1333, ymax = 1347,
           fill = "#3a8fa0") +
  # recharge (infiltration) arrows
  geom_segment(data = reg_recharge, aes(x, y, xend = xend, yend = yend),
               color = FC[1], linewidth = 0.35, linetype = "22", arrow = arr) +
  geom_segment(data = loc_recharge, aes(x, y, xend = xend, yend = yend),
               color = FC[2], linewidth = 0.35, linetype = "22", arrow = arr) +
  # flow paths
  geom_path(data = regional, aes(x, y, group = id, color = kind,
                                 linetype = kind),
            linewidth = 0.6, arrow = arr) +
  geom_path(data = local, aes(x, y, group = id, color = kind,
                              linetype = kind, linewidth = lw),
            arrow = arr) +
  geom_path(data = young, aes(x, y, group = id, color = kind,
                              linetype = kind),
            linewidth = 0.55, arrow = arr, lineend = "butt") +
  scale_linewidth_identity() +
  scale_color_manual(values = FC, name = NULL, breaks = names(FC)) +
  scale_linetype_manual(values = FL, name = NULL, breaks = names(FC)) +
  # springs: fill = conductivity flow path
  geom_segment(data = springs, aes(x = x + 0.08, y = y, xend = lab_x - 0.1,
                                   yend = y),
               color = "grey55", linewidth = 0.2) +
  geom_point(data = springs, aes(x, y, fill = chem), shape = 21, size = 1.7,
             stroke = 0.4) +
  scale_fill_manual(values = CHEM, name = "Spring chemistry (conductivity)",
                    breaks = names(CHEM)) +
  geom_text(data = springs, aes(lab_x, y, label = lab), hjust = 0,
            color = springs$lab_col, size = 6.5 * PT, family = "Arial") +
  # unit and region labels
  annotate("label", x = 0.3, y = 2215, hjust = 0,
           label = "Carmel and Temple Cap formations (cover)",
           size = 7 * PT, family = "Arial", linewidth = 0,
           fill = alpha("white", 0.75), label.padding = unit(0.08, "lines")) +
  annotate("label", x = 0.3, y = 1585, hjust = 0,
           label = paste0("Navajo Sandstone (aquifer, ", NAVAJO_THICK, ")"),
           size = 7 * PT, family = "Arial", fontface = "bold", linewidth = 0,
           fill = alpha("white", 0.75), label.padding = unit(0.08, "lines")) +
  lab(0.3, 1225, paste0("Kayenta Formation: leaky base (low-K layer in ",
                        "the model; model base no-flow)"),
      "white", size = 7) +
  annotate("label", x = 11.75, y = 1885, hjust = 0,
           label = "thick unsaturated zone", color = "grey30",
           size = 6.5 * PT, family = "Arial", fontface = "italic",
           linewidth = 0, fill = alpha("white", 0.8),
           label.padding = unit(0.06, "lines")) +
  lab(17.6, 1325, "Navajo–Kayenta contact", "#f2d0d0", hjust = 1,
      size = 6.5) +
  lab(24.95, 1322, "North Fork\nVirgin River", "white", hjust = 1,
      size = 6.5, vjust = 1) +
  annotate("label", x = 0.3, y = 1765, hjust = 0,
           label = paste0("REGIONAL: recharge mostly through the buried ",
                          "Navajo\nunder the plateau; ", AGE_REGIONAL),
           color = FC[1], size = 7 * PT, family = "Arial", linewidth = 0,
           fill = alpha("white", 0.8), label.padding = unit(0.1, "lines"),
           lineheight = 0.95) +
  annotate("label", x = 11.75, y = 2045, hjust = 0,
           label = paste0("LOCAL: recharge on exposed Navajo next\nto the ",
                          "canyon; ", AGE_LOCAL),
           color = "#b5651d", size = 7 * PT, family = "Arial", linewidth = 0,
           fill = alpha("white", 0.8), label.padding = unit(0.1, "lines"),
           lineheight = 0.95) +
  lab(18.75, 1905, "young water at the face\n(rim runoff, Echo Canyon\ndrainage)",
      FC[3], size = 6.5, vjust = 1) +
  lab(0.0, 2385, "N", size = 8, face = "bold") +
  lab(X_END, 2385, "S", size = 8, face = "bold", hjust = 1) +
  lab(5.5, 2385, "Plateau north of Zion Canyon", hjust = 0.5, size = 7) +
  lab(14.5, 2385, "Mesas next to the canyon", hjust = 0.5, size = 7) +
  lab(21.7, 2385, "Zion Canyon", hjust = 0.5, size = 7) +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, X_END), ylim = c(YMIN, 2410), clip = "off") +
  theme_classic(base_family = "Arial", base_size = 7.5) +
  theme(axis.line = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), axis.title = element_blank(),
        legend.position = "bottom", legend.box = "horizontal",
        legend.title = element_text(face = "bold", size = 7),
        legend.text = element_text(size = 7),
        legend.key.width = unit(0.7, "cm"),
        legend.key.height = unit(0.3, "cm"),
        legend.key.spacing.y = unit(0, "cm"),
        legend.margin = margin(0, 6, 0, 6),
        plot.margin = margin(4, 6, 2, 4)) +
  guides(color = guide_legend(order = 1, ncol = 1),
         linetype = guide_legend(order = 1, ncol = 1),
         fill = guide_legend(order = 2, ncol = 1))

note <- paste0("Schematic, not to scale; spring positions on the canyon wall ",
               "are schematic. Symbol fill: flow path from conductivity. ",
               "Name colour: source in the model particle tracking.")
fig <- sec + plot_annotation(
  caption = note,
  theme = theme(plot.caption = element_text(size = 6.5, color = "grey35",
                                            hjust = 0, family = "Arial")))

W <- 174 * MM
H <- 108 * MM
ggsave(file.path(FIG_M, "fig6_merged_conceptual_section.png"), fig, width = W,
       height = H, dpi = 600, bg = "white")
ggsave(file.path(FIG_M, "fig6_merged_conceptual_section.pdf"), fig, width = W,
       height = H, device = cairo_pdf, bg = "white")
message("written ", file.path(FIG_M, "fig6_merged_conceptual_section.png/.pdf"))
