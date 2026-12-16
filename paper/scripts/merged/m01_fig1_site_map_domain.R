# m01_fig1_site_map_domain.R -- Fig. 1 of the merged Zion + Navajo model
# paper: (a) the groundwater model domain in its regional setting and (b) the
# Zion Canyon springs and wells.
#
# Not part of run_all.R. It reads outputs of the main pipeline (00-21) and the
# model outline exported by the merged-paper work; it writes nothing outside
# paper/outputs/figures/merged/. The figures of the Zion age paper (09, 12)
# are left unchanged.
#
# Inputs (all read-only)
#   model outline   navajo_gw_model/paper/navajo_model_domain.gpkg (scripts/export_domain.py)
#                   navajo_model_domain.gpkg, layer model_domain (EPSG:26912)
#   regional layers DATA/navajo_model_inputs/navajo_model_layers.gpkg
#                   (Glen Canyon Group outcrop, Navajo absent where older rocks
#                   crop out, Hurricane and Sevier faults, Zion NP boundary)
#   head targets    the model's own targets, same gpkg as the outline
#                   (layers head_targets_wells, head_targets_springs)
#   streams         DATA/external/nhdplus_flowlines.gpkg
#   gage basin      DATA/external/gage_09405500_basin.gpkg and
#                   nwis_gage_09405500.csv
#   Zion geology    NPS GRI geodatabase (as in 09)
#   sites           paper/data/sites.csv (sampled sites) and
#                   DATA/navajo_model_inputs/spring_heads.csv (ZION-n emergence
#                   points)
#
# Outputs
#   paper/outputs/figures/merged/fig1_merged_site_map_domain.png (600 dpi)
#   paper/outputs/figures/merged/fig1_merged_site_map_domain.pdf
#
# Run from the repository root:
#   Rscript paper/scripts/merged/m01_fig1_site_map_domain.R

source("paper/scripts/00_setup.R")
suppressPackageStartupMessages({
  library(sf)
  library(patchwork)
})
sf_use_s2(FALSE)

FIG_M <- file.path(FIG, "merged")
dir.create(FIG_M, recursive = TRUE, showWarnings = FALSE)
MODEL_IN <- file.path(DATA, "navajo_model_inputs")
LAYERS <- file.path(MODEL_IN, "navajo_model_layers.gpkg")
# Model outline and head targets, written by navajo_gw_model/scripts/export_domain.py.
# Set NAVAJO_REPO if that repository is not beside this one.
NAVAJO_REPO <- Sys.getenv("NAVAJO_REPO", "../navajo_gw_model")
DOMAIN_GPKG <- file.path(NAVAJO_REPO, "paper", "navajo_model_domain.gpkg")
stopifnot(file.exists(DOMAIN_GPKG))

MM <- 1 / 25.4            # inches per mm
PT <- 1 / ggplot2::.pt    # ggplot text size (mm) per point
NORTH_EDGE <- 37.80       # north edge of the model (no-flow), degrees N


# ---- Regional layers (panel a) ----------------------------------------------

# Read one layer and project it to UTM zone 12N
rd <- function(path, layer = NULL) {
  x <- if (is.null(layer)) st_read(path, quiet = TRUE) else
    st_read(path, layer, quiet = TRUE)
  x %>% st_make_valid() %>% st_transform(UTM)
}

domain <- rd(DOMAIN_GPKG, "model_domain") %>% summarise()
outcrop <- rd(LAYERS, "navajo_outcrop_glen_canyon")
absent <- rd(LAYERS, "navajo_absent_older_rocks")
hurricane <- rd(LAYERS, "hurricane_fault")
sevier <- rd(LAYERS, "sevier_fault")
park <- rd(LAYERS, "zion_np_boundary")

# Within the model outline: Navajo exposed (Glen Canyon Group outcrop), absent
# (older rocks at the surface) and buried (everything else)
exposed_in <- st_intersection(outcrop, domain) %>% summarise()
absent_in <- st_intersection(absent, domain) %>% summarise()
buried_in <- st_difference(domain, st_union(exposed_in, absent_in))
navajo_cover <- bind_rows(
  exposed_in %>% mutate(cls = "Navajo exposed (Glen Canyon Group outcrop)"),
  buried_in %>% mutate(cls = "Navajo buried by younger rocks"),
  absent_in %>% mutate(cls = "Navajo eroded (older rocks at surface)")
) %>% select(cls)

# Streams: main stems only, and the gage 09405500 basin and gage
flow <- rd(file.path(EXT, "nhdplus_flowlines.gpkg")) %>%
  filter(gnis_name %in% c("North Fork Virgin River", "East Fork Virgin River",
                          "Virgin River"))
basin <- rd(file.path(EXT, "gage_09405500_basin.gpkg"))
gage <- read_csv(file.path(EXT, "nwis_gage_09405500.csv"),
                 show_col_types = FALSE) %>%
  st_as_sf(coords = c("dec_long_va", "dec_lat_va"), crs = 4269) %>%
  st_transform(UTM)

# Head targets used by the model (exported by the merged-paper session):
# wells and spring-emergence heads
wells <- rd(DOMAIN_GPKG, "head_targets_wells")
spring_targets <- rd(DOMAIN_GPKG, "head_targets_springs")
message(nrow(wells), " well and ", nrow(spring_targets),
        " spring head targets; outside the outline: ",
        sum(!st_within(wells, domain, sparse = FALSE)), " wells, ",
        sum(!st_within(spring_targets, domain, sparse = FALSE)), " springs")

# Sampled sites (as in AM Fig. 1); Taylor Creek Well is outside Zion Canyon
sites <- site_locations() %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326) %>%
  st_transform(UTM) %>%
  mutate(kolob = Location == KOLOB)
tcw <- sites %>% filter(kolob)


# ---- Panel a: regional setting ----------------------------------------------

bb_a <- st_bbox(st_buffer(domain, 3000))
xy <- function(x) st_coordinates(x)[1, ]
# hard-coded label anchor points (lon, lat) chosen by eye
lab_ll <- tribble(
  ~lab,                          ~lon,     ~lat,   ~ang, ~col,
  "Hurricane fault",             -113.20,  37.66,  62,   "#7a1f1f",
  "Sevier–Toroweap fault",       -112.57,  37.47,  62,   "#7a1f1f",
  "North Fork\nVirgin River",    -112.86,  37.53,  0,    "#2a6f8a",
  "East Fork\nVirgin River",     -112.84,  37.11,  0,    "#2a6f8a"
) %>%
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) %>%
  st_transform(UTM) %>%
  mutate(x = st_coordinates(.)[, 1], y = st_coordinates(.)[, 2])
north_y <- st_coordinates(st_transform(
  st_sfc(st_point(c(-112.85, NORTH_EDGE)), crs = 4326), UTM))[2]

CC <- c("Navajo exposed (Glen Canyon Group outcrop)" = "#efc9a4",
        "Navajo buried by younger rocks" = "#c9d3dd",
        "Navajo eroded (older rocks at surface)" = "#e4e4e4")
LC <- c("Model domain" = "black", "Fault" = "#7a1f1f",
        "Gage basin (USGS 09405500)" = "#2060cc",
        "Zion National Park" = "#208040", "Stream" = "#3a8fa0")
LT <- c("Model domain" = "solid", "Fault" = "solid",
        "Gage basin (USGS 09405500)" = "dashed",
        "Zion National Park" = "solid", "Stream" = "solid")
legend_df <- tibble(what = rep(names(LC), each = 2), x = 0, y = 0)

theme_map <- theme_minimal(base_family = "Arial", base_size = 8) +
  theme(panel.grid = element_line(color = "grey90", linewidth = 0.2),
        axis.title = element_blank(), axis.text = element_text(size = 8),
        plot.title = element_text(size = 9, face = "bold"),
        legend.key.size = unit(0.32, "cm"),
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 8, face = "bold"))

pA <- ggplot() +
  geom_sf(data = navajo_cover, aes(fill = cls), color = NA) +
  geom_sf(data = basin, aes(color = "Gage basin (USGS 09405500)",
                            linetype = "Gage basin (USGS 09405500)"),
          fill = NA, linewidth = 0.45, show.legend = FALSE) +
  geom_sf(data = park, aes(color = "Zion National Park",
                           linetype = "Zion National Park"),
          fill = NA, linewidth = 0.45, show.legend = FALSE) +
  geom_sf(data = flow, aes(color = "Stream", linetype = "Stream"),
          linewidth = 0.4, show.legend = FALSE) +
  geom_sf(data = bind_rows(hurricane, sevier),
          aes(color = "Fault", linetype = "Fault"), linewidth = 0.55,
          show.legend = FALSE) +
  geom_sf(data = domain, aes(color = "Model domain", linetype = "Model domain"),
          fill = NA, linewidth = 0.7, show.legend = FALSE) +
  geom_path(data = legend_df, aes(x, y, color = what, linetype = what,
                                  group = what), linewidth = 0.6) +
  geom_sf(data = wells, aes(shape = "Head target (well)"), fill = "#ffd84d",
          color = "black", size = 1.1, stroke = 0.3) +
  geom_sf(data = spring_targets,
          aes(shape = "Head target (spring emergence)"), fill = "#ffd84d",
          color = "black", size = 1.0, stroke = 0.3) +
  geom_sf(data = gage, aes(shape = "Gage 09405500"), fill = "white",
          color = "black", size = 1.6) +
  geom_sf(data = tcw, aes(shape = "Taylor Creek Well"), fill = "#cc3030",
          color = "black", size = 1.6, stroke = 0.4) +
  annotate("text", x = xy(tcw)[1] + 2500, y = xy(tcw)[2] - 300,
           label = "Taylor Creek Well", hjust = 0, size = 8 * PT,
           family = "Arial", lineheight = 0.9) +
  geom_text(data = lab_ll, aes(x, y, label = lab, angle = ang),
            color = lab_ll$col, size = 8 * PT, family = "Arial",
            fontface = "italic", lineheight = 0.9) +
  annotate("label", x = mean(bb_a[c(1, 3)]), y = north_y, vjust = 0.5,
           label = "north edge 37.80° N: no-flow", size = 8 * PT,
           family = "Arial", linewidth = 0, fill = alpha("white", 0.85),
           label.padding = unit(0.06, "lines")) +
  scale_fill_manual(values = CC, name = "Explanation\nNavajo Sandstone in the model",
                    breaks = names(CC)) +
  scale_color_manual(values = LC, name = NULL, breaks = names(LC)) +
  scale_linetype_manual(values = LT, name = NULL, breaks = names(LC)) +
  scale_shape_manual(values = c("Head target (well)" = 21,
                                "Head target (spring emergence)" = 25,
                                "Gage 09405500" = 24,
                                "Taylor Creek Well" = 23), name = NULL) +
  coord_sf(crs = UTM, xlim = bb_a[c(1, 3)], ylim = bb_a[c(2, 4)],
           expand = FALSE, datum = 4326) +
  scale_x_continuous(breaks = seq(-113.3, -112.3, 0.3)) +
  ggspatial::annotation_scale(location = "br", width_hint = 0.25,
                              text_family = "Arial", text_cex = 8 / 12,
                              height = unit(0.1, "cm")) +
  ggspatial::annotation_north_arrow(
    location = "tr", height = unit(0.6, "cm"), width = unit(0.42, "cm"),
    pad_y = unit(0.45, "cm"),
    style = ggspatial::north_arrow_orienteering(text_family = "Arial",
                                                text_size = 8)) +
  theme_map +
  guides(fill = guide_legend(ncol = 1, order = 1),
         color = guide_legend(ncol = 2, order = 2),
         linetype = guide_legend(ncol = 2, order = 2),
         shape = guide_legend(ncol = 2, order = 3)) +
  labs(title = "a  Model domain")

# Inset: location in North America (country scale, as Hydrogeology Journal asks), with Utah and the model outline.
# Countries: Natural Earth 1:110m, bundled with rnaturalearth (public domain); Utah: basemap_states.gpkg.
st_us <- st_read(file.path(EXT, "basemap_states.gpkg"), quiet = TRUE) %>%
  st_transform(5070)
ut <- st_us %>% filter(STUSPS == "UT")
na <- rnaturalearth::ne_countries(scale = 110, returnclass = "sf",
                                  country = c("United States of America", "Canada", "Mexico")) %>%
  st_transform(5070)
in_bb <- c(-2450000, -150000, 2350000, 3350000)   # conterminous USA with southern Canada and northern Mexico (EPSG:5070)
in_lab <- tibble::tribble(
  ~lab,             ~x,       ~y,      ~face,
  "CAN",           -300000,  3080000, "plain",
  "USA",            700000,  1400000, "plain",
  "MEX",          -150000,   130000,  "plain",
  "Utah",          -930000,  2020000, "bold")
inset <- ggplot() +
  geom_sf(data = na, aes(fill = name == "United States of America"), color = "grey45", linewidth = 0.2,
          show.legend = FALSE) +
  scale_fill_manual(values = c(`TRUE` = "#f3f0ea", `FALSE` = "white")) +
  geom_sf(data = ut, fill = "#e8d4b8", color = "grey30", linewidth = 0.2) +
  geom_sf(data = st_transform(domain, 5070), fill = "#cc3030", color = NA) +
  geom_sf(data = st_as_sfc(st_bbox(st_buffer(st_transform(domain, 5070), 60000))), fill = NA,
          color = "#cc3030", linewidth = 0.35) +
  geom_text(data = in_lab, aes(x, y, label = lab, fontface = face), size = 8 * PT, hjust = c(0.5, 0.5, 0.5, 0),
            family = "Arial", color = "grey20") +
  coord_sf(crs = 5070, xlim = in_bb[c(1, 3)], ylim = in_bb[c(2, 4)], datum = NA, expand = FALSE) +
  theme_void() +
  theme(panel.background = element_rect(fill = "#eef4f8", color = "grey30",
                                        linewidth = 0.3))
pA_map <- pA
pA <- pA + theme(legend.position = "none") + inset_element(inset, left = 0.0, bottom = 0.0, right = 0.32,
                         top = 0.25, align_to = "panel")


# ---- Panel b: Zion Canyon ---------------------------------------------------

gdb <- raw_path("geology/zion_geology_gdb_pro/zion_geology.gdb")
geo <- st_read(gdb, "zionglg", quiet = TRUE) %>% st_make_valid() %>%
  st_transform(UTM)
flt <- st_read(gdb, "zionflt", quiet = TRUE) %>% st_transform(UTM)

# hard-coded GRI map-unit symbols per formation group (same as 09)
CARMEL     <- c("Jc", "Jcw", "Jcp", "Jcx", "Jcc", "Jccu", "Jccl")
TEMPLE_CAP <- c("Jt", "Jtw", "Jts")
NAVAJO     <- c("Jn", "Jnw", "Jnp", "Jnb", "Jnl")
KAYENTA    <- c("Jk", "Jkt", "Jku", "Jks")
GC <- c("Carmel and Temple Cap fms." = "#a8b4d0",
        "Navajo Sandstone" = "#efc9a4", "Kayenta Formation" = "#b5654d",
        "Quaternary deposits" = "#e8e3c9", "Other units" = "#d9d9d9")
geo_g <- geo %>%
  mutate(group = case_when(
    GLG_SYM %in% c(CARMEL, TEMPLE_CAP) ~ "Carmel and Temple Cap fms.",
    GLG_SYM %in% NAVAJO ~ "Navajo Sandstone",
    GLG_SYM %in% KAYENTA ~ "Kayenta Formation",
    str_detect(GLG_SYM, "^Q") & !str_detect(GLG_SYM, "^Qb") ~
      "Quaternary deposits",
    TRUE ~ "Other units"),
    group = factor(group, levels = names(GC))) %>%
  group_by(group) %>%
  summarise(.groups = "drop")
navajo <- geo_g %>% filter(group == "Navajo Sandstone")
kay <- geo_g %>% filter(group == "Kayenta Formation")
nk_contact <- st_intersection(st_boundary(navajo), st_boundary(kay)) %>%
  st_collection_extract("LINESTRING")

# Sampled sites in Zion Canyon: symbol by flow path from conductivity;
# Echo Canyon Spring is perched
zc <- sites %>%
  filter(!kolob) %>%
  mutate(kind = case_when(
    Location == "Echo Canyon Spring" ~ "Sampled, perched",
    Location %in% PATH_A ~ "Sampled, path A",
    TRUE ~ "Sampled, path B"))

# Unsampled emergence points used by the model (ZION-n ids). ZION-2, -4, -5,
# -12 to -14 and -15 (Refrigerator Spring) are sampled sites already shown above.
# ZION-3 is the Temple of Sinawava spring (2026-12-11; it had been taken for
# Refrigerator Spring) and ZION-9 is Watercress Spring.
emerg <- read_csv(file.path(MODEL_IN, "spring_heads.csv"),
                  show_col_types = FALSE) %>%
  filter(monitoring_location_id %in%
           c("ZION-1", "ZION-3", "ZION-6", "ZION-7", "ZION-8", "ZION-9",
             "ZION-10", "ZION-11")) %>%
  mutate(Location = recode(monitoring_location_id,
                           "ZION-3" = "Temple of Sinawava",
                           "ZION-7" = "Wylie Springs",
                           "ZION-9" = "Watercress Spring",
                           "ZION-10" = "Big Spring",
                           "ZION-11" = "Emerald Pools spring"),
         kind = "Emergence point, not sampled\nfor tritium or carbon-14") %>%
  select(Location, kind, longitude, latitude) %>%
  st_as_sf(coords = c("longitude", "latitude"), crs = 4326) %>%
  st_transform(UTM)

pts_b <- bind_rows(zc %>% select(Location, kind), emerg) %>%
  mutate(Location = recode(str_remove(Location, " Sandtrap"),
                           "The Grotto" = "Upper Grotto"),
         x = st_coordinates(.)[, 1], y = st_coordinates(.)[, 2])
bb_b <- st_bbox(st_buffer(pts_b, 900))
# widen panel b to the same aspect ratio as panel a, so the panels line up
asp_a <- (bb_a[4] - bb_a[2]) / (bb_a[3] - bb_a[1])
half_w <- (bb_b[4] - bb_b[2]) / asp_a / 2
bb_b[c(1, 3)] <- mean(bb_b[c(1, 3)]) + c(-1, 1) * max(half_w, (bb_b[3] - bb_b[1]) / 2)
flow_b <- rd(file.path(EXT, "nhdplus_flowlines.gpkg")) %>%
  st_crop(bb_b + c(-2000, -2000, 2000, 2000))

KC <- c("Sampled, path A" = "#8040cc", "Sampled, path B" = "#208040",
        "Sampled, perched" = "#2060cc",
        "Emergence point, not sampled\nfor tritium or carbon-14" = "white")
KS <- c("Sampled, path A" = 21, "Sampled, path B" = 21,
        "Sampled, perched" = 22, "Emergence point, not sampled\nfor tritium or carbon-14" = 21)

pB <- ggplot() +
  geom_sf(data = geo_g, aes(fill = group), color = NA) +
  scale_fill_manual(values = GC, name = "Explanation\nGeology (NPS GRI)",
                    guide = guide_legend(ncol = 2, order = 1)) +
  geom_sf(data = flt, aes(color = "Fault"), linewidth = 0.3) +
  geom_sf(data = nk_contact, aes(color = "Navajo–Kayenta contact"),
          linewidth = 0.5) +
  scale_color_manual(values = c("Fault" = "black",
                                "Navajo–Kayenta contact" = "#cc3030"),
                     name = NULL,
                     guide = guide_legend(ncol = 2, order = 3)) +
  geom_sf(data = flow_b, color = "#3a8fa0", linewidth = 0.35) +
  geom_sf(data = park, fill = NA, color = "#208040", linewidth = 0.45) +
  ggnewscale::new_scale_fill() +
  geom_sf(data = pts_b, aes(fill = kind, shape = kind), color = "black",
          size = 1.7, stroke = 0.4) +
  scale_fill_manual(values = KC, name = "Springs and wells",
                    breaks = names(KC)) +
  scale_shape_manual(values = KS, name = "Springs and wells",
                     breaks = names(KC)) +
  ggrepel::geom_text_repel(
    data = pts_b, aes(x, y, label = Location), size = 8 * PT,
    family = "Arial", bg.color = "white", bg.r = 0.12,
    min.segment.length = 0, segment.size = 0.2, box.padding = 0.3,
    force = 4, max.overlaps = Inf, seed = 7) +
  coord_sf(crs = UTM, xlim = bb_b[c(1, 3)], ylim = bb_b[c(2, 4)],
           expand = FALSE, datum = 4326) +
  scale_x_continuous(breaks = seq(-113.00, -112.88, 0.04)) +
  ggspatial::annotation_scale(location = "bl", width_hint = 0.25,
                              text_family = "Arial", text_cex = 8 / 12,
                              height = unit(0.1, "cm"),
                              bar_cols = c("black", "white")) +
  theme_map +
  guides(fill = guide_legend(ncol = 2, order = 2),
         shape = guide_legend(ncol = 2, order = 2)) +
  labs(title = "b  Zion Canyon")


# ---- Combine and save -------------------------------------------------------

# Legends are drawn as their own row under each map so that the two maps
# line up (a legend attached to a map would change its height)
leg_theme <- theme(legend.position = "bottom", legend.box = "vertical",
                   legend.box.just = "left", legend.justification = "left",
                   legend.margin = margin(0, 0, 0, 0),
                   legend.spacing.y = unit(0.08, "cm"),
                   legend.title.position = "top")
legend_of <- function(p) {
  g <- ggplotGrob(p + leg_theme)
  wrap_elements(full = g$grobs[[which(g$layout$name == "guide-box-bottom")]])
}
# grob sizes need an open device that has Arial (the default PDF one does not)
ragg::agg_png(tempfile(fileext = ".png"))
lA <- legend_of(pA_map)
lB <- legend_of(pB)
invisible(dev.off())
no_leg <- theme(legend.position = "none")
fig <- (pA | pB + no_leg) / (lA | lB) +
  plot_layout(heights = c(1, 0.36))

W <- 174 * MM
H <- 148 * MM
ggsave(file.path(FIG_M, "fig1_merged_site_map_domain.png"), fig, width = W,
       height = H, dpi = 600, bg = "white")
ggsave(file.path(FIG_M, "fig1_merged_site_map_domain.pdf"), fig, width = W,
       height = H, device = cairo_pdf, bg = "white")
message("written ", file.path(FIG_M, "fig1_merged_site_map_domain.png/.pdf"))
