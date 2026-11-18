# 21_navajo_spring_records.R -- how many springs coded to the Navajo aquifer
# have discharge records (paper section 4.4; ESM S8, Fig. S9).
#
# Springs: NWIS sites of type SP in Utah, Arizona, Colorado and New Mexico
# whose aquifer code is the Navajo Sandstone (NAVAJO_AQUIFER_CODES in
# 00_setup.R). Discharge: every value from NWIS field measurements, water-
# quality samples and daily means (cached by 02), converted to L/s. A sample
# and a field measurement on the same day are counted once.
#
# Outputs
#   derived: navajo_spring_records.csv (one row per spring)
#   figures: figS9_navajo_spring_records.png (with the Glen Canyon Group
#            outcrop from the State Geologic Map Compilation, Horton et al. 2017)
# Runs after 02.

source("paper/scripts/00_setup.R")
suppressPackageStartupMessages({
  library(sf)
  library(lubridate)
})
sf_use_s2(FALSE)

GPM_TO_LPS <- 0.0630902
# conversion to L/s for every unit the services return
TO_LPS <- c("ft^3/s" = CFS_TO_LPS, "ft3/sec" = CFS_TO_LPS,
            "gal/min" = GPM_TO_LPS)
MIN_RECORD <- 4   # a spring with at least this many values has a "record"


# ---- Springs and their discharge values -------------------------------------

springs <- st_read(ext_path("nwis_navajo_springs.gpkg"), quiet = TRUE)
st_geometry(springs) <- "geometry"   # the GeoPackage stores it as "geom"

q <- read_csv(ext_path("nwis_navajo_spring_discharge.csv"),
              show_col_types = FALSE)
stopifnot(all(q$unit %in% names(TO_LPS)))
q <- q %>%
  mutate(q_lps = value * TO_LPS[unit]) %>%
  # one value per spring and day; the field measurement is kept over a sample
  # ("Daily mean" < "Field measurement" < "Water-quality sample")
  arrange(monitoring_location_id, date, source) %>%
  distinct(monitoring_location_id, date, .keep_all = TRUE)

# one row per spring: number of values, years and months sampled
records <- springs %>%
  st_drop_geometry() %>%
  select(monitoring_location_id, name = monitoring_location_name,
         state = state_name, aquifer_code, retrieved) %>%
  left_join(
    q %>%
      group_by(monitoring_location_id) %>%
      summarise(
        n_values = n(),
        n_years = n_distinct(year(date)),
        max_per_year = max(table(year(date))),
        n_months = n_distinct(month(date)),
        first = min(date),
        last = max(date),
        q_median_lps = median(q_lps),
        .groups = "drop"
      ),
    by = "monitoring_location_id"
  ) %>%
  mutate(n_values = replace_na(n_values, 0L)) %>%
  arrange(desc(n_values))
write_csv(records, file.path(DER, "navajo_spring_records.csv"))


# ---- Counts used in the text ------------------------------------------------

counts <- records %>%
  summarise(
    springs = n(),
    with_discharge = sum(n_values > 0),
    with_record = sum(n_values >= MIN_RECORD),
    with_10 = sum(n_values >= 10),
    record_states = str_c(unique(state[n_values >= MIN_RECORD]),
                          collapse = ", "),
    record_max_per_year = max(max_per_year[n_values >= MIN_RECORD])
  )
print(as.data.frame(counts))
message("query date: ", str_c(unique(records$retrieved), collapse = ", "))
records %>%
  filter(n_values >= MIN_RECORD) %>%
  select(name, state, n_values, n_years, max_per_year, n_months, first, last) %>%
  as.data.frame() %>%
  print()

# values quoted in section 4.4 and ESM S8
check_close(counts$with_discharge, 91, 0, "Navajo springs with discharge")
check_close(counts$with_record, 4, 0,
            sprintf("springs with >= %d values", MIN_RECORD))
check_close(counts$with_10, 3, 0, "springs with >= 10 values")
check_close(counts$record_max_per_year, 2, 0, "max values in one year")


# ---- ESM Fig. S9 ------------------------------------------------------------

ALBERS <- 5070   # CONUS Albers, for a map of four states

states <- st_read(ext_path("basemap_states.gpkg"), quiet = TRUE) %>%
  filter(NAME %in% FOUR_CORNERS) %>%
  st_transform(ALBERS)
zion <- st_read(file.path(EXT, "nps_boundary/nps_boundary.shp"),
                quiet = TRUE) %>%
  filter(UNIT_CODE == "ZION") %>%
  st_transform(ALBERS)

# Navajo outcrop from the State Geologic Map Compilation (cached by 02). The
# state maps do not separate the Navajo, so the unit is the Glen Canyon Group
# (Navajo with the Kayenta, Moenave and Wingate). New Mexico has no such unit.
# hard-coded: the map label of that unit in each state's map
GLEN_CANYON <- tibble(st = c("UT", "AZ", "CO"),
                      label = c("Jg", "Jgc", "J@g"))
outcrop <- GLEN_CANYON %>%
  pmap(function(st, label) {
    st_read(sprintf("/vsizip/%s/%s_geol_poly.shp",
                    ext_path(file.path("sgmc", str_c(st, ".zip"))), st),
            quiet = TRUE) %>%
      filter(ORIG_LABEL == label) %>%
      st_make_valid() %>%
      st_transform(ALBERS) %>%
      st_union()
  }) %>%
  reduce(c) %>%
  st_union()
stopifnot(length(outcrop) == 1)

# springs with a record are numbered south to north for panel b
spring_pts <- springs %>%
  st_transform(ALBERS) %>%
  left_join(records %>% select(monitoring_location_id, n_values),
            by = "monitoring_location_id") %>%
  mutate(
    values = cut(n_values, c(-Inf, 0, 1, 3, 9, Inf),
                 labels = c("None", "1", "2-3", "4-9", "10 or more")),
    y = st_coordinates(.)[, 2]
  ) %>%
  arrange(n_values)
numbered <- spring_pts %>%
  filter(n_values >= MIN_RECORD) %>%
  arrange(y) %>%
  mutate(num = row_number())

bb <- st_bbox(st_buffer(st_union(st_geometry(spring_pts)), 60000))

# state names, placed inside the part of each state within the map frame
# and away from the springs (outside 40 km of any spring)
state_lab <- states %>%
  st_intersection(st_as_sfc(bb)) %>%
  st_difference(st_union(st_buffer(spring_pts, 40000))) %>%
  st_point_on_surface()

pA <- ggplot() +
  geom_sf(data = states, fill = "grey97", color = "grey45", linewidth = 0.3) +
  geom_sf(data = outcrop, fill = "#e8b48a", color = NA) +
  geom_sf(data = zion, fill = "#1b7837", color = "#1b7837", alpha = 0.3,
          linewidth = 0.4) +
  geom_sf(data = filter(spring_pts, values == "None"), color = "grey60",
          size = 0.5) +
  geom_sf(data = filter(spring_pts, values != "None"),
          aes(size = values, fill = values), shape = 21, stroke = 0.25) +
  ggrepel::geom_text_repel(
    data = numbered, aes(geometry = geometry, label = num),
    stat = "sf_coordinates", size = 2.6, fontface = "bold",
    min.segment.length = 0, segment.size = 0.25, box.padding = 0.4,
    seed = 21
  ) +
  # park label above the park, clear of the springs along the state line
  annotate("text", x = st_coordinates(st_centroid(zion))[1],
           y = st_coordinates(st_centroid(zion))[2] + 70000, label = "Zion NP",
           size = 2.6, color = "#1b7837", fontface = "bold") +
  scale_size_manual(values = c("1" = 1, "2-3" = 1.6, "4-9" = 2.4,
                               "10 or more" = 3.2), drop = FALSE,
                    name = "Discharge values") +
  scale_fill_manual(values = c("1" = "#c6dbef", "2-3" = "#6baed6",
                               "4-9" = "#2171b5", "10 or more" = "#08306b"),
                    drop = FALSE, name = "Discharge values") +
  geom_sf_label(data = state_lab, aes(label = toupper(NAME)),
                color = "grey40", size = 2.4, fontface = "bold",
                fill = alpha("white", 0.7), label.size = 0) +
  coord_sf(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")]) +
  labs(title = "a  Springs coded to the Navajo aquifer in NWIS",
       subtitle = "Tan: Glen Canyon Group outcrop. Grey points: no discharge value") +
  theme_paper(8) +
  theme(axis.title = element_blank())

# (b) the springs with a record: every value, log scale, zeros as crosses
rec <- q %>%
  inner_join(numbered %>% st_drop_geometry() %>%
               select(monitoring_location_id, num),
             by = "monitoring_location_id") %>%
  left_join(records %>% select(monitoring_location_id, name),
            by = "monitoring_location_id") %>%
  mutate(panel = str_c(num, "  ", name))
floor_lps <- min(rec$q_lps[rec$q_lps > 0]) / 2   # where zeros are drawn

pB <- ggplot(rec, aes(date, pmax(q_lps, floor_lps))) +
  geom_point(aes(shape = q_lps == 0), size = 1) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4),
                     labels = c(`FALSE` = "Flowing", `TRUE` = "Zero"),
                     name = NULL) +
  scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  facet_wrap(~ panel, ncol = 1, scales = "free_y") +
  labs(x = NULL, y = "Discharge (L/s)",
       title = sprintf("b  Springs with %d or more values", MIN_RECORD)) +
  theme_paper(8) +
  theme(legend.position = "bottom", strip.text = element_text(hjust = 0))

fig <- pA + pB + plot_layout(widths = c(1.35, 1))
ggsave(file.path(FIG, "figS9_navajo_spring_records.png"), fig, width = 7.2,
       height = 5.6, dpi = 450, bg = "white")
message("Fig. S9 written to ", FIG)
