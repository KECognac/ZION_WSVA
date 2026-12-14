# make_site_tables.R -- build the site location tables in paper/data/ from the
# original inputs. Maintainer only: it reads the private raw copies (made by
# 01_copy_raw_data.R), which are not in the public repository. The public
# scripts read only the tables it writes.
#
# Outputs (paper/data/)
#   sites.csv             one row per sampled site: the coordinates used in
#                         the paper and where they come from, plus the
#                         coordinates recorded with the samples
#   emergence_points.csv  every spring emergence placemark picked on Google
#                         Earth imagery, at full precision
#
# Run from the repository root:
#   Rscript paper/scripts/maintainer/make_site_tables.R

source("paper/scripts/00_setup.R")
suppressPackageStartupMessages(library(sf))


# ---- Emergence points picked on Google Earth imagery ------------------------

# every placemark in the KML, in file order, with the Google Earth elevation
# stored as its third coordinate
kml <- st_read(raw_path("Spring Emergence Points from google earth.kml"),
               quiet = TRUE)
xyz <- st_coordinates(kml)
emergence <- tibble(
  point_id = sprintf("EP%02d", seq_len(nrow(kml))),
  name = kml$Name,
  latitude = xyz[, "Y"],
  longitude = xyz[, "X"],
  elev_ge_m = xyz[, "Z"],
  datum = "WGS84",
  source = str_c("Google Earth imagery, picked by K. Cognac, November 2026 ",
                 "(Spring Emergence Points from google earth.kml)")
)


# ---- Coordinates of the sampled sites ---------------------------------------

# coordinates recorded with the samples (one pair per site)
recorded <- read_csv(raw_path("Tritium/Park_Samples/Zion_Tritium.csv"),
                     show_col_types = FALSE) %>%
  mutate(Location = recode(Location, !!!SITE_RENAME)) %>%
  mutate(year = lubridate::year(as.Date(Date, "%m/%d/%y"))) %>%
  group_by(Location) %>%
  summarise(lat_recorded = first(latitude), lon_recorded = first(longitude),
            n_coords = n_distinct(latitude, longitude),
            sampled = str_c(sort(unique(year)), collapse = ", "),
            .groups = "drop")
stopifnot(all(recorded$n_coords == 1))

# hard-coded: tritium site name -> location name in the 2025 field summary
gps_names <- tribble(
  ~Location,               ~location,
  "East Entrance Well",    "East Entrance Well",
  "Taylor Creek Well",     "Taylor Creek Well",
  "Lower Grotto Sandtrap", "Lower Grotto Spring",
  "Birch Spring",          "Birch Spring"
)
gps <- read_csv(
  raw_path("site_visit/2025_July_Zion_CEBR_PIPE_Sampling_Summary.csv"),
  show_col_types = FALSE
) %>%
  mutate(location = str_trim(location)) %>%
  inner_join(gps_names, by = "location") %>%
  select(Location, lat_gps = latitude, lon_gps = longitude)
stopifnot(nrow(gps) == nrow(gps_names))

# hard-coded: emergence points that replace the recorded coordinates, with the
# Google Earth elevation (previously EMERGENCE_POINTS in functions.R). These
# are the values the paper used. The Birch Spring point lies a few metres from
# placemarks EP02 and EP17 and matches neither exactly (see the check below).
# Refrigerator Spring was placemark EP03 until 2026-12-11; EP03 is the Temple
# of Sinawava spring. Refrigerator Spring is in Refrigerator Canyon, west of
# Angels Landing, where the map of Kimball and Christensen (1996) places it
# (point from K. Cognac; elevation from the 1-m 3DEP lidar, USGS EPQS).
picked <- tribble(
  ~Location,             ~lat_em,    ~lon_em,      ~elev_ge_m, ~point_id, ~src_em,                                        ~elev_src,
  "Birch Spring",        37.243310,  -112.974886,  1469,       "EP17",    "Google Earth imagery (emergence point)",       "Google Earth (emergence point)",
  "Refrigerator Spring", 37.269313,  -112.949897,  1401,       NA,        "Kimball and Christensen (1996) location map", "3DEP 1-m lidar"
)

# hard-coded: site type, area and notes on each site
info <- tribble(
  ~Location,               ~site_type, ~area,
  "Echo Canyon Spring",    "spring",   "Zion Canyon",
  "Weeping Rock",          "spring",   "Zion Canyon",
  "The Grotto",            "spring",   "Zion Canyon",
  "Refrigerator Spring",   "spring",   "Zion Canyon",
  "Larry's Grotto",        "spring",   "Zion Canyon",
  "Birch Spring",          "spring",   "Zion Canyon",
  "Lower Grotto Sandtrap", "spring",   "Zion Canyon",
  "East Entrance Well",    "well",     "Zion Canyon (East Entrance)",
  "Taylor Creek Well",     "well",     "Kolob Canyons"
)
notes <- c(
  "Birch Spring" = str_c(
    "Sampled at the upper sediment trap (the recorded coordinates), which ",
    "the 2025 field notes place about 1,000 ft from and 400 ft below the ",
    "discharge point."),
  "Refrigerator Spring" = str_c(
    "Recorded 1988-89 coordinates are rounded to arc-seconds and lie about ",
    "1.5 km north of Refrigerator Canyon; the point used is from the location ",
    "map of Kimball and Christensen (1996)."),
  "Lower Grotto Sandtrap" = str_c(
    "Located at the sand trap, downslope of the emergence point (a rockfall ",
    "cave)."),
  "Taylor Creek Well" = "Outside Zion Canyon; never assigned a flow path."
)

sites <- recorded %>%
  left_join(gps, by = "Location") %>%
  left_join(picked, by = "Location") %>%
  left_join(info, by = "Location") %>%
  mutate(
    # priority: emergence point, then 2025 field GPS, then recorded
    coord_source = case_when(
      !is.na(lat_em)  ~ src_em,
      !is.na(lat_gps) ~ "2025 field GPS",
      TRUE            ~ "Recorded with the samples"
    ),
    latitude  = coalesce(lat_em, lat_gps, lat_recorded),
    longitude = coalesce(lon_em, lon_gps, lon_recorded),
    # distance from the recorded coordinates to the ones used (m)
    shift_from_recorded_m = round(1000 * gc_km(lat_recorded, lon_recorded,
                                               latitude, longitude)),
    elev_source = if_else(is.na(elev_ge_m), NA_character_, elev_src),
    datum = "WGS84",
    note = notes[Location]
  ) %>%
  select(site = Location, site_type, area, sampled, latitude, longitude,
         datum, coord_source, emergence_point_id = point_id, elev_ge_m,
         elev_source, lat_recorded, lon_recorded, shift_from_recorded_m,
         note) %>%
  # keep the order in which sites first appear in the sample records (the
  # order every script has used)
  arrange(match(site, unique(recode(
    read_csv(raw_path("Tritium/Park_Samples/Zion_Tritium.csv"),
             show_col_types = FALSE)$Location, !!!SITE_RENAME))))
stopifnot(nrow(sites) == nrow(info), !anyNA(sites$site_type))


# ---- Checks -----------------------------------------------------------------

# how far each picked emergence point is from the placemark it was taken from
sites %>%
  filter(!is.na(emergence_point_id)) %>%
  left_join(emergence %>% select(point_id, lat_kml = latitude,
                                 lon_kml = longitude, elev_kml = elev_ge_m),
            by = c("emergence_point_id" = "point_id")) %>%
  transmute(site, emergence_point_id,
            offset_m = 1000 * gc_km(latitude, longitude, lat_kml, lon_kml),
            elev_diff_m = elev_ge_m - elev_kml) %>%
  as.data.frame() %>%
  print(digits = 3)


# ---- Write ------------------------------------------------------------------

MASTER_DIR <- "paper/data"
dir.create(MASTER_DIR, showWarnings = FALSE)
write_csv(sites, file.path(MASTER_DIR, "sites.csv"), na = "")
write_csv(emergence, file.path(MASTER_DIR, "emergence_points.csv"), na = "")
message("site tables written to ", MASTER_DIR)
