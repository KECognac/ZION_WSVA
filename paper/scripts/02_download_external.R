# 02_download_external.R -- fetch and cache every input that comes from a web
# service, so later scripts never call the network.
#
# Each item is downloaded only if its cached file is missing; delete a file in
# data/park/ZION/paper/data/external/ to refresh it. Results can change if a
# service updates its data (for example new NWIS water levels), so the cache
# is the record of what the paper used. The initial cache was seeded from the
# October 2026 analysis run.
#
# Sections
#   NPS boundaries; USGS gage 09405501 and its basin; Watershed Boundary
#   Dataset units; NHDPlus flowlines; NWIS Navajo Sandstone wells; state
#   geologic maps (UT, AZ, CO); Utah Division of Water Rights well logs east
#   of Zion Canyon; NWIS Navajo springs and wells in the Four Corners states,
#   their discharge and water levels; published Navajo aquifer extent
#   (Sweetkind and Masbruch 2020); elevation
#   models and site elevations; inset base maps; USGS tritium in precipitation;
#   daily streamflow (09405500, 09405501, canal 09405499); GridMET climate;
#   Cuthbert et al. (2019) rasters.

source("paper/scripts/00_setup.R")
suppressPackageStartupMessages({
  library(sf)
  library(terra)
  library(dataRetrieval)
  library(nhdplusTools)
  library(elevatr)
})
sf_use_s2(FALSE)

# Run `fun(path)` only if the cached file does not exist yet. `file` is the
# path relative to EXT; `fun` receives the full path and must write the file.
fetch <- function(file, fun) {
  p <- file.path(EXT, file)
  if (!file.exists(p)) {
    message("fetching ", file)
    fun(p)
  } else {
    message("cached   ", file)
  }
  invisible(p)
}


# ---- NPS administrative boundaries (Zion, Cedar Breaks) ---------------------

fetch("nps_boundary/nps_boundary.shp", function(p) {
  # hard-coded: NPS IRMA DataStore reference 733895 (NPS unit boundaries)
  z <- tempfile(fileext = ".zip")
  download.file("https://irma.nps.gov/DataStore/DownloadFile/733895", z,
                mode = "wb", quiet = TRUE)
  d <- tempfile()
  unzip(z, exdir = d)
  b <- list.files(d, "nps_boundary.shp$", recursive = TRUE,
                  full.names = TRUE)[1] %>%
    st_read(quiet = TRUE) %>%
    filter(UNIT_CODE %in% c("ZION", "CEBR"))
  dir.create(dirname(p), showWarnings = FALSE)
  st_write(b, p, quiet = TRUE, delete_dsn = TRUE)
})


# ---- USGS streamgage 09405501 and its NLDI drainage basin -------------------

fetch("nwis_gage_09405501.csv", function(p) {
  write_csv(readNWISsite("09405501"), p)
})
fetch("gage_09405501_basin.gpkg", function(p) {
  basin <- get_nldi_basin(list(featureSource = "nwissite",
                               featureID = "USGS-09405501"))
  st_write(basin, p, quiet = TRUE, delete_dsn = TRUE)
})


# ---- Watershed Boundary Dataset units containing the sampling sites ---------

fetch("huc_units.gpkg", function(p) {
  # the coordinates recorded with the samples (sites.csv), from which the
  # cached file was built
  tr <- recorded_site_locations()
  pts <- st_as_sf(tr, coords = c("longitude", "latitude"), crs = 4326)

  # HUC-8, HUC-10 and HUC-12 units; the ID column name differs by level
  h <- map_dfr(c("huc08", "huc10", "huc12"), function(level) {
    # one site per query (newer nhdplusTools accepts a single feature)
    u <- map_dfr(seq_len(nrow(pts)), function(i) get_huc(AOI = pts[i, ], type = level))
    id_col <- intersect(c("huc8", "huc10", "huc12"), names(u))[1]
    u %>%
      transmute(huc = .data[[id_col]], name, areasqkm, level = level) %>%
      distinct(huc, .keep_all = TRUE)
  })
  st_write(h, p, quiet = TRUE, delete_dsn = TRUE)
})


# ---- NHDPlus flowlines: gage basin plus an 8-km margin covering all sites ---

fetch("nhdplus_flowlines.gpkg", function(p) {
  basin <- st_read(file.path(EXT, "gage_09405501_basin.gpkg"), quiet = TRUE)
  aoi <- st_buffer(st_transform(basin, UTM), 8000) %>%
    st_bbox() %>%
    st_as_sfc() %>%
    st_transform(4326)
  st_write(get_nhdplus(AOI = aoi, realization = "flowline"), p,
           quiet = TRUE, delete_dsn = TRUE)
})


# ---- NWIS wells completed in the Navajo Sandstone within 30 km of the park --

fetch("nwis_navajo_wells.csv", function(p) {
  park <- st_read(file.path(EXT, "nps_boundary/nps_boundary.shp"),
                  quiet = TRUE) %>%
    filter(UNIT_CODE == "ZION") %>%
    st_transform(UTM)
  bb <- st_bbox(st_transform(st_buffer(park, 30000), 4269))

  inv <- whatNWISdata(bBox = round(as.numeric(bb), 6))
  gw <- inv %>%
    filter(data_type_cd == "gw") %>%
    distinct(site_no, .keep_all = TRUE)
  meta <- readNWISsite(unique(gw$site_no)) %>%
    select(site_no, station_nm, dec_lat_va, dec_long_va, alt_va, alt_datum_cd,
           aqfr_cd, aqfr_type_cd, well_depth_va)
  # hard-coded: NWIS aquifer code 220NVJO = Navajo Sandstone
  nav <- meta %>% filter(aqfr_cd == "220NVJO")

  # depth to water below land surface (parameter 72019), summarized per well
  lev <- read_waterdata_field_measurements(
    monitoring_location_id = paste0("USGS-", nav$site_no),
    parameter_code = "72019"
  ) %>%
    st_drop_geometry() %>%
    mutate(site_no = sub("USGS-", "", monitoring_location_id)) %>%
    group_by(site_no) %>%
    summarise(
      n_meas = n(),
      dtw_ft_mean = mean(value, na.rm = TRUE),
      dtw_ft_min = min(value, na.rm = TRUE),
      dtw_ft_max = max(value, na.rm = TRUE),
      first = min(time),
      last = max(time),
      .groups = "drop"
    )

  nav %>%
    left_join(lev, by = "site_no") %>%
    mutate(gw_alt_ft = as.numeric(alt_va) - dtw_ft_mean) %>%
    write_csv(p)
})


# ---- State geologic maps for the Navajo outcrop (21) ------------------------

# USGS State Geologic Map Compilation (Horton et al. 2017), one zipped
# shapefile per state; read by 21 for the Glen Canyon Group outcrop. New Mexico
# is not needed: its map has no Navajo or Glen Canyon unit.
walk(c("UT", "AZ", "CO"), function(st) {
  fetch(file.path("sgmc", str_c(st, ".zip")), function(p) {
    dir.create(dirname(p), showWarnings = FALSE)
    options(timeout = max(600, getOption("timeout")))   # 8-16 MB each
    download.file(
      sprintf("https://mrdata.usgs.gov/geology/state/shp/%s.zip", st), p,
      mode = "wb")
  })
})


# ---- Utah Division of Water Rights well logs east of Zion Canyon (11) ------

# Locations from the State of Utah well-log layer, and the well-log page of
# each well (depths, water levels, driller's comments), for the wells in
# UTAH_WELL_WINS (00_setup.R). One page every 3 s.
UTAH_WELL_LAYER <- str_c("https://services.arcgis.com/ZzrwjTRez6FJiOq4/ArcGIS/",
                         "rest/services/Utah_Well_Logs/FeatureServer/0/query")
fetch("utah_well_logs/well_locations.csv", function(p) {
  dir.create(dirname(p), showWarnings = FALSE)
  q <- str_c(UTAH_WELL_LAYER, "?where=",
             URLencode(sprintf("WIN IN (%s)", str_c(UTAH_WELL_WINS,
                                                   collapse = ",")),
                       reserved = TRUE),
             "&outFields=WIN,Latitude,Longitude,Location,Owner,LINK",
             "&returnGeometry=false&f=json")
  jsonlite::fromJSON(q)$features$attributes %>%
    as_tibble() %>%
    distinct(WIN, .keep_all = TRUE) %>%
    mutate(retrieved = as.character(Sys.Date())) %>%
    write_csv(p)
})
# land-surface elevation of each well from the USGS 3D Elevation Program point
# query service (1/3 arc-second DEM, NAVD88)
fetch("utah_well_logs/well_elevations_3dep.csv", function(p) {
  read_csv(file.path(EXT, "utah_well_logs/well_locations.csv"),
           show_col_types = FALSE) %>%
    mutate(elev_3dep_m = map2_dbl(Longitude, Latitude, function(lon, lat) {
      Sys.sleep(1)
      as.numeric(jsonlite::fromJSON(sprintf(str_c(
        "https://epqs.nationalmap.gov/v1/json?x=%.6f&y=%.6f&wkid=4326",
        "&units=Meters&includeDate=false"), lon, lat))$value)
    })) %>%
    select(WIN, elev_3dep_m) %>%
    write_csv(p)
})
walk(UTAH_WELL_WINS, function(win) {
  fetch(sprintf("utah_well_logs/%s.html", win), function(p) {
    Sys.sleep(3)
    download.file(str_c("https://waterrights.utah.gov/wellinfo/welldrilling/",
                        "wlbrowse.asp?WIN=", win), p, quiet = TRUE)
  })
})


# ---- NWIS springs coded to the Navajo aquifer and their discharge (21) -----

# Spring sites (site type SP) in the Four Corners states whose NWIS aquifer
# code is the Navajo Sandstone (NAVAJO_AQUIFER_CODES in 00_setup.R)
fetch("nwis_navajo_springs.gpkg", function(p) {
  FOUR_CORNERS %>%
    map(~ read_waterdata_monitoring_location(
      state_name = .x, site_type_code = "SP",
      aquifer_code = NAVAJO_AQUIFER_CODES)) %>%
    discard(~ nrow(.x) == 0) %>%
    # column types differ between states, so bind everything as character
    map(~ .x %>% mutate(across(-geometry, as.character))) %>%
    bind_rows() %>%
    select(monitoring_location_id, monitoring_location_name, state_name,
           aquifer_code, altitude, vertical_datum) %>%
    mutate(retrieved = as.character(Sys.Date())) %>%
    st_write(p, quiet = TRUE, delete_dsn = TRUE)
})

# Every discharge value at those springs, from three services:
#   field measurements, parameters 00060 and 00061;
#   water-quality samples, parameters 00060, 00061 (ft3/s) and 00059 (gal/min)
#   (30209, m3/s, is reported to 0.01 m3/s and is not used);
#   daily mean discharge, parameter 00060, statistic 00003.
fetch("nwis_navajo_spring_discharge.csv", function(p) {
  ids <- st_read(file.path(EXT, "nwis_navajo_springs.gpkg"),
                 quiet = TRUE)$monitoring_location_id
  empty <- tibble(monitoring_location_id = character(), date = as.Date(NA)[0],
                  value = numeric(), unit = character(), source = character())

  field <- read_waterdata_field_measurements(
    monitoring_location_id = ids, parameter_code = c("00060", "00061")) %>%
    st_drop_geometry() %>%
    transmute(monitoring_location_id, date = as.Date(time), value,
              unit = unit_of_measure, source = "Field measurement")

  # the samples service takes a limited number of sites per request
  samples <- split(ids, ceiling(seq_along(ids) / 100)) %>%
    map(~ read_waterdata_samples(
      monitoringLocationIdentifier = .x,
      usgsPCode = c("00060", "00061", "00059"),
      dataProfile = "basicphyschem") %>%
        mutate(across(everything(), as.character))) %>%
    bind_rows()
  samples <- if (nrow(samples) > 0) {
    samples %>%
      transmute(monitoring_location_id = Location_Identifier,
                date = as.Date(Activity_StartDate),
                value = as.numeric(Result_Measure), unit = Result_MeasureUnit,
                source = "Water-quality sample")
  } else {
    empty
  }

  daily <- read_waterdata_daily(monitoring_location_id = ids,
                                parameter_code = "00060",
                                statistic_id = "00003")
  daily <- if (nrow(daily) > 0) {
    daily %>%
      st_drop_geometry() %>%
      transmute(monitoring_location_id, date = as.Date(time), value,
                unit = unit_of_measure, source = "Daily mean")
  } else {
    empty
  }

  bind_rows(field, samples, daily) %>%
    filter(!is.na(value)) %>%
    mutate(retrieved = as.character(Sys.Date())) %>%
    write_csv(p)
})


# ---- NWIS wells coded to the Navajo aquifer and their water levels (21) -----

# Groundwater sites (site type GW) in the Four Corners states whose NWIS
# aquifer code is the Navajo Sandstone (NAVAJO_AQUIFER_CODES in 00_setup.R)
fetch("nwis_navajo_wells_4states.gpkg", function(p) {
  FOUR_CORNERS %>%
    map(~ read_waterdata_monitoring_location(
      state_name = .x, site_type_code = "GW",
      aquifer_code = NAVAJO_AQUIFER_CODES)) %>%
    discard(~ nrow(.x) == 0) %>%
    # column types differ between states, so bind everything as character
    map(~ .x %>% mutate(across(-geometry, as.character))) %>%
    bind_rows() %>%
    select(monitoring_location_id, monitoring_location_name, state_name,
           aquifer_code) %>%
    mutate(retrieved = as.character(Sys.Date())) %>%
    st_write(p, quiet = TRUE, delete_dsn = TRUE)
})

# Every water-level value at those wells: field measurements of depth to
# water (72019) or head (62611), and daily mean depth to water (72019). A
# depth and a head on the same visit are both kept here; 21 counts dates.
fetch("nwis_navajo_well_levels.csv", function(p) {
  ids <- st_read(file.path(EXT, "nwis_navajo_wells_4states.gpkg"),
                 quiet = TRUE)$monitoring_location_id
  field <- read_waterdata_field_measurements(
    monitoring_location_id = ids, parameter_code = c("72019", "62611")) %>%
    st_drop_geometry() %>%
    filter(!is.na(value)) %>%
    transmute(monitoring_location_id, date = as.Date(time), parameter_code,
              source = "Field measurement")
  daily <- read_waterdata_daily(
    monitoring_location_id = ids, parameter_code = "72019",
    statistic_id = "00003")
  daily <- if (nrow(daily) > 0) {
    daily %>%
      st_drop_geometry() %>%
      filter(!is.na(value)) %>%
      transmute(monitoring_location_id, date = as.Date(time),
                parameter_code, source = "Daily mean")
  } else {
    NULL
  }
  write_csv(bind_rows(field, daily), p)
})


# ---- Water-quality samples at the East Entrance Well and Weeping Rock -------

# Major ions from the Water Quality Portal (USGS, National Park Service and
# Utah DNR records) at three sites (22, 23, maintainer/make_sample_tables.R):
#   USGS-371400112523001          East Entrance Well (NWIS (C-41- 9)20bdb- 1),
#                                 1962 and 1990
#   11NPSWRD_WQX-ZION_USGS_WR     Weeping Rock, 1988-89 USGS samples
#                                 (Kimball and Christensen 1996)
#   11NPSWRD_WQX-ZION_UTDNR_43.1  Weeping Rock, 1981-82 Utah DNR samples, with
#                                 silica and temperature
fetch("wqp_zion_chemistry.csv", function(p) {
  # hard-coded: the characteristics used
  chars <- c("Calcium", "Magnesium", "Sodium", "Potassium", "Chloride",
             "Sulfate", "Sulfur Sulfate", "Alkalinity", "Alkalinity, total",
             "Alkalinity, carbonate", "Silica", "pH", "Temperature, water",
             "Specific conductance")
  readWQPdata(siteid = c("USGS-371400112523001", "11NPSWRD_WQX-ZION_USGS_WR",
                         "11NPSWRD_WQX-ZION_UTDNR_43.1")) %>%
    filter(CharacteristicName %in% chars) %>%
    transmute(site_id = MonitoringLocationIdentifier,
              organization = OrganizationFormalName,
              date = as.Date(ActivityStartDate),
              characteristic = CharacteristicName,
              fraction = ResultSampleFractionText,
              value = ResultMeasureValue,
              unit = ResultMeasure.MeasureUnitCode,
              retrieved = as.character(Sys.Date())) %>%
    arrange(site_id, date, characteristic) %>%
    write_csv(p)
})


# ---- Water-quality samples at all springs and wells around Zion Canyon -------

# Every Water Quality Portal result at springs and wells (any organization) in
# a box around Zion Canyon, with the site's aquifer, formation and well depth
# where reported. Mostly USGS major-ion samples of 1954-1990 and the National
# Park Service records above. Used to screen for chemistry beyond the four
# 1988-89 springs (ESM Sections S2-S3). About 5,000 rows, 1.0 MB.
fetch("wqp_zion_groundwater_chemistry.csv", function(p) {
  # hard-coded: box around Zion Canyon (west, south, east, north; degrees)
  bbox <- c(-113.10, 37.15, -112.80, 37.40)
  sites <- whatWQPsites(bBox = bbox, siteType = c("Spring", "Well")) %>%
    transmute(site_id = MonitoringLocationIdentifier,
              site_name = MonitoringLocationName,
              site_type = MonitoringLocationTypeName,
              latitude = LatitudeMeasure, longitude = LongitudeMeasure,
              horizontal_datum = HorizontalCoordinateReferenceSystemDatumName,
              altitude = VerticalMeasure.MeasureValue,
              altitude_unit = VerticalMeasure.MeasureUnitCode,
              aquifer = AquiferName, formation = FormationTypeText,
              well_depth = WellDepthMeasure.MeasureValue,
              well_depth_unit = WellDepthMeasure.MeasureUnitCode)
  readWQPdata(bBox = bbox, siteType = c("Spring", "Well")) %>%
    transmute(site_id = MonitoringLocationIdentifier,
              organization = OrganizationIdentifier,
              date = as.Date(ActivityStartDate),
              activity_id = ActivityIdentifier,
              characteristic = CharacteristicName,
              fraction = ResultSampleFractionText,
              value = ResultMeasureValue,
              unit = ResultMeasure.MeasureUnitCode,
              detection = ResultDetectionConditionText) %>%
    left_join(sites, by = "site_id") %>%
    mutate(retrieved = as.character(Sys.Date())) %>%
    arrange(site_id, date, characteristic) %>%
    write_csv(p)
})


# ---- Published extent of the Navajo aquifer (21) ----------------------------

# Navajo aquifer extent from the USGS Regional Aquifer System Analysis of the
# Upper Colorado River Basin (Freethey and Cordy 1991), digital data release
# Sweetkind and Masbruch (2020), doi:10.5066/P9HPE08L. Only the Navajo layer
# (P3A_Navajo_extent) of the zipped shapefiles (0.8 MB) is kept.
fetch("rasa_navajo_extent.gpkg", function(p) {
  z <- tempfile(fileext = ".zip")
  # hard-coded: ScienceBase file Shapefiles_PP1411C.zip of that data release
  download.file(str_c("https://www.sciencebase.gov/catalog/file/get/",
                      "5f173ed582cef313ed841a77?f=__disk__9a%2F44%2F34%2F",
                      "9a443467a194ab21b3ad19742a60d5275f43ae09"),
                z, mode = "wb", quiet = TRUE)
  d <- tempfile()
  unzip(z, exdir = d)
  list.files(d, "P3A_Navajo_extent.shp$", recursive = TRUE,
             full.names = TRUE)[1] %>%
    st_read(quiet = TRUE) %>%
    st_write(p, quiet = TRUE, delete_dsn = TRUE)
})


# ---- Digital elevation models (AWS terrain tiles via elevatr) ---------------

# Response-time and recharge-zone DEM: geologic map extent plus 40 km around
# the springs, zoom 9 (127-m cells after reprojection)
fetch("dem_z9.tif", function(p) {
  gdb <- raw_path("geology/zion_geology_gdb_pro/zion_geology.gdb")
  geo <- st_read(gdb, "zionglg", quiet = TRUE) %>% st_transform(UTM)
  sites <- recorded_site_locations() %>%
    filter(Location %in% REPEAT_SPRINGS) %>%
    st_as_sf(coords = c("longitude", "latitude"), crs = 4326) %>%
    st_transform(UTM)
  aoi <- st_union(st_union(geo), st_buffer(st_union(sites), 40000)) %>%
    st_as_sf()
  r <- get_elev_raster(st_transform(aoi, 4326), z = 9, src = "aws",
                       clip = "bbox") %>%
    rast() %>%
    project(paste0("EPSG:", UTM))
  names(r) <- "elev_m"
  writeRaster(r, p, overwrite = TRUE)
})

# Locates Brian Head Peak: highest cell within 8 km of 37.68 N, 112.83 W
# (hard-coded approximate peak location), zoom 11
fetch("dem_brian_head_z11.tif", function(p) {
  a <- st_sfc(st_point(c(-112.83, 37.68)), crs = 4326) %>% st_transform(UTM)
  r <- st_buffer(a, 8000) %>%
    st_transform(4326) %>%
    st_as_sf() %>%
    get_elev_raster(z = 11, src = "aws", clip = "locations") %>%
    rast() %>%
    project(paste0("EPSG:", UTM))
  writeRaster(r, p, overwrite = TRUE)
})

# Spring outlet position and catchments (script 16): zoom 14 (3DEP-sourced)
# over the canyon springs plus 8 km, reprojected to UTM 12N at 8 m
fetch("dem_canyon_z14.tif", function(p) {
  s <- site_locations() %>%
    filter(Location %in% c(REPEAT_SPRINGS, "Lower Grotto Sandtrap",
                           "Birch Spring")) %>%
    st_as_sf(coords = c("longitude", "latitude"), crs = 4326) %>%
    st_transform(UTM)
  aoi <- st_as_sfc(st_bbox(st_buffer(st_union(s), 8000))) %>% st_sf()
  r <- get_elev_raster(st_transform(aoi, 4326), z = 14, src = "aws",
                       clip = "bbox") %>%
    rast()
  r <- project(r, paste0("EPSG:", UTM), res = 8, method = "bilinear") %>%
    crop(vect(aoi))
  names(r) <- "elev_m"
  writeRaster(r, p, overwrite = TRUE, gdal = "COMPRESS=LZW")
})

# Land-surface elevation at each sampling site, zoom 14
fetch("site_elevations_z14.csv", function(p) {
  s <- site_locations() %>%
    st_as_sf(coords = c("longitude", "latitude"), crs = 4326, remove = FALSE)
  get_elev_point(s, src = "aws", z = 14) %>%
    st_drop_geometry() %>%
    select(Location, latitude, longitude, elev_m = elevation) %>%
    apply_emergence_elevation() %>%   # Google Earth elevation at emergence points
    write_csv(p)
})
# Check: the cache must hold the current site coordinates (site_locations()
# in paper/R/functions.R). If a site moves, delete the file to download it
# again (or update its row from the cached DEM).
moved <- site_locations() %>%
  left_join(read_csv(ext_path("site_elevations_z14.csv"),
                     show_col_types = FALSE) %>%
              select(Location, lat_cached = latitude, lon_cached = longitude),
            by = "Location") %>%
  filter(is.na(lat_cached) |
           abs(lat_cached - latitude) > 1e-6 |
           abs(lon_cached - longitude) > 1e-6)
if (nrow(moved) > 0) {
  stop("site_elevations_z14.csv is out of date for: ",
       str_c(moved$Location, collapse = ", "))
}


# ---- Base maps for the location inset ---------------------------------------

fetch("basemap_states.gpkg", function(p) {
  # hard-coded: western states shown in the Fig. 1 inset
  st <- tigris::states(cb = TRUE, resolution = "20m", progress_bar = FALSE) %>%
    filter(STUSPS %in% c("UT", "NV", "AZ", "CO", "NM", "ID", "WY", "CA", "OR"))
  st_write(st, p, quiet = TRUE, delete_dsn = TRUE)
})

fetch("basemap_mexico.gpkg", function(p) {
  # Natural Earth 1:110m admin-0 countries
  z <- tempfile(fileext = ".zip")
  download.file(
    "https://naciscdn.org/naturalearth/110m/cultural/ne_110m_admin_0_countries.zip",
    z, mode = "wb", quiet = TRUE
  )
  d <- tempfile()
  unzip(z, exdir = d)
  mex <- st_read(list.files(d, "\\.shp$", full.names = TRUE)[1],
                 quiet = TRUE) %>%
    filter(ADMIN == "Mexico")
  st_write(mex, p, quiet = TRUE, delete_dsn = TRUE)
})


# ---- USGS tritium in precipitation by quadrangle ----------------------------
# Jurgens (2018), ver. 2.0, doi:10.5066/P92CEFXN. The URL is the ScienceBase
# file link for Table 2.

fetch("usgs_tritium_quadrangles/Table_2_TritiumInQuadrangles.csv", function(p) {
  dir.create(dirname(p), showWarnings = FALSE)
  download.file(
    paste0("https://www.sciencebase.gov/catalog/file/get/",
           "641b2a9bd34e4c337f0c246a?f=__disk__85%2F86%2F0d%2F",
           "85860dbc2b0c4ff65a359aaf3f34e58ab11038f3"),
    p, mode = "wb", quiet = TRUE
  )
})


# ---- Long-term streamflow: USGS 09405500 (daily) ----------------------------
# North Fork Virgin River near Springdale. The record is cut at the end of
# water year 2025 (hard-coded end date) so results do not shift as new
# provisional data arrive.

fetch("nwis_dv_09405500.csv", function(p) {
  readNWISdv("09405500", "00060",            # 00060 = discharge, ft3/s
             startDate = "1923-01-01", endDate = "2025-09-30") %>%
    renameNWISColumns() %>%
    write_csv(p)
})
fetch("nwis_gage_09405500.csv", function(p) {
  write_csv(readNWISsite("09405500"), p)
})

# Springdale Canal (09405499) diverts at river mile 4.9, just above 09405500
# (mile 4.7). For WY1969-1989 the published 09405500 record equals river +
# canal; 09405501 is the river alone (1968-1991). Christensen et al. (2005)
# report the combined flow. Both are used in 14 to build a consistent series.
fetch("nwis_dv_09405501.csv", function(p) {
  readNWISdv("09405501", "00060") %>%
    renameNWISColumns() %>%
    write_csv(p)
})
fetch("nwis_dv_09405499.csv", function(p) {
  readNWISdv("09405499", "00060") %>%
    renameNWISColumns() %>%
    write_csv(p)
})
fetch("gage_09405500_basin.gpkg", function(p) {
  basin <- get_nldi_basin(list(featureSource = "nwissite",
                               featureID = "USGS-09405500"))
  st_write(basin, p, quiet = TRUE, delete_dsn = TRUE)
})


# ---- GridMET daily climate averaged over the 09405500 basin -----------------
# pr (mm), pet (grass reference ET, mm), tmmx/tmmn (K). Area-weighted basin
# mean of the 4-km cells (exactextractr), downloaded one year at a time
# through climateR, 1979 through the end of water year 2025.

fetch("gridmet_basin_09405500_daily.csv", function(p) {
  b <- st_read(file.path(EXT, "gage_09405500_basin.gpkg"), quiet = TRUE) %>%
    st_transform(4326)
  # 5-km margin so every edge cell is returned
  aoi <- st_buffer(st_transform(b, UTM), 5000) %>% st_transform(4326)

  # One variable at a time: GridMET names both temperatures "air_temperature",
  # so a multi-variable request could not be matched up by name.
  # Returns the daily basin mean of variable `v` from date `s` to date `e`.
  one <- function(v, s, e) {
    r <- climateR::getGridMET(AOI = aoi, varname = v,
                              startDate = s, endDate = e)[[1]]
    tibble(
      date = as.Date(time(r)),
      value = as.numeric(exactextractr::exact_extract(r, b, "mean",
                                                      progress = FALSE))
    )
  }

  # one calendar year per request (the last ends with water year 2025)
  out <- map_dfr(1979:2025, function(y) {
    s <- sprintf("%d-01-01", y)
    e <- if (y == 2025) "2025-09-30" else sprintf("%d-12-31", y)
    v <- map(c(pr = "pr", pet = "pet", tmmx = "tmmx", tmmn = "tmmn"),
             one, s = s, e = e)
    # every variable must cover the same days
    stopifnot(every(v, ~ identical(.x$date, v$pr$date)))
    tibble(
      date = v$pr$date,
      pr_mm = v$pr$value,
      pet_mm = v$pet$value,
      tmax_c = v$tmmx$value - 273.15,
      tmin_c = v$tmmn$value - 273.15
    )
  })
  write_csv(out, p)
})


# ---- Cuthbert et al. (2019) water table ratio and response time rasters -----
# figshare doi:10.6084/m9.figshare.7393304 (CC BY 4.0). Global 1-km Eckert IV
# GeoTIFFs (349 MB to 2 GB each), internally tiled 128 x 128, so only the
# window covering the North Fork Virgin gage basin + 20 km and the Zion NP
# boundary is read over HTTP. Cropped on the native grid (no resampling), so
# cell values are exactly as published.

# hard-coded: figshare file IDs for each raster
CUTHBERT_FILES <- c(
  Log_GRT_a     = "13677749",
  LOG_WTR_NL_01 = "13677845",
  LOG_WTR_L_01  = "13677830",
  L01_m         = "28402347"
)
CUTHBERT_BUFFER_M <- 20000

# Clip one raster `nm` (figshare file `id`) to the area of interest
fetch_cuthbert <- function(nm, id) {
  fetch(file.path("cuthbert2019", paste0(nm, "_zion_clip.tif")), function(p) {
    r <- rast(paste0("/vsicurl/https://ndownloader.figshare.com/files/", id))
    basin <- st_read(file.path(EXT, "gage_09405501_basin.gpkg"),
                     quiet = TRUE) %>%
      st_transform(UTM)
    park <- st_read(file.path(EXT, "nps_boundary/nps_boundary.shp"),
                    quiet = TRUE) %>%
      filter(UNIT_CODE == "ZION") %>%
      st_transform(UTM)
    aoi <- st_union(st_union(st_buffer(basin, CUTHBERT_BUFFER_M)),
                    st_union(park)) %>%
      st_transform(crs(r))
    clip <- crop(r, ext(vect(aoi)), snap = "out")
    dir.create(dirname(p), showWarnings = FALSE)
    writeRaster(clip, p, overwrite = TRUE, gdal = "COMPRESS=LZW")
  })
}
iwalk(CUTHBERT_FILES, ~ fetch_cuthbert(.y, .x))

message("external cache complete: ", EXT)
