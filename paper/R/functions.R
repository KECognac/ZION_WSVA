# Shared helper functions for the Zion multi-tracer scripts.
# Sourced by 00_setup.R, so every numbered script can use them.
#
# Contents
#   General        decay(), dec_year(), gc_km(), water_year()
#   Paths, checks  master_path(), raw_path(), ext_path(), check_close()
#   Sites          SITE_RENAME, EMERGENCE_POINTS, apply_emergence_elevation(),
#                  read_tritium_raw(), site_locations()
#   Outlets        read_emergence_points(), contact_points(), contact_plane_fit()
#   Well logs      read_utah_well_log()
#   Water quality  read_wqp_sample()
#   Baseflow       recession_alpha(), bfimax_backward(), baseflow_eckhardt()


# ---- General ----------------------------------------------------------------

# Radioactive decay: concentration remaining after t years.
#   c0         starting concentration
#   t          elapsed time (years)
#   half_life  half-life (years)
decay <- function(c0, t, half_life) {
  c0 * 0.5^(t / half_life)
}

# Decimal year of a Date, taken at mid-day (e.g. 2 July 1988 -> 1988.50).
dec_year <- function(d) {
  lubridate::year(d) + (lubridate::yday(d) - 0.5) / 365.25
}

# Great-circle distance (km) between two points given in decimal degrees, on
# a sphere of radius 6,371 km (haversine formula).
gc_km <- function(lat1, lon1, lat2, lon2) {
  rad <- pi / 180   # degrees to radians
  a <- sin((lat2 - lat1) * rad / 2)^2 +
    cos(lat1 * rad) * cos(lat2 * rad) * sin((lon2 - lon1) * rad / 2)^2
  6371 * 2 * asin(sqrt(a))
}

# Water year (October-September), labeled by the calendar year in which it
# ends (e.g. 1 Oct 1987 - 30 Sep 1988 is WY1988).
water_year <- function(d) {
  as.integer(lubridate::year(d) + (lubridate::month(d) >= 10))
}


# ---- Paths and checks -------------------------------------------------------

# Path to a curated input table in paper/data/ (committed to the repository).
# Stops with a clear message if the table is missing.
master_path <- function(...) {
  p <- file.path(MASTER, ...)
  if (!file.exists(p)) stop("Missing input table: ", p)
  p
}

# Path to a raw input copied by 01_copy_raw_data.R. Stops with a clear message
# if the copy is missing.
raw_path <- function(...) {
  p <- file.path(RAW, ...)
  if (!file.exists(p)) {
    stop("Missing raw input: ", p,
         " -- run paper/scripts/01_copy_raw_data.R first")
  }
  p
}

# Path to a cached download from 02_download_external.R. Stops with a clear
# message if the file is missing.
ext_path <- function(...) {
  p <- file.path(EXT, ...)
  if (!file.exists(p)) {
    stop("Missing cached download: ", p,
         " -- run paper/scripts/02_download_external.R first")
  }
  p
}

# Regression check: compare a new result with the value reported in the paper
# and print a line starting with [OK] or [DIFF]. run_all.R collects these
# lines.
#   new, ref  numeric vectors of the same length (new result, reported value)
#   tol       largest absolute difference that still counts as OK
#   label     what is being checked
check_close <- function(new, ref, tol, label) {
  max_diff <- max(abs(new - ref), na.rm = TRUE)
  ok <- isTRUE(all(abs(new - ref) <= tol, na.rm = TRUE))
  status <- dplyr::if_else(ok, "OK", "DIFF")
  message(sprintf("[%s] %s (max |diff| = %.4g, tol %.4g)",
                  status, label, max_diff, tol))
  invisible(ok)
}


# ---- Sites ------------------------------------------------------------------

# hard-coded: site names in Zion_Tritium.csv -> names used in the paper. The
# Birch Spring sample was collected at the upper sediment trap.
SITE_RENAME <- c("Birch Sediment Trap" = "Birch Spring")

# Spring emergence points that replace the recorded site coordinates, with the
# Google Earth elevation of the point (paper/data/sites.csv, coord_source
# "Google Earth imagery (emergence point)"). On cliff faces the 8-m DEM can
# differ from these elevations by more than 100 m within 15 m, so the Google
# Earth elevation is used for these sites (apply_emergence_elevation()).
EMERGENCE_POINTS <- readr::read_csv(master_path("sites.csv"),
                                    show_col_types = FALSE) %>%
  dplyr::filter(!is.na(emergence_point_id)) %>%
  dplyr::select(Location = site, latitude, longitude, elev_ge_m)

# Replace the elevation column `col` of a site table with the Google Earth
# elevation, for the sites listed in EMERGENCE_POINTS. Other sites keep their
# value. `d` needs a Location column.
apply_emergence_elevation <- function(d, col = "elev_m") {
  d %>%
    dplyr::left_join(
      EMERGENCE_POINTS %>% dplyr::select(Location, .elev_ge = elev_ge_m),
      by = "Location"
    ) %>%
    dplyr::mutate("{col}" := dplyr::coalesce(.elev_ge, .data[[col]])) %>%
    dplyr::select(-.elev_ge)
}

# Tritium and conductivity samples (one row per sample) from
# paper/data/samples_tritium.csv, with the column names the scripts use:
# Location (site name in the paper), Date (as m/d/yy text, as recorded),
# Tritium (TU) and Cond (uS/cm).
read_tritium_raw <- function() {
  readr::read_csv(master_path("samples_tritium.csv"),
                  show_col_types = FALSE) %>%
    dplyr::transmute(
      Location = site,
      Date = sprintf("%d/%d/%02d", lubridate::month(date),
                     lubridate::day(date), lubridate::year(date) %% 100),
      Tritium = tritium_TU,
      Cond = cond_uScm
    )
}

# Site locations: one row per site with latitude, longitude and the source of
# the coordinates, from paper/data/sites.csv (built by
# scripts/maintainer/make_site_tables.R, which documents the choice: an
# emergence point picked from imagery, else the 2025 field GPS fix, else the
# coordinates recorded with the samples).
# Coordinates recorded with the tritium samples (sites.csv lat_recorded,
# lon_recorded), one row per site; used by the cached downloads of script 02
recorded_site_locations <- function() {
  readr::read_csv(master_path("sites.csv"), show_col_types = FALSE) %>%
    dplyr::filter(!is.na(lat_recorded), !is.na(lon_recorded)) %>%
    dplyr::transmute(Location = site, latitude = lat_recorded,
                     longitude = lon_recorded)
}

site_locations <- function() {
  readr::read_csv(master_path("sites.csv"), show_col_types = FALSE) %>%
    dplyr::select(Location = site, latitude, longitude, coord_source)
}


# ---- Spring outlets relative to the Navajo-Kayenta contact (11, 16, 19) ----

# Spring emergence points picked on Google Earth imagery (K. Cognac, November
# 2026), from paper/data/emergence_points.csv. Returns an sf point
# layer in `crs` with id, label (placemark name), longitude, latitude,
# elev_ge_m (Google Earth elevation stored in the KML), generic (TRUE when the
# name is only "... emergence") and n_placemarks.
# Placemarks closer than 5 m are the same emergence labelled twice; they are
# merged into one point, with the specific name where one of the pair has it
# and the mean of the Google Earth elevations.
read_emergence_points <- function(crs) {
  pts <- readr::read_csv(master_path("emergence_points.csv"),
                         show_col_types = FALSE)
  em <- pts %>%
    dplyr::transmute(id = dplyr::row_number(), label = name, longitude,
                     latitude, elev_ge_m) %>%
    sf::st_as_sf(coords = c("longitude", "latitude"), crs = 4326,
                 remove = FALSE) %>%
    sf::st_transform(crs)
  # grp_id = first placemark within 5 m of each placemark
  dup <- sf::st_distance(em) %>% units::drop_units()
  grp_id <- purrr::map_int(seq_len(nrow(em)), ~ min(which(dup[.x, ] < 5)))
  out <- em %>%
    dplyr::mutate(generic = stringr::str_detect(
                    label, stringr::regex("emergence", ignore_case = TRUE)),
                  grp_id = grp_id) %>%
    dplyr::group_by(grp_id) %>%
    dplyr::mutate(elev_ge_m = mean(elev_ge_m), n_placemarks = dplyr::n()) %>%
    dplyr::arrange(generic, .by_group = TRUE) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup() %>%
    dplyr::select(-grp_id)
  message(nrow(pts) - nrow(out), " duplicate placemark(s) merged")
  out
}

# Points every `spacing` m along the mapped Navajo-Kayenta contact (an sf line,
# UTM), with the elevation `z` from `dem` (a SpatRaster with layer "elev")
contact_points <- function(contact, dem, spacing = 20) {
  pts <- sf::st_line_sample(sf::st_cast(contact, "LINESTRING"),
                            density = 1 / spacing) %>%
    sf::st_cast("POINT") %>%
    sf::st_sf()
  xy <- sf::st_coordinates(pts)
  pts %>%
    dplyr::mutate(x = xy[, "X"], y = xy[, "Y"],
                  z = terra::extract(dem, terra::vect(pts))$elev) %>%
    sf::st_drop_geometry()
}

# Local contact elevation at each point of `pts` (sf, UTM): a plane
# z = a + bx + cy fitted to the contact points (from contact_points()) within
# `radius` m, with coordinates centered on the point so the intercept is the
# estimate. The residual standard deviation is the uncertainty. Needs at least
# 10 contact points; otherwise NA.
# Returns one row per point: contact_elev_m, contact_sd_m, contact_n.
contact_plane_fit <- function(pts, cpts, radius = 1500) {
  xy <- sf::st_coordinates(pts)
  purrr::map2_dfr(xy[, "X"], xy[, "Y"], function(px, py) {
    near <- cpts %>%
      dplyr::filter(!is.na(z), sqrt((x - px)^2 + (y - py)^2) <= radius) %>%
      dplyr::mutate(x = x - px, y = y - py)
    if (nrow(near) < 10) {
      return(tibble::tibble(contact_elev_m = NA_real_, contact_sd_m = NA_real_,
                            contact_n = nrow(near)))
    }
    m <- lm(z ~ x + y, data = near)
    tibble::tibble(contact_elev_m = unname(coef(m)[1]),
                   contact_sd_m = sigma(m), contact_n = nrow(near))
  })
}


# ---- Utah Division of Water Rights well logs (11) ---------------------------

# Read one well-log page of the Utah Division of Water Rights (saved by 02).
# The page lays its tables out irregularly, so rows are told apart by their
# number of cells: well features have 8 (#, WIN, drilling method, total bore
# depth, finished depth, casing diameter, intake depth, geologic log), water
# levels 7 (#, WIN, date, time, depth, status, method) and comments 3
# (#, datestamp, text). Depths are in feet below land surface.
# Returns a list: features (one row), levels and comments (tibbles).
read_utah_well_log <- function(path) {
  rows <- xml2::read_html(path, encoding = "latin1") %>%
    rvest::html_elements("tr") %>%
    purrr::map(~ rvest::html_elements(.x, "td") %>%
                 rvest::html_text2() %>%
                 stringr::str_squish())
  # data rows start with a row number
  data_rows <- purrr::keep(rows, ~ length(.x) > 0 && grepl("^[0-9]+$", .x[1]))
  num <- function(x) suppressWarnings(as.numeric(x))
  features <- purrr::keep(data_rows, ~ length(.x) == 8) %>%
    purrr::map(~ tibble::tibble(method = .x[3], bore_ft = num(.x[4]),
                                finished_ft = num(.x[5]),
                                casing_in = num(.x[6]),
                                intake_ft = num(.x[7]), geol_log = .x[8])) %>%
    dplyr::bind_rows()
  levels <- purrr::keep(data_rows, ~ length(.x) == 7) %>%
    purrr::map(~ tibble::tibble(date = as.Date(.x[3], "%m/%d/%Y"),
                                depth_ft = num(.x[5]), status = .x[6],
                                method = .x[7])) %>%
    dplyr::bind_rows()
  comments <- purrr::keep(data_rows, ~ length(.x) == 3) %>%
    purrr::map_chr(~ .x[3])
  list(features = features, levels = levels, comments = comments)
}


# ---- Water-quality samples from the Water Quality Portal (22, 23) ----------

# One sample from wqp_zion_chemistry.csv (cached by 02) as a one-row tibble:
# pH, temp_c, cond_uScm, Ca_mgL, Mg_mgL, Na_mgL, K_mgL, Cl_mgL, SO4_mgL,
# Alk_mgL_CaCO3 and SiO2_mgL. Where a sample reports a characteristic twice
# (for example field and laboratory pH), the mean is used.
read_wqp_sample <- function(site_id, date) {
  # hard-coded: Water Quality Portal characteristic -> column
  cols <- c("pH" = "pH", "Temperature, water" = "temp_c",
            "Specific conductance" = "cond_uScm", "Calcium" = "Ca_mgL",
            "Magnesium" = "Mg_mgL", "Sodium" = "Na_mgL",
            "Potassium" = "K_mgL", "Chloride" = "Cl_mgL",
            "Sulfate" = "SO4_mgL", "Sulfur Sulfate" = "SO4_mgL",
            "Alkalinity" = "Alk_mgL_CaCO3",
            "Alkalinity, total" = "Alk_mgL_CaCO3", "Silica" = "SiO2_mgL")
  d <- readr::read_csv(ext_path("wqp_zion_chemistry.csv"),
                       show_col_types = FALSE) %>%
    dplyr::filter(site_id == !!site_id, date == as.Date(!!date),
                  characteristic %in% names(cols))
  stopifnot(nrow(d) > 0)
  d %>%
    dplyr::mutate(col = cols[characteristic]) %>%
    dplyr::group_by(col) %>%
    dplyr::summarise(value = mean(value), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = col, values_from = value)
}


# ---- Baseflow (14_baseflow_climate.R) ---------------------------------------

# Daily recession constant alpha: the median ratio Q[t+1] / Q[t] over
# recession days.
#   q               daily flows, in date order
#   min_len         a recession is a run of at least this many declining days
#   skip            first days of each run to drop (quickflow tail)
#   q_max_quantile  keep only days with flow at or below this quantile of all
#                   flows
# Returns a list with alpha and the number of recession days used.
recession_alpha <- function(q, min_len = 7, skip = 3, q_max_quantile = 0.5) {
  q_max <- quantile(q, q_max_quantile, na.rm = TRUE)

  recession_days <- tibble::tibble(q = q, q_next = dplyr::lead(q)) %>%
    dplyr::mutate(
      # a day is "declining" if the next day's flow is lower
      declining = dplyr::coalesce(q_next < q, FALSE),
      # number the runs of consecutive declining (or not declining) days
      run = dplyr::consecutive_id(declining)
    ) %>%
    dplyr::group_by(run) %>%
    dplyr::mutate(run_len = dplyr::n(), day_in_run = dplyr::row_number()) %>%
    dplyr::ungroup() %>%
    dplyr::filter(
      declining, run_len >= min_len,
      day_in_run > skip,        # drop the first `skip` days of the run
      day_in_run < run_len,     # the last day's ratio leaves the run
      q > 0, q <= q_max
    )

  list(alpha = median(recession_days$q_next / recession_days$q),
       n_days = nrow(recession_days))
}

# Maximum baseflow index from the backward filter of Collischonn and Fan
# (2013). Working back from the last day, b[t] = min(b[t+1] / alpha, Q[t]);
# then BFImax = sum(b) / sum(Q).
bfimax_backward <- function(q, alpha) {
  n <- length(q)
  # accumulate() walks backward from the last day; `b_next` is b[t+1]. With
  # .dir = "backward" the running value is the second argument.
  b <- purrr::accumulate(q[-n], function(q_t, b_next) min(b_next / alpha, q_t),
                         .init = q[n], .dir = "backward")
  sum(b) / sum(q)
}

# Eckhardt (2005) two-parameter recursive digital filter for baseflow
# separation. Baseflow never exceeds streamflow (b[t] <= Q[t]), and the first
# day starts at b[1] = BFImax * Q[1].
#   q       daily flows, in date order
#   alpha   recession constant
#   bfimax  maximum baseflow index
# Returns the daily baseflow, the same length as q.
baseflow_eckhardt <- function(q, alpha, bfimax) {
  # accumulate() walks forward from day 2; `b_prev` is b[t-1]
  purrr::accumulate(
    q[-1],
    function(b_prev, q_t) {
      min(((1 - bfimax) * alpha * b_prev + (1 - alpha) * bfimax * q_t) /
            (1 - alpha * bfimax),
          q_t)
    },
    .init = bfimax * q[1]
  )
}
