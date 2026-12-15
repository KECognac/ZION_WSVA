# Input tables

Curated inputs read by the scripts in `paper/scripts/`. They are built from
the original records by `paper/scripts/maintainer/make_site_tables.R` and
`make_sample_tables.R`; edit those scripts, not these files. Every table has
a `source` column (or `Source` and `reference` for the isotopes). Coordinates are WGS84 decimal degrees.
Elevations are metres above sea level.

## sites.csv

One row per sampled site, with the coordinates used in the paper.

| Column | Description |
|---|---|
| `site` | site name as used in the paper |
| `site_type` | `spring` or `well` |
| `area` | Zion Canyon, Zion Canyon (East Entrance), or Kolob Canyons |
| `sampled` | years with tritium or conductivity samples |
| `latitude`, `longitude` | coordinates used in the paper |
| `datum` | horizontal datum of the coordinates |
| `coord_source` | where the coordinates come from (see below) |
| `emergence_point_id` | the placemark in `emergence_points.csv` the coordinates were taken from |
| `elev_ge_m` | Google Earth elevation of the emergence point; used instead of the digital elevation model on cliff faces |
| `elev_source` | source of `elev_ge_m` |
| `lat_recorded`, `lon_recorded` | coordinates recorded with the samples |
| `shift_from_recorded_m` | distance from the recorded coordinates to the ones used (m) |
| `note` | remarks on the location |

Coordinate sources, in order of priority:

1. **Google Earth imagery (emergence point).** The spring's discharge point,
   identified on high-resolution imagery. This source is used where the
   recorded position is not at the emergence.
2. **2025 field GPS.** A handheld GPS fix taken during the July 2025 sampling.
3. **Recorded with the samples.** The coordinates stored with the 1988-89
   sample results. They are approximate.

## emergence_points.csv

Every spring emergence point picked on Google Earth imagery (17 placemarks),
at full precision. The scripts treat placemarks less than 5 m apart as one
point.

| Column | Description |
|---|---|
| `point_id` | EP01-EP17, in placemark order |
| `name` | placemark name. "Likely" and "Upper" mark uncertain points and points near the top of the Navajo Sandstone. |
| `latitude`, `longitude` | position of the placemark |
| `elev_ge_m` | Google Earth terrain elevation at the placemark |
| `datum` | horizontal datum |
| `source` | who picked the points and when |

## samples_tritium.csv

One row per sample: tritium and specific conductivity, 1988-89 and 2025.

| Column | Description |
|---|---|
| `site` | site name as used in the paper (as in `sites.csv`) |
| `name_recorded` | site name in the original record |
| `date` | sample date as recorded. The 2025 samples are recorded as 12 August 2025; the field summary gives collection dates of 22-24 July 2025. |
| `tritium_TU` | tritium (TU); empty for conductivity-only visits. The 1988-89 values are `tritium_pCiL` / 3.22. |
| `tritium_pCiL` | 1988-89 tritium as reported (pCi/L; Kimball and Christensen 1996 and the Water Quality Portal) |
| `cond_uScm` | specific conductivity (uS/cm) |
| `campaign` | 1988-89 or 2025 |
| `source`, `note` | origin of the row and remarks |

## samples_isotopes.csv

delta-18O and delta-2H (per mil, VSMOW) from all sources, with the original
column names: `Park_Code`, `Alternate_ID`, `Sample_Type` (P precipitation,
GWS spring, GWW well, SWR river), `Collection_Date` (m/d/yy),
`delta_18O`, `delta_2H`, `d_excess_calculated`, `Lat_dd_WGS`,
`Long_dd_WGS`, `Elevation__ftamsl_`, `Location`, `Source`, `Project_ID`
(Water Isotopes Database project). `reference` names the publication where
the source is in the paper's reference list. Unpublished samples of the
National Park Service from other investigators ("NPS Unpublished") are
included only for the sites the paper uses (ESM Table S2 and the Birch Creek
precipitation endmember); `make_sample_tables.R` leaves out the other 59 rows,
which stay in the original `isotope.csv`.

## chemistry_kc1996.csv

Major ions, conductivity, stable isotopes and tritium of the four 1988-89
springs sampled for chemistry (Kimball and Christensen 1996). Concentrations
in mg/L, alkalinity in mg/L as CaCO3. Dates ending in `_b` are a second
sample on the same day. Tritium is given as reported (`H3_pCiL`) and in TU
(`H3_TU` = `H3_pCiL` / 3.22).

## Carbon-14 tables

| Table | Contents |
|---|---|
| `c14_kc1996.csv` | 1988-89 activity (pmc), delta-13C, apparent age, and the published corrections for each recharge scenario (Kimball and Christensen 1996) |
| `c14_2025.csv` | 2025 activity, its standard deviation, delta-13C and conventional age, with laboratory numbers (Beta Analytic), and the field pH and water temperature at sampling (2025 field summary) |
| `c14_scenarios.csv` | log PCO2 and delta-13C of dissolving minerals and gas for the five recharge scenarios |
| `c14_final_water_chemistry.csv` | site-mean chemistry of the 1988-89 springs (mmol/L), from `chemistry_kc1996.csv` |
| `c14_proxy_chemistry.csv` | group means of that chemistry, used as the final water for the 2025 samples |
