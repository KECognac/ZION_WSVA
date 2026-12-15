# Data inventory for the open-science release

Working document (18 November 2026). It lists every input that the scripts
in `paper/scripts/` and `paper/explore/navajo_spring_discharge.Rmd` read, and
how each will be provided in the public repository.

Decisions so far:

- Coordinates are kept exact for now. Rounding is decided before the public
  release.
- GNIP precipitation tritium is the one input that users download by hand
  (link and instructions in the README).
- Laboratory reports and field sheets are not published; only the tabulated
  values are.
- The exploratory Rmd is included. It runs after `run_all.R`.

Plan for each input: **commit** (curated table in `paper/data/`), **download**
(fetched by `02_download_external.R` into the git-ignored cache), **manual**
(the user downloads it), or **drop** (not used).

## Inputs copied from the shared OneDrive folder (script 01)

| Input | Read by | What it is | Plan |
|---|---|---|---|
| `Tritium/Park_Samples/Zion_Tritium.csv` | 03, `functions.R` (`read_tritium_raw`, `site_locations`) | tritium and conductivity by sample, 1988-89 and 2025, with site coordinates | **done**: `samples_tritium.csv`; coordinates in `sites.csv`; Weeping Rock dates flagged |
| `site_visit/2025_July_Zion_CEBR_PIPE_Sampling_Summary.csv` | `functions.R` (`site_locations`) | 2025 field GPS fixes and field parameters | GPS fixes **done** (`sites.csv`); field parameters still to do if cited |
| `Spring Emergence Points from google earth.kml` | 11, 19, `functions.R`, Rmd | emergence points picked from Google Earth imagery | **done**: `paper/data/emergence_points.csv` |
| `EMERGENCE_POINTS` (typed into `functions.R`) | `functions.R` | two emergence points (Birch Spring, Refrigerator Spring) | **done**: `paper/data/sites.csv` (the Birch Spring point is about 7 m from placemark EP17; the value used is kept) |
| `isotope.csv` | 06, 12, Rmd | delta-18O and delta-2H: Zion samples and precipitation endmembers from other sources | **done**: `samples_isotopes.csv` (with `reference`); the 59 unpublished third-party rows the paper does not use are left out (decided 15 December 2026); the exploratory Rmd fits its isotope-elevation line to the remaining springs |
| `Carbon_14/kimball_christensen_published_table.csv` | 05 | C-14 and corrected ages transcribed from Kimball and Christensen (1996) | **done**: `c14_kc1996.csv` (1988-89 rows only) |
| `Carbon_14/kimball_christensen_table2_chemistry.csv` | 07 | major ions transcribed from Kimball and Christensen (1996) | **done**: `chemistry_kc1996.csv` |
| `Carbon_14/final_water_chemistry_mmolL.csv`, `group_average_chemistry_mmolL.csv` | 05 | final-water chemistry for the 2025 corrections | **done**: `c14_final_water_chemistry.csv`, `c14_proxy_chemistry.csv` (recomputed from the ion table within 0.02%) |
| `Carbon_14/scenario_definitions.csv` | 05 | the five recharge scenarios of Kimball and Christensen (1996) | **done**: `c14_scenarios.csv` (gas delta-13C sign differs from the published-table transcription; flagged) |
| `Carbon_14/new_samples_c14_correction.csv` | not used | output of the earlier stand-alone correction script; superseded by the corrected model in 05 | **dropped** |
| 2025 C-14 results (Beta-764442, Beta-764272) | 05 (values typed into the script) | laboratory results | **done**: `c14_2025.csv` |
| `Tritium/GNIP WISER/*.xlsx` (5 files) | 03 | GNIP precipitation tritium (IAEA/WMO) | **manual**: README gives the WISER link, stations and the exact place to save the files |
| `geology/zion_geology_gdb_pro/zion_geology.gdb` | 09, 10, 11, 16, 19, 20, Rmd | NPS Geologic Resources Inventory map of Zion | **download** from the NPS DataStore in 02 (check the reference number and licence) |
| `Carbon_14/carbon_14_kimball_christenson.csv` | none | older transcription | drop |
| `Tritium/Park_Samples/0235 - Data Summary - Tritium.xlsm` | none | laboratory summary | drop (values already in `Zion_Tritium.csv`) |

## Inputs downloaded by `02_download_external.R` (already scripted)

NPS boundaries; USGS gages 09405500, 09405501 and canal 09405499 (daily
flows) and their basins; Watershed Boundary Dataset units; NHDPlus
flowlines; NWIS Navajo wells near Zion; NWIS Navajo springs, their
discharge, and Navajo wells and their water levels in the Four Corners
states; State Geologic Map Compilation (UT, AZ, CO); published Navajo
aquifer extent (Sweetkind and Masbruch 2020); Utah Division of Water Rights
well pages (four wells) with locations and 3DEP elevations; elevation models
(AWS terrain tiles); USGS tritium in precipitation by quadrangle; GridMET
climate; Cuthbert et al. (2019) rasters.

To do: give every time-series query a fixed end date, so a rerun asks for
the same period. Also commit `wells_utah_dwr.csv` with the values read from
the four well pages (without owner names), in case the pages change.

## The exploratory Rmd

It downloads its own regional data (NWIS, State Geologic Map Compilation,
Qfaults, 3DEP points, published extent) into `external/navajo_springs/`, and
reuses that cache. It also reads:

- pipeline outputs: `derived/utah_wells_east_zion.csv` and
  `derived/spring_heads.csv` (11), `tables/tableS3_c14_by_site.csv` and
  `derived/c14_mixing_check.csv` (05), and
  `tables/response_time_results.csv` (10);
- raw inputs listed above: `isotope.csv`, the emergence points and the Zion
  geologic map;
- cached downloads from 02: the DEMs, flowlines, NPS boundary and state
  outlines.

Nothing in it is typed in from PDFs. The Utah well water levels come from
the Division of Water Rights web pages, which 02 downloads and
`read_utah_well_log()` reads. It needs only the path changes and must run
after `run_all.R`.
