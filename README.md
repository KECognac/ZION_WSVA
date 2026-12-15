# ZION_WSVA

Zion water supply vulnerability analysis for the main canyon system: the tracer, spring and baseflow analyses
for Zion Canyon, Utah, USA, of the paper

> Cognac KE, Willi K. Using environmental tracers and groundwater flow modeling to evaluate the vulnerability of
> springs to recharge change in Zion Canyon, Utah, USA. *Hydrogeology Journal* (submitted).

The groundwater flow model of the paper (MODFLOW 6, PEST++ IES, MODPATH 7) is in the companion repository
[navajo_gw_model](https://github.com/KECognac/navajo_gw_model). The versions of both repositories used in the
paper, with the model input files and the calibrated parameter ensemble, are archived on Zenodo (DOI to be added).

## Contents

| Folder | What it holds |
|---|---|
| `paper/scripts/` | R scripts for the tritium, carbon-14, stable-isotope, major-ion, seasonal, spring-emergence and baseflow analyses (`run_all.R` runs them in order); `merged/` makes the figures and tables of the paper that do not come from the flow model |
| `paper/R/` | shared functions |
| `paper/data/` | curated input tables (sites, emergence points, samples), each with its source; described in `paper/data/README.md` |
| `paper/explore/navajo_spring_discharge.Rmd` | regional Navajo spring and water-level analysis; it writes the input tables of the flow model (`navajo_model_inputs/`) |
| `paper/DATA_INVENTORY.md` | every input the scripts read and how it is provided |
| `src/` | shared National Park Service water-supply code (water balance, water rights) used in other parks' analyses; not used by the paper |
| `Reports/` | earlier exploratory reports |

`paper/README.md` gives the run order and maps each figure and table of the paper and of the electronic
supplementary material (ESM) to the script that makes it.

## Reproducing the analyses

Run everything from the repository root (open `ZION_WSVA.Rproj` in RStudio). The R packages are listed in
`paper/README.md`, with the versions used in `paper/sessionInfo.txt`. Script 23 also needs the USGS PHREEQC 3
batch program; the `merged/` scripts need Python and a checkout of `navajo_gw_model` beside this repository.

The scripts read and write a data folder, `data/park/ZION/paper/data/` (git-ignored), with three parts:

- `raw/`: inputs that are not downloaded by the scripts. Script 01 copies them from the authors' shared folder.
  Two are public and must be downloaded by hand:
  - GNIP precipitation tritium from the IAEA/WMO WISER portal (free account), saved as `.xlsx` files in
    `raw/Tritium/GNIP WISER/` (the stations are listed in `paper/scripts/03_tritium.R`);
  - the NPS Geologic Resources Inventory digital geologic map of Zion National Park (NPS DataStore), saved as
    `raw/geology/zion_geology_gdb_pro/zion_geology.gdb`.
- `external/`: public data downloaded and cached by `02_download_external.R` (USGS NWIS streamflow, springs and
  water levels, Water Quality Portal, NHDPlus, Watershed Boundary Dataset, terrain tiles, NPS boundaries, State
  Geologic Map Compilation, GridMET, Utah Division of Water Rights well logs and the published datasets cited in
  the paper).
- `derived/`: intermediate results written by the scripts.

Then run

```bash
Rscript paper/scripts/run_all.R
```

followed by `paper/explore/navajo_spring_discharge.Rmd` and the scripts in `paper/scripts/merged/`. Each script
prints `[OK]`/`[DIFF]` checks against the values reported in the paper. Web services update (for example new NWIS
water levels), so a rerun with fresh downloads can differ slightly from the paper. If a download fails because a
service is down (the NPS DataStore was unavailable on 15 December 2026), run `run_all.R` again later; finished
downloads are kept.

## Data

Every sample value used in the paper is listed in Table 1 of the paper and in the ESM. The tables in `paper/data/`
hold the tritium, conductivity, carbon-14, major-ion and stable-isotope samples, the site coordinates and the
spring emergence points, each with its source; the 1988–1989 samples are from Kimball and Christensen (1996).
Laboratory reports and field sheets are not included. Unpublished stable-isotope samples from other investigators are
included only for the sites the paper uses.

## Citation

Please cite the paper and this software (`CITATION.cff`).
