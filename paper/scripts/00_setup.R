# 00_setup.R -- packages, paths and shared settings for the Zion multi-tracer
# paper. Every numbered script sources this file. Run all scripts from the
# repository root (ZION_WSVA/), for example:
#   Rscript paper/scripts/03_tritium.R
#
# Curated input tables (site locations, ...) are in paper/data/, committed to
# the repository and described in paper/data/README.md.
# Data layout (all under the symlinked data directory):
#   data/park/ZION/paper/data/raw/       copies of the original inputs
#                                        (read-only)
#   data/park/ZION/paper/data/external/  cached downloads from web services
#   data/park/ZION/paper/data/derived/   intermediate results written by the
#                                        scripts
# Outputs (figures and tables for the manuscript) go to paper/outputs/.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
})


# ---- Paths ------------------------------------------------------------------

MASTER <- "paper/data"   # curated input tables, committed to the repository
DATA <- "data/park/ZION/paper/data"
RAW  <- file.path(DATA, "raw")
EXT  <- file.path(DATA, "external")
DER  <- file.path(DATA, "derived")
OUT  <- "paper/outputs"
FIG  <- file.path(OUT, "figures")
TAB  <- file.path(OUT, "tables")
# create any folder that does not exist yet
walk(c(RAW, EXT, DER, FIG, TAB), dir.create, recursive = TRUE,
     showWarnings = FALSE)


# ---- Constants --------------------------------------------------------------

UTM <- 26912            # NAD83 / UTM zone 12N, used for all areas and distances
H3_HALF_LIFE <- 12.32   # tritium half-life, years (Lucas and Unterweger 2000)
# Tritium activity of 1 TU, pCi per kg of water: one tritium atom per 10^18 H
# atoms with the half-life above. The 1988-89 tritium was reported in pCi/L.
PCI_PER_TU <- 3.22
C14_HALF_LIFE <- 5730   # carbon-14 half-life used by Kimball and Christensen
                        # (1996)
SEED <- 20261006        # fixed seed for every Monte Carlo step
FT_TO_M <- 0.3048
CFS_TO_LPS <- 28.3168   # ft3/s to L/s

# hard-coded NWIS aquifer codes for the Navajo Sandstone: both spellings of
# the Navajo (220NVJO, 220NAVJ), the 227 variant used for a few Utah sites, and
# the Glen Canyon Group (227GLNC) (02, 21)
NAVAJO_AQUIFER_CODES <- c("220NVJO", "220NAVJ", "227NVJO", "227GLNC")
# the Four Corners states, where the Navajo Sandstone crops out (02, 21)
FOUR_CORNERS <- c("Utah", "Arizona", "Colorado", "New Mexico")
# hard-coded: Utah Division of Water Rights wells east of Zion Canyon that
# reach the top of the Navajo or below (well identification numbers; 02, 11).
# 5218 is NWIS East Entrance Well (C-41- 9)20bdb- 1; 3060 is open in the
# Navajo; 428956 and 439120, about 1 km from the two shallow NWIS wells at the
# East Entrance, show that their water is perched (see 11)
UTAH_WELL_WINS <- c(5218, 3060, 428956, 439120)


# ---- Site groups used throughout --------------------------------------------

# hard-coded site names; they must match the Location column of
# Zion_Tritium.csv
REPEAT_SPRINGS <- c("Echo Canyon Spring", "Weeping Rock", "The Grotto",
                    "Refrigerator Spring", "Larry's Grotto")   # sampled 1988-89
ZC_2025 <- c("Birch Spring", "East Entrance Well",
             "Lower Grotto Sandtrap")                          # sampled 2025
# Outside Zion Canyon: reported, never assigned a flow path
KOLOB <- "Taylor Creek Well"
# Conductivity > 1,000 uS/cm (Kimball and Christensen 1996)
PATH_A <- c("Larry's Grotto", "Weeping Rock")


# ---- Figure theme shared by all non-map figures -----------------------------

# `base` is the base font size in points.
theme_paper <- function(base = 8.5) {
  theme_minimal(base_family = "Arial", base_size = base) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey88", linewidth = 0.3),
      axis.line = element_line(color = "grey30", linewidth = 0.3),
      legend.title = element_text(face = "bold"),
      plot.title = element_text(size = base + 0.5)
    )
}

# ESM figures at final size: every label 8 pt (theme_minimal shrinks tick, legend and strip text to 80% of the base)
PT8 <- 8 / ggplot2::.pt   # geom_text / annotate size (mm) for 8 pt
theme_esm <- function() {
  theme_paper(8) +
    theme(axis.text = element_text(size = 8), axis.title = element_text(size = 8),
          legend.text = element_text(size = 8), legend.title = element_text(size = 8, face = "bold"),
          strip.text = element_text(size = 8), plot.title = element_text(size = 8.5),
          plot.subtitle = element_text(size = 8), plot.caption = element_text(size = 8))
}

# ---- Shared helper functions ------------------------------------------------

source("paper/R/functions.R")
