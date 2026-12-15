# make_sample_tables.R -- build the sample tables in paper/data/ from the
# original inputs. Maintainer only: it reads the private raw copies (made by
# 01_copy_raw_data.R), which are not in the public repository. The public
# scripts read only the tables it writes.
#
# The tables keep the column names the scripts already use, and add the
# source of each row. Values are copied unchanged, except that the 1988-89
# tritium is converted from pCi/L to TU (see below); checks below confirm that
# transcriptions agree with each other.
#
# Outputs (paper/data/)
#   samples_tritium.csv          tritium and specific conductivity by sample
#   samples_isotopes.csv         delta-18O and delta-2H by sample (all sources)
#   chemistry_kc1996.csv         major ions, 1988-89 (Kimball and Christensen
#                                1996)
#   c14_kc1996.csv               carbon-14 and published corrections, 1988-89
#                                (Kimball and Christensen 1996)
#   c14_2025.csv                 carbon-14, 2025 (Beta Analytic)
#   c14_scenarios.csv            the five recharge scenarios
#   c14_final_water_chemistry.csv  site-mean chemistry, 1988-89 springs (mmol/L)
#   c14_proxy_chemistry.csv      group-mean chemistry used for the 2025 samples
#
# Run from the repository root:
#   Rscript paper/scripts/maintainer/make_sample_tables.R

source("paper/scripts/00_setup.R")

MASTER_DIR <- "paper/data"
KC1996 <- "Kimball and Christensen (1996)"
# write a table with empty cells for missing values
write_master <- function(d, name) {
  write_csv(d, file.path(MASTER_DIR, name), na = "")
  message("wrote ", name, " (", nrow(d), " rows)")
}


# ---- Tritium and specific conductivity --------------------------------------

# Zion_Tritium.csv, one row per sample. Its coordinates are in sites.csv and
# its carbon-14 column (published corrected ages, repeated per sample) is not
# used, so both are left out. Site names are as used in the paper.
# hard-coded: two Weeping Rock dates in Zion_Tritium.csv that are wrong.
# The USGS record of these samples (Water Quality Portal site
# 11NPSWRD_WQX-ZION_USGS_WR) and both transcriptions of Kimball and
# Christensen (1996) (major ions, stable isotopes) date the 9.3 pCi/L /
# 1,079 uS/cm sample 16 Feb 1989 and the 1,233 uS/cm sample 4 May 1989;
# Zion_Tritium.csv has 1 Feb and 16 Feb 1989. Checked below.
DATE_FIXES <- tribble(
  ~site,          ~date_recorded,         ~date_fixed,            ~cond_uScm,
  "Weeping Rock", as.Date("1989-02-01"),  as.Date("1989-02-16"),  1079,
  "Weeping Rock", as.Date("1989-02-16"),  as.Date("1989-05-04"),  1233
)

# Units: the 1988-89 tritium in Zion_Tritium.csv and in the transcription of
# Kimball and Christensen (1996) is in pCi/L, although the transcription labels
# it H3_TU. Table 2 of the paper gives it in picocuries, its text in pCi/L, and
# the Water Quality Portal lists the same numbers in pCi/L. It is divided by
# PCI_PER_TU here (corrected Dec 2026; the values were used as TU before). The
# 2025 values were reported in TU.
tritium <- read_csv(raw_path("Tritium/Park_Samples/Zion_Tritium.csv"),
                    show_col_types = FALSE) %>%
  transmute(
    site = recode(Location, !!!SITE_RENAME),
    name_recorded = Location,
    date_recorded = as.Date(Date, "%m/%d/%y"),
    tritium_recorded = Tritium,
    cond_uScm = Cond
  ) %>%
  left_join(DATE_FIXES, by = c("site", "date_recorded", "cond_uScm")) %>%
  mutate(
    date = coalesce(date_fixed, date_recorded),
    campaign = if_else(lubridate::year(date) < 2000, "1988-89", "2025"),
    tritium_pCiL = if_else(campaign == "1988-89", tritium_recorded, NA_real_),
    tritium_TU = if_else(campaign == "1988-89",
                         round(tritium_recorded / PCI_PER_TU, 3),
                         tritium_recorded),
    source = "Zion_Tritium.csv (project compilation)",
    note = case_when(
      campaign == "2025" ~ str_c(
        "Date as recorded in Zion_Tritium.csv; the 2025 field summary gives ",
        "collection dates of 22-24 July 2025."),
      !is.na(date_fixed) ~ str_c(
        "Date corrected from ", format(date_recorded, "%d %b %Y"),
        " in Zion_Tritium.csv to the date of the USGS record (Water Quality ",
        "Portal) and Kimball and Christensen (1996)."),
      is.na(tritium_recorded) ~ "Conductivity-only field visit.",
      TRUE ~ NA_character_
    )
  ) %>%
  select(site, name_recorded, date, tritium_TU, tritium_pCiL, cond_uScm,
         campaign, source, note)
stopifnot(sum(str_detect(tritium$note, "corrected"), na.rm = TRUE) == 2)

# check: the corrected dates and conductivities agree with the USGS record
wqp_wr <- read_csv(ext_path("wqp_zion_chemistry.csv"), show_col_types = FALSE) %>%
  filter(site_id == "11NPSWRD_WQX-ZION_USGS_WR",
         characteristic == "Specific conductance") %>%
  select(date, cond_wqp = value)
chk <- DATE_FIXES %>% inner_join(wqp_wr, by = c("date_fixed" = "date"))
stopifnot(nrow(chk) == 2, all(chk$cond_uScm == chk$cond_wqp))

# check: the 1988-89 tritium and conductivity agree with the major-ion
# transcription of Kimball and Christensen (1996) wherever both have a value
# on the same date
kc_chem <- read_csv(raw_path("Carbon_14/kimball_christensen_table2_chemistry.csv"),
                    show_col_types = FALSE)
kc_h3 <- kc_chem %>%
  transmute(site, date = as.Date(str_remove(date, "_b$"), "%m/%d/%y"),
            H3_pCiL = H3_TU, cond_uScm)
both <- tritium %>%
  inner_join(kc_h3, by = c("site", "date"), relationship = "many-to-many",
             suffix = c("", "_kc")) %>%
  # duplicate samples on one day pair with either duplicate; keep matches
  group_by(site, date, tritium_pCiL, cond_uScm) %>%
  summarise(h3_match = any(H3_pCiL %in% tritium_pCiL | is.na(H3_pCiL)),
            cond_match = any(cond_uScm_kc == cond_uScm), .groups = "drop")
message(sprintf(
  "tritium rows also in the Kimball and Christensen transcription: %d; tritium agrees: %d; conductivity agrees: %d",
  nrow(both), sum(both$h3_match), sum(both$cond_match)))
both %>% filter(!h3_match | !cond_match) %>% as.data.frame() %>% print()


# ---- Stable isotopes ----------------------------------------------------------

# isotope.csv: every column kept as is; `reference` added where the source is
# a publication in the paper's reference list
isotopes <- read_csv(raw_path("isotope.csv"), show_col_types = FALSE,
                     col_types = cols(.default = col_character())) %>%
  mutate(reference = case_when(
    Source == "Kimball & Christensen, 1996." ~ KC1996,
    # hard-coded: waterisotopes.org project 14 is the Cedar City event
    # precipitation of Friedman et al. (2002)
    Source == "WaterIsotope.org" & Project_ID == "14" ~
      "Friedman et al. (2002), via the Water Isotopes Database (waterisotopes.org)",
    TRUE ~ NA_character_
  ))
# every Cedar City sample is from that project
stopifnot(all(isotopes$Project_ID[which(str_detect(
  isotopes$Location, regex("^Cedar City", ignore_case = TRUE)))] == "14"))
# Unpublished NPS samples from other investigators are released only where the
# paper uses them (ESM Table S2 and the endmembers); the rest stay in the
# original isotope.csv. hard-coded: the Location labels used by
# 06_stable_isotopes.R, 12_figures_main.R and merged/m03_esm_figs_S2_S3.R.
PAPER_ISOTOPE_LABELS <- c(
  "Echo Canyon Spring", "Weeping Rock (spring)", "Weeping Rock", "The Grotto",
  "Refridgerator Spring", "Larry's Grotto", "Birch Spring Box",
  "Birch Spring upper sediment trap (spring box)", "East Entrance Well",
  "Lower Grotto Spring Box", "Upper Grotto Spring Box",
  "Upper Grotto Spring; ZION_S0002", "Lower Grotto sediment trap (spring box)",
  "Upper Grotto sediment trap (spring box)", "Upper Grotto hanging garden",
  "Taylor Creek Well", "SNOW PILE NEAR WEEPING ROCK")
n_before <- nrow(isotopes)
isotopes <- isotopes %>%
  mutate(.loc = str_trim(str_remove(replace_na(Location, ""), ",.*"))) %>%
  filter(!Source %in% c("NPS Unpublished",
                        "NPS Unpublished- Smith_La Verkin Creeks") |
           .loc %in% PAPER_ISOTOPE_LABELS |
           str_starts(.loc, "Birch Creek Precipitation")) %>%
  select(-.loc)
message("isotopes: ", n_before - nrow(isotopes),
        " unpublished third-party rows not used in the paper left out")
message("isotope sources:")
isotopes %>% count(Source, reference) %>% as.data.frame() %>% print()


# ---- Major ions, 1988-89 ------------------------------------------------------

# H3_TU in the transcription holds pCi/L (see the units note above)
chemistry <- kc_chem %>%
  rename(H3_pCiL = H3_TU) %>%
  mutate(H3_TU = round(H3_pCiL / PCI_PER_TU, 3), .after = H3_pCiL) %>%
  mutate(source = KC1996,
         note = if_else(str_ends(date, "_b"),
                        "Second sample on the same date.", NA_character_))


# ---- Carbon-14 ----------------------------------------------------------------

pub <- read_csv(raw_path("Carbon_14/kimball_christensen_published_table.csv"),
                show_col_types = FALSE)
# 1988-89 springs only: the published scenarios
c14_kc <- pub %>%
  filter(!Site %in% c("East Entrance Well", "Lower Grotto")) %>%
  mutate(source = KC1996)
stopifnot(nrow(c14_kc) == 20)

# hard-coded from the Beta Analytic reports (previously typed into 05): the
# sample names follow 05 and Table S3
c14_2025 <- tribble(
  ~Site,                ~lab_no,       ~sample_date, ~C14_pmc, ~C14_pmc_sd,
  ~C13_permil, ~Uncorrected_Age,
  "Lower Grotto",       "Beta-764442", "2025-07-22", 57.82, 0.21, -9.15, 4400,
  "East Entrance Well", "Beta-764272", "2025-07-24", 83.29, 0.30, -10.24, 1470
) %>%
  mutate(sample_date = as.Date(sample_date),
         source = "Beta Analytic radiocarbon dating reports (2025)",
         note = if_else(Site == "Lower Grotto",
                        "Lower Grotto Sandtrap in sites.csv.", NA_character_))

# check: the 2025 values agree with the rows of the published-table file
pub25 <- pub %>%
  filter(Site %in% c14_2025$Site) %>%
  distinct(Site, C14_pmc, C13_permil, Uncorrected_Age)
chk <- c14_2025 %>% inner_join(pub25, by = "Site", suffix = c("", "_pub"))
stopifnot(nrow(chk) == 2,
          all(chk$C14_pmc == chk$C14_pmc_pub),
          all(chk$C13_permil == chk$C13_permil_pub),
          all(chk$Uncorrected_Age == chk$Uncorrected_Age_pub))

# check: the 2025 sample dates agree with the 2025 field summary
field <- read_csv(
  raw_path("site_visit/2025_July_Zion_CEBR_PIPE_Sampling_Summary.csv"),
  show_col_types = FALSE
) %>%
  mutate(location = str_trim(location))
field_c14 <- field %>%
  filter(location %in% c("Lower Grotto Spring", "East Entrance Well")) %>%
  transmute(Site = recode(location, "Lower Grotto Spring" = "Lower Grotto"),
            field_date = as.Date(carbon_14_sample_date, "%m/%d/%y"))
chk <- c14_2025 %>% inner_join(field_c14, by = "Site")
stopifnot(nrow(chk) == 2, all(chk$sample_date == chk$field_date))

# field pH and water temperature at the time of sampling (2025 field
# summary), used by the PHREEQC models (23)
c14_2025 <- c14_2025 %>%
  left_join(field %>%
              filter(location %in% c("Lower Grotto Spring",
                                     "East Entrance Well")) %>%
              transmute(Site = recode(location,
                                      "Lower Grotto Spring" = "Lower Grotto"),
                        pH_field = ph, temp_field_c = temp_c),
            by = "Site") %>%
  relocate(source, note, .after = last_col())
stopifnot(!anyNA(c14_2025$pH_field))

scenarios <- read_csv(raw_path("Carbon_14/scenario_definitions.csv"),
                      show_col_types = FALSE) %>%
  mutate(source = KC1996)
# the transcribed scenario parameters, against the published-table file
sc_pub <- c14_kc %>%
  distinct(scenario = Scenario, logPCO2_pub = LogPCO2atm,
           c13_min_pub = C13_dissolving_minerals, c13_gas_pub = C13_gas)
sc_chk <- scenarios %>% inner_join(sc_pub, by = "scenario")
message("scenario parameters that differ between the two transcriptions:")
sc_chk %>%
  filter(logPCO2atm != logPCO2_pub | c13_dissolving_minerals != c13_min_pub |
           c13_gas != c13_gas_pub) %>%
  as.data.frame() %>%
  print()

# site-mean chemistry (mmol/L) and its group means, with a check that they
# follow from the major-ion table: mean mg/L over each site's samples divided
# by the molar mass; C from alkalinity (mg/L as CaCO3 / 50)
final_chem <- read_csv(raw_path("Carbon_14/final_water_chemistry_mmolL.csv"),
                       show_col_types = FALSE)
proxy_chem <- read_csv(raw_path("Carbon_14/group_average_chemistry_mmolL.csv"),
                       show_col_types = FALSE)
# hard-coded molar masses (g/mol)
MM <- c(Ca = 40.078, Mg = 24.305, Na = 22.990, K = 39.098, Cl = 35.453,
        SO4 = 96.06)
recalc <- kc_chem %>%
  group_by(site) %>%
  summarise(across(c(Ca_mgL, Mg_mgL, Na_mgL, K_mgL, Cl_mgL, SO4_mgL,
                     Alk_mgL_CaCO3), ~ mean(.x, na.rm = TRUE)),
            .groups = "drop") %>%
  transmute(site, Ca_r = Ca_mgL / MM["Ca"], Mg_r = Mg_mgL / MM["Mg"],
            Na_r = Na_mgL / MM["Na"], K_r = K_mgL / MM["K"],
            Cl_r = Cl_mgL / MM["Cl"], SO4_r = SO4_mgL / MM["SO4"],
            C_r = Alk_mgL_CaCO3 / 50)
fc <- final_chem %>% inner_join(recalc, by = "site")
rel <- with(fc, abs(c(Ca_mM / Ca_r, Mg_mM / Mg_r, Na_mM / Na_r, K_mM / K_r,
                      Cl_mM / Cl_r, SO4_mM / SO4_r, C_mM / C_r) - 1))
message(sprintf("final-water chemistry vs recomputed means: max relative difference %.2g (%d sites)",
                max(rel), nrow(fc)))
final_chem <- final_chem %>%
  mutate(source = str_c("Site means of chemistry_kc1996.csv (", KC1996, ")"))
proxy_chem <- proxy_chem %>%
  mutate(source = "Means of the member sites in c14_final_water_chemistry.csv")


# ---- Write --------------------------------------------------------------------

dir.create(MASTER_DIR, showWarnings = FALSE)
write_master(tritium, "samples_tritium.csv")
write_master(isotopes, "samples_isotopes.csv")
write_master(chemistry, "chemistry_kc1996.csv")
write_master(c14_kc, "c14_kc1996.csv")
write_master(c14_2025, "c14_2025.csv")
write_master(scenarios, "c14_scenarios.csv")
write_master(final_chem, "c14_final_water_chemistry.csv")
write_master(proxy_chem, "c14_proxy_chemistry.csv")
