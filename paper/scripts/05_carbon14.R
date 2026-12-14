# 05_carbon14.R -- carbon-14 (paper sections 2.4, 3.2, 4.1, 4.3; ESM Tables
# S3-S4).
#
# 1. Path A ages from the published Kimball and Christensen (1996) scenarios:
#    central age = mean of Plateau 3 and 4; range = all published scenarios.
# 2. Rebuilt mass-balance correction (after the methods of Kimball and
#    Christensen 1996): recharge water in equilibrium with calcite at each
#    scenario's PCO2, then closed (carbon from CO2 at 100 pmc, carbon from
#    calcite at 0 pmc); mass transfer of calcite, dolomite, albite, halite,
#    gypsum and CO2, with all reactions proceeding together along the path
#    and precipitated calcite leaving with the activity of the water (Wigley
#    et al. 1978); carbonate carbon at 0 pmc, CO2 gas at 100 pmc; half-life
#    5,730 yr. (The earlier version gave all modern carbon 50 pmc and
#    subtracted precipitated calcite from the mineral carbon, which raised
#    A_nd by up to 28 pmc for Plateau 2-4; see 22 and 23.)
#    a. Validated against the published A_nd for the four 1988-89 springs.
#    b. Applied to the 2025 samples, with final-water chemistry bracketed by
#       the Path A and Path B group means (no major ions were measured).
# 3. Binary mixing check: A_obs = f A_modern + (1 - f) A_nd exp(-lambda t_old),
#    with A_modern = 100 pmc and f = site-mean young fraction (primary
#    estimate, and the age-model fractions of section 4.3).
#
# Outputs
#   derived: c14_model_validation.csv, c14_mixing_check.csv
#   tables:  tableS3_c14_by_site.csv, tableS4_c14_2025_scenarios.csv
# Runs after 03 and 04 (young fractions).

source("paper/scripts/00_setup.R")


# ---- Mass-balance model -----------------------------------------------------

# hard-coded equilibrium constants (standard 25 C values), copied from
# raw/Carbon_14/kimball_christensen_c14_correction.R: CO2 solubility (K0),
# carbonic acid (K1, K2), calcite solubility product (Ksp)
K0 <- 10^-1.47
K1 <- 10^-6.35
K2 <- 10^-10.33
Ksp <- 10^-8.48

# Initial water (mmol/L of Ca and of total carbon) in equilibrium with calcite
# at log PCO2 = l
initial_water <- function(l) {
  co2 <- K0 * 10^l
  h <- (2 * Ksp * K1 * co2 / K2)^(1 / 3)
  list(Ca = h / 2 * 1000, C = (h + co2) * 1000)
}

# Stoichiometry: rows = Ca, Mg, Na, Cl, SO4, C; columns = mass transfer of
# calcite, dolomite, albite, halite, gypsum, CO2
S <- matrix(c(1, 1, 0, 0, 1, 0,
              0, 1, 0, 0, 0, 0,
              0, 0, 1, 1, 0, 0,
              0, 0, 0, 1, 0, 0,
              0, 0, 0, 0, 1, 0,
              1, 2, 0, 0, 0, 1), 6, byrow = TRUE)

# Chemistry columns (mmol/L) of the final water, in the order of the rows of S
CHEM <- c("Ca_mM", "Mg_mM", "Na_mM", "Cl_mM", "SO4_mM", "C_mM")

# Corrected initial activity (And, pmc) and age (years).
#   fc        named final-water chemistry (CHEM, mmol/L)
#   l         log PCO2 of the scenario
#   c13_min, c13_gas   delta-13C of the minerals and gas (not used for the
#             activity; kept so every scenario column can be passed)
#   a14       measured carbon-14 activity (pmc)
N_STEPS <- 500   # integration steps for the simultaneous reactions
mass_balance <- function(fc, l, c13_min, c13_gas, a14) {
  iw <- initial_water(l)
  # change in each solute from the initial to the final water
  dm <- c(fc[["Ca_mM"]] - iw$Ca, fc[["Mg_mM"]], fc[["Na_mM"]],
          fc[["Cl_mM"]], fc[["SO4_mM"]], fc[["C_mM"]] - iw$C)
  a <- solve(S, dm)            # mass transfer of each phase
  # carbon added: dissolving calcite and dolomite (0 pmc), CO2 gas
  # (100 pmc); carbon removed: precipitating calcite, CO2 lost (at the
  # water's activity)
  c_dead <- max(a[1], 0) + 2 * max(a[2], 0)
  c_gas <- max(a[6], 0)
  c_out <- max(-a[1], 0) + max(-a[6], 0)
  # closed recharge water: carbon from CO2 (C - Ca) at 100 pmc, carbon from
  # calcite (Ca) at 0 pmc
  cc <- iw$C
  and <- 100 * (iw$C - iw$Ca) / iw$C
  for (k in seq_len(N_STEPS)) {
    c_new <- cc + (c_dead + c_gas) / N_STEPS
    and <- (cc * and + c_gas / N_STEPS * 100) / c_new
    cc <- c_new - c_out / N_STEPS
  }
  c(
    And = and,
    age = if (and > 0) C14_HALF_LIFE / log(2) * log(and / a14) else NA_real_
  )
}

# Run the mass balance for every row of a table that holds the chemistry
# columns, the scenario columns and a14; returns one column of the result
# ("And" or "age")
mass_balance_col <- function(d, what) {
  pmap_dbl(d, function(...) {
    r <- list(...)
    mass_balance(unlist(r[CHEM]), r$logPCO2atm, r$c13_dissolving_minerals,
                 r$c13_gas, r$a14)[[what]]
  })
}

# input tables (paper/data/; sources in paper/data/README.md)
scen <- read_csv(master_path("c14_scenarios.csv"), show_col_types = FALSE)
# published 1988-89 results and corrections (Kimball and Christensen 1996)
pub <- read_csv(master_path("c14_kc1996.csv"), show_col_types = FALSE)
# 2025 results (Beta Analytic reports)
new <- read_csv(master_path("c14_2025.csv"), show_col_types = FALSE)
fchem <- read_csv(master_path("c14_final_water_chemistry.csv"),
                  show_col_types = FALSE)
proxy <- read_csv(master_path("c14_proxy_chemistry.csv"),
                  show_col_types = FALSE)

# Measured activity and d13C of each site (one row per site, 1988-89 and
# 2025, in alphabetical order)
pub_site <- pub %>%
  bind_rows(new) %>%
  group_by(Site) %>%
  summarise(a14 = first(C14_pmc), d13C = first(C13_permil),
            apparent_age = first(Uncorrected_Age), .groups = "drop")


# ---- 1. Path A ages (published scenarios) -----------------------------------

pathA <- pub %>%
  filter(Site %in% PATH_A) %>%
  group_by(Site) %>%
  summarise(
    central = mean(C14_age_corrected[Scenario %in% c("Plateau 3", "Plateau 4")]),
    min = min(C14_age_corrected),
    max = max(C14_age_corrected),
    .groups = "drop"
  )


# ---- 2a. Validate the rebuilt model against published A_nd (1988-89) -------

# Every site with final-water chemistry x every scenario
val <- fchem %>%
  select(site, all_of(CHEM)) %>%
  cross_join(scen) %>%
  left_join(pub_site %>% select(site = Site, a14), by = "site") %>%
  mutate(And_model = mass_balance_col(pick(everything()), "And")) %>%
  left_join(pub %>%
              distinct(Site, Scenario, .keep_all = TRUE) %>%
              select(site = Site, scenario = Scenario, And_published = And_pmc),
            by = c("site", "scenario")) %>%
  select(site, scenario, a14, And_model, And_published)
write_csv(val, file.path(DER, "c14_model_validation.csv"))

# Rebuilt minus published A_nd (rebuilt rounded as published, to 0.1 pmc)
dv <- val %>%
  filter(!is.na(And_published)) %>%
  mutate(diff = round(And_model, 1) - And_published)
v_rmse <- sqrt(mean(dv$diff^2))
v_max <- max(abs(dv$diff))


# ---- 2b. 2025 samples -------------------------------------------------------

# Every 2025 sample (Beta-764442 Lower Grotto Sandtrap, 22 Jul 2025;
# Beta-764272 East Entrance Well, 24 Jul 2025) x every scenario x both
# bracketing chemistries
nb <- new %>%
  select(site = Site, a14 = C14_pmc) %>%
  cross_join(scen) %>%
  cross_join(proxy %>% select(proxy_chem = proxy_group, all_of(CHEM))) %>%
  mutate(And_pmc = round(mass_balance_col(pick(everything()), "And"), 1),
         C14_age = round(mass_balance_col(pick(everything()), "age"))) %>%
  select(site, scenario, proxy_chem, And_pmc, C14_age)
write_csv(nb, file.path(TAB, "tableS4_c14_2025_scenarios.csv"))


# ---- 3. Mixing check --------------------------------------------------------

# Site-mean primary young fraction (03) and age-model fractions (04)
yf <- read_csv(file.path(DER, "tritium_samples.csv"), show_col_types = FALSE) %>%
  filter(!is.na(Tritium)) %>%
  group_by(Location) %>%
  summarise(f = mean(yf), .groups = "drop")
bmm <- read_csv(file.path(TAB, "tableS8_tritium_age_models.csv"),
                show_col_types = FALSE)

# Old-water age for modern fraction f; NA when the modern contribution alone
# exceeds the measured activity. hard-coded: A_modern = 100 pmc
t_old <- function(and, aobs, f, am = 100) {
  d <- aobs - f * am
  if (d <= 0) NA_real_ else C14_HALF_LIFE / log(2) * log(and * (1 - f) / d)
}

mix <- pub %>%
  filter(Site %in% PATH_A, Scenario %in% c("Plateau 3", "Plateau 4")) %>%
  group_by(Site) %>%
  summarise(And = mean(And_pmc), Aobs = first(C14_pmc), .groups = "drop") %>%
  left_join(yf, by = c("Site" = "Location")) %>%
  left_join(bmm, by = c("Site" = "Location")) %>%
  mutate(
    age_no_mixing = map2_dbl(And, Aobs, t_old, f = 0),
    age_primary_f = pmap_dbl(list(And, Aobs, f), t_old),
    age_Ty2 = pmap_dbl(list(And, Aobs, BMM_f_Ty2), t_old),
    age_Ty10 = pmap_dbl(list(And, Aobs, BMM_f_Ty10), t_old),
    age_Ty20 = pmap_dbl(list(And, Aobs, BMM_f_Ty20), t_old),
    age_Ty30 = pmap_dbl(list(And, Aobs, BMM_f_Ty30), t_old)
  ) %>%
  select(Site, And, Aobs, f, starts_with("age"))
write_csv(mix, file.path(DER, "c14_mixing_check.csv"))


# ---- ESM Table S3: site-level carbon-14 -------------------------------------

s3 <- pub_site %>%
  select(Site, pmc = a14, d13C, apparent_age) %>%
  left_join(pathA, by = "Site")
write_csv(s3, file.path(TAB, "tableS3_c14_by_site.csv"))
print(as.data.frame(pathA))
print(as.data.frame(mix), digits = 5)


# ---- Regression checks against the paper ------------------------------------

check_close(c(pathA$central, pathA$min, pathA$max),
            c(4200, 1280, 3390, 300, 6290, 3690), 0.5,
            "Path A central ages and ranges")
check_close(c(v_rmse, v_max), c(2.4, 5.4), 0.05,
            "rebuilt-model match to published A_nd, RMSE and maximum (pmc)")
# no positive corrected age for the 2025 samples in any scenario
stopifnot(all(nb$C14_age < 0))

lg <- mix %>% filter(Site == "Larry's Grotto")
wr <- mix %>% filter(Site == "Weeping Rock")
check_close(c(lg$age_no_mixing, lg$age_primary_f), c(4239, 4239), 3,
            "Larry's Grotto mixing check")
# revised Dec 2026, when the 1988-89 tritium was converted from pCi/L to TU
check_close(wr$age_primary_f, 6148, 1, "Weeping Rock mixing check")
check_close(c(wr$age_Ty10, wr$age_Ty20, wr$age_Ty30), c(2929, 2561, 2654), 1,
            "Weeping Rock old-water age with age-model fractions")
check_close(c(lg$age_Ty20, lg$age_Ty10, lg$age_Ty2), c(4668, 4781, 5600), 1,
            "Larry's Grotto old-water age with age-model fractions")
