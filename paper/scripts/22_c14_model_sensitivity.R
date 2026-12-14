# 22_c14_model_sensitivity.R -- sensitivity of the carbon-14 initial activity
# (A_nd) and corrected ages to the assumptions of the mass-balance model in
# 05 (exploratory; it does not change Table S4).
#
# The model of 05 subtracts precipitated calcite from the "dead" carbon pool,
# so A_nd can exceed the 50 pmc of its modern pool when calcite precipitates,
# and it has no delta-13C check. This script:
#   1. Fixes the carbon bookkeeping. Carbon added to the water (dissolving
#      calcite or dolomite, CO2 gained along the path) is mixed in with its
#      own C-14 and delta-13C; carbon removed (precipitating calcite, CO2
#      lost) leaves at the composition of the water, so it does not change
#      the C-14 activity and shifts delta-13C only by the calcite-bicarbonate
#      fractionation.
#   2. Computes the delta-13C of the final water, as a check against the
#      measured value.
#   3. Varies the assumptions:
#        sodium source:   albite (as 05 and Kimball and Christensen 1996) or
#                         cation exchange (Ca2+ taken up, 2 Na+ released)
#        temperature:     25 C (as 05) or 15 C
#        recharge water:  "KC 50 pmc"  -- the convention of 05: all modern
#                                         carbon at 50 pmc
#                         "closed"     -- equilibrated with soil CO2 and
#                                         calcite, then closed: carbon from
#                                         CO2 at 100 pmc, carbon from calcite
#                                         (equal to Ca) at 0 pmc
#                         "open"       -- dissolved carbon in isotopic
#                                         equilibrium with soil CO2 (100 pmc)
#      for each of the five recharge scenarios (c14_scenarios.csv).
#   4. Adds the Pearson delta-13C correction as a bracket that needs no major
#      ions: A_nd = 100 (d13C_sample - d13C_min) / (d13C_recharge - d13C_min),
#      with the delta-13C of the open-system recharge water.
#
# Fractionation (per mil; T in kelvin):
#   HCO3- vs CO2(g):    9483 / T - 23.89 (Mook et al. 1974)
#   CO2(aq) vs CO2(g):  -373 / T + 0.19 (standard expression; source to be
#                       confirmed before it is cited)
#   calcite vs HCO3-:   +1 (hard-coded approximation)
# Equilibrium constants: Plummer and Busenberg (1982); at 25 C they equal the
# constants of 05.
#
# Final-water chemistry: site means for the 1988-89 springs; for the 2025
# samples, which have no major ions, the two group means used in 05 and, for
# East Entrance Well, the well's own 1962 and 1990 USGS samples (Water
# Quality Portal; 1990 conductivity 396 uS/cm against 394 in 2025).
#
# Outputs
#   derived: c14_model_sensitivity.csv (every site x variant x scenario)
#   tables:  c14_model_sensitivity_summary.csv
# Runs after 05.

source("paper/scripts/00_setup.R")

# min and max that return NA (not Inf, with a warning) when nothing is left
min_na <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
max_na <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)


# ---- Chemistry and isotopes ---------------------------------------------------

# Equilibrium constants at temperature t_c (degrees C)
constants <- function(t_c) {
  t <- t_c + 273.15
  list(
    K1 = 10^(-356.3094 - 0.06091964 * t + 21834.37 / t + 126.8339 * log10(t) -
               1684915 / t^2),
    K2 = 10^(-107.8871 - 0.03252849 * t + 5151.79 / t + 38.92561 * log10(t) -
               563713.9 / t^2),
    K0 = 10^(108.3865 + 0.01985076 * t - 6919.53 / t - 40.45154 * log10(t) +
               669365 / t^2),
    Ksp = 10^(-171.9065 - 0.077993 * t + 2839.319 / t + 71.595 * log10(t)),
    eps_hco3 = 9483 / t - 23.89,
    eps_co2aq = -373 / t + 0.19
  )
}
EPS_CALCITE <- 1   # hard-coded: calcite vs HCO3- (per mil)

# Recharge water in equilibrium with calcite at log PCO2 = l (mmol/L), with
# its C-14 activity and delta-13C for each recharge assumption
recharge_water <- function(l, t_c, recharge, c13_gas, c13_min) {
  k <- constants(t_c)
  co2 <- k$K0 * 10^l                                   # mol/L
  hco3 <- (2 * k$Ksp * k$K1 * co2 / k$K2)^(1 / 3)      # mol/L
  ca <- hco3 / 2
  ctot <- hco3 + co2
  # open system: dissolved carbon in isotopic equilibrium with soil CO2
  d13_open <- c13_gas + (co2 * k$eps_co2aq + hco3 * k$eps_hco3) / ctot
  # closed: carbon from CO2 (ctot - ca) keeps its delta-13C; carbon from
  # calcite (ca) has that of the mineral
  d13_closed <- ((ctot - ca) * c13_gas + ca * c13_min) / ctot
  out <- switch(recharge,
    "KC 50 pmc" = list(a14 = 50, d13 = d13_closed),
    "closed"    = list(a14 = 100 * (ctot - ca) / ctot, d13 = d13_closed),
    "open"      = list(a14 = 100, d13 = d13_open)
  )
  c(out, Ca = ca * 1000, C = ctot * 1000, d13_open = d13_open)
}

# Stoichiometry: rows Ca, Mg, Na, Cl, SO4, C; columns calcite, dolomite,
# sodium source, halite, gypsum, CO2. The sodium source is albite (+1 Na) or
# exchange (-1 Ca, +2 Na).
stoich <- function(na_source) {
  na_col <- if (na_source == "albite") c(0, 0, 1, 0, 0, 0) else
    c(-1, 0, 2, 0, 0, 0)
  cbind(calcite = c(1, 0, 0, 0, 0, 1), dolomite = c(1, 1, 0, 0, 0, 2),
        na_source = na_col, halite = c(0, 0, 1, 1, 0, 0),
        gypsum = c(1, 0, 0, 0, 1, 0), co2 = c(0, 0, 0, 0, 0, 1))
}
CHEM <- c("Ca_mM", "Mg_mM", "Na_mM", "Cl_mM", "SO4_mM", "C_mM")

# Corrected model for one final water (`fc`, named mmol/L) and one set of
# assumptions. Returns mass transfers, A_nd (pmc) and modelled delta-13C.
N_STEPS <- 500   # integration steps for simultaneous reactions
model <- function(fc, l, c13_min, c13_gas, na_source, t_c, recharge,
                  order) {
  rw <- recharge_water(l, t_c, recharge, c13_gas, c13_min)
  dm <- c(fc[["Ca_mM"]] - rw$Ca, fc[["Mg_mM"]], fc[["Na_mM"]],
          fc[["Cl_mM"]], fc[["SO4_mM"]], fc[["C_mM"]] - rw$C)
  a <- setNames(solve(stoich(na_source), dm),
                c("calcite", "dolomite", "na_source", "halite", "gypsum",
                  "co2"))
  # carbon added by each phase (dissolution or gain only) and removed
  # (precipitation or loss)
  c_dead <- max(a[["calcite"]], 0) + 2 * max(a[["dolomite"]], 0)
  c_gas <- max(a[["co2"]], 0)
  c_ppt <- max(-a[["calcite"]], 0) + max(-a[["co2"]], 0)
  a14_gas <- if (recharge == "KC 50 pmc") 50 else 100
  if (order == "sequential") {
    # everything dissolves first, then calcite precipitates from the mixture
    c_in <- rw$C + c_dead + c_gas
    and <- (rw$C * rw$a14 + c_gas * a14_gas) / c_in
    d13_mix <- (rw$C * rw$d13 + c_dead * c13_min + c_gas * c13_gas) / c_in
    d13 <- (c_in * d13_mix - c_ppt * (d13_mix + EPS_CALCITE)) /
      (c_in - c_ppt)
  } else {
    # simultaneous: all reactions advance in fixed proportion along the
    # path (as in NETPATH, after Wigley et al. 1978), integrated in N_STEPS
    # steps; precipitate leaves at the water's current composition
    cc <- rw$C; and <- rw$a14; d13 <- rw$d13
    for (k in seq_len(N_STEPS)) {
      add_dead <- c_dead / N_STEPS
      add_gas <- c_gas / N_STEPS
      rem <- c_ppt / N_STEPS
      c_new <- cc + add_dead + add_gas
      and <- (cc * and + add_gas * a14_gas) / c_new
      d13 <- (cc * d13 + add_dead * c13_min + add_gas * c13_gas) / c_new
      d13 <- (c_new * d13 - rem * (d13 + EPS_CALCITE)) / (c_new - rem)
      cc <- c_new - rem
    }
  }
  d13 <- d13
  tibble(calcite = a[["calcite"]], dolomite = a[["dolomite"]],
         na_source_mM = a[["na_source"]], co2 = a[["co2"]],
         And = and, d13C_model = d13, d13C_recharge_open = rw$d13_open)
}


# ---- Inputs ---------------------------------------------------------------------

scen <- read_csv(master_path("c14_scenarios.csv"), show_col_types = FALSE)
pub <- read_csv(master_path("c14_kc1996.csv"), show_col_types = FALSE)
new <- read_csv(master_path("c14_2025.csv"), show_col_types = FALSE)
fchem <- read_csv(master_path("c14_final_water_chemistry.csv"),
                  show_col_types = FALSE)
proxy <- read_csv(master_path("c14_proxy_chemistry.csv"),
                  show_col_types = FALSE)

# one row per sample and final-water chemistry: measured activity and d13C
samples <- bind_rows(
  # 1988-89 springs: their own site-mean chemistry
  pub %>%
    distinct(site = Site, a14 = C14_pmc, d13C_meas = C13_permil) %>%
    inner_join(fchem %>% select(site, all_of(CHEM)), by = "site") %>%
    mutate(chem = "site mean"),
  # 2025 samples: both bracketing group chemistries
  new %>%
    select(site = Site, a14 = C14_pmc, d13C_meas = C13_permil) %>%
    cross_join(proxy %>% select(chem = proxy_group, all_of(CHEM)))
)

# East Entrance Well's own chemistry (mmol/L; C from alkalinity as in 05)
MM <- c(Ca = 40.078, Mg = 24.305, Na = 22.990, Cl = 35.453, SO4 = 96.06)
eew_own <- map_dfr(c("1962-07-06", "1990-11-14"), function(d) {
  read_wqp_sample("USGS-371400112523001", d) %>%
    transmute(chem = str_c("own ", substr(d, 1, 4)),
              Ca_mM = Ca_mgL / MM["Ca"], Mg_mM = Mg_mgL / MM["Mg"],
              Na_mM = Na_mgL / MM["Na"], Cl_mM = Cl_mgL / MM["Cl"],
              SO4_mM = SO4_mgL / MM["SO4"], C_mM = Alk_mgL_CaCO3 / 50)
})
samples <- samples %>%
  bind_rows(new %>%
              filter(Site == "East Entrance Well") %>%
              select(site = Site, a14 = C14_pmc, d13C_meas = C13_permil) %>%
              cross_join(eew_own))

variants <- expand_grid(order = c("simultaneous", "sequential"),
                        na_source = c("albite", "exchange"),
                        t_c = c(25, 15),
                        recharge = c("KC 50 pmc", "closed", "open"))


# ---- Run every combination ------------------------------------------------------

res <- samples %>%
  cross_join(scen) %>%
  cross_join(variants) %>%
  mutate(out = pmap(
    list(Ca_mM, Mg_mM, Na_mM, Cl_mM, SO4_mM, C_mM, logPCO2atm,
         c13_dissolving_minerals, c13_gas, na_source, t_c, recharge, order),
    function(Ca_mM, Mg_mM, Na_mM, Cl_mM, SO4_mM, C_mM, l, cmin, cgas, na,
             t, r, o) {
      model(c(Ca_mM = Ca_mM, Mg_mM = Mg_mM, Na_mM = Na_mM, Cl_mM = Cl_mM,
              SO4_mM = SO4_mM, C_mM = C_mM), l, cmin, cgas, na, t, r, o)
    })) %>%
  unnest(out) %>%
  mutate(
    age = if_else(And > a14, C14_HALF_LIFE / log(2) * log(And / a14),
                  NA_real_),
    d13C_misfit = d13C_model - d13C_meas,
    # Pearson correction, with the open-system recharge water. It applies
    # only when the measured delta-13C lies between the recharge water and
    # the mineral (not for soil CO2 of -7 per mil, Plateau 1 and Outcrop,
    # whose recharge water is heavier than every sample)
    pearson_ok = (d13C_meas - d13C_recharge_open) *
      (c13_dissolving_minerals - d13C_meas) > 0,
    And_pearson = if_else(pearson_ok,
                          100 * (d13C_meas - c13_dissolving_minerals) /
                            (d13C_recharge_open - c13_dissolving_minerals),
                          NA_real_),
    age_pearson = if_else(And_pearson > a14,
                          C14_HALF_LIFE / log(2) * log(And_pearson / a14),
                          NA_real_)
  )
write_csv(res %>% select(-all_of(CHEM)),
          file.path(DER, "c14_model_sensitivity.csv"))


# ---- Checks ---------------------------------------------------------------------

# 1. with the convention of 05 (albite, 25 C, KC 50 pmc), the corrected
#    bookkeeping must equal 05 wherever 05 had no calcite precipitation, and
#    can never exceed 50 pmc
kc <- res %>% filter(na_source == "albite", t_c == 25,
                     recharge == "KC 50 pmc")
stopifnot(all(kc$And <= 50 + 1e-9))

# 2. against the published A_nd (1988-89 springs)
val <- kc %>%
  filter(chem == "site mean") %>%
  inner_join(pub %>% distinct(site = Site, scenario = Scenario,
                              And_pub = And_pmc, d13C_pub = C13_calculated),
             by = c("site", "scenario")) %>%
  filter(!is.na(And_pub)) %>%
  transmute(site, scenario, order, And = round(And, 1), And_pub,
            diff = round(And - And_pub, 1), d13C_model = round(d13C_model, 2),
            d13C_pub, d13C_meas)
message("Corrected model (05 convention) vs published A_nd:")
print(as.data.frame(val))


# ---- Summary ----------------------------------------------------------------------

# For each sample, chemistry and variant: range of A_nd and age over the five
# scenarios, and the scenarios whose modelled delta-13C is within 2 per mil
# of the measured value
summary_tab <- res %>%
  group_by(site, chem, order, na_source, t_c, recharge) %>%
  summarise(
    And_min = min(And), And_max = max(And),
    age_min = min_na(age), age_max = max_na(age),
    n_d13C_ok = sum(abs(d13C_misfit) <= 2),
    d13C_ok_scenarios = str_c(scenario[abs(d13C_misfit) <= 2],
                              collapse = ", "),
    age_d13C_ok_min = min_na(age[abs(d13C_misfit) <= 2]),
    age_d13C_ok_max = max_na(age[abs(d13C_misfit) <= 2]),
    .groups = "drop"
  )
write_csv(summary_tab, file.path(TAB, "c14_model_sensitivity_summary.csv"))

pearson <- res %>%
  filter(pearson_ok) %>%
  distinct(site, scenario, t_c, d13C_meas, a14, And_pearson, age_pearson) %>%
  group_by(site, t_c) %>%
  summarise(scenarios = str_c(unique(scenario), collapse = ", "),
            And_pearson_min = min(And_pearson),
            And_pearson_max = max(And_pearson),
            age_pearson_min = min_na(age_pearson),
            age_pearson_max = max_na(age_pearson),
            .groups = "drop")
message("Pearson correction (range over scenarios):")
print(as.data.frame(pearson), digits = 4)
message("Sensitivity written to ", DER, " and ", TAB)
