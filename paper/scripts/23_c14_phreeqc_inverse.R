# 23_c14_phreeqc_inverse.R -- PHREEQC inverse models for the carbon-14
# correction (exploratory; it does not change Tables S3-S4).
#
# For each final water and recharge scenario, PHREEQC (Parkhurst and Appelo
# 2013) finds every set of phase mole transfers that turns the recharge water
# into the final water within the analytical uncertainty, honouring the mole
# balance of Ca, Mg, Na, Cl, S and C, charge and delta-13C. Compared with the
# mass balance of 05 and 22, it adds activity corrections, total dissolved
# carbon computed from alkalinity and pH, uncertainty on every concentration,
# a delta-13C constraint, and cation exchange as the sodium source (albite
# cannot be constrained without silica, which was not measured). The setup
# follows example 18 of the PHREEQC distribution (Madison aquifer).
#
#   Recharge water: pure water equilibrated with calcite at the scenario's
#     log PCO2 (computed by PHREEQC), then closed: delta-13C is the mix of
#     carbon from soil CO2 and from calcite. Its C-14 activity is
#     100 pmc x (C - Ca) / C, the "closed" recharge of 22, which best
#     reproduces the published A_nd there.
#   Phases: calcite (dissolving, delta-13C of the scenario's minerals);
#     calcite precipitating (delta-13C between the recharge and final water,
#     plus 1 per mil); dolomite (dissolving, minerals); gypsum and halite
#     (dissolving); CO2 gas (gained, delta-13C of the scenario's gas); and a
#     sodium source, either Ca-Na exchange (CaX2, NaX) or silicate weathering
#     as in Kimball and Christensen (1996). Albite weathering adds Na+ and
#     alkalinity without changing total carbon (NaAlSi3O8 + CO2 + H2O ->
#     Na+ + HCO3- + kaolinite + silica); without silica data it is
#     represented by a pseudo-phase that releases NaOH.
#   A_nd: the carbon added by each phase in each model, integrated with
#     simultaneous reactions as in 22 (carbonate carbon 0 pmc, CO2 gas
#     100 pmc; precipitated carbon leaves at the water's activity).
#
# Final waters: the 1988-89 site means (chemistry_kc1996.csv; temperature
# not reported, so 25 and 15 C are tried); for the 2025 samples, the two
# group-mean chemistries of 05 with the field pH and temperature; and for
# East Entrance Well, its own 1962 and 1990 USGS samples (Water Quality
# Portal), with their pH (1990: mean of 7.1 and 7.3) and the 1990
# temperature (21 C; none reported in 1962, so the 2025 field value).
#
# Needs the PHREEQC batch program (USGS, version 3). Set PHREEQC_BIN and
# PHREEQC_DB if it is not at ~/.local/phreeqc.
#
# Outputs
#   derived: c14_phreeqc_models.csv (one row per model)
#   tables:  c14_phreeqc_summary.csv
# Runs after 05.

source("paper/scripts/00_setup.R")

PHREEQC_BIN <- Sys.getenv("PHREEQC_BIN",
                          path.expand("~/.local/phreeqc/bin/phreeqc"))
PHREEQC_DB <- Sys.getenv(
  "PHREEQC_DB",
  path.expand("~/.local/phreeqc/share/doc/phreeqc/database/phreeqc.dat"))
if (!file.exists(PHREEQC_BIN) || !file.exists(PHREEQC_DB)) {
  stop("PHREEQC not found; set PHREEQC_BIN and PHREEQC_DB")
}

UNCERTAINTY <- 0.05   # fractional uncertainty of every concentration
N_STEPS <- 500        # integration steps for A_nd


# ---- Running PHREEQC ------------------------------------------------------------

# Run one PHREEQC input (a character vector of lines); return the output
# lines and, if requested, the selected-output table
run_phreeqc <- function(input, sel = FALSE) {
  d <- tempfile("phreeqc")
  dir.create(d)
  writeLines(input, file.path(d, "in.pqi"))
  # PHREEQC writes the selected output relative to its working directory
  status <- withr::with_dir(d, system2(PHREEQC_BIN,
                                       c("in.pqi", "out.pqo", PHREEQC_DB),
                                       stdout = FALSE, stderr = FALSE))
  out <- readLines(file.path(d, "out.pqo"))
  if (any(str_detect(out, "^ERROR"))) {
    stop("PHREEQC error:\n", str_c(str_subset(out, "ERROR"), collapse = "\n"))
  }
  list(out = out,
       sel = if (sel) read.table(file.path(d, "sel.txt"), header = TRUE)
             else NULL)
}

# Recharge water: pure water in equilibrium with calcite and CO2 gas at
# log PCO2 = l and temperature t_c. Returns Ca and C (mmol/kgw) and pH.
recharge_water <- function(l, t_c) {
  r <- run_phreeqc(c(
    "SOLUTION 1", sprintf("    temp %g", t_c),
    "EQUILIBRIUM_PHASES 1", "    Calcite 0 10",
    sprintf("    CO2(g) %g 10", l),
    "SELECTED_OUTPUT", "    -file sel.txt", "    -totals Ca C(4)",
    "    -pH true", "END"), sel = TRUE)
  last <- tail(r$sel, 1)
  list(Ca = last$Ca * 1000, C = last$C.4. * 1000, pH = last$pH)
}

# Phase mole transfers (mmol/kgw) of every model in an inverse-modelling
# output; one row per model and phase
parse_models <- function(out) {
  starts <- which(str_detect(out, "^Phase mole transfers:"))
  map_dfr(seq_along(starts), function(m) {
    rows <- out[(starts[m] + 1):length(out)]
    rows <- rows[seq_len(which(rows == "")[1] - 1)]
    f <- str_split_fixed(str_trim(rows), "\\s+", 5)
    tibble(model = m, phase = f[, 1],
           transfer = as.numeric(f[, 2]) * 1000,
           min = as.numeric(f[, 3]) * 1000,
           max = as.numeric(f[, 4]) * 1000)
  })
}

# One inverse model run. `final` holds the final-water input lines (units,
# temp, pH, concentrations); d13 values in per mil.
inverse_models <- function(rw, t_c, d13_recharge, final, d13_final,
                           c13_min, c13_gas, na_source) {
  na_phases <- if (na_source == "exchange") {
    c("        CaX2", "        NaX")
  } else {
    "        Na_silicate  dis"
  }
  d13_ppt <- (d13_recharge + d13_final) / 2 + 1
  input <- c(
    "PHASES", "   Calcite_ppt", "        CaCO3 = CO3-2 + Ca+2",
    "        -log_k -8.48",
    "   Na_silicate", "        NaOH = Na+ + OH-", "        -log_k 0",
    "SOLUTION 1 Recharge water", "    units mmol/kgw",
    sprintf("    temp %g", t_c), sprintf("    pH %.5f", rw$pH),
    sprintf("    Ca %.6f", rw$Ca), sprintf("    C(4) %.6f", rw$C),
    sprintf("    -i 13C %.3f 0.5", d13_recharge),
    "SOLUTION 2 Final water", final,
    sprintf("    -i 13C %.3f 0.2", d13_final),
    "INVERSE_MODELING 1", "    -solutions 1 2",
    sprintf("    -uncertainty %g %g", UNCERTAINTY, UNCERTAINTY),
    "    -range", "    -isotopes", "        13C", "    -phases",
    sprintf("        Calcite      dis 13C %g 2", c13_min),
    sprintf("        Calcite_ppt  pre 13C %.2f 3", d13_ppt),
    sprintf("        Dolomite     dis 13C %g 2", c13_min),
    "        Gypsum       dis", "        Halite       dis",
    sprintf("        CO2(g)       dis 13C %g 2", c13_gas),
    na_phases, "END")
  parse_models(run_phreeqc(input)$out)
}

# A_nd (pmc) from the transfers of one model (named vector, mmol/kgw), with
# simultaneous reactions: carbonate carbon at 0 pmc, CO2 gas at 100 pmc,
# precipitated carbon at the water's activity
and_from_transfers <- function(tr, c0, a0) {
  g <- function(p) if (p %in% names(tr)) tr[[p]] else 0
  c_dead <- max(g("Calcite"), 0) + 2 * max(g("Dolomite"), 0)
  c_gas <- max(g("CO2(g)"), 0)
  c_ppt <- max(-g("Calcite_ppt"), 0) + max(-g("Calcite"), 0)
  cc <- c0
  and <- a0
  for (k in seq_len(N_STEPS)) {
    c_new <- cc + (c_dead + c_gas) / N_STEPS
    and <- (cc * and + c_gas / N_STEPS * 100) / c_new
    cc <- c_new - c_ppt / N_STEPS
  }
  and
}


# ---- Final waters -----------------------------------------------------------------

chem <- read_csv(master_path("chemistry_kc1996.csv"), show_col_types = FALSE)
pub <- read_csv(master_path("c14_kc1996.csv"), show_col_types = FALSE)
new <- read_csv(master_path("c14_2025.csv"), show_col_types = FALSE)
proxy <- read_csv(master_path("c14_proxy_chemistry.csv"),
                  show_col_types = FALSE)
scen <- read_csv(master_path("c14_scenarios.csv"), show_col_types = FALSE)

# 1988-89 springs: site means of every sample (mg/L), with the measured
# activity and delta-13C
site_means <- chem %>%
  group_by(site) %>%
  summarise(across(c(pH, Ca_mgL, Mg_mgL, Na_mgL, K_mgL, Cl_mgL, SO4_mgL,
                     Alk_mgL_CaCO3), ~ mean(.x, na.rm = TRUE)),
            .groups = "drop") %>%
  inner_join(pub %>% distinct(site = Site, a14 = C14_pmc, d13 = C13_permil),
             by = "site")
finals_1988 <- site_means %>%
  cross_join(tibble(t_c = c(25, 15))) %>%
  mutate(chem = "site mean",
         final = pmap(list(t_c, pH, Ca_mgL, Mg_mgL, Na_mgL, K_mgL, Cl_mgL,
                           SO4_mgL, Alk_mgL_CaCO3),
                      function(t, ph, ca, mg, na, k, cl, so4, alk) c(
                        "    units mg/L", sprintf("    temp %g", t),
                        sprintf("    pH %.2f", ph), sprintf("    Ca %.3f", ca),
                        sprintf("    Mg %.3f", mg), sprintf("    Na %.3f", na),
                        sprintf("    K %.3f", k), sprintf("    Cl %.3f", cl),
                        sprintf("    S(6) %.3f as SO4", so4),
                        sprintf("    Alkalinity %.3f as CaCO3", alk)))) %>%
  select(site, chem, t_c, a14, d13, final)

# 2025 samples: group-mean chemistry (mmol/L; C_mM is the alkalinity in
# meq/L) with the field pH and temperature of the sample
finals_2025 <- new %>%
  select(site = Site, a14 = C14_pmc, d13 = C13_permil, pH = pH_field,
         t_field = temp_field_c) %>%
  cross_join(proxy) %>%
  mutate(chem = proxy_group, t_c = round(t_field, 1),
         final = pmap(list(t_c, pH, Ca_mM, Mg_mM, Na_mM, Cl_mM, SO4_mM, C_mM),
                      function(t, ph, ca, mg, na, cl, so4, alk) c(
                        "    units mmol/kgw", sprintf("    temp %g", t),
                        sprintf("    pH %.3f", ph), sprintf("    Ca %.4f", ca),
                        sprintf("    Mg %.4f", mg), sprintf("    Na %.4f", na),
                        sprintf("    Cl %.4f", cl), sprintf("    S(6) %.4f", so4),
                        sprintf("    Alkalinity %.4f", alk)))) %>%
  select(site, chem, t_c, a14, d13, final)
# East Entrance Well's own samples (mg/L)
eew_t2025 <- new$temp_field_c[new$Site == "East Entrance Well"]
finals_eew <- map_dfr(c("1962-07-06", "1990-11-14"), function(d) {
  read_wqp_sample("USGS-371400112523001", d) %>%
    mutate(chem = str_c("own ", substr(d, 1, 4)))
}) %>%
  mutate(t_c = round(coalesce(temp_c, eew_t2025), 1),
         site = "East Entrance Well",
         a14 = new$C14_pmc[new$Site == "East Entrance Well"],
         d13 = new$C13_permil[new$Site == "East Entrance Well"],
         final = pmap(list(t_c, pH, Ca_mgL, Mg_mgL, Na_mgL, K_mgL, Cl_mgL,
                           SO4_mgL, Alk_mgL_CaCO3, SiO2_mgL),
                      function(t, ph, ca, mg, na, k, cl, so4, alk, si) c(
                        "    units mg/L", sprintf("    temp %g", t),
                        sprintf("    pH %.2f", ph), sprintf("    Ca %.3f", ca),
                        sprintf("    Mg %.3f", mg), sprintf("    Na %.3f", na),
                        sprintf("    K %.3f", k), sprintf("    Cl %.3f", cl),
                        sprintf("    S(6) %.3f as SO4", so4),
                        sprintf("    Alkalinity %.3f as CaCO3", alk),
                        sprintf("    Si %.3f as SiO2", si)))) %>%
  select(site, chem, t_c, a14, d13, final)
finals_2025 <- bind_rows(finals_2025, finals_eew)

message("2025 inputs:")
print(as.data.frame(finals_2025 %>% select(-final)))


# ---- Run every final water x scenario ---------------------------------------------

runs <- bind_rows(finals_1988, finals_2025) %>%
  cross_join(scen) %>%
  cross_join(tibble(na_source = c("silicate", "exchange"))) %>%
  mutate(rw = map2(logPCO2atm, t_c, recharge_water),
         rw_Ca = map_dbl(rw, "Ca"), rw_C = map_dbl(rw, "C"),
         # closed recharge: carbon from CO2 (C - Ca) and from calcite (Ca)
         d13_recharge = ((rw_C - rw_Ca) * c13_gas +
                           rw_Ca * c13_dissolving_minerals) / rw_C,
         a14_recharge = 100 * (rw_C - rw_Ca) / rw_C)

models <- runs %>%
  mutate(m = pmap(list(rw, t_c, d13_recharge, final, d13,
                       c13_dissolving_minerals, c13_gas, na_source),
                  inverse_models)) %>%
  select(site, chem, t_c, scenario, na_source, a14, d13, rw_C, a14_recharge,
         m) %>%
  unnest(m)

# one row per model: transfers side by side, then A_nd and age
wide <- models %>%
  select(site, chem, t_c, scenario, na_source, a14, d13, rw_C, a14_recharge,
         model, phase, transfer) %>%
  pivot_wider(names_from = phase, values_from = transfer, values_fill = 0)
wide <- wide %>%
  mutate(
    And = pmap_dbl(
      list(Calcite = if ("Calcite" %in% names(wide)) Calcite else 0,
           Calcite_ppt = if ("Calcite_ppt" %in% names(wide)) Calcite_ppt else 0,
           Dolomite = if ("Dolomite" %in% names(wide)) Dolomite else 0,
           co2 = if ("CO2(g)" %in% names(wide)) `CO2(g)` else 0,
           c0 = rw_C, a0 = a14_recharge),
      function(Calcite, Calcite_ppt, Dolomite, co2, c0, a0)
        and_from_transfers(c(Calcite = Calcite, Calcite_ppt = Calcite_ppt,
                             Dolomite = Dolomite, `CO2(g)` = co2), c0, a0)),
    age = if_else(And > a14, C14_HALF_LIFE / log(2) * log(And / a14),
                  NA_real_)
  )
write_csv(wide, file.path(DER, "c14_phreeqc_models.csv"))


# ---- Summary and comparison with the published A_nd -------------------------------

# every final water x scenario, including those with no feasible model
summary_tab <- runs %>%
  select(site, chem, t_c, scenario, na_source) %>%
  left_join(wide %>%
              group_by(site, chem, t_c, scenario, na_source) %>%
              summarise(n_models = n(), And_min = min(And), And_max = max(And),
                        age_min = suppressWarnings(min(age, na.rm = TRUE)),
                        age_max = suppressWarnings(max(age, na.rm = TRUE)),
                        .groups = "drop"),
            by = c("site", "chem", "t_c", "scenario", "na_source")) %>%
  mutate(n_models = replace_na(n_models, 0L),
         across(c(age_min, age_max), ~ if_else(is.finite(.x), .x, NA_real_))) %>%
  left_join(pub %>% distinct(site = Site, scenario = Scenario,
                             And_pub = And_pmc, age_pub = C14_age_corrected),
            by = c("site", "scenario"))
write_csv(summary_tab, file.path(TAB, "c14_phreeqc_summary.csv"))
print(as.data.frame(summary_tab), digits = 4)
message("PHREEQC inverse models written to ", DER, " and ", TAB)
