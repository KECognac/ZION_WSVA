# m03_esm_figs_S2_S3.R -- supplement Figs. S2 (dual-isotope plot) and S3 (seasonal tracers) of the merged paper.
# Versions of the S4 part of 12_figures_main.R and the S1 part of 13_esm_figures.R in which the samples of the
# former "Lower/Upper Grotto Complex" are shown as Upper Grotto and Lower Grotto. The Grotto of Kimball and
# Christensen (1996) is labelled Upper Grotto, its name in the park today (2026-12-11). Run from the repository root,
# after 00-21. Writes paper/outputs/figures/merged/figS4_dual_isotope.png and figS1_seasonal.png (Figs. S2, S3).
source("paper/scripts/00_setup.R")
FIG <- file.path(FIG, "merged")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

# ---- ESM Fig. S4: dual-isotope plot ----------------------------------------------

iso <- read_csv(master_path("samples_isotopes.csv"), show_col_types = FALSE) %>%
  # site name = text before the first comma of the Location field
  mutate(loc = str_trim(str_remove(replace_na(Location, ""), ",.*")))
s2 <- read_csv(file.path(TAB, "tableS2_isotopes.csv"), show_col_types = FALSE) %>%
  mutate(group = case_when(group == "The Grotto" ~ "Upper Grotto",
                           group != "Lower/Upper Grotto Complex" ~ group,
                           str_starts(label, "Upper") ~ "Upper Grotto", TRUE ~ "Lower Grotto"))

# Endmember samples (see 06_stable_isotopes.R)
snow <- iso %>% filter(loc == "SNOW PILE NEAR WEEPING ROCK")
rain <- iso %>% filter(str_starts(loc, "Birch Creek Precipitation"))
# hard-coded: the one rain-leaning Echo Canyon sample, labeled on the plot
echo3 <- s2 %>% filter(group == "Echo Canyon Spring", Collection_Date == "11/3/88")

gp <- c("Weeping Rock" = "#cc3030", "Refrigerator Spring" = "#cc7020",
        "Larry's Grotto" = "#8040cc", "Birch Spring" = "#b08020",
        "Upper Grotto" = "#208040", "East Entrance Well" = "#3a8fa0",
        "Lower Grotto" = "#a0507a",
        "Taylor Creek Well" = "#666666", "Echo Canyon Spring" = "#2060cc")
# Small text note at (x, y); hard-coded offsets (per mil) chosen by eye
note <- function(x, y, label, hjust) {
  annotate("text", x = x, y = y, label = label, hjust = hjust, size = 2.2,
           family = "Arial")
}

f4 <- ggplot(s2 %>% mutate(group = factor(group, levels = names(gp))),
             aes(delta_18O, delta_2H)) +
  # Global Meteoric Water Line, d2H = 8.02 d18O + 9.47
  geom_abline(intercept = 9.47, slope = 8.02, color = "grey35",
              linewidth = 0.4) +
  geom_point(aes(color = group, shape = group == KOLOB), size = 1.4,
             stroke = 0.6) +
  geom_point(data = bind_rows(snow, rain), shape = 8, size = 2.2,
             color = "#222222") +
  note(snow$delta_18O + 0.3, snow$delta_2H - 3,
       "Snow endmember (d-excess 16.8)", hjust = 0) +
  note(rain$delta_18O - 0.4, rain$delta_2H + 7,
       "Rain endmember\n(d-excess −10.3)", hjust = 1) +
  note(echo3$delta_18O + 0.4, echo3$delta_2H - 8,
       "Echo Canyon, 3 Nov 1988\n(snow fraction 0.336)", hjust = 0) +
  scale_color_manual(
    values = gp, name = "Explanation",
    guide = guide_legend(override.aes = list(
      shape = if_else(names(gp) == KOLOB, 1, 16)
    ))
  ) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), guide = "none") +
  coord_cartesian(xlim = c(-17, -0.5), ylim = c(-118, 2)) +
  labs(x = "δ¹⁸O (‰ VSMOW)", y = "δ²H (‰ VSMOW)") +
  theme_paper(8) +
  theme(legend.text = element_text(size = 6),
        legend.key.size = unit(0.3, "cm"))
ggsave(file.path(FIG, "figS4_dual_isotope.png"), f4, width = 5.2, height = 3.0,
       dpi = 450, bg = "white")



suppressPackageStartupMessages(library(lubridate))

# Position of a date on a 1-13 month axis (e.g. 15 Mar -> about 3.45)
mpos <- function(d) {
  month(d) + (day(d) - 1) / as.numeric(days_in_month(d))
}

# hard-coded site colors (same as main-text figures)
SITE_COL <- c(
  "Echo Canyon Spring" = "#2060cc", "Weeping Rock" = "#cc3030",
  "Upper Grotto" = "#208040", "Refrigerator Spring" = "#cc7020",
  "Larry's Grotto" = "#8040cc", "Lower/Upper Grotto Complex" = "#7a7a7a",
  "Birch Spring" = "#b08020", "East Entrance Well" = "#3a8fa0"
)
MLAB <- c("J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D")

tr <- read_csv(file.path(DER, "tritium_samples.csv"), show_col_types = FALSE) %>%
  mutate(Location = recode(Location, "The Grotto" = "Upper Grotto"))
isd <- read_csv(file.path(TAB, "tableS2_isotopes.csv"), show_col_types = FALSE) %>%
  mutate(group = case_when(group == "The Grotto" ~ "Upper Grotto",
                           group != "Lower/Upper Grotto Complex" ~ group,
                           str_starts(label, "Upper") ~ "Upper Grotto", TRUE ~ "Lower Grotto"))


# ---- S1: seasonal plots, five springs x four tracers ------------------------

REPEAT_SPRINGS <- recode(REPEAT_SPRINGS, "The Grotto" = "Upper Grotto")

vars <- c(tritium_dc = "tritium, decay-corr. (TU)",
          yf = "young-water fraction",
          Cond = "conductivity (µS/cm)",
          fsnow = "snow fraction")

long <- bind_rows(
  tr %>%
    filter(Location %in% REPEAT_SPRINGS) %>%
    select(site = Location, date, tritium_dc, yf, Cond) %>%
    pivot_longer(-c(site, date), names_to = "var"),
  isd %>%
    filter(group %in% REPEAT_SPRINGS) %>%
    transmute(site = group, date, var = "fsnow", value = fsnow)
) %>%
  filter(!is.na(value)) %>%
  mutate(x = mpos(date),
         late = year(date) >= 2000,             # 2005-2025 samples
         site = factor(site, levels = REPEAT_SPRINGS),
         var = factor(var, levels = names(vars), labels = vars))

# monthly means, joined by a line in each panel
means <- long %>%
  group_by(site, var, m = month(date)) %>%
  summarise(x = mean(x), y = mean(value), .groups = "drop")

# hard-coded fixed y-limits for the bounded tracers (blank points)
lims <- expand_grid(site = factor(REPEAT_SPRINGS, levels = REPEAT_SPRINGS),
                    var = factor(vars, levels = vars)) %>%
  mutate(
    lo = case_when(var == vars["yf"] ~ -0.05,
                   var == vars["fsnow"] ~ 0.3,
                   var == vars["tritium_dc"] ~ 0,
                   TRUE ~ NA_real_),
    hi = case_when(var == vars["yf"] ~ 1.05,
                   var == vars["fsnow"] ~ 0.97,
                   TRUE ~ NA_real_)
  ) %>%
  pivot_longer(c(lo, hi), values_to = "y") %>%
  filter(!is.na(y))

s1 <- ggplot(long, aes(x, value)) +
  # shaded November, the month with the lowest tritium at every spring
  annotate("rect", xmin = 11, xmax = 12, ymin = -Inf, ymax = Inf,
           fill = "grey90") +
  geom_blank(data = lims, aes(x = 6, y = y)) +
  geom_line(data = means, aes(x, y, color = site), alpha = 0.6,
            linewidth = 0.4) +
  geom_point(aes(color = site, fill = site, shape = late), size = 1.3,
             stroke = 0.5) +
  scale_shape_manual(
    values = c(`FALSE` = 21, `TRUE` = 1),
    labels = c("1988-89 sample", "2005-2025 sample"), name = NULL,
    guide = guide_legend(override.aes = list(fill = c("grey40", NA),
                                             color = "grey40"))
  ) +
  scale_fill_manual(values = SITE_COL, guide = "none") +
  scale_color_manual(values = SITE_COL, guide = "none") +
  scale_x_continuous(limits = c(1, 13), breaks = 1:12 + 0.5, labels = MLAB,
                     minor_breaks = 1:13) +
  facet_wrap(~ site + var, ncol = 4, scales = "free_y",
             labeller = function(l) list(paste0(l$site, ":\n", l$var))) +
  labs(x = "Month of sample collection (all years)", y = NULL) +
  theme_paper(7) +
  theme(strip.text = element_text(size = 6), legend.position = "top",
        panel.grid.major.x = element_blank())
ggsave(file.path(FIG, "figS1_seasonal.png"), s1, width = 6.8, height = 8.2,
       dpi = 450, bg = "white")
