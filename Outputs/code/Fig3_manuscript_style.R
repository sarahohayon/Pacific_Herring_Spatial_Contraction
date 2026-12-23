## =============================================================================
## Figure 3
## A  proportion of older fish (age >= 5) in the dominant size-selective gear of each era (top) and
##    spawning occupancy, observed and predicted from it (bottom; AR(1) GAMM, 95% band). Lines break
##    where there are no samples: 1966-1971 (gear change and closure) and 1986.
## B  variance in occupancy explained by each candidate driver, against its own null from
##    1,000 randomizations (draws written by Fig3b_null_draws.R and Fig3b_null_draws_extra.R)
## Saved to Figures/Main/Figure 3 as Figure3_AB.pdf / .png.
## Also writes Outputs/tables/within_era_tests.csv (roe-era catch test, Results and table S1) and
## Outputs/tables/TableS10b_driver_randomizations.csv.
## Run from Outputs/code:  Rscript Fig3_manuscript_style.R
## =============================================================================

suppressMessages({
  library(tidyverse); library(mgcv); library(nlme); library(patchwork)
  library(scales); library(showtext); library(sysfonts)
})

ALIGNED <- normalizePath("../..")   # repository root; run from Outputs/code
OUT     <- file.path(ALIGNED, "Figures/Main/Figure 3")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

## Helvetica on macOS; elsewhere the default sans-serif font, so the script runs on any system
FONT_REG  <- "/System/Library/Fonts/Helvetica.ttc"
FONT_BOLD <- "/System/Library/Fonts/Supplemental/Arial Bold.ttf"
if (!file.exists(FONT_REG))  FONT_REG  <- systemfonts::match_fonts("Arial")$path
if (!file.exists(FONT_BOLD)) FONT_BOLD <- systemfonts::match_fonts("Arial", weight = "bold")$path
font_add(family = "helvetica", regular = FONT_REG, bold = FONT_BOLD)
showtext_auto()

COL_RED <- "#2F6F91"; COL_ROE <- "#6B1C3A"                 # reduction seine, roe gillnet (as Fig. 2)
COL_FIT <- "#34557A"                                        # model prediction
CLASS_COLS <- c("Climate" = "#2A9D8F", "Fishery" = COL_ROE, "SB" = "black")

scale_x_decades <- scale_x_continuous(
  limits = c(1950, 2025), breaks = seq(1950, 2020, by = 10),
  expand = expansion(mult = c(0.01, 0.02)))
theme_science <- theme_classic(base_size = 24, base_family = "helvetica") +
  theme(axis.text = element_text(size = 24, colour = "black"),
        axis.title.x = element_text(size = 24, margin = margin(t = 14)),
        axis.title.y = element_text(size = 24, margin = margin(r = 14)),
        axis.ticks = element_line(linewidth = 0.6), axis.line = element_line(linewidth = 0.6),
        axis.ticks.length = unit(5, "pt"),
        plot.title = element_text(size = 23, face = "bold", margin = margin(b = 14)),
        plot.title.position = "plot",
        legend.text = element_text(size = 20), legend.title = element_blank(),
        legend.background = element_blank(), legend.key = element_blank())
bands <- list(
  annotate("rect", xmin = 1984, xmax = 2025, ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.5),
  annotate("rect", xmin = 1968, xmax = 1971, ymin = -Inf, ymax = Inf, fill = "#f4a3a3", alpha = 0.6))
pct_axis <- function(name) scale_y_continuous(name, labels = percent_format(accuracy = 1),
                                              limits = c(0, 1), breaks = seq(0, 1, 0.25))

annual <- read_csv(file.path(ALIGNED, "Outputs/derived/annual_series.csv"), show_col_types = FALSE) %>%
  filter(Year %in% 1951:2024)
dm <- annual %>%
  filter(!is.na(occupancy), !is.na(prop_old_wt), !is.na(mean_SST), !is.na(ONI_ann), !is.na(mean_PDO)) %>%
  arrange(Year)
cat(sprintf("Model frame: %d years (%d-%d)\n", nrow(dm), min(dm$Year), max(dm$Year)))

## ---- model: AR(1) GAMM, as in 05_occupancy_drivers_GAMM.Rmd ----
ctrl  <- corAR1(form = ~ Year)
m_old <- gamm(logit_occ ~ s(prop_old_wt, k = 5), data = dm, correlation = ctrl, method = "REML")
st <- summary(m_old$gam)$s.table
cat(sprintf("prop_old alone: edf %.2f, F %.2f, P %.3g, adj R2 %.2f\n",
            st[1, "edf"], st[1, "F"], st[1, "p-value"], summary(m_old$gam)$r.sq))

## within-era checks: does occupancy track old fish, or total catch, inside each gear era alone?
## Linear GLS with AR(1) errors on the model frame (n = 67 years). The total-catch rows give the
## roe-era result cited in the Results ("no detectable effect within the roe-fishery era") and
## in table S1. Written to Outputs/tables/within_era_tests.csv.
roe <- dm %>% filter(Year >= 1972)
red <- dm %>% filter(Year <= 1965)
within_era <- list()
for (dd in list(list(roe, "Roe gillnet era (1972-2024)"), list(red, "Reduction era (1951-1965)"))) {
  d0 <- dd[[1]] %>% mutate(catch_kt = catch_total_t / 1000)
  for (pv in c("prop_old_wt", "catch_kt")) {
    g  <- gls(as.formula(paste("logit_occ ~", pv)), data = d0,
              correlation = corAR1(form = ~ Year), method = "ML")
    tt <- summary(g)$tTable; ci <- tt[2, 1] + c(-1.96, 1.96) * tt[2, 2]
    cat(sprintf("within %s (n = %d), %s: slope = %.3f (SE %.3f), P = %.3f\n",
                dd[[2]], nrow(d0), pv, tt[2, 1], tt[2, 2], tt[2, 4]))
    within_era[[length(within_era) + 1]] <- tibble(
      Era = dd[[2]], Predictor = if (pv == "catch_kt") "Total catch (kt)" else "Proportion of older fish",
      n_years = nrow(d0), slope = round(tt[2, 1], 4), lo95 = round(ci[1], 4), hi95 = round(ci[2], 4),
      t = round(tt[2, 3], 2), P = signif(tt[2, 4], 3),
      phi = round(coef(g$modelStruct$corStruct, unconstrained = FALSE), 2))
  }
}
write_csv(bind_rows(within_era), file.path(ALIGNED, "Outputs/tables/within_era_tests.csv"))


## ============================================================
## A - older fish in the catch (top), observed and predicted occupancy (bottom)
## ============================================================
sel <- annual %>% filter(!is.na(prop_old_wt)) %>%
  mutate(gear = factor(if_else(Year <= 1965, "Reduction seine", "Roe gillnet")))
pA1 <- ggplot(sel, aes(Year, prop_old_wt, colour = gear)) +
  bands +
  geom_line(linewidth = 0.8, alpha = 0.75) + geom_point(size = 2.8) +
  scale_colour_manual(values = c("Reduction seine" = COL_RED, "Roe gillnet" = COL_ROE)) +
  pct_axis("Old fish in catch") + scale_x_decades +
  labs(x = NULL, title = "A     Proportion of old fish in the catch as predictor for spawning occupancy") +
  theme_science +
  theme(axis.text.x = element_blank(), legend.position = "inside",
        legend.position.inside = c(0.02, 1), legend.justification = c(0, 1))

pr  <- predict(m_old$gam, se.fit = TRUE)
fit <- dm %>% transmute(Year, fit = plogis(pr$fit), lwr = plogis(pr$fit - 1.96 * pr$se.fit),
                        upr = plogis(pr$fit + 1.96 * pr$se.fit)) %>%
  arrange(Year) %>% mutate(run = cumsum(c(1, diff(Year) > 1)))      # no prediction across gaps
pA2 <- ggplot() +
  bands +
  geom_ribbon(data = fit, aes(Year, ymin = lwr, ymax = upr, group = run), fill = "grey60", alpha = 0.4) +
  geom_line(data = annual, aes(Year, occupancy, colour = "Observed"), linewidth = 0.8) +
  geom_line(data = fit, aes(Year, fit, group = run, colour = "Predicted"), linewidth = 1.4) +
  scale_colour_manual(values = c("Predicted" = COL_FIT, "Observed" = "black"),
                      breaks = c("Predicted", "Observed")) +
  pct_axis("Spawning occupancy") + scale_x_decades + labs(x = "Year") +
  theme_science +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0), legend.justification = c(0, 0))

## ============================================================
## B - every candidate driver against its own randomized null: central 95% of 1,000 draws in
##     which the driver is shifted in time within collapse phase (bar), median (small point)
##     and observed adjusted R2 (large point)
## ============================================================
nd <- read_csv(file.path(ALIGNED, "Outputs/derived/fig3b_null_draws.csv"), show_col_types = FALSE) %>%
  mutate(driver = recode(driver,
           "Old fish removed"                       = "Proportion of\nold fish in catch",
           "Oceanic Nino Index"                     = "ONI",
           "Pacific Decadal Oscillation"            = "PDO",
           "Tonnage of old fish removed"            = "Tonnage of\nold fish removed",
           "Population fraction of old fish removed" = "Population fraction of\nold fish removed",
           "Spawn biomass"                          = "SB"),
         class = case_when(driver %in% c("Mean SST", "ONI", "PDO") ~ "Climate",
                           driver == "SB" ~ "SB", TRUE ~ "Fishery"))
drv <- nd %>% group_by(driver, class, observed) %>%
  summarise(null_lo = quantile(null_r2, 0.025), null_median = median(null_r2),
            null_p95 = quantile(null_r2, 0.95), null_hi = quantile(null_r2, 0.975),
            n = n(), P = first(p_emp), .groups = "drop") %>%
  arrange(observed) %>% mutate(driver = factor(driver, levels = driver))
write_csv(drv %>% arrange(desc(observed)) %>% mutate(driver = gsub("\n", " ", driver)),
          file.path(ALIGNED, "Outputs/tables/TableS10b_driver_randomizations.csv"))

pB <- ggplot(drv, aes(y = driver)) +
  geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.4) +
  geom_segment(aes(x = null_lo, xend = null_hi, yend = driver), colour = "grey75",
               linewidth = 4.5, lineend = "round") +
  geom_point(aes(x = null_median), colour = "grey45", size = 2) +
  geom_point(aes(x = observed, colour = class), size = 5.5) +
  geom_text(aes(x = 0.70, label = sprintf("P = %.3f", P)), hjust = 0, size = 6.2,
            family = "helvetica", colour = "grey25") +
  scale_colour_manual(values = CLASS_COLS) +
  scale_x_continuous("Variance explained (adjusted R\u00b2)", limits = c(-0.45, 0.95),
                     breaks = seq(-0.4, 0.6, 0.2), labels = c("-0.4", "", "0", "", "0.4", "")) +
  labs(y = NULL, title = "B     Drivers against chance") +
  theme_science +
  theme(axis.text.y = element_text(size = 20, lineheight = 0.95), legend.position = "bottom")

## plotted values, collected in Data S1 by DataS1_figure_data.R
FIGDATA <- file.path(ALIGNED, "Outputs/figure_data"); dir.create(FIGDATA, recursive = TRUE, showWarnings = FALSE)
save_figdata <- function(x, name)
  readr::write_csv(mutate(ungroup(x), across(where(is.array), as.vector)), file.path(FIGDATA, paste0(name, ".csv")))
save_figdata(annual %>% select(Year, occupancy_observed = occupancy) %>%
               left_join(sel %>% transmute(Year, gear, prop_age5plus_in_catch = prop_old_wt), by = "Year") %>%
               left_join(fit %>% transmute(Year, occupancy_predicted = fit, lo95 = lwr, hi95 = upr), by = "Year"), "Fig3A_annual")
save_figdata(drv %>% arrange(desc(observed)) %>%
               transmute(driver = gsub("\n", " ", driver), class, observed_adj_R2 = observed, null_p2.5 = null_lo,
                         null_median, null_p95, null_p97.5 = null_hi, n_randomizations = n, P), "Fig3B_drivers")
save_figdata(nd %>% group_by(driver) %>% mutate(draw = row_number()) %>% ungroup() %>%
               transmute(driver = gsub("\n", " ", driver), draw, null_adj_R2 = null_r2), "Fig3B_draws")

## ---- save ----
fig3 <- wrap_plots(pA1 / pA2 + plot_layout(heights = c(1, 1.15)), pB, widths = c(1.65, 1))
ggsave(file.path(OUT, "Figure3_AB.pdf"), fig3, width = 22, height = 10)
showtext_opts(dpi = 300)
ggsave(file.path(OUT, "Figure3_AB.png"), fig3, width = 22, height = 10, dpi = 300)
showtext_opts(dpi = 96)
cat("Saved to", OUT, "\n")
