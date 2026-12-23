## Figure S1 of the supplement: temporal contraction of spawning, with the legend on the right instead of below.
## Same data and plot as chunk figS1 of 03_biomass_occupancy_decoupling.Rmd; the
## figure is widened by exactly the legend's width, so the plotting panel is at
## least as large as in the original 9 x 6 in version (it is also taller, since
## the bottom legend no longer takes height).
suppressPackageStartupMessages({library(dplyr); library(readr); library(ggplot2); library(scales)})
source("00_setup.R")
if (!exists("OUT_S1")) OUT_S1 <- FIGS

spawn_raw <- read_csv(F_SPAWN, show_col_types = FALSE) %>%
  mutate(StatisticalArea = suppressWarnings(as.numeric(StatisticalArea))) %>%
  keep_surveyed()
season_pts <- spawn_raw %>%
  filter(Region == SOG_REGION, StatisticalArea %in% OCC_AREAS, !is.na(StartDate)) %>%
  mutate(start  = suppressWarnings(as.Date(StartDate)),
         doy    = as.integer(format(start, "%j")),
         bio    = rowSums(cbind(Surface, Understory, Macrocystis), na.rm = TRUE),
         area_f = factor(as.character(StatisticalArea), levels = names(area_cols))) %>%
  filter(!is.na(doy), Year %in% 1951:2025, !is.na(area_f))

base <- ggplot(season_pts, aes(Year, doy)) +
  geom_rect(data = shade_df, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = "grey85", alpha = 0.45) +
  band_closure() +
  geom_point(aes(size = bio, colour = area_f), alpha = 0.65) +
  scale_size_continuous(name = "Spawn biomass (t)", range = c(0.6, 5.5),
                        labels = label_number(big.mark = ",")) +
  scale_colour_manual(values = area_cols, name = "Management area") +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.02))) +
  labs(x = "Year", y = "Day of year")

## original layout (legend below), only to measure its panel width
p_orig <- base + common_panel_legend(pos = "bottom", just = "center") +
  guides(colour = guide_legend(override.aes = list(size = 5, alpha = 1), nrow = 1), size = "none")
## new layout: legend on the right, one column
pS1 <- base + common_panel_legend(pos = "right", just = "center", dir = "vertical") +
  guides(colour = guide_legend(override.aes = list(size = 5, alpha = 1), ncol = 1), size = "none")

save_figdata(season_pts %>% transmute(Year, management_area = area_f, location_code = LocationCode, start_date = start,
                                      day_of_year = doy, SB_t = bio), "FigS1_spawn_events")

fixed_in <- function(p, w = 9, h = 6) {
  g <- ggplotGrob(p)
  pdf(NULL, width = w, height = h)
  on.exit(dev.off())
  ws <- grid::convertWidth(g$widths, "in", valueOnly = TRUE)
  sum(ws[!grid::unitType(g$widths) %in% "null"])
}
W0 <- 9; H0 <- 6
panel_w <- W0 - fixed_in(p_orig, W0, H0)
W1 <- ceiling((panel_w + fixed_in(pS1, W0, H0)) * 10) / 10
message(sprintf("Original panel width %.2f in; new figure %.1f x %.0f in", panel_w, W1, H0))

if (nzchar(HERRING_FONT)) showtext::showtext_opts(dpi = 300)
ggsave(file.path(OUT_S1, "FigureS1_temporal_contraction_legend_side.png"), pS1, width = W1, height = H0, dpi = 300, bg = "white")
if (nzchar(HERRING_FONT)) showtext::showtext_opts(dpi = 96)
ggsave(file.path(OUT_S1, "FigureS1_temporal_contraction_legend_side.pdf"), pS1, width = W1, height = H0, bg = "white")
