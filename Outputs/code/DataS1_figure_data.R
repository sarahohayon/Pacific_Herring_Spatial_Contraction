## =============================================================================
## Data S1: the values plotted in every figure panel, one sheet per table, named by panel.
## Reads Outputs/figure_data (written by the figure scripts) and saves
## Outputs/figure_data/Data S1.xlsx.
## Catch by management area (Fig. 1E), catch by fishery (Fig. 2A) and total allowable catch were
## provided by DFO and are not redistributed here: those sheets give the annual total only.
## Set INCLUDE_DFO_CATCH <- TRUE once DFO agrees to publication.
## Run from Outputs/code, after the figure scripts:  Rscript DataS1_figure_data.R
## =============================================================================
suppressPackageStartupMessages({library(dplyr); library(readr); library(openxlsx)})
source("00_setup.R")
if (!exists("INCLUDE_DFO_CATCH")) INCLUDE_DFO_CATCH <- FALSE

rd <- function(name) read_csv(file.path(FIGDATA, paste0(name, ".csv")), show_col_types = FALSE)
total <- read_csv(file.path(DERIVED, "annual_series.csv"), show_col_types = FALSE) %>%
  transmute(Year, total_catch_t = catch_total_t)

sheets <- list(
  c("1A",        "Fig1A_annual",  "Annual spawn biomass (SB, thousand tonnes)"),
  c("1A smooth", "Fig1A_smooth",  "Smoothed trend in 1A with 95% CI"),
  c("1B",        "Fig1B_annual",  "Occupied sections and spawning occupancy (share of 19 historical sections)"),
  c("1B smooth", "Fig1B_smooth",  "Smoothed trend in 1B with 95% CI"),
  c("1C",        "Fig1C_annual",  "Annual SB and spawning occupancy, before and after the collapse"),
  c("1D",        "Fig1D_sites",   "Latitude and SB (tonnes) of each occupied location and year; 0 = spawn recorded without a biomass estimate"),
  c("1D edges",  "Fig1D_edges",   "Smoothed 5% and 95% quantiles of latitude with 95% CI"),
  c("1E",        "Fig1E_catch_by_area", "Commercial catch by management area and total allowable catch (thousand tonnes)"),
  c("1F",        "Fig1F_value_per_tonne", "Landed value per tonne, nominal and in 2024 CAD"),
  c("2A",        "Fig2A_catch_by_fishery", "Commercial catch by fishery and gear and total allowable catch (tonnes)"),
  c("2B",        "Fig2B_annual",  "Proportion of fish aged 5 or older, by sample source and year"),
  c("2B smooth", "Fig2B_smooth",  "Fitted smooths in 2B with 95% CI"),
  c("2C",        "Fig2C_annual",  "Mean length at age (cm), by sample source and year; all test-fishery samples"),
  c("2D",        "Fig2D_annual",  "Proportion of fish aged 5 or older in the test fishery (March-May samples) and segmented fit"),
  c("3A",        "Fig3A_annual",  "Proportion of older fish in the catch (by weight); observed and predicted spawning occupancy with 95% CI"),
  c("3B",        "Fig3B_drivers", "Observed adjusted R2 of each driver, summary of 1,000 randomizations, and P value"),
  c("3B draws",  "Fig3B_draws",   "Adjusted R2 of every randomization in 3B"),
  c("4A",        "Fig4A_sites",   "Mapped spawning sites: position, years with spawn and mean annual SB (tonnes) in each period"),
  c("4B",        "Fig4B_change",  "Percent change in occupied sites and SB between periods, by management area"),
  c("4C",        "Fig4C_areas",   "Relative exploitation rate and proportion of historical sites lost, by management area"),
  c("4C curve",  "Fig4C_curve",   "Logistic fit in 4C with 95% CI"),
  c("4D",        "Fig4D_bins",    "Binned site occupancy against the proportion of older fish, by management area; all test-fishery samples"),
  c("4D curves", "Fig4D_curves",  "Marginal mixed-model fits in 4D with 95% CI (8,255 site-years; interaction P = 0.004)"),
  c("S1",        "FigS1_spawn_events", "Start day and SB (tonnes) of each spawning event; 0 = no biomass estimate"),
  c("S2",        "FigS2_age_composition", "Age composition of the test fishery and the roe-gillnet catch"),
  c("S3",        "FigS3_age_structure", "Annual test-fishery age structure, segmented fits (_fit), and mean age by phase"),
  c("S4",        "FigS4_robustness", "Adjusted R2 and P value of each alternative model"),
  c("S5",        "FigS5_smooths", "Partial effects of the four drivers with 95% CI"),
  c("S5 observed", "FigS5_observed_drivers", "Observed driver values (rug marks in S5)"))
withheld <- if (INCLUDE_DFO_CATCH) character() else c("1E", "2A")

title <- "Data S1. Values plotted in Figs. 1 to 4 and S1 to S5"
paper <- "Biomass recovery masks spatial collapse in Pacific herring following loss of old fish"
wb <- createWorkbook()
modifyBaseFont(wb, fontName = "Arial", fontSize = 10)
bold <- createStyle(textDecoration = "bold"); wrap <- createStyle(wrapText = TRUE, valign = "top")
head_style <- createStyle(textDecoration = "bold", border = "bottom")

addWorksheet(wb, "README")
contents <- list()
for (s in sheets) {
  d <- if (s[1] %in% withheld) total else rd(s[2])
  desc <- if (s[1] %in% withheld)
    "Annual total commercial catch (tonnes). The breakdown shown in the figure and total allowable catch were provided by Fisheries and Oceans Canada and are available from it on request"
  else s[3]
  stopifnot(nrow(d) > 0)
  addWorksheet(wb, s[1])
  writeData(wb, s[1], as.data.frame(d), headerStyle = head_style)
  freezePane(wb, s[1], firstRow = TRUE)
  setColWidths(wb, s[1], cols = seq_along(d), widths = pmax(12, nchar(names(d)) + 3))
  contents[[length(contents) + 1]] <- tibble(Sheet = s[1], Figure = paste0("Fig. ", sub(" .*", "", s[1])),
                                             Contents = desc, Rows = nrow(d))
}
writeData(wb, "README", c(title, paper), startRow = 1)
writeData(wb, "README", bind_rows(contents), startRow = 4, headerStyle = head_style)
notes <- c("Older fish are fish aged 5 or older. SB is spawn biomass, the unscaled spawn survey index.",
           "Management areas are Fisheries and Oceans Canada statistical areas 13 to 19, 28 and 29.",
           "Blank cells are years without data. CI, confidence interval; lo95 and hi95, its limits.")
writeData(wb, "README", c("Notes", notes), startRow = length(contents) + 6)
addStyle(wb, "README", bold, rows = c(1, length(contents) + 6), cols = 1)
addStyle(wb, "README", wrap, rows = 5:(length(contents) + 4), cols = 3)
setColWidths(wb, "README", cols = 1:4, widths = c(14, 10, 95, 8))
saveWorkbook(wb, file.path(FIGDATA, "Data S1.xlsx"), overwrite = TRUE)
message("Saved Data S1 with ", length(sheets), " data sheets",
        if (length(withheld)) paste0("; annual totals only for ", paste(withheld, collapse = " and ")))
