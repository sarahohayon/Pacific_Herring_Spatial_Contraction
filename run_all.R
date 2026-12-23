## ---------------------------------------------------------------------------
## Reproduce every statistic, table and figure in the paper, in order.
##
##   cd Outputs/code && Rscript ../../run_all.R
##
## 01 runs first: it builds the derived series that everything else reads. It needs the
## DFO catch and TAC data, which are available on request and not in this repository
## (see README). Without them, 01 and the catch panels and tables are skipped, and
## everything else runs from the series supplied in Outputs/derived.
##
## Each step runs in its own R session. Scripts in extra/ are not part of the paper.
## ---------------------------------------------------------------------------

if (!file.exists("00_setup.R"))
  stop("Run this from Outputs/code/ (the folder that holds 00_setup.R).")

reports <- sort(list.files(pattern = "^0[1-8].*\\.Rmd$"))   # 01-06 and 08

has_dfo_catch <- local({ source("00_setup.R", local = TRUE); HAS_DFO_CATCH })
if (!has_dfo_catch) {
  message("DFO catch and TAC files not found: skipping 01 and the catch panels and tables.")
  reports <- setdiff(reports, "01_data_preparation.Rmd")
}

scripts <- c(
  "09_prop_old_by_area.R",          # Area 14 versus the peripheral areas (Results)
  "10_reported_counts.R",           # counts of records, sites and samples (Supplementary Materials)
  "Fig1_bcd_SoG_pipeline.R",        # Figure 1 b, c, d
  "Fig2bcd_manuscript_style.R",     # Figure 2 a, b, c, d
  "Fig2c_length_at_age_tests.R",    # length-at-age tests (Results)
  "Fig3b_null_draws.R",             # randomization nulls for Figure 3b and Table S10b
  "Fig3b_null_draws_extra.R",       # ... the remaining drivers (run after the line above)
  "Fig3b_sst_increment_test.R",     # does SST add to older fish? (Table S10c)
  "Fig3_randomisation_test.R",      # slope randomizations and gear-era model (Table S10a)
  "Fig3_manuscript_style.R",        # Figure 3 a, b
  "FigS1_legend_side.R",            # Figure S1, legend at the side
  "FigS2_manuscript_style.R",       # Figure S2, main-text style
  "DataS1_figure_data.R"            # Data S1: the data underlying every figure panel
)

for (f in reports) {
  message("== render ", f)
  status <- system2("Rscript", c("-e", shQuote(sprintf("rmarkdown::render('%s', quiet = TRUE)", f))))
  if (status != 0) stop(f, " failed")
}
for (f in scripts) {
  message("== run    ", f)
  status <- system2("Rscript", f)
  if (status != 0) stop(f, " failed")
}

message("\nDone. Derived series in Outputs/derived, tables in Outputs/tables, figures in Outputs/figures.")
