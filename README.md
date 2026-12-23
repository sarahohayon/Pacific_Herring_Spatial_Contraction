# Biomass recovery masks spatial collapse in Pacific herring following loss of old fish

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25581921.svg)](https://doi.org/10.5281/zenodo.25581921)

Analysis code for the Strait of Georgia Pacific herring study (Ohayon, Dingwall, Cleary & Bates).
Every statistic, table and figure in the paper and its supplement is produced by the files
here, starting from the raw DFO extracts (the catch and TAC extracts are not public; see Data).

## Layout

```
Raw_data/              input data (see Data below)
Outputs/code/          the analysis: 00_setup.R, 01-10, and the figure scripts
Outputs/derived/       series built by 01 and read by everything else
run_all.R              runs the whole analysis in order
```

The repository holds the data and the code only. Running the code creates four more
folders, which are not tracked: `Outputs/figure_data/` (the values plotted in each panel, and
`Data S1.xlsx`, which collects all but the fitted curves), `Outputs/tables/` (one CSV per supplementary table, plus
supporting tables), `Outputs/figures/` (Figs. 1a, e, f, 4 and S1-S5) and `Figures/Main/`
(the panels of Figs. 1b-d, 2 and 3). Each `.Rmd` also renders an HTML report next to it
with its printed output.

## How to run

```bash
cd Outputs/code && Rscript ../../run_all.R
```

`01` runs first: it builds the derived series that everything else reads. The commercial catch
and total allowable catch (TAC) data are not in this repository (see Data). Without them,
`run_all.R` skips `01`, the catch panels of Figures 1 and 2 (1e, 2a) and the catch-based parts of
`04` (catch by gear and removals at age); everything else runs from the series in
`Outputs/derived/`.

A full run takes about 15 minutes, mostly in `01` (a 100 MB biosample file) and `05` and the
randomization scripts (thousands of model fits). If `rmarkdown::render` cannot find pandoc
outside RStudio:

```bash
export RSTUDIO_PANDOC="/Applications/RStudio.app/Contents/Resources/app/quarto/bin/tools/aarch64"
```

## What each file produces

| File | Produces |
|---|---|
| `00_setup.R` | paths, analysis constants, the presence rule, the test-fishery rule, themes and palettes. Read by every other file. |
| `01_data_preparation.Rmd` | all derived series in `Outputs/derived/` |
| `02_contraction_metrics.Rmd` | eleven contraction metrics and the PCA behind the choice of response (**Table S8**) |
| `03_biomass_occupancy_decoupling.Rmd` | biomass-occupancy decoupling and spawning phenology (**Fig. 1a, e, f**, **Fig. S1**, **Tables S3, S9**) |
| `04_demography_selectivity.Rmd` | fishery selectivity and age structure (**Fig. S3**); loss of older fish versus recruitment dilution, mortality and removals at age (**Table S2**) |
| `05_occupancy_drivers_GAMM.Rmd` | models of spawning occupancy, robustness checks and subset refits (**Figs. S4, S5**, **Tables S4-S7, S9**) |
| `06_spatial_asymmetry_refuge.Rmd` | spatial collapse, historical exploitation and the Area 14 core (**Fig. 4**) |
| `08_roe_gillnet_age_composition.Rmd` | age composition of the roe-gillnet catch against the test fishery (**Fig. S2**) |
| `09_prop_old_by_area.R` | older fish in Area 14 versus the peripheral areas (Results) |
| `10_reported_counts.R` | counts of spawn records, sites, sections and biological samples (Supplementary Materials) |
| `Fig1_bcd_SoG_pipeline.R` | Figure 1 b, c, d |
| `Fig2bcd_manuscript_style.R` | Figure 2 a, b, c, d |
| `Fig2c_length_at_age_tests.R` | length-at-age tests quoted in the Results |
| `Fig3b_null_draws.R`, `Fig3b_null_draws_extra.R` | randomization nulls for Figure 3b and **Table S10b** |
| `Fig3b_sst_increment_test.R` | whether SST adds to the older-fish model (**Table S10c**) |
| `Fig3_randomisation_test.R` | slope randomizations and the gear-era model (**Table S10a**) |
| `Fig3_manuscript_style.R` | Figure 3 a, b and the within-era tests (Results, **Table S1**) |
| `FigS1_legend_side.R`, `FigS2_manuscript_style.R` | Figures S1 and S2 as published |
| `DataS1_figure_data.R` | Data S1: the data points, bars and test results in every figure panel |

Main-text figures are drawn as single panels and assembled into the final layout by hand.

## Decisions used throughout

They are set at the top of `00_setup.R` and described in the Methods.

* **Presence rule** (`keep_surveyed`): a spawn record counts as presence if it was surveyed,
  including records without a biomass estimate; records DFO classes as *Incomplete* are
  excluded, because that category first appears in the 1990s and would add presence only after
  the collapse. Table S9 repeats the results under the two alternative rules.
* **Historically used sections** (`MIN_ACTIVE = 6`): spawn recorded in at least six years,
  giving 19 sections.
* **Biosamples** (`MIN_FISH = 30`): a sample is used only if it holds at least 30 aged fish.
* **Older fish** (`OLD_AGE = 5`): age 5 and older.
* **Test fishery** (`keep_tf`): all months, seine sets, from 1977. The 1975 samples were
  collected in February only, and there are no samples for 1976.
* **Test-fishery samples drawn in the figures.** Two panels show a different set of test-fishery
  samples from the rule above: Fig. 2C (all samples, including 1975) and Fig. 2D (seine,
  March-May). All reported statistics, tables and other figures use the rule above.
* **Collapse boundary** (`BREAK_YEAR = 1984`): the year of the largest single-year decline in
  occupancy.
* **Map rule** (in `06`): the two-period maps show sites used in at least 2 years of any
  5-year window.

`01` writes two site-by-year files. `site_year_spawn.csv` keeps only records with coordinates
and is used for anything placed in space (contraction metrics, maps, per-area change).
`site_year_spawn_all.csv` keeps every record and is used for site occupancy histories, so a
site is never dropped from its own history for lacking a position.

## Data

| File | Source | Included |
|---|---|---|
| `Pacific_herring_spawn_index_data_2025_EN.csv` | DFO Pacific Herring Spawn Index, 1951-2025 | yes |
| `Lighthouse_Stations_SST_Combined.csv` | DFO BC lighthouse sea-surface temperature | yes |
| `ONI_index_1950_2025.csv`, `PDO_1854_2025.csv` | NOAA climate indices | yes |
| `Pacific herring catch and landed value dfo_INFLATION.xlsx` | DFO landed value, deflated with the CPI | yes |
| `SOG_TAC.csv` | total allowable catch, provided by DFO | no, available from DFO on request |
| `sections/SectionsIntegrated.shp` | DFO herring section boundaries | yes |
| `Biosample_Strait_of_Georgia.csv.gz` | DFO herring biosample database, Strait of Georgia, 1946-2024 (gzip-compressed; read directly) | yes |
| `Strait of Georgia_Roe_fishery_2026_02_26.csv` | DFO Herring Roe Fishery Catch Data, Strait of Georgia, 1972-2025 (unmodified; `WP` marks catches DFO withholds for privacy) | yes, for reference; not read by the code |
| `SOG_herring_catch_all_fishing_types*.csv` | DFO commercial catch (reduction, food and bait, roe) by season, area, fishery and gear, provided by DFO | no, available from DFO on request |

Catch data for the historical reduction fishery (before the roe fishery) and the food-and-bait
fishery, and total allowable catch, were obtained directly from DFO and are available from the
department on request, as is the detailed catch series derived from them
(`catch_decomposition.csv`). The code reads catch for all fisheries, including roe, from the
DFO file listed as not included; the public roe-fishery file is provided for reference.
Annual catch totals and the older-fish removal series used in the models are included in
`Outputs/derived/annual_series.csv`.

The DFO spawn index, biosample, roe-fishery catch and lightstation data are published on the
Government of Canada Open Government Portal under the Open Government Licence - Canada; the NOAA ONI and
PDO series are in the public domain.

The biosample extract is published by DFO as a CSV and stored here gzip-compressed; it has no
usable header row, so column names are assigned from `BIO_COLS` in
`00_setup.R`, and two-digit years are converted to calendar years.

## Requirements

R 4.5 or later, with tidyverse, mgcv, nlme, lme4, segmented, strucchange, sf, adehabitatHR,
spdep, geosphere, ineq, rnaturalearth (and rnaturalearthhires), gratia, patchwork, ggrepel,
showtext, scales, openxlsx, knitr and rmarkdown.
