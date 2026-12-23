## =============================================================================
## Counts of records, sites and samples quoted in the Supplementary Materials (Study system,
## Historical spawning sections, Presence rule, Survey method, Biological samples, Table S2)
## Prints only; no files are written.  Run from Outputs/code:  Rscript 10_reported_counts.R
## =============================================================================
suppressPackageStartupMessages({library(dplyr); library(readr)})
source("00_setup.R")
say <- function(...) cat(sprintf(...), "\n", sep = "")

## ---- spawn records, 1951-2024 -----------------------------------------------
spawn <- read_csv(F_SPAWN, show_col_types = FALSE) %>%
  filter(Region == SOG_REGION, Year %in% YRS) %>%
  mutate(no_biomass = is.na(Surface) & is.na(Understory) & is.na(Macrocystis),
         biomass = rowSums(cbind(Surface, Understory, Macrocystis), na.rm = TRUE))
kept <- keep_surveyed(spawn)
say("Spawn records: %d at %d locations in %d sections", nrow(spawn),
    n_distinct(spawn$LocationCode), n_distinct(spawn$Section))
say("  without a biomass estimate: %d (%d surveyed, kept; %d Incomplete, excluded)",
    sum(spawn$no_biomass), sum(kept$no_biomass), nrow(spawn) - nrow(kept))

## ---- survey method ----------------------------------------------------------
dive <- kept %>% filter(Year >= 1985) %>% group_by(Year) %>%
  summarise(b = sum(biomass), share = 1 - sum(Surface, na.rm = TRUE) / b)
say("Dive surveys, share of spawn biomass: 1985 %.0f%%; 1986-1989 %.0f-%.0f%%; 1985-2024 %.0f%%",
    100 * dive$share[dive$Year == 1985], 100 * min(dive$share[dive$Year %in% 1986:1989]),
    100 * max(dive$share[dive$Year %in% 1986:1989]), 100 * weighted.mean(dive$share, dive$b))
say("Surface surveys, share of all records 1985-2024: %.0f%%",
    100 * mean(spawn$Method[spawn$Year >= 1985] %in% "Surface"))

## ---- sections and sites -----------------------------------------------------
sec <- kept %>% distinct(Section, Year) %>% count(Section, name = "years") %>% arrange(years)
say("Years with spawn, sections below the %d-year threshold: %s; next section: %d", MIN_ACTIVE,
    paste(sec$years[sec$years < MIN_ACTIVE], collapse = ", "), min(sec$years[sec$years >= MIN_ACTIVE]))
site <- kept %>% group_by(LocationCode) %>%
  summarise(pre = any(Year < BREAK_YEAR), post = any(Year >= BREAK_YEAR))
say("Sites with spawn before %d: %d, of which %d never recorded again; %d recorded only afterward",
    BREAK_YEAR, sum(site$pre), sum(site$pre & !site$post), sum(!site$pre))
occ <- read_csv(file.path(DERIVED, "site_occupancy_dataset.csv"), show_col_types = FALSE) %>%
  group_by(StatisticalArea) %>% summarise(occupied = sum(occupied))
say("Occupied site-years from %d: %s", TF_FIRST_YEAR,
    paste(sprintf("Area %d, %d", occ$StatisticalArea, occ$occupied), collapse = "; "))

## ---- biological samples -----------------------------------------------------
bio <- read_csv(F_BIO, show_col_types = FALSE, name_repair = "minimal", guess_max = 100000)
names(bio) <- BIO_COLS
bio <- bio %>%
  mutate(Year = recode_two_digit_year(year),
         across(c(age, stat_area, weight_g), ~ suppressWarnings(as.numeric(.x)))) %>%
  filter(!is.na(age), age >= 1, stat_area %in% BIO_AREAS)
tf_years <- bio %>% filter(source == "Test Fishery", keep_tf(source, Year, gear), Year >= BREAK_YEAR) %>%
  count(stat_area, Year) %>% filter(n >= MIN_FISH) %>% count(stat_area)
say("Years of test-fishery samples from %d: %s", BREAK_YEAR,
    paste(sprintf("Area %d, %d", tf_years$stat_area, tf_years$n), collapse = "; "))
index <- bio %>%
  filter(!is.na(weight_g), (source == "Reduction Fishery" & Year <= 1971) |
                             (source == "Roe Fishery" & gear == "Gillnet" & Year >= 1972)) %>%
  count(Year, season, sample_number) %>% filter(n >= MIN_FISH)
say("Selectivity index: %s samples, median %.0f aged fish per sample",
    format(nrow(index), big.mark = ","), median(index$n))
