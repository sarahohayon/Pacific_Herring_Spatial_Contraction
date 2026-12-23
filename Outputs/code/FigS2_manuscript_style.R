## Fig. S2 in the main-text style (Figs. 1-2): age composition of the seine test
## fishery (A) and the roe-gillnet catch (B), stacked by age class.
## Same data and binning as 08_roe_gillnet_age_composition.Rmd (chunk figS2);
## only the styling changes: theme_science, closure band, gold-rush rectangle, dashed line at the
## 1984 collapse, Fig. 2C age colours, bold panel letter + title.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(patchwork); library(scales)
})
if (!exists("S2_TAG")) S2_TAG <- "mainstyle"
if (!exists("SIDE")) SIDE <- TRUE       # TRUE (as published): A and B side by side, one key
if (SIDE) { LEG_OUT <- TRUE; S2_TAG <- "side_by_side" }
if (!exists("LEG_OUT")) LEG_OUT <- FALSE   # TRUE: age key outside, right of panel A
source("00_setup.R")
if (!exists("OUT_S2")) OUT_S2 <- FIGS
if (!exists("XSCALE")) XSCALE <- scale_x_continuous(          # as published: samples start in 1972
  limits = c(1965, 2025), breaks = seq(1970, 2020, by = 10), expand = expansion(mult = c(0.01, 0.02)))

bio_raw <- read_csv(F_BIO, show_col_types = FALSE, name_repair = "minimal", guess_max = 100000)
names(bio_raw) <- BIO_COLS
bio <- bio_raw %>%
  mutate(age = suppressWarnings(as.numeric(age)),
         stat_area = suppressWarnings(as.numeric(stat_area)),
         Year = recode_two_digit_year(year)) %>%
  filter(stat_area %in% BIO_AREAS, !is.na(age), age >= 1)
gn <- bio %>% filter(source == "Roe Fishery", gear == "Gillnet")
tf <- bio %>% filter(source == "Test Fishery", keep_tf(source, Year, gear))
gn <- gn %>% filter(Year %in% (gn %>% count(Year) %>% filter(n >= MIN_FISH) %>% pull(Year)))
tf <- tf %>% filter(Year %in% (tf %>% count(Year) %>% filter(n >= MIN_FISH) %>% pull(Year)))

AGES_CMP <- 2:10
age_bin  <- function(a) pmin(pmax(a, 2), 10)
## Fig. 2C colours for ages 2-9; 10+ continues the ramp
age_palette <- c("2"="#2D6A4F","3"="#40916C","4"="#74C69D","5"="#B7E4C7","6"="#FFD166",
                 "7"="#F4A261","8"="#E76F51","9"="#C0392B","10"="#7B241C")
age_labels  <- c("2"="≤2","3"="3","4"="4","5"="5","6"="6","7"="7","8"="8","9"="9","10"="10+")

comp <- bind_rows(gn %>% mutate(src = "gn"), tf %>% mutate(src = "tf")) %>%
  mutate(age_c = age_bin(age)) %>%
  count(src, Year, age_c, name = "n") %>%
  group_by(src) %>%
  complete(Year = full_seq(Year, 1), age_c = AGES_CMP, fill = list(n = 0)) %>%
  group_by(src, Year) %>% filter(sum(n) > 0) %>% mutate(prop = n / sum(n)) %>% ungroup() %>%
  mutate(age_f = factor(age_c, levels = rev(AGES_CMP),
                        labels = unname(age_labels[as.character(rev(AGES_CMP))])))
stopifnot(all(abs(comp %>% group_by(src, Year) %>% summarise(t = sum(prop), .groups="drop") %>% pull(t) - 1) < 1e-9))
thresh <- comp %>% group_by(src, Year) %>% summarise(p_young = sum(prop[age_c <= 4]), .groups = "drop")

save_figdata(comp %>% transmute(sample = if_else(src == "tf", "Test fishery", "Roe gillnet"), Year, age_class = age_f,
                                n_fish = n, proportion = prop) %>% arrange(desc(sample), Year), "FigS2_age_composition")

fill_vals <- setNames(unname(age_palette[as.character(rev(AGES_CMP))]),
                      unname(age_labels[as.character(rev(AGES_CMP))]))
GOLD <- c(1978, 1979)

panel <- function(s, letter, title, legend = FALSE, xlab = NULL) {
  d <- filter(comp, src == s); th <- filter(thresh, src == s)
  ggplot(d, aes(Year, prop, fill = age_f)) +
    ## 1968-1971 closure (red band), as in Figs. 1-2
    annotate("rect", xmin = 1968, xmax = 1971, ymin = -Inf, ymax = Inf, fill = "#f4a3a3", alpha = 0.6) +
    geom_area(linewidth = 0, alpha = 0.95) +
    geom_line(data = th, aes(Year, p_young), inherit.aes = FALSE,
              colour = "black", linewidth = 1, lineend = "round") +
    ## gold rush: label above the stack, as "Herring Gold Rush" in Fig. 1F
    ## gold rush 1978-1979: rectangle outline over the two years
    annotate("rect", xmin = GOLD[1] - 0.5, xmax = GOLD[2] + 0.5, ymin = 0, ymax = 1.02,
             fill = NA, colour = "grey10", linewidth = 0.6) +
    annotate("text", x = mean(GOLD), y = 1.035, label = "Herring\nGold Rush",
             size = 4.6, vjust = 0, hjust = 0.5, lineheight = 0.9) +
    ## spatial collapse: first post-collapse year, 1984 (MS: post-collapse era begins 1984)
    annotate("segment", x = 1984, xend = 1984, y = 0, yend = 1.06,
             colour = "grey20", linewidth = 0.9, linetype = "dashed") +
    annotate("text", x = 1985, y = 1.035, label = "Spatial collapse\n(1984)",
             size = 4.6, vjust = 0, hjust = 0, lineheight = 0.9) +
    scale_fill_manual(values = fill_vals, name = "Age",
                      guide = guide_legend(reverse = TRUE, ncol = 1,
                                           keyheight = unit(16, "pt"), keywidth = unit(16, "pt"))) +
    scale_y_continuous(labels = percent_format(1), breaks = seq(0, 1, 0.25),
                       limits = c(0, 1.15), expand = expansion(mult = c(0, 0))) +
    XSCALE +
    labs(x = xlab, y = "Proportion of aged fish",
         title = paste0("**", letter, "**&nbsp;&nbsp;&nbsp;&nbsp;**", title, "**")) +
    theme_science +
    theme(plot.title = element_text(face = "bold", size = 24, hjust = 0, margin = margin(b = 10)),
          plot.title.position = "plot",
          legend.position = if (!legend) "none" else if (LEG_OUT) "right" else "inside",
          legend.position.inside = c(0.02, 0.5), legend.justification = c(0, 0.5),
          legend.background = element_blank(),
          legend.text = element_text(size = 16), legend.title = element_text(size = 17))
}
## bold letter and title as plain text (ggtext may be missing)
fix_title <- function(p, letter, title) p + labs(title = paste0(letter, "     ", title))

pA <- fix_title(panel("tf", "A", "", legend = TRUE), "A", "Age composition of the test fishery")
pB <- fix_title(panel("gn", "B", "", legend = FALSE, xlab = "Year"), "B", "Age composition of the roe-gillnet catch")
if (SIDE) {
  pA <- pA + labs(x = "Year")
  pB <- pB + theme(axis.title.y = element_blank(), axis.text.y = element_blank())
}
fig <- if (SIDE) (pA | pB) + plot_layout(guides = "collect") else if (LEG_OUT) (pA / pB) + plot_layout(guides = "collect") else pA / pB

if (nzchar(HERRING_FONT)) showtext::showtext_opts(dpi = 300)
ggsave(file.path(OUT_S2, paste0("FigS2_age_composition_", S2_TAG, ".png")), fig, width = if (SIDE) 17 else 9, height = if (SIDE) 6.5 else 12, dpi = 300, bg = "white")
if (nzchar(HERRING_FONT)) showtext::showtext_opts(dpi = 96)
ggsave(file.path(OUT_S2, paste0("FigS2_age_composition_", S2_TAG, ".pdf")), fig, width = if (SIDE) 17 else 9, height = if (SIDE) 6.5 else 12, bg = "white", device = cairo_pdf)
message("Saved Fig. S2 (main style)")
