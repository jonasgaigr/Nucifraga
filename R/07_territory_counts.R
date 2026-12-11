#----------------------------------------------------------#
# 07 Territories per field: 2026 mapping and top 2025 fields -----
#----------------------------------------------------------#
# Input:  Data/Input/mapovani_2026.csv, Data/Processed/fields_clean.rds
# Output: Outputs/Figures/fig8_mapping_2026_territories{,_cs}.{pdf,png,tiff}
#         Outputs/Figures/fig9_top_fields_2025{,_cs}.{pdf,png,tiff}
#
# Figure 8: in 2026, the 1st visit to each field was counted in two ways:
# along two transects (the 2025 protocol, 4-6 km in total) and by territory
# mapping over the whole field. Both 1st-visit counts are set beside the season
# total, the number of distinct territories mapped in the field over all
# visits (not the sum of the visits). The input is transcribed from Tables 5
# and 6 of the 2026 report; it is not part of Oresnik_statistika.xlsx. Fields
# with territory mapping only (no transect count in the 1st visit) are not in
# the file.
#
# Figure 9: the 2025 fields with the most territories (those of Table 3 in the
# 2025 report), with territories per visit and the field total, which in 2025
# is the higher of the two visit counts.

source(here::here("R", "00_setup.R"))

file_suffix <- c(en = "", cs = "_cs")
x_label <- c(en = "Number of territories", cs = "Počet teritorií")

#----------------------------------------------------------#
# Shared bar chart -----
#----------------------------------------------------------#
# One group per field, in the row order of `data` from the top; one bar per
# series in `colours`, drawn top to bottom in that order
territory_bars <- function(data, colours, series_labels, lang, x_step) {
  long <- data %>%
    mutate(field = paste(area, kfme_cell)) %>%
    select(field, all_of(names(colours))) %>%
    pivot_longer(-field, names_to = "series", values_to = "territories") %>%
    mutate(
      field = factor(field, levels = rev(unique(field))),
      series = factor(series, levels = names(colours))
    )

  ggplot(long, aes(x = territories, y = field, fill = series)) +
    # reverse: the first series sits at the top of each group, in legend order
    geom_col(width = 0.84, position = position_dodge2(padding = 0.12, reverse = TRUE)) +
    scale_fill_manual(values = colours, labels = series_labels, name = NULL) +
    scale_x_continuous(breaks = seq(0, max(long$territories), x_step),
                       expand = expansion(mult = c(0, 0.03))) +
    labs(x = x_label[[lang]], y = NULL) +
    theme(
      legend.position = "top",
      legend.justification = "left",
      legend.key.size = unit(3, "mm"),
      panel.grid.major.y = element_blank(),
      panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.25),
      axis.ticks.y = element_blank()
    )
}

#----------------------------------------------------------#
# Figure 8: two transects vs the whole field, 2026 -----
#----------------------------------------------------------#
mapping <- read_csv(here("Data", "Input", "mapovani_2026.csv"), show_col_types = FALSE)

# Transects cover part of the field, so their count cannot exceed the
# whole-field count of the same visit; no single visit can exceed the total
stopifnot(
  !anyNA(mapping),
  !anyDuplicated(mapping$kfme_cell),
  all(mapping$lines_1 <= mapping$field_1),
  all(mapping$lines_4 <= mapping$field_4),
  all(pmax(mapping$field_1, mapping$field_4) <= mapping$total)
)

# Brown for the 2025 transect protocol, greens for the 2026 whole-field
# mapping: light for the 1st visit, dark for the season total
mapping_colours <- c(lines_1 = col_accent, field_1 = col_light, total = col_main)
mapping_labels <- list(
  en = c(lines_1 = "Two transects (4–6 km), 1st visit",
         field_1 = "Whole field, 1st visit",
         total = "Whole field, all visits"),
  cs = c(lines_1 = "Dvě linie (4–6 km), 1. termín",
         field_1 = "Celé pole, 1. termín",
         total = "Celé pole, všechny termíny")
)

# Fields ordered by season total, largest at the top; ties keep the table order
mapping <- mapping %>% arrange(desc(total))

for (lang in c("en", "cs")) {
  fig_8 <- territory_bars(mapping, mapping_colours, mapping_labels[[lang]], lang, x_step = 5)
  save_figure(fig_8, paste0("fig8_mapping_2026_territories", file_suffix[[lang]]), height_mm = 110)
}

#----------------------------------------------------------#
# Figure 9: fields with the most territories, 2025 -----
#----------------------------------------------------------#
fields <- readRDS(path_clean_rds)

# Table 3 of the 2025 report lists every field with at least this many
top_min_territories <- 5

# Area names are not in the source data; these are the ones in Table 3
top_areas_2025 <- tribble(
  ~kfme_cell, ~area,
  "5255db",   "Ještěd",
  "6248ad",   "Rokycansko",
  "7252ad",   "Kaplicko",
  "5843cd",   "Slavkovský les",
  "5738bd",   "Ašsko",
  "5446ac",   "Krušné hory",
  "5942ca",   "Slavkovský les",
  "6156da",   "Kutnohorsko"
)

# Ordered by total, largest at the top; ties by density per km of transect
top_2025 <- fields %>%
  filter(count_total >= top_min_territories) %>%
  arrange(desc(count_total), desc(density)) %>%
  left_join(top_areas_2025, by = "kfme_cell") %>%
  select(kfme_cell, area, count_1, count_2, count_total)

# Stops if a field enters the top group without an area name
stopifnot(
  !anyNA(top_2025),
  all(top_2025$count_total == pmax(top_2025$count_1, top_2025$count_2))
)

# Browns for the two transect visits, as for the transects in Figure 8; dark
# green for the field total
top_colours <- c(count_1 = col_accent, count_2 = col_accent_light, count_total = col_main)
top_labels <- list(
  en = c(count_1 = "1st visit", count_2 = "2nd visit",
         count_total = "Total (higher of the two visits)"),
  cs = c(count_1 = "1. termín", count_2 = "2. termín",
         count_total = "Celkem (vyšší z obou termínů)")
)

for (lang in c("en", "cs")) {
  fig_9 <- territory_bars(top_2025, top_colours, top_labels[[lang]], lang, x_step = 1)
  save_figure(fig_9, paste0("fig9_top_fields_2025", file_suffix[[lang]]), height_mm = 65)
}

message("07: territory-count figures written to ", dir_figures)
