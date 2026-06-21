# 0. HOUSEKEEPING ####
# clearing environment and memory
rm(list = ls())
graphics.off()

# loading packages
library(readxl)
library(tidyverse)
library(tableone)
library(countrycode)
library(AMR)
library(taxize)
library(purrr)
library(data.table)
library(tibble)
library(ggplot2)
library(ggtext)
library(forcats)
library(cmdstanr)
library(writexl)
library(arsenal)


# Setting working directory and file paths
setwd("/Users/anjalikanande/Work_Oxford/Vivli_2026")

input_output_path <- "/Users/anjalikanande/Work_Oxford/Vivli_2026/DataProcessing/Outputs"

dir.create(output_path, recursive = TRUE, showWarnings = FALSE)

# Helper to save CSV files
save_csv <- function(x, filename) {
  write.csv(x, file.path(input_output_path, filename), row.names = FALSE)
}

# 1. Read in data. This file was created and saved in the Outputs folder in raw_ATLAS_data_process_script.R

df_counts_income <- read.csv(file.path(input_output_path, "blood_count_dist_country_income.csv"), check.names = FALSE)

# 2. Rank countries by number of total isolates

## All countries over all the years
allcounts <- ggplot(df_counts_income,
       aes(x = reorder(country, total_counts),
           y = total_counts,
           fill = income_level)) +
  geom_col() +
  coord_flip()

allcounts

ggsave("total_counts_entire_dataset.png", plot = allcounts, path = output_path)

## Note: Malawi and Uganda are the only two low income countries in the data set. Both only have data from 2021-2023 and total counts are less than 100

## Countries where total isolates > 1000 over all the years

top41 <- df_counts_income %>%
  arrange(desc(total_counts)) %>%
  slice_head(n = 41)

ggplot(top41,
       aes(x = reorder(country, total_counts),
           y = total_counts,
           fill = income_level)) +
  geom_col() +
  coord_flip()

## All countries but grouped by income group 

ggplot(df_counts_income,
       aes(reorder(country, total_counts),
           total_counts)) +
  geom_col() +
  coord_flip() +
  facet_wrap(~ income_level, scales = "free_y")

## Countries where total isolates > 800 between 2018 and 2024 i.e., ATLAS dataset. Picked 800 instead of thousand since otherwise India was the only lower middle income country in there

counts_greater_800 <- df_counts_income %>%
  mutate(
    counts_2018_2024 = rowSums(
      select(., `2018`:`2024`),
      na.rm = TRUE
    )
  ) %>%
  filter(counts_2018_2024 > 800) %>%
  arrange(desc(counts_2018_2024))

total_counts_ATLAS_800subset <- ggplot(
  counts_greater_800,
  aes(
    x = reorder(country, counts_2018_2024),
    y = counts_2018_2024,
    fill = income_level
  )
) +
  geom_col() +
  coord_flip() +
  labs(
    x = "Country",
    y = "Number of isolates in ATLAS (2018–2024)",
    fill = "Income level"
  )
total_counts_ATLAS_800subset

ggsave("total_counts_ATLAS_800subset.png", plot = total_counts_ATLAS_800subset, path = output_path)

# 3. Heat map of total counts for countries with total count > 800 between 2018 and 2024 with income indicators

## Check this code, there is probably a better way to do this!
country_year <- counts_greater_800 %>%
  pivot_longer(
    cols = `2018`:`2024`,
    names_to = "year",
    values_to = "count"
  )

# Create a named color vector based on income level
income_colors <- c(
  "High income"          = "red",
  "Lower middle income"  = "green",
  "Upper middle income"  = "blue"
)

# Get countries in the same order as the plot (reordered by counts_2018_2024)
country_order <- country_year %>%
  distinct(country, counts_2018_2024, income_level) %>%
  arrange(counts_2018_2024) %>%
  mutate(label_color = income_colors[income_level])

temporal_heatmap <- ggplot(country_year,
       aes(year,
           reorder(country, counts_2018_2024),
           fill = count)) +
  geom_tile() +
  geom_tile(color = "white") +
  geom_text(
    aes(label = count),
    size = 3
  ) +
  scale_fill_viridis_c(
    trans = "log10",
    na.value = "white"
  ) +
  theme(
    axis.text.y = element_text(
      color = country_order$label_color
    )
  )

temporal_heatmap
ggsave("heatmap_temporal_ATLAS_800subset.png", plot = temporal_heatmap, path = output_path)

# 4. Aggregated temporal trends between 2018 and 2024

year_summary <- country_year %>%
  group_by(year) %>%
  summarise(
    total = sum(count),
    countries = sum(count > 0)
  )

## Trend by total number of isolates
ggplot(year_summary,
       aes(year, total, group = 1)) +
  geom_line() +
  geom_point()

## Trend by number of countries in the data set 
ggplot(year_summary,
       aes(year, countries, group = 1)) +
  geom_line() +
  geom_point()

