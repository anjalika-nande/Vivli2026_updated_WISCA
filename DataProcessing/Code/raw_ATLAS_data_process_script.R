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
library(future.apply)
library(parallel)
library(future)
library(rstan)
library(bayesplot)
library(mvtnorm)
library(posterior)
library(tibble)
library(ggplot2)
library(forcats)
library(cmdstanr)
library(writexl)
library(arsenal)
library(furrr)
library(sf)
library(scales)
library(rnaturalearth)
library(wbstats)
plan(multisession)

# Setting working directory and file paths
setwd("/Users/anjalikanande/Work_Oxford/Vivli_2026")

input_path <- "/Users/anjalikanande/Work_Oxford/Vivli_2026/DataProcessing/InputData"
output_path <- "/Users/anjalikanande/Work_Oxford/Vivli_2026/DataProcessing/Outputs"

dir.create(output_path, recursive = TRUE, showWarnings = FALSE)

# Helper to save CSV files
save_csv <- function(x, filename) {
  write.csv(x, file.path(output_path, filename), row.names = FALSE)
}

# 1. READ IN DATA 
## Raw ATLAS data. Note: this file is very large and won't be uploaded to Github.
df <- read.csv(file.path(input_path, "atlas_vivli_2004_2024.csv"), colClasses = rep("character", 127), na.strings = "", stringsAsFactors = FALSE)

## File mapping unique bacterial species in the ATLAS data set to their respective families. File was generated in the script Map_species_to_family.R
df_family <- read.csv(file.path(input_path, "species_with_family.csv"), stringsAsFactors = FALSE)

## File with list of unique antibiotics 
df_antibiotics <- read.csv(file.path(input_path, "Antibiotic_list_complete.csv"), stringsAsFactors = FALSE)

# 2. DATASET STRUCTURE AND BASIC CHECKS
dim(df)
head(df)
str(df)

## Rename columns to lower case and shorten
df <- df %>%
  rename(
    id         = Isolate.Id,
    study      = Study,
    species    = Species,
    country    = Country,
    source     = Source,
    gender     = Gender,
    age        = Age.Group,
    speciality = Speciality,
    year       = Year
  )

## Checking for duplicates
sum(duplicated(df$id)) # no duplicates. 

## Add column with bacterial family info using the AMR R package
df$family <- df_family$Family[match(df$species, df_family$Species)]

# 3. RAW BLOOD ISOLATE COUNTS BY COUNTRY 
## Filtering for blood isolates (ignoring blood vessel as a source) as this will be the focus of our analysis
df_blood <- df %>%
  filter(source == "Blood")

## Counts of blood isolates by country for the whole time-frame
df_blood_country <- df_blood %>%
  count(country, name = "n") %>%
  # calculating percentage contribution of each country to total blood isolates
  mutate(
    perc  = n / sum(n),
    label = paste0(country, " (", scales::percent(perc, accuracy = 0.1), ")")
  )

## Pie chart for blood isolates by country
ggplot(df_blood_country, aes(x = "", y = perc, fill = country)) +
  geom_col(width = 1, color = "white") +
  coord_polar(theta = "y") +
  geom_text(aes(label = label),
            position = position_stack(vjust = 0.5),
            color = "white", size = 5) +
  theme_void() +
  theme(legend.position = "none") +
  labs(title = "Counts of blood isolates by country")

## Save frequency table for data over the whole time-frame
counts_table <- df_blood_country[, c("country", "n", "perc")]
counts_table <- counts_table[order(-counts_table$n), ]
names(counts_table) <- c("country", "total_counts", "total_percent")

## To the table above add counts for each year
### Generate yearly counts
year_counts <- df_blood %>%
  count(country, year) %>%
  pivot_wider(
    names_from = year,
    values_from = n,
    values_fill = 0
  )

### Re-order columns such that the years are in proper order
year_cols <- sort(as.integer(setdiff(names(year_counts), "country")))
year_counts <- year_counts %>%
  select(country, all_of(as.character(year_cols)))

counts_table <- counts_table %>%
  left_join(year_counts, by = "country")

## Save file
save_csv(counts_table, "blood_count_dist_country.csv")

# 4. HEATMAP SHOWING RAW BLOOD ISOLATE COUNTS BY COUNTRY 
## Adding ISO3C code to data
df_blood_country <- df_blood_country %>%
  mutate(iso3c = countrycode(country, origin = "country.name", destination = "iso3c"))

# Creating a country heat map for blood isolate counts
world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") %>%
  left_join(df_blood_country, by = c("iso_a3_eh" = "iso3c"))

p_heatmap <- ggplot(world) +
  geom_sf(aes(fill = n), color = "white", size = 0.2) +   # thin borders
  scale_fill_gradient(
    low = "#619cff",   # medium blue
    high = "#ff6f61",  # medium red
    na.value = "grey90"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, size = 18, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 14),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10)
  ) +
  labs(
    title = "Global distribution of ATLAS blood isolates",
    fill = "Value"
  )

ggsave("blood_isolates_heatmap.png", plot = p_heatmap, path = output_path)

# 5. RAW BLOOD ISOLATE COUNTS BY WORLD BANK INCOME GROUP 
## Getting World Bank income group data
countries <- wb_countries()
income <- countries[, c("iso3c", "country", "income_level")]

## Adding ISO3C to blood isolate data
df_blood <- df_blood %>%
  mutate(iso3c = countrycode(country, origin = "country.name", destination = "iso3c"))

## Joining income group to blood isolate data
df_blood <- df_blood %>%
  left_join(income, by = "iso3c")

df_blood %>% filter(income_level == "Not classified" | is.na(income_level)) %>% distinct(iso3c)
## Taiwan and Venezuela are the two countries with missing income group
## From a Google search, Taiwan is high-income
## Venezuela is genuinely currently unclassified by the World Bank due to a lack of economic data

## filling in the gaps for Taiwan
df_blood <- df_blood %>%
  mutate(income_level = ifelse(iso3c == "TWN", "High income", income_level))

## Update counts_table data-frame with income group info and save another csv
income_lookup <- df_blood %>%
  select(country.x, income_level) %>%
  distinct()

counts_table_income <- counts_table %>%
  left_join(income_lookup, by = c("country" = "country.x"))

## Save file
save_csv(counts_table_income, "blood_count_dist_country_income.csv")

## Full analysis of this table is done in the script counts_dist_analysis.R. Keeping some aggregated visualisations here.  

## Aggregating at the level of income groups
### Counts of blood isolates by income group & removing countries that are not classified (this is just Venezuela)
df_blood_income <- df_blood %>%
  count(income_level, name = "n") %>%
  filter(income_level != "Not classified") %>%
  # adding each income group's percentage contribution to total blood isolates
  mutate(
    perc  = n / sum(n),
    label = paste0(income_level, " (", scales::percent(perc, accuracy = 0.1), ")")
  )

### creating a pie chart for raw blood isolate counts by World Bank income group
ggplot(df_blood_income, aes(x = "", y = perc, fill = income_level)) +
  geom_col(width = 1, color = "white") +
  coord_polar(theta = "y") +
  geom_text(aes(label = label),
            position = position_stack(vjust = 0.5),
            color = "white", size = 5) +
  theme_void() +
  theme(legend.position = "none") +
  labs(title = "Counts of isolates by World Bank income group")

# 6. LOOK AT THE CONTRIBUTION OF EACH OF THE STUDIES IN THE DATA SET 
## Isolate counts and percentages by study
n_study <- df %>%
  count(study, name = "count") %>%
  mutate(percent = round(100 * count / nrow(df), 1)) %>%
  arrange(desc(count))
print(n_study)

## Checking duration of each study
n_study_country <- df %>%
  group_by(study) %>%
  summarise(
    start = min(year),
    end = max(year),
    n_countries = n_distinct(country),
    .groups = "drop"
  )

### NOTE: ATLAS is the only one from 2018-2024 so if we restrict to the last few years, we will by definition restrict to ATLAS.

# 7. SUBSET DATA FRAME TO GET ONLY ATLAS ISOLATES
df_blood_ATLAS <- df_blood %>% filter(study == "ATLAS")

# 8. HOW MANY UNIQUE PATHOGENS AND PATHOGEN FAMILIES EXIST IN THE ATLAS DATA SET FOR BLOOD ISOLATES?

## Checking number of unique species
species <- unique(df_blood_ATLAS$species)
length(species)

## Checking number of unique bacterial families
bact_fam <- unique(df_blood_ATLAS$family)
length(bact_fam)

## Distribution of species in the data set

species_counts <- df_blood_ATLAS %>%
  count(species, name = "n") %>%
  arrange(desc(n)) %>%
  mutate(
    perc = n / sum(n)
  )

### All species
ggplot(species_counts,
       aes(x = reorder(species, n),
           y = n)) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Blood isolates by species",
    x = "Species",
    y = "Number of isolates"
  ) +
  theme_minimal()

### Picking top 44 species since they have at least 100 isolates (but note this is for all countries aggregated and across all years).
### Note: top 20 species account for ~ 90% of isolates, top 44 ~ 98%
top44_species <- species_counts %>%
  slice_max(n, n = 44) %>%
  mutate(
    label = scales::percent(perc, accuracy = 0.1)
  )

species_dist <- ggplot(top44_species,
       aes(x = reorder(species, n),
           y = n)) +
  geom_col() +
  geom_text(
    aes(label = label),
    hjust = -0.1
  ) +
  coord_flip() +
  xlab("Species") +
  ylab("Number of isolates") +
  theme_minimal()
species_dist

ggsave("species_dist_top44.png", plot = species_dist, path = output_path, width = 12, height = 10, dpi = 300)

# 9. SUBSET DATA TO FOCUS ON OUR CHOSEN COUNTRIES

df_blood_ATLAS <- df_blood_ATLAS %>% rename(country = country.x) # Clean this code, shouldn't happen in the first place

countries_of_interest <- c(
  "Canada",
  "Spain",
  "China",
  "India",
  "Brazil",
  "South Africa",
  "Thailand",
  "Nigeria",
  "Morocco"
)

df_blood_ATLAS_subset <- df_blood_ATLAS %>% filter(country %in% countries_of_interest)

## Get rid of columns where every entry is NA
### Remove unwanted columns
df_blood_ATLAS_subset <- df_blood_ATLAS_subset %>%
  select(-any_of(c("country.y", "State")))

### Move iso3, family, and income_group right after country
df_blood_ATLAS_subset <- df_blood_ATLAS_subset %>%
  relocate(any_of(c("iso3c", "family", "income_level")), .after = country)

### Antibiotic columns start at column 13
abx_cols <- names(df_blood_ATLAS_subset)[13:ncol(df_blood_ATLAS_subset)]
abx_cols <- abx_cols[!grepl("_I$", abx_cols)] # To get unique antibiotic names and dropping the susceptibility columns

### Find antibiotic columns that are entirely NA
na_abx_cols <- abx_cols[sapply(df_blood_ATLAS_subset[abx_cols], function(x) all(is.na(x)))]

### Also remove matching *_I columns, if they exist
na_abx_cols_I <- paste0(na_abx_cols, "_I")
na_abx_cols_I <- na_abx_cols_I[na_abx_cols_I %in% names(df_blood_ATLAS_subset)]

### Drop them
df_blood_ATLAS_subset <- df_blood_ATLAS_subset %>%
  select(-any_of(c(na_abx_cols, na_abx_cols_I)))

### Reduce time frame to 2021 - 2024
years_of_interest <- c(
  "2021",
  "2022",
  "2023",
  "2024"
)

df_blood_ATLAS_subset <- df_blood_ATLAS_subset %>% filter(year %in% years_of_interest)

## To keep the scripts easy to use, saving this subset of data and continuing in the script subset_ATLAS_data_process_script.R
## Which will contain EUCAST breakpoints and further processing code. 

write.csv(df_blood_ATLAS_subset, file.path(input_path, "blood_ATLAS_subset_2021-2024.csv"), row.names = FALSE)
