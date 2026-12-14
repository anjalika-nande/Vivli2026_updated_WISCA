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
library(dplyr)
library(stringr)
plan(multisession)

# Setting working directory and file paths
setwd("/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA")

input_path <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/DataProcessing/InputData"

## Outputs for data processing
output_path <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/DataProcessing/Outputs/Safrica"
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)

## Outputs for inference inputs
output_path_inf <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/InputData/Safrica"
dir.create(output_path_inf, recursive = TRUE, showWarnings = FALSE)

# Helper to save CSV files
save_csv <- function(x, filename) {
  write.csv(x, file.path(output_path, filename), row.names = FALSE)
}

# 1. READ IN DATA 
## Subset of the ATLAS data for our countries and time frame of interest processed in subset_ATLAS_data_process_script.R
## Contains susceptibility classification by EUCAST breakpoints 
df <- read.csv(file.path(input_path, "blood_ATLAS_subset_adult_2021-2024_EUCAST.csv"), stringsAsFactors = FALSE)

## File with list of unique antibiotics 
df_antibiotics <- read.csv(file.path(input_path, "Antibiotic_list_complete.csv"), stringsAsFactors = FALSE)

## Need to sort out this formatting but okay for now
df_antibiotics$Antibiotic <- gsub(" ", ".", df_antibiotics$Antibiotic)

# 2. RESTRICT TO SAFRICA AND PLOT PATHOGEN FREQUENCIES OVER THE WHOLE TIME FRAME

df_safrica <- df %>% filter(country == 'South Africa')

## Checking number of unique species
species <- unique(df_safrica$species)
length(species)

## Checking number of unique bacterial families
bact_fam <- unique(df_safrica$family)
length(bact_fam)

## Distribution of species in the data set
species_counts <- df_safrica %>%
  count(species, name = "n") %>%
  arrange(desc(n)) %>%
  mutate(
    perc = n / sum(n)
  )

min(species_counts$n)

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

### Picking top 15 species since they have >= 10 isolates 
top_species <- species_counts %>%
  slice_max(n, n = 15) %>%
  mutate(
    label = scales::percent(perc, accuracy = 0.1)
  )

species_dist <- ggplot(top_species, aes(x = reorder(species, n), y = n)) + 
                geom_col() + geom_text(aes(label = label), hjust = -0.1) +
                coord_flip() + xlab("Species") +
                ylab("Number of isolates") + theme_minimal()

species_dist

# 3. ANALYSE PER TIME FRAME OF INTEREST
## 3.1 We first want to consider just 2023 and validate on 2024
df_safrica_2023 <- df_safrica %>% filter(year == '2023')

## Checking number of unique species
species <- unique(df_safrica_2023$species)
length(species)

## Checking number of unique bacterial families
bact_fam <- unique(df_safrica_2023$family)
length(bact_fam)

### 3.1.1 Distribution of species
species_counts <- df_safrica_2023 %>%
  count(species, name = "n") %>%
  arrange(desc(n)) %>%
  mutate(
    perc = n / sum(n)
  ) %>%
  mutate(
    label = scales::percent(perc, accuracy = 0.1)
  )

### Adding gram positive/negative info
species_counts <- species_counts %>%
  mutate(gramstain_amr = mo_gramstain(species))

### Counting the number of gram-positive and negative isolates for species with < 5 isolates.
gram_isolate_counts <- species_counts %>%
  filter(n < 5) %>%
  group_by(gramstain_amr) %>%
  summarise(
    total_isolates = sum(n),
    .groups = "drop"
  )

### All species
species_dist_all <- ggplot(species_counts, aes(x = reorder(species, n), y = n)) + 
  geom_col() + geom_text(aes(label = label), hjust = -0.1) +
  coord_flip() + xlab("Species") +
  ylab("Number of isolates") + theme_minimal()

species_dist_all
ggsave("species_dist_safrica_2023.png", plot = species_dist_all, path = output_path, width = 12, height = 10, dpi = 300)

### Picking top 12 species since they have >= 5 isolates and account for ~ 88% of isolates (might want to include more?)
sum(species_counts$perc[1:12])

top_species <- species_counts %>%
  filter(n > 4) %>%
  mutate(
    label = scales::percent(perc, accuracy = 0.1)
  )

species_dist_top <- ggplot(top_species, aes(x = reorder(species, n), y = n)) + 
  geom_col() + geom_text(aes(label = label), hjust = -0.1) +
  coord_flip() + xlab("Species") +
  ylab("Number of isolates") + theme_minimal()

species_dist_top

ggsave("species_dist_top_safrica_2023.png", plot = species_dist_top, path = output_path, width = 12, height = 10, dpi = 300)

## Create a df that counts number of isolates by covariates of interest
df_safrica_2023_covar <- df_safrica_2023 %>%
  group_by(species) %>%
  summarise(
    Total    = n(),
    Male     = sum(gender == "Male", na.rm = TRUE),
    Female   = sum(gender == "Female", na.rm = TRUE),
    `<=60`    = sum(age != "61+", na.rm = TRUE),
    `61+`    = sum(age == "61+", na.rm = TRUE),
    ICU      = sum(icu == 1, na.rm = TRUE),
    `non-ICU` = sum(icu == 0, na.rm = TRUE),
    .groups  = "drop"
  )

view(df_safrica_2023_covar)

save_csv(df_safrica_2023_covar, "covariate_summary_stats_safrica_2023")

### Most of the top 12 species apart from 3 don't have zeros in any of the covariates at this aggregated level.

## Create a df with number of counts from each of the categories of interest
df_safrica_2023_covar_comb <- df_safrica_2023 %>%
  group_by(species) %>%
  summarise(
    total = n(),
    male_le60_icu      = sum(gender == "Male"   & age != "61+" & icu == 1, na.rm = TRUE),
    male_le60_nonicu   = sum(gender == "Male"   & age != "61+" & icu == 0, na.rm = TRUE),
    male_61plus_icu    = sum(gender == "Male"   & age == "61+"  & icu == 1, na.rm = TRUE),
    male_61plus_nonicu = sum(gender == "Male"   & age == "61+"  & icu == 0, na.rm = TRUE),
    
    female_le60_icu      = sum(gender == "Female" & age != "61+" & icu == 1, na.rm = TRUE),
    female_le60_nonicu   = sum(gender == "Female" & age != "61+" & icu == 0, na.rm = TRUE),
    female_61plus_icu    = sum(gender == "Female" & age == "61+"  & icu == 1, na.rm = TRUE),
    female_61plus_nonicu = sum(gender == "Female" & age == "61+"  & icu == 0, na.rm = TRUE),
    .groups = "drop"
  )

view(df_safrica_2023_covar_comb)
save_csv(df_safrica_2023_covar_comb, "covariate_combined_summary_stats_safrica_2023")

### Apart from the top pathogen there are zeros for at least one combined category for all other pathogens. 
### Till the 12th ranked species, half or less than half categories have zeros so might be okay

### 3.1.2 What antibiotics are tested for susceptibility for each pathogen?

#### Antibiotic columns to use
abx_cols <- intersect(df_antibiotics$Antibiotic, names(df_safrica_2023))

#### Number of isolates per species
species_counts <- df_safrica_2023 %>%
  count(species, name = "n_isolates")

#### Number of non-NA tests per species and antibiotic
heat_df <- df_safrica_2023 %>%
  select(species, all_of(abx_cols)) %>%
  mutate(
    across(
      all_of(abx_cols),
      ~ !is.na(.)
    )
  ) %>%
  pivot_longer(
    cols = -species,
    names_to = "antibiotic",
    values_to = "tested"
  ) %>%
  group_by(species, antibiotic) %>%
  summarise(
    n_tests = sum(tested),
    .groups = "drop"
  ) %>%
  left_join(species_counts, by = "species") %>%
  mutate(
    prop_tested = n_tests / n_isolates
  )

species_order <- species_counts %>%
  arrange(n_isolates) %>%
  pull(species)

heat_df$species <- factor(
  heat_df$species,
  levels = species_order
)

#### Always check that this is true in heat_df before binarising 
heat_df$tested <- ifelse(heat_df$prop_tested > 0, 1, 0) # Prop tested are always either 0 or 1

heat_number_tested <- ggplot(
  heat_df,
  aes(x = antibiotic,
      y = species,
      fill = factor(tested))
) +
  geom_tile(color = "grey90") +
  scale_fill_manual(
    values = c("0" = "white",
               "1" = "steelblue"),
    labels = c("Not tested", "Tested"),
    name = NULL
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(
    x = "Antibiotic",
    y = "Species"
  )

heat_number_tested

ggsave("species_antibiotics_tested_safrica_2023.png", plot = heat_number_tested, path = output_path, width = 12, height = 10, dpi = 300)

### 3.1.3 Proportion of susceptibility among tested isolates
#### Antibiotic columns to use
abx_cols <- intersect(df_antibiotics$Antibiotic, names(df_safrica_2023))
sir_cols <- paste0(abx_cols, "_SIR_EUCAST_IR")

#### Number of isolates per species
species_counts <- df_safrica_2023 %>%
  count(species, name = "n_isolates")

#### Calculate proportion susceptible
heat_df_sus <- df_safrica_2023 %>%
  select(species, all_of(sir_cols)) %>%
  pivot_longer(
    cols = -species,
    names_to = "antibiotic",
    values_to = "sir"
  ) %>%
  group_by(species, antibiotic) %>%
  summarise(
    n_tested = sum(!is.na(sir)),
    n_susceptible = sum(sir %in% c("S", "I"), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    prop_susceptible = ifelse(
      n_tested > 0,
      n_susceptible / n_tested,
      NA_real_
    )
  )

species_order <- species_counts %>%
  arrange(n_isolates) %>%
  pull(species)

heat_df_sus$species <- factor(heat_df_sus$species, levels = species_order)

#### Clean antibiotic names for plotting
heat_df_sus$antibiotic <- gsub(
  "_SIR_EUCAST_IR$",
  "",
  heat_df_sus$antibiotic
)

# Heatmap
heat_prop_sus <- ggplot(
  heat_df_sus,
  aes(
    x = antibiotic,
    y = species,
    fill = prop_susceptible
  )
) +
  geom_tile(color = "grey90") +
  scale_fill_gradient(
    low = "red",
    high = "darkgreen",
    limits = c(0, 1),
    na.value = "white",
    name = "Proportion\nsusceptible"
  ) +
  labs(
    x = "Antibiotic",
    y = "Species",
    title = "Proportion susceptible by species and antibiotic"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid = element_blank()
  )

heat_prop_sus
ggsave("species_antibiotics_EUCAST_sus_safrica_2023.png", plot = heat_prop_sus, path = output_path, width = 12, height = 10, dpi = 300)

# 4. Clean file and add information about intrinsic resistance
## At this stage keep all pathogens but with gram stain info since we might have to lump drop them differently in later iterations
## Drop all antibiotics with NAs for EUCAST for all isolates and binarise entries. 1 for susceptible or intermediate (S or I), 0 for resistant (R). NAs are kept as NAs
## Information about intrinsic resistance is added here since the AMR package didn't do it for some reason! (check why when time in the future)

sir_cols_keep <- df_safrica_2023 %>%
  select(ends_with("_SIR_EUCAST_IR")) %>%
  select(where(~ !all(is.na(.)))) %>%
  names()

for (col in sir_cols) {
  # Extract antibiotic prefix
  ab <- str_remove(col, "_SIR_EUCAST_IR$")
  
  # Corresponding intrinsic resistance column
  ir_col <- paste0(ab, "_intrinsic_resistant")
  
  if (ir_col %in% names(df_safrica_2023)) {
    df_safrica_2023 <- df_safrica_2023 %>%
      mutate(
        !!col := if_else(
          is.na(.data[[col]]) & .data[[ir_col]] == TRUE,
          "R",
          .data[[col]]
        )
      )
  } else {
    warning(paste("No matching intrinsic resistance column found for:", ab))
  }
}

df_safrica_2023_clean <- df_safrica_2023 %>%
  select(
    country, species, family, gender, age, icu, year, gramstain_amr,
    all_of(sir_cols_keep)
  ) %>%
  rename_with(
    ~ sub("_SIR_EUCAST_IR$", "_bin", .x),
    all_of(sir_cols_keep)
  ) %>%
  mutate(
    across(
      ends_with("_bin"),
      ~ case_when(
        is.na(.) ~ NA_integer_,
        . %in% c("S", "I") ~ 1L,
        TRUE ~ 0L
      )
    )
  ) %>%
  mutate(
    age = case_when(
      age == "61+" ~ "61_and_over",
      age == "Unknown" ~ "Unknown",
      is.na(age) ~ NA_character_,
      TRUE ~ "60_and_under"
    )
  )

sir_cols <- names(df_safrica_2023_clean)[str_detect(names(df_safrica_2023_clean), "_bin$")]

## Plot heatmap to see how previous one is changed after adding information about intrinsic resistance
#### Calculate proportion susceptible
heat_df_sus_IR <- df_safrica_2023_clean %>%
  select(species, all_of(sir_cols)) %>%
  pivot_longer(
    cols = -species,
    names_to = "antibiotic",
    values_to = "sir"
  ) %>%
  group_by(species, antibiotic) %>%
  summarise(
    n_tested = sum(!is.na(sir)),
    n_susceptible = sum(sir == "1", na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    prop_susceptible = ifelse(
      n_tested > 0,
      n_susceptible / n_tested,
      NA_real_
    )
  )

species_order <- species_counts %>%
  arrange(n_isolates) %>%
  pull(species)

heat_df_sus_IR$species <- factor(heat_df_sus_IR$species, levels = species_order)

#### Clean antibiotic names for plotting
heat_df_sus_IR$antibiotic <- gsub(
  "_bin$",
  "",
  heat_df_sus_IR$antibiotic
)

#### Heatmap
heat_prop_sus_IR <- ggplot(
  heat_df_sus_IR,
  aes(
    x = antibiotic,
    y = species,
    fill = prop_susceptible
  )
) +
  geom_tile(color = "grey90") +
  scale_fill_gradient(
    low = "red",
    high = "darkgreen",
    limits = c(0, 1),
    na.value = "white",
    name = "Proportion\nsusceptible"
  ) +
  labs(
    x = "Antibiotic",
    y = "Species",
    title = "Proportion susceptible by species and antibiotic"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid = element_blank()
  )

heat_prop_sus_IR
ggsave("species_antibiotics_EUCAST_sus_safrica_2023_IR.png", plot = heat_prop_sus_IR, path = output_path, width = 12, height = 10, dpi = 300)

# 5. Save data table for further analysis and modelling
saveRDS(df_safrica_2023_clean, file = file.path(output_path_inf, "SouthAfrica_2023_modelling_data.RDS"))

# 6. Similarly clean and save 2024 data to be used for validation later on. 
df_safrica_2024 <- df_safrica %>% filter(year == '2024')

## Running similar checks for comparison
#### Antibiotic columns to use
abx_cols <- intersect(df_antibiotics$Antibiotic, names(df_safrica_2024))

#### Number of isolates per species
species_counts <- df_safrica_2024 %>%
  count(species, name = "n_isolates")

#### Number of non-NA tests per species and antibiotic
heat_df <- df_safrica_2024 %>%
  select(species, all_of(abx_cols)) %>%
  mutate(
    across(
      all_of(abx_cols),
      ~ !is.na(.)
    )
  ) %>%
  pivot_longer(
    cols = -species,
    names_to = "antibiotic",
    values_to = "tested"
  ) %>%
  group_by(species, antibiotic) %>%
  summarise(
    n_tests = sum(tested),
    .groups = "drop"
  ) %>%
  left_join(species_counts, by = "species") %>%
  mutate(
    prop_tested = n_tests / n_isolates
  )

species_order <- species_counts %>%
  arrange(n_isolates) %>%
  pull(species)

heat_df$species <- factor(
  heat_df$species,
  levels = species_order
)

heat_df$tested <- ifelse(heat_df$prop_tested > 0, 1, 0) # Prop tested are always either 0 or 1

heat_number_tested <- ggplot(
  heat_df,
  aes(x = antibiotic,
      y = species,
      fill = factor(tested))
) +
  geom_tile(color = "grey90") +
  scale_fill_manual(
    values = c("0" = "white",
               "1" = "steelblue"),
    labels = c("Not tested", "Tested"),
    name = NULL
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(
    x = "Antibiotic",
    y = "Species"
  )

heat_number_tested

ggsave("species_antibiotics_tested_safrica_2024.png", plot = heat_number_tested, path = output_path, width = 12, height = 10, dpi = 300)

### Proportion of susceptibility among tested isolates
#### Antibiotic columns to use
abx_cols <- intersect(df_antibiotics$Antibiotic, names(df_safrica_2024))
sir_cols <- paste0(abx_cols, "_SIR_EUCAST_IR")

#### Number of isolates per species
species_counts <- df_safrica_2024 %>%
  count(species, name = "n_isolates")

#### Calculate proportion susceptible
heat_df_sus <- df_safrica_2024 %>%
  select(species, all_of(sir_cols)) %>%
  pivot_longer(
    cols = -species,
    names_to = "antibiotic",
    values_to = "sir"
  ) %>%
  group_by(species, antibiotic) %>%
  summarise(
    n_tested = sum(!is.na(sir)),
    n_susceptible = sum(sir %in% c("S", "I"), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    prop_susceptible = ifelse(
      n_tested > 0,
      n_susceptible / n_tested,
      NA_real_
    )
  )

species_order <- species_counts %>%
  arrange(n_isolates) %>%
  pull(species)

heat_df_sus$species <- factor(heat_df_sus$species, levels = species_order)

#### Clean antibiotic names for plotting
heat_df_sus$antibiotic <- gsub(
  "_SIR_EUCAST_IR$",
  "",
  heat_df_sus$antibiotic
)

# Heatmap
heat_prop_sus <- ggplot(
  heat_df_sus,
  aes(
    x = antibiotic,
    y = species,
    fill = prop_susceptible
  )
) +
  geom_tile(color = "grey90") +
  scale_fill_gradient(
    low = "red",
    high = "darkgreen",
    limits = c(0, 1),
    na.value = "white",
    name = "Proportion\nsusceptible"
  ) +
  labs(
    x = "Antibiotic",
    y = "Species",
    title = "Proportion susceptible by species and antibiotic"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid = element_blank()
  )

heat_prop_sus
ggsave("species_antibiotics_EUCAST_sus_safrica_2024.png", plot = heat_prop_sus, path = output_path, width = 12, height = 10, dpi = 300)

## Clean file and add information about intrinsic resistance
## At this stage keep all pathogens but with gram stain info since we might have to lump drop them differently in later iterations
## Drop all antibiotics with NAs for EUCAST for all isolates and binarise entries. 1 for susceptible or intermediate (S or I), 0 for resistant (R). NAs are kept as NAs
## Information about intrinsic resistance is added here since the AMR package didn't do it for some reason! (check why when time in the future)

sir_cols_keep <- df_safrica_2024 %>%
  select(ends_with("_SIR_EUCAST_IR")) %>%
  select(where(~ !all(is.na(.)))) %>%
  names()

for (col in sir_cols) {
  # Extract antibiotic prefix
  ab <- str_remove(col, "_SIR_EUCAST_IR$")
  
  # Corresponding intrinsic resistance column
  ir_col <- paste0(ab, "_intrinsic_resistant")
  
  if (ir_col %in% names(df_safrica_2024)) {
    df_safrica_2024 <- df_safrica_2024 %>%
      mutate(
        !!col := if_else(
          is.na(.data[[col]]) & .data[[ir_col]] == TRUE,
          "R",
          .data[[col]]
        )
      )
  } else {
    warning(paste("No matching intrinsic resistance column found for:", ab))
  }
}

df_safrica_2024_clean <- df_safrica_2024 %>%
  select(
    country, species, family, gender, age, icu, year, gramstain_amr,
    all_of(sir_cols_keep)
  ) %>%
  rename_with(
    ~ sub("_SIR_EUCAST_IR$", "_bin", .x),
    all_of(sir_cols_keep)
  ) %>%
  mutate(
    across(
      ends_with("_bin"),
      ~ case_when(
        is.na(.) ~ NA_integer_,
        . %in% c("S", "I") ~ 1L,
        TRUE ~ 0L
      )
    )
  ) %>%
  mutate(
    age = case_when(
      age == "61+" ~ "61_and_over",
      age == "Unknown" ~ "Unknown",
      is.na(age) ~ NA_character_,
      TRUE ~ "60_and_under"
    )
  )

sir_cols <- names(df_safrica_2024_clean)[str_detect(names(df_safrica_2024_clean), "_bin$")]

## Plot heatmap to see how previous one is changed after adding information about intrinsic resistance
#### Calculate proportion susceptible
heat_df_sus_IR <- df_safrica_2024_clean %>%
  select(species, all_of(sir_cols)) %>%
  pivot_longer(
    cols = -species,
    names_to = "antibiotic",
    values_to = "sir"
  ) %>%
  group_by(species, antibiotic) %>%
  summarise(
    n_tested = sum(!is.na(sir)),
    n_susceptible = sum(sir == "1", na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    prop_susceptible = ifelse(
      n_tested > 0,
      n_susceptible / n_tested,
      NA_real_
    )
  )

species_order <- species_counts %>%
  arrange(n_isolates) %>%
  pull(species)

heat_df_sus_IR$species <- factor(heat_df_sus_IR$species, levels = species_order)

#### Clean antibiotic names for plotting
heat_df_sus_IR$antibiotic <- gsub(
  "_bin$",
  "",
  heat_df_sus_IR$antibiotic
)

#### Heatmap
heat_prop_sus_IR <- ggplot(
  heat_df_sus_IR,
  aes(
    x = antibiotic,
    y = species,
    fill = prop_susceptible
  )
) +
  geom_tile(color = "grey90") +
  scale_fill_gradient(
    low = "red",
    high = "darkgreen",
    limits = c(0, 1),
    na.value = "white",
    name = "Proportion\nsusceptible"
  ) +
  labs(
    x = "Antibiotic",
    y = "Species",
    title = "Proportion susceptible by species and antibiotic"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    panel.grid = element_blank()
  )

heat_prop_sus_IR
ggsave("species_antibiotics_EUCAST_sus_safrica_2024_IR.png", plot = heat_prop_sus_IR, path = output_path, width = 12, height = 10, dpi = 300)

## Save data table for further analysis and validation
saveRDS(df_safrica_2024_clean, file = file.path(output_path_inf, "SouthAfrica_2024_modelling_data.RDS"))
