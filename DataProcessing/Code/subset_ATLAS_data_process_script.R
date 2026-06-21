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
## Subset of the ATLAS data for our countries and time frame of interest processed in raw_ATLAS_data_process_script.R. Note: the raw data file has not been uploaded on Github due to its large size. 
## Data processing analysis can be run from this file onward
df <- read.csv(file.path(input_path, "blood_ATLAS_subset_2021-2024.csv"), stringsAsFactors = FALSE)

## File with list of unique antibiotics 
df_antibiotics <- read.csv(file.path(input_path, "Antibiotic_list_complete.csv"), stringsAsFactors = FALSE)

# 2. CREATE VECTORS FOR MIC AND SIR COLUMN NAMES
## Naming system: 
## "Amikacin" = MIC
## "Amikacin_I" = SIR

## First remove columns with enzyme info
## For a very small % of isolates there is information on whether the isolated organisms can produce (I think) 
## enzymes that have antibacterial properties. Removing those for now as was done last year

cols_remove <- c("AMPC", "CMY2", "CTX.M.1", "CTX.M.2", "CTX.M.8.25", "CTX.M.9", "DHA", "GES", "IMP", "KPC", "NDM",  "OXA",
                 "PER", "SHV", "SPM", "TEM", "VEB", "VIM")

df_mod <- df %>% dplyr::select(-all_of(cols_remove))
names(df_mod)

## Creating vectors for all MIC and SIR column names
mic_col_names <- grep("^[A-Z].*[^_I]$", colnames(df_mod), value = TRUE)
mic_col_names <- mic_col_names[mic_col_names %in% colnames(df_mod)[13:88]] ### Making sure only abx names are extracted
sir_col_names <- grep("_I$", colnames(df), value = TRUE)

# 3. KEEP ONLY ADULTS AND CREATE AN ICU/NON-ICU VARIABLE
## Including unknowns here initially but then filtering out potential pediatric cases based on specialty
df_adult_with_unknown <- df_mod %>% filter(age %in% c("18 - 30", "31 - 60", "61+", "Unknown"))

## Distribution of specialties among unknown age isolates
df_adult_unknown <- df_adult_with_unknown %>% filter(age == "Unknown")

speciality_counts <- df_adult_unknown %>%
  count(speciality, name = "n") %>%
  arrange(desc(n))

speciality_plot <- ggplot(
  speciality_counts,
  aes(x = reorder(speciality, n), y = n)
) +
  geom_col() +
  coord_flip() +
  labs(
    title = "Number of isolates by speciality",
    x = "Speciality",
    y = "Number of isolates"
  ) +
  theme_minimal()

speciality_plot

## Quite a few have pediatric specialties, so get rid of those. Assuming 'None Given' are adult isolates.
df_adult <- df_adult_with_unknown %>% filter(!speciality %in% c("Pediatric ICU", "Pediatric General"))

# Create binary ICU vs non-ICU variable
df_adult <- df_adult %>%
  mutate(icu = case_when(
    is.na(speciality) ~ NA_integer_,
    speciality %in% c("Medicine ICU", "General Unspecified ICU", "Surgery ICU") ~ 1L,
    TRUE ~ 0L
  ))
summary(df_adult$icu)

# 4. USING AMR PACKAGE TO GET RANGE OF POTENTIALLY USEFUL MICROORGANISM PROPERTIES 
df_adult <- df_adult %>%
  mutate(mo_amr = as.mo(species),
         short_name_amr = mo_shortname(species),
         genus_amr = mo_genus(species),
         order_amr = mo_order(species),
         class_amr = mo_class(species),
         phylum_amr = mo_phylum(species),
         pathogenicity_amr = mo_pathogenicity(species),
         gramstain_amr = mo_gramstain(species),
         gram_negative_amr = mo_is_gram_negative(species),
         gram_positive_amr = mo_is_gram_positive(species),
         oxygen_tolerance_amr = mo_oxygen_tolerance(species),
         anaerobic_amr = mo_is_anaerobic(species))

# 5. CONVERTING MIC VALUES INTO SIR BASED ON EUCAST USING AMR PACKAGE
## Investigating intrinsic resistance
## Add column for intrinsic resistance (TRUE or FALSE) based on EUCAST for each antibiotic

for (ab in mic_col_names) {
  # Create column name for intrinsic resistance
  col_name <- paste0(ab, "_intrinsic_resistant")
  
  # Apply the function and create the column
  df_adult[[col_name]] <- mo_is_intrinsic_resistant(
    x = df_adult$mo_amr,
    ab = ab
  )
}
summary(df_adult)

## Counting cases where SIR is missing but intrinsic resistance = TRUE meaning
## that the SIR value should really be R
missing_SIR_counts <- sapply(mic_col_names, function(ab) {
  sir_col <- paste0(ab, "_I")
  intrinsic_col <- paste0(ab, "_intrinsic_resistant")
  
  sum(is.na(df_adult[[sir_col]]) & df_adult[[intrinsic_col]] == TRUE)
})

# View result
missing_SIR_counts

## EUCAST classification taking into account intrinsic resistance
for (ab in mic_col_names) {
  mic_col <- ab
  sir_col <- paste0(ab, "_SIR_EUCAST_IR")
  
  # Apply as.sir to get SIR values
  df_adult[[sir_col]] <- as.sir(
    x = as.mic(df_adult[[mic_col]]),
    mo = df_adult$mo_amr,
    ab = as.ab(ab),
    guideline = "EUCAST 2025", ## 2026 doesn't exist yet
    uti = FALSE,
    add_intrinsic_resistance = TRUE
  )
}

# 6. DOING SOME CHECKS TO COMPARE THE GIVEN CLSI SIR VALUES WITH EUCAST
## Standardising the CLSI columns
df_adult <- df_adult %>%
  mutate(
    across(
      ends_with("_I"),
      ~ case_when(
        . == "Susceptible"  ~ "S",
        . == "Intermediate" ~ "I",
        . == "Resistant"    ~ "R",
        TRUE ~ .
      )
    )
  )

## Per antibiotic calculate how similar the classifications are
agreement_summary <- lapply(mic_col_names, function(ab) {
  
  i_col <- paste0(ab, "_I")
  e_col <- paste0(ab, "_SIR_EUCAST_IR")
  
  if (!all(c(i_col, e_col) %in% names(df_adult))) {
    return(NULL)
  }
  
  x <- df_adult[[i_col]]
  y <- df_adult[[e_col]]
  
  valid <- !is.na(x) & !is.na(y)
  
  n_compared <- sum(valid)
  
  n_agree <- sum(x[valid] == y[valid])
  
  data.frame(
    antibiotic = ab,
    n_compared = n_compared,
    n_agree = n_agree,
    prop_agree = n_agree / n_compared
  )
})

agreement_summary <- do.call(rbind, agreement_summary)
view(agreement_summary)

### Most classifications are consistent. Note however that some antibiotics like Cefixime don't have EUCAST break points 
### as their clinical use isn't recommended so such antibiotics have all NAs in the EUCAST columns.

## Check for missing-ness per antibiotic
na_proportions_IR <- sapply(
  df_adult[grep("_SIR_EUCAST_IR$", names(df_adult))],
  function(x) 100*mean(is.na(x))
)
na_proportions_IR <- as.data.frame(na_proportions_IR)
na_proportions_IR <- na_proportions_IR %>%
  filter(na_proportions_IR < 3)

nrow(na_proportions_IR)

# 6. CLEAN THE DATA SET TO GET RID OF COLUMNS THAT WERE JUST FOR CHECKING AND THEN SAVE
## Remove intrinsic_resistant columns
cols_to_remove <- names(df_adult)[
  grepl("_intrinsic_resistant$", names(df_adult))
]

cols_to_remove

df_adult <- df_adult %>%
  select(-all_of(cols_to_remove))

## Save this intermediate file to avoid having to re-run EUCAST analysis every time. Since we will be fitting each country separately 
## further file processing will be done in one script per country, for e.g., india_ATLAS_data_process_script.R

write.csv(df_adult, file.path(input_path, "blood_ATLAS_subset_adult_2021-2024_EUCAST.csv"), row.names = FALSE)


