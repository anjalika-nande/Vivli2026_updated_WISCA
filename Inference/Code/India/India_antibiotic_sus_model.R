library(dplyr)
library(tidyr)
library(cmdstanr)
library(posterior)
library(bayesplot)
library(ggplot2)
library(purrr)
library(bayesplot)
library(binom)
library(stringr)

# Setting working directory and file paths
setwd("/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA")

input_path <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/InputData/India"

## Outputs for data processing
output_path <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/India/Antibiotic_susceptibility"
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)

# 1. READ IN DATA 
## Subset of the ATLAS data for our countries and time frame of interest processed in subset_ATLAS_data_process_script.R
## Contains susceptibility classification by EUCAST breakpoints 
df_india_2023 <- readRDS(file.path(input_path, "India_2023_modelling_data.RDS"))

# 2. CREATE COUNTS PER PATHOGEN  
## Make sure covariates are consistently coded, get rid of NAs, and lump together rare pathogens based on gram stain

df_india_2023_clean <- df_india_2023 %>%
  mutate(
    age = factor(age, levels = c("60_and_under", "61_and_over")),
    gender = factor(gender, levels = c("Male", "Female")),
    icu = case_when(
      icu %in% c(1, "1", "ICU", "icu") ~ "icu",
      icu %in% c(0, "0", "non_icu", "non-icu", "nonICU") ~ "non_icu",
      TRUE ~ NA_character_
    ),
    icu = factor(icu, levels = c("non_icu", "icu")),
    species = factor(species)
  ) %>%
  filter(
    !is.na(species),
    !is.na(age),
    !is.na(gender),
    !is.na(icu)
  )

## First count pathogens within covariate groups
pathogen_counts_long <- df_india_2023_clean %>%
  count(
    age,
    gender,
    icu,
    gramstain_amr,
    species,
    name = "count"
  )

## Identify species with total count < 5 across all groups
rare_species <- pathogen_counts_long %>%
  group_by(species, gramstain_amr) %>%
  summarise(
    total_count = sum(count),
    .groups = "drop"
  ) %>%
  filter(total_count < 5)

## Recode rare species into Other_gram_positive / Other_gram_negative
df_recoded <- df_india_2023_clean %>%
  mutate(
    species = case_when(
      species %in% rare_species$species & gramstain_amr == "Gram-positive" ~ "Other_gram_positive",
      species %in% rare_species$species & gramstain_amr == "Gram-negative" ~ "Other_gram_negative",
      TRUE ~ species
    )
  )

# 3. IDENTIFY ANTIBIOTICS

abx_cols <- names(df_recoded) %>% str_subset("_bin$")

# 4. PER SPECIES DATA PREP FUNCTION

## For a given species:
##   - keep only antibiotics tested on at least `min_tested` isolates of
##     that species (drops drugs that are never/rarely tested for it, e.g.
##     intrinsic resistance panels that differ by organism)
##   - drops isolates with missing covariates (can't pass NA in X to Stan)
##   - builds a long-format index of *observed* (non-NA) isolate x antibiotic
##     pairs, since Stan int arrays cannot contain NA. The likelihood in the
##     modified Stan model below loops over these observed pairs only.

prepare_stan_data <- function(species_name, df, abx_cols, min_tested = 1) {
  
  df_sp <- df %>% filter(species == species_name)
  
  abx_keep <- abx_cols[
    sapply(abx_cols, function(cc) sum(!is.na(df_sp[[cc]])) >= min_tested)
  ]
  
  if (length(abx_keep) < 2) {
    message("Skipping ", species_name,
            ": fewer than 2 antibiotics with >= ", min_tested, " tested isolates")
    return(NULL)
  }
  
  df_sp <- df_sp %>% filter(!is.na(gender), !is.na(age), !is.na(icu))
  
  if (nrow(df_sp) < min_tested) {
    message("Skipping ", species_name, ": too few isolates with complete covariates")
    return(NULL)
  }
  
  df_sp <- df_sp %>%
    mutate(
      age    = relevel(factor(age),    ref = "60_and_under"),
      gender = relevel(factor(gender), ref = "Male"),
      icu    = relevel(factor(icu),    ref = "non_icu")
    )
  
  X <- model.matrix(~ gender + age + icu, data = df_sp)
  X <- X[, -1, drop = FALSE]
  
  N <- nrow(df_sp)
  P <- ncol(X)
  D <- length(abx_keep)
  
  # Coding kept as-is: 1 = susceptible, 0 = resistant, NA = not tested.
  # The model therefore estimates P(susceptible) rather than P(resistant) -
  # Phi(Z[n,d]) / pred_prob downstream are susceptibility probabilities.
  Y_raw <- df_sp %>%
    select(all_of(abx_keep)) %>%
    as.matrix()
  
  # Observed (non-missing) isolate x antibiotic pairs
  obs_idx <- which(!is.na(Y_raw), arr.ind = TRUE)
  colnames(obs_idx) <- c("n", "d")
  y_obs <- as.integer(Y_raw[obs_idx])
  
  # Y passed to Stan just needs to be a valid int array (0/1) - placeholder
  # value for untested cells is never used because those (n,d) pairs are
  # excluded from n_idx/d_idx and therefore never enter the likelihood
  Y_filled <- Y_raw
  Y_filled[is.na(Y_filled)] <- 0L
  
  list(
    N        = N,
    P        = P,
    D        = D,
    X        = X,
    Y        = matrix(as.integer(Y_filled), nrow = N, ncol = D),
    N_obs    = nrow(obs_idx),
    n_idx    = as.integer(obs_idx[, "n"]),
    d_idx    = as.integer(obs_idx[, "d"]),
    y_obs    = y_obs,
    # metadata, not passed to Stan - keep alongside for labelling posteriors
    meta = list(
      species     = species_name,
      antibiotics = abx_keep,
      covariates  = colnames(X)
    )
  )
}

# 5. Build the list of per-species Stan data, dropping skipped species

species_list <- unique(df_recoded$species)

stan_data_list <- species_list %>%
  set_names() %>%
  map(prepare_stan_data, df = df_recoded, abx_cols = abx_cols) %>%
  compact()   # drops NULLs from skipped species

## Quick sanity check before fitting anything
purrr::iwalk(stan_data_list, function(d, nm) {
  cat(sprintf("%-25s N=%-5d D=%-2d antibiotics: %s\n",
              nm, d$N, d$D, paste(d$meta$antibiotics, collapse = ", ")))
})

# 6. Fit the model per species with cmdstanr
# Requires multivariate_probit_missing.stan (compiled once, reused per species)

stan_path <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Code"
mod <- cmdstan_model(file.path(stan_path, "multivariate_probit_abx_sus.stan"))

stan_only_fields <- c("N", "P", "D", "X", "Y", "N_obs", "n_idx", "d_idx", "y_obs")

fits <- imap(stan_data_list, function(d, nm) {
  message("Fitting: ", nm)
  mod$sample(
    data            = d[stan_only_fields],
    chains          = 4,
    parallel_chains = 4,
    iter_warmup     = 1000,
    iter_sampling   = 1000,
    adapt_delta     = 0.95,
    seed            = 123
  )
})

# fits[["Escherichia coli"]]$summary("Omega") # etc.
fits[["Escherichia coli"]]$diagnostic_summary()
summary_df <- fits[["Escherichia coli"]]$summary()
summary_df %>% filter(rhat > 1.01 | ess_bulk < 400 | ess_tail < 400)
