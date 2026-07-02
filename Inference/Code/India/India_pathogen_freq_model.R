library(dplyr)
library(tidyr)
library(cmdstanr)
library(posterior)
library(bayesplot)
library(ggplot2)
library(purrr)

# Setting working directory and file paths
setwd("/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA")

input_path <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/InputData/India"

## Outputs for data processing
output_path <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/India/Pathogen_freq"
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

## Collapse rare species into other_gram_positive / other_gram_negative
pathogen_counts_long_collapsed <- pathogen_counts_long %>%
  left_join(
    rare_species %>%
      mutate(is_rare = TRUE) %>%
      select(species, gramstain_amr, is_rare),
    by = c("species", "gramstain_amr")
  ) %>%
  mutate(
    species = case_when(
      is_rare == TRUE & gramstain_amr == "Gram-positive" ~ "Other_gram_positive",
      is_rare == TRUE & gramstain_amr == "Gram-negative" ~ "Other_gram_negative",
      TRUE ~ species
    )
  ) %>%
  group_by(
    age,
    gender,
    icu,
    gramstain_amr,
    species
  ) %>%
  summarise(
    count = sum(count),
    .groups = "drop"
  )

## Make sure all group x species combinations exist
pathogen_counts_long_collapsed <- pathogen_counts_long_collapsed %>%
  complete(
    age,
    gender,
    icu,
    species,
    fill = list(count = 0)
  )

## Create group ID
pathogen_counts_long_collapsed <- pathogen_counts_long_collapsed %>%
  mutate(
    group = interaction(age, gender, icu, drop = TRUE, sep = "_")
  )

# 3. CREATE MATRICES FOR STAN INPUT 
## Count matrix Y: rows = patient groups, columns = pathogen species
Y_df <- pathogen_counts_long_collapsed %>%
  select(group, species, count) %>%
  pivot_wider(
    names_from = species,
    values_from = count,
    values_fill = 0
  ) %>%
  arrange(group)

Y <- Y_df %>%
  select(-group) %>%
  as.matrix()

### Re-order columns in Y in ascending order, i.e., least to most abundant such that the most
### abundant pathogen is the reference one

pathogen_totals <- colSums(Y)
pathogen_order <- names(sort(pathogen_totals, decreasing = FALSE))

Y <- Y[, pathogen_order, drop = FALSE]

### Check reference pathogen
pathogen_lookup <- colnames(Y)
reference_pathogen <- pathogen_lookup[length(pathogen_lookup)]
reference_pathogen

## Design matrix X: rows = patient groups, columns = intercept + covariates
## Reference group is Male, under 60 and non-icu
group_covariates <- pathogen_counts_long_collapsed %>%
  distinct(group, age, gender, icu) %>%
  arrange(group)

X <- model.matrix(
  ~ age + gender + icu,
  data = group_covariates
)

stan_data <- list(
  G = nrow(Y),
  K = ncol(Y),
  D = ncol(X),
  y = Y,
  X = X
)

# 4. RUN STAN MODEL
writeLines(
  '
data {
  int<lower=1> G;
  int<lower=2> K;
  int<lower=1> D;
  array[G, K] int<lower=0> y;
  matrix[G, D] X;
}

parameters {
  matrix[D, K - 1] beta;

  matrix[G, K - 1] z_u;
  real<lower=0> sigma_u;
}

transformed parameters {
  matrix[G, K - 1] u;
  array[G] simplex[K] theta;

  u = sigma_u * z_u;

  for (g in 1:G) {
    vector[K] eta;

    for (k in 1:(K - 1)) {
      eta[k] = dot_product(X[g], beta[, k]) + u[g, k];
    }

    eta[K] = 0;

    theta[g] = softmax(eta);
  }
}

model {
  to_vector(beta) ~ normal(0, 2);

  to_vector(z_u) ~ normal(0, 1);
  sigma_u ~ normal(0, 1);

  for (g in 1:G) {
    y[g] ~ multinomial(theta[g]);
  }
}

generated quantities {
  array[G, K] int y_rep;
  matrix[G, K] theta_out;

  for (g in 1:G) {
    theta_out[g] = theta[g]\\\';
    y_rep[g] = multinomial_rng(theta[g], sum(y[g]));
  }
}
',
con = "pathogen_freq_multinomial_groups.stan"
)

stan_path <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Code"

mod <- cmdstan_model(file.path(stan_path, "pathogen_freq_multinomial_groups.stan"))

fit <- mod$sample(
  data = stan_data,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  seed = 123
)

# 5. RUN DIAGNOSTIC TESTS
## Summary of main fitted parameters
fit$summary(c("beta", "sigma_u"))

## Check for problematic parameters
summary_df <- fit$summary()
summary_df %>% filter(rhat > 1.01 | ess_bulk < 400 | ess_tail < 400)

## Diagnostic summary
fit$diagnostic_summary()

## Detailed diagnostic report
fit$cmdstan_diagnose()

## Trace plots
draws <- fit$draws()

### Change these to view parameters of interest
mcmc_trace(
  draws,
  pars = c("beta[1,1]", "beta[2,1]", "beta[3,1]", "beta[4,1]")
)

## Posterior intervals for main fitted parameters
fit$summary(
variables = c("sigma_u", "beta"),
~ posterior::quantile2(.x, probs = c(0.025, 0.5, 0.975))
)

## Posterior predictive checks

yrep_draws <- fit$draws("y_rep", format = "draws_matrix")
y_obs <- as.vector(Y)

### Simple check of overall counts
yrep_mat <- as_draws_matrix(fit$draws("y_rep"))

#### Convert y_rep draws into a matrix: draws x observations and plot sampled distributions along with the observed
yrep_df <- as.data.frame(yrep_mat)

ppc_dens_overlay(
  y = y_obs,
  yrep = as.matrix(yrep_df[1:100, ])
)

#### Posterior predictive checks by groups


### Compare proportions
#### Observed proportions
obs_props <- Y / rowSums(Y)

obs_long <- as.data.frame(obs_props) %>%
  mutate(group_index = row_number()) %>%
  pivot_longer(
    cols = -group_index,
    names_to = "pathogen",
    values_to = "observed_prop"
  )

#### Posterior summary of theta
theta_summary <- fit$summary(
  "theta_out",
  mean,
  ~ posterior::quantile2(.x, probs = c(0.05, 0.95))
) %>%
  mutate(
    group_index = as.integer(gsub("theta_out\\[([0-9]+),([0-9]+)\\]", "\\1", variable)),
    pathogen_index = as.integer(gsub("theta_out\\[([0-9]+),([0-9]+)\\]", "\\2", variable)),
    pathogen = colnames(Y)[pathogen_index]
  ) %>%
  rename(
    predicted_prop = mean,
    lower_90 = q5,
    upper_90 = q95
  )

#### Join observed and predicted
obs_theta_df <- obs_long %>%
  left_join(
    theta_summary %>%
      select(group_index, pathogen, predicted_prop, lower_90, upper_90),
    by = c("group_index", "pathogen")
  ) %>%
  left_join(
    group_covariates %>%
      mutate(group_index = row_number()),
    by = "group_index"
  )

#### Scatter plot (we want points to fall near the line) combining all pathogens
ggplot(
  obs_theta_df,
  aes(x = observed_prop, y = predicted_prop)
) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  geom_point(alpha = 0.7) +
  facet_wrap(~ age + gender + icu) +
  labs(
    x = "Observed pathogen proportion",
    y = "Posterior mean predicted pathogen probability",
    title = "Observed vs predicted pathogen proportions by patient group"
  ) +
  theme_minimal()

#### Per pathogen per group plots
group_plots <- obs_theta_df %>%
  group_split(group_index) %>%
  map(function(df) {
    group_label <- df %>%
      distinct(age, gender, icu) %>%
      { paste0("Age: ", .$age, " | Gender: ", .$gender, " | ICU: ", .$icu) }
    
    ggplot(df, aes(x = reorder(pathogen, observed_prop))) +
      geom_point(aes(y = observed_prop), size = 2) +
      geom_point(aes(y = predicted_prop), shape = 1, size = 2) +
      geom_errorbar(
        aes(ymin = lower_90, ymax = upper_90),
        width = 0.2,
        alpha = 0.5
      ) +
      coord_flip() +
      labs(
        x = "Pathogen",
        y = "Proportion",
        title = group_label,
        subtitle = "Filled = observed; open circle = posterior mean; bars = 90% CI"
      ) +
      theme_minimal()
  })

##### Then view each group plot as needed
group_plots[[1]]

### Heatmap of (observed - predicted) 
### Red means under prediction, blue means over prediction, white means about the same

obs_theta_df <- obs_theta_df %>%
  mutate(
    residual_prop = observed_prop - predicted_prop,
    group_label = paste(age, gender, icu, sep = " | ")
  )

ggplot(
  obs_theta_df,
  aes(
    x = pathogen,
    y = group_label,
    fill = residual_prop
  )
) +
  geom_tile(color = "white") +
  scale_fill_gradient2(
    low = "blue",
    mid = "white",
    high = "red",
    midpoint = 0,
    name = "Observed -\npredicted"
  ) +
  labs(
    x = "Pathogen",
    y = "Patient group",
    title = "Difference between observed and predicted pathogen proportions"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank()
  )

