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

## Save fitted model
fits$save_object(file = file.path(output_path, "India_fitted_abx_sus_model.rds"))

# fits[["Escherichia coli"]]$summary("Omega") # etc.
fits[["Escherichia coli"]]$diagnostic_summary()
summary_df <- fits[["Escherichia coli"]]$summary()
summary_df %>% filter(rhat > 1.01 | ess_bulk < 400 | ess_tail < 400)

## -------------------------------------------------------------------
## 6. Save each fitted model to disk
## -------------------------------------------------------------------
# cmdstanr fits must be saved with $save_object() (not plain saveRDS()) -
# it copies the underlying CSV output files into the RDS so the fit
# remains readable after temp files are cleaned up. One file per species.

iwalk(fits, function(fit, nm) {
  safe_name <- gsub("[^A-Za-z0-9]+", "_", nm)  # sanitise species name for filename
  fit$save_object(
    file = file.path(output_path, paste0("India_fitted_abx_sus_model_", safe_name, ".rds"))
  )
})

# To reload a fit later:
# fit_ecoli <- readRDS(file.path(output_path, "India_fitted_abx_sus_model_Escherichia_coli.rds"))

## -------------------------------------------------------------------
## 7. Diagnostics across all species, summarised in one table
## -------------------------------------------------------------------
# Pulls the key sampler health checks (divergences, treedepth, E-BFMI) and
# convergence checks (max Rhat, min ESS) for each species' fit into a single
# data frame, so problem species can be spotted at a glance rather than
# inspecting each fit one at a time.
diagnose_fit <- function(fit, nm) {
  
  sd <- fit$sampler_diagnostics(format = "df")
  n_iter_total <- nrow(sd)
  
  n_divergent   <- sum(sd$divergent__)
  n_max_treedepth <- sum(sd$treedepth__ >= fit$metadata()$max_treedepth)
  ebfmi <- tryCatch(min(fit$diagnostic_summary(quiet = TRUE)$ebfmi), error = function(e) NA_real_)
  
  # Rhat / ESS across all monitored parameters (excludes Z_raw/Z/Y_rep/log_lik
  # by default via variables(), which can be very high-dimensional and are
  # not usually the target of convergence checks)
  summ <- fit$summary(variables = c("alpha", "beta", "L", "Omega"))
  
  data.frame(
    species          = nm,
    n_divergent      = n_divergent,
    pct_divergent    = round(100 * n_divergent / n_iter_total, 2),
    n_max_treedepth  = n_max_treedepth,
    min_ebfmi        = round(ebfmi, 3),
    max_rhat         = round(max(summ$rhat, na.rm = TRUE), 3),
    min_ess_bulk     = round(min(summ$ess_bulk, na.rm = TRUE), 0),
    min_ess_tail     = round(min(summ$ess_tail, na.rm = TRUE), 0)
  )
}

diagnostics_summary <- imap(fits, diagnose_fit) %>%
  bind_rows() %>%
  mutate(
    flag = case_when(
      n_divergent > 0                 ~ "divergences",
      min_ebfmi < 0.3                 ~ "low E-BFMI",
      max_rhat > 1.01                 ~ "high Rhat",
      min_ess_bulk < 400              ~ "low ESS",
      TRUE                            ~ "ok"
    )
  )

print(diagnostics_summary)

# Quick look at just the species that need a closer inspection
diagnostics_summary %>% filter(flag != "ok")

## -------------------------------------------------------------------
## 8. Predicted P(susceptible) by patient subgroup, per species/antibiotic
## -------------------------------------------------------------------
# Computes posterior mean + 95% credible interval for P(susceptible) for
# each of the 8 patient subgroups (gender x age x icu), for every
# antibiotic within every species, then visualises as a faceted heatmap.


# All 8 patient subgroup combinations, matching the model's dummy coding
# (reference levels: Male, 60_and_under, non_icu)
group_grid <- expand_grid(
  gender = c("Male", "Female"),
  age    = c("60_and_under", "61_and_over"),
  icu    = c("non_icu", "icu")
) %>%
  mutate(
    group_label    = paste(gender, age, icu, sep = " / "),
    genderFemale   = as.integer(gender == "Female"),
    age61_and_over = as.integer(age == "61_and_over"),
    icuicu         = as.integer(icu == "icu")
  )

predict_group_probs <- function(fit, meta, group_grid) {
  
  D <- length(meta$antibiotics)
  covariate_cols <- meta$covariates          # e.g. c("genderFemale","age61_and_over","icuicu")
  X_grid <- as.matrix(group_grid[, covariate_cols])   # groups x P
  
  alpha_draws <- as_draws_matrix(fit$draws("alpha"))   # draws x D
  
  map_dfr(1:D, function(d) {
    
    beta_d <- as_draws_matrix(
      fit$draws(variables = paste0("beta[", seq_along(covariate_cols), ",", d, "]"))
    )  # draws x P, columns in covariate order
    
    lin_pred <- X_grid %*% t(beta_d)                     # groups x draws
    lin_pred <- sweep(lin_pred, 2, alpha_draws[, d], "+")
    p <- pnorm(lin_pred)                                  # groups x draws, P(susceptible)
    
    tibble(
      antibiotic  = meta$antibiotics[d],
      group_label = group_grid$group_label,
      mean_prob   = rowMeans(p),
      lower       = apply(p, 1, quantile, 0.025),
      upper       = apply(p, 1, quantile, 0.975)
    )
  })
}

group_probs_all <- imap_dfr(fits, function(fit, nm) {
  meta <- stan_data_list[[nm]]$meta
  predict_group_probs(fit, meta, group_grid) %>%
    mutate(species = nm, .before = 1)
})

## -- Primary view: heatmap of posterior mean P(susceptible) --------------

post_mean_sus <- ggplot(group_probs_all, aes(x = group_label, y = antibiotic, fill = mean_prob)) +
  geom_tile(color = "white", linewidth = 0.3) +
  facet_wrap(~ species, scales = "free_y") +
  scale_fill_viridis_c(limits = c(0, 1), name = "P(susceptible)") +
  labs(x = "Patient subgroup", y = "Antibiotic") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  filename = file.path(output_path, "India_post_mean_sus_per_pathogen.pdf"),
  plot = post_mean_sus,
  width = 20,
  height = 18
)

## -- Companion view: credible interval width (uncertainty) ---------------
# Same layout, but fill = width of the 95% CrI, so wide/uncertain cells
# (often the smaller-N species or subgroups) are visible at a glance
# rather than hidden behind a confident-looking mean.

group_probs_all <- group_probs_all %>% mutate(ci_width = upper - lower)

ggplot(group_probs_all, aes(x = group_label, y = antibiotic, fill = ci_width)) +
  geom_tile(color = "white", linewidth = 0.3) +
  facet_wrap(~ species, scales = "free_y") +
  scale_fill_viridis_c(option = "magma", name = "95% CrI width") +
  labs(x = "Patient subgroup", y = "Antibiotic",
       title = "Uncertainty in predicted P(susceptible)") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

## -- Optional secondary view: dot-and-whisker for a single species -------
# More precise for comparing subgroups within one species/antibiotic set;
# swap species_name for whichever you want to inspect more closely.

species_name <- names(fits)[1]

post_mean_sus_whisker <- group_probs_all %>%
  filter(species == species_name) %>%
  ggplot(aes(x = mean_prob, y = antibiotic, color = group_label)) +
  geom_pointrange(aes(xmin = lower, xmax = upper),
                  position = position_dodge(width = 0.6), size = 0.3) +
  labs(x = "P(susceptible)", y = NULL, color = "Patient subgroup",
       title = species_name) +
  xlim(0, 1) +
  theme_minimal(base_size = 10)

ggsave(
  filename = file.path(output_path, "India_post_mean_sus_per_pathogen_whisker_example.pdf"),
  plot = post_mean_sus_whisker,
  width = 20,
  height = 18
)

# -------------------------------------------------------------------
## 9. Prior vs posterior comparison, one figure per pathogen
## -------------------------------------------------------------------
# Refits the same compiled model per species with N_obs = 0, so the
# likelihood drops out and alpha/beta/L are sampled purely from their
# priors - this gives an exact prior comparison at the correct
# dimensionality (D antibiotics) for each species, rather than relying
# on an approximate analytic formula for the LKJ marginal.

prior_fits <- imap(stan_data_list, function(d, nm) {
  message("Prior sampling: ", nm)
  prior_data <- d[stan_only_fields]
  prior_data$N_obs <- 0L
  prior_data$n_idx <- integer(0)
  prior_data$d_idx <- integer(0)
  prior_data$y_obs <- integer(0)
  
  mod$sample(
    data            = prior_data,
    chains          = 2,
    parallel_chains = 2,
    iter_warmup     = 500,
    iter_sampling   = 1000,
    seed            = 456,
    refresh         = 0
  )
})

# Pulls alpha, beta, and off-diagonal Omega draws into a long data frame
# with human-readable parameter labels (antibiotic / covariate names)
extract_named_draws <- function(fit, meta) {
  
  D    <- length(meta$antibiotics)
  P    <- length(meta$covariates)
  abx  <- meta$antibiotics
  covs <- meta$covariates
  
  alpha_long <- suppressMessages(
    as_draws_df(fit$draws("alpha")) %>%
      select(starts_with("alpha["))
  ) %>%
    pivot_longer(everything(), names_to = "raw", values_to = "value") %>%
    mutate(
      d = as.integer(gsub("alpha\\[(\\d+)\\]", "\\1", raw)),
      parameter = paste0("alpha: ", abx[d])
    ) %>%
    select(parameter, value)
  
  beta_long <- suppressMessages(
    as_draws_df(fit$draws("beta")) %>%
      select(starts_with("beta["))
  ) %>%
    pivot_longer(everything(), names_to = "raw", values_to = "value") %>%
    mutate(
      idx = gsub("beta\\[(\\d+),(\\d+)\\]", "\\1_\\2", raw),
      p   = as.integer(sub("_.*", "", idx)),
      d   = as.integer(sub(".*_", "", idx)),
      parameter = paste0("beta: ", covs[p], " -> ", abx[d])
    ) %>%
    select(parameter, value)
  
  keep_names <- c()
  for (i in 1:(D - 1)) for (j in (i + 1):D) {
    keep_names <- c(keep_names, paste0("Omega[", i, ",", j, "]"))
  }
  
  omega_long <- suppressMessages(
    as_draws_df(fit$draws("Omega")) %>%
      select(all_of(keep_names))
  ) %>%
    pivot_longer(everything(), names_to = "raw", values_to = "value") %>%
    mutate(
      idx = gsub("Omega\\[(\\d+),(\\d+)\\]", "\\1_\\2", raw),
      i   = as.integer(sub("_.*", "", idx)),
      j   = as.integer(sub(".*_", "", idx)),
      parameter = paste0("Omega: ", abx[i], " x ", abx[j])
    ) %>%
    select(parameter, value)
  
  bind_rows(alpha_long, beta_long, omega_long)
}

plot_prior_posterior <- function(species_name) {
  
  meta <- stan_data_list[[species_name]]$meta
  
  post_long  <- extract_named_draws(fits[[species_name]],       meta) %>% mutate(source = "posterior")
  prior_long <- extract_named_draws(prior_fits[[species_name]], meta) %>% mutate(source = "prior")
  
  combined <- bind_rows(post_long, prior_long) %>%
    mutate(param_group = case_when(
      startsWith(parameter, "alpha") ~ "alpha",
      startsWith(parameter, "beta")  ~ "beta",
      startsWith(parameter, "Omega") ~ "Omega"
    ))
  
  # One plot per parameter group, sized to the number of facets it actually
  # needs, so panels stay readable instead of being crammed into one figure
  make_group_plot <- function(group_name) {
    df <- combined %>% filter(param_group == group_name)
    if (nrow(df) == 0) return(NULL)
    
    n_facets <- n_distinct(df$parameter)
    ncol_use <- min(4, n_facets)
    nrow_use <- ceiling(n_facets / ncol_use)
    
    p <- ggplot(df, aes(x = value, fill = source, color = source)) +
      geom_density(alpha = 0.4, linewidth = 0.3) +
      facet_wrap(~ parameter, scales = "free", ncol = ncol_use) +
      scale_fill_manual(values = c(prior = "grey60", posterior = "steelblue")) +
      scale_color_manual(values = c(prior = "grey60", posterior = "steelblue")) +
      labs(title = paste0(species_name, " - ", group_name), x = NULL, y = "Density") +
      theme_minimal(base_size = 9) +
      theme(legend.position = "top")
    
    list(plot = p, ncol = ncol_use, nrow = nrow_use)
  }
  
  list(
    alpha = make_group_plot("alpha"),
    beta  = make_group_plot("beta"),
    Omega = make_group_plot("Omega")
  )
}

prior_posterior_plots <- map(names(fits), plot_prior_posterior) %>%
  set_names(names(fits))

# Save one figure per pathogen per parameter group (alpha / beta / Omega),
# each sized proportionally to how many facets it contains
iwalk(prior_posterior_plots, function(groups, species_name) {
  safe_name <- gsub("[^A-Za-z0-9]+", "_", species_name)
  
  iwalk(groups, function(g, group_name) {
    if (is.null(g)) return(invisible(NULL))
    ggsave(
      file.path(output_path, paste0("prior_posterior_", safe_name, "_", group_name, ".png")),
      g$plot,
      width  = 3 * g$ncol,
      height = pmax(3, 2.2 * g$nrow),
      dpi    = 300,
      limitsize = FALSE
    )
  })
})
