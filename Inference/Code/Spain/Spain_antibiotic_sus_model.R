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

input_path <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/InputData/Spain"

## Input path for the multinomial model
input_path_multi <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/Spain/Pathogen_freq"

## Outputs for data processing
output_path <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/Spain/Antibiotic_susceptibility"
dir.create(output_path, recursive = TRUE, showWarnings = FALSE)

# 1. READ IN DATA 
## Subset of the ATLAS data for our countries and time frame of interest processed in subset_ATLAS_data_process_script.R
## Contains susceptibility classification by EUCAST breakpoints 
df_spain_2023 <- readRDS(file.path(input_path, "Spain_2023_modelling_data.RDS"))

# 2. CREATE COUNTS PER PATHOGEN  
## Make sure covariates are consistently coded, get rid of NAs, and lump together rare pathogens based on gram stain

df_spain_2023_clean <- df_spain_2023 %>%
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
pathogen_counts_long <- df_spain_2023_clean %>%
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
df_recoded <- df_spain_2023_clean %>%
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
      age    = factor(age,    levels = c("60_and_under", "61_and_over")),
      gender = factor(gender, levels = c("Male", "Female")),
      icu    = factor(icu,    levels = c("non_icu", "icu"))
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
      antibiotics = str_remove(abx_keep, "_bin$"),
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
    iter_sampling   = 3000,
    adapt_delta     = 0.95,
    seed            = 123
  )
})

# 7. Save each fitted model to disk
# cmdstanr fits must be saved with $save_object() (not plain saveRDS()) -
# it copies the underlying CSV output files into the RDS so the fit
# remains readable after temp files are cleaned up. One file per species.

## Note: these are very large files so maybe it is better to just load fits from first model and then calculate the joint posterior which gets saved.
## Commenting out for now for this reason
##iwalk(fits, function(fit, nm) {
##  safe_name <- gsub("[^A-Za-z0-9]+", "_", nm)  # sanitise species name for filename
##  fit$save_object(
##    file = file.path(output_path, paste0("Spain_fitted_abx_sus_model_", safe_name, ".rds"))
##)
##})

## To reload a fit later:
## fit_ecoli <- readRDS(file.path(output_path, "Spain_fitted_abx_sus_model_Escherichia_coli.rds"))

# 8. Diagnostics across all species, summarised in one table
# Pulls the key sampler health checks (divergences, treedepth, E-BFMI) and
# convergence checks (max Rhat, min ESS) for each species' fit into a single
# data frame, so problem species can be spotted at a glance rather than
# inspecting each fit one at a time. Harder to visualise given the number of models fit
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

# Quick look at species that need a closer inspection
diagnostics_summary %>% filter(flag != "ok")

# 9. Predicted P(susceptible) by patient subgroup, per species/antibiotic
# Computes posterior mean + 95% credible interval for P(susceptible) for
# each of the 8 patient subgroups (gender x age x icu), for every
# antibiotic within every species, then visualises as a faceted heatmap.

# All 8 patient subgroup combinations, in the exact order used by fit_multi's
# G index (reference: 60_and_under, Male, non_icu)
group_grid <- tribble(
  ~gender,   ~age,             ~icu,
  "Male",    "60_and_under",   "non_icu",
  "Male",    "61_and_over",    "non_icu",
  "Female",  "60_and_under",   "non_icu",
  "Female",  "61_and_over",    "non_icu",
  "Male",    "60_and_under",   "icu",
  "Male",    "61_and_over",    "icu",
  "Female",  "60_and_under",   "icu",
  "Female",  "61_and_over",    "icu"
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
    # Model-implied P(susceptible) for a group: Z = mu + eps with
    # eps ~ N(0, 1) marginally, and Y ~ Bernoulli(Phi(Z)), so
    # P(Y = 1 | mu) = E[Phi(mu + eps)] = Phi(mu / sqrt(2)).
    p <- pnorm(lin_pred / sqrt(2))                        # groups x draws, P(susceptible)
    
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

## -- Heatmap of posterior mean P(susceptible) --------------

post_mean_sus <- ggplot(group_probs_all, aes(x = group_label, y = antibiotic, fill = mean_prob)) +
  geom_tile(color = "white", linewidth = 0.3) +
  facet_wrap(~ species, scales = "free_y") +
  scale_fill_gradient2(
    low = "red", mid = "yellow", high = "darkgreen",
    midpoint = 0.5, limits = c(0, 1), name = "P(susceptible)"
  ) +
  labs(x = "Patient subgroup", y = "Antibiotic") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

post_mean_sus

ggsave(
  filename = file.path(output_path, "Spain_post_mean_sus_per_pathogen.pdf"),
  plot = post_mean_sus,
  width = 20,
  height = 18
)

## -- Credible interval width (uncertainty) ---------------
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

## -- Observed 2023 proportions, for overlaying on the dot-and-whisker plot --
# Computed directly from df_recoded per species/group/antibiotic, with a
# Jeffreys interval (consistent with the convention used elsewhere in this
# pipeline for small-sample binomial proportions).

observed_summary_2023 <- imap_dfr(stan_data_list, function(d, species_name) {
  df_sp <- df_recoded %>%
    filter(species == species_name) %>%
    mutate(group_label = paste(gender, age, icu, sep = " / "))
  
  map_dfr(d$meta$antibiotics, function(ab) {
    ab_col <- paste0(ab, "_bin")   # meta$antibiotics is the stripped label; raw data still has _bin
    df_sp %>%
      filter(!is.na(.data[[ab_col]])) %>%
      group_by(group_label) %>%
      summarise(n_tested = n(), n_susceptible = sum(.data[[ab_col]]), .groups = "drop") %>%
      mutate(antibiotic = ab)
  }) %>%
    mutate(species = species_name, .before = 1)
}) %>%
  mutate(
    prop_susceptible = n_susceptible / n_tested,
    obs_lower = qbeta(0.025, n_susceptible + 0.5, n_tested - n_susceptible + 0.5),
    obs_upper = qbeta(0.975, n_susceptible + 0.5, n_tested - n_susceptible + 0.5)
  )

## -- Dot-and-whisker per species: one facet per patient subgroup, with -----
## -- observed 2023 proportions (grey) overlaid on predicted values (teal) --
# swap species_name for whichever pathogen you want to inspect

plot_species_dot_whisker <- function(species_name) {
  
  pred_df <- group_probs_all %>%
    filter(species == species_name) %>%
    select(antibiotic, group_label, mean_prob, lower, upper) %>%
    mutate(source = "Predicted (posterior)")
  
  obs_df <- observed_summary_2023 %>%
    filter(species == species_name) %>%
    select(antibiotic, group_label,
           mean_prob = prop_susceptible, lower = obs_lower, upper = obs_upper) %>%
    mutate(source = "Observed (2023)")
  
  ggplot(bind_rows(pred_df, obs_df) %>% mutate(antibiotic = str_remove(antibiotic, "_bin$")),
         aes(x = mean_prob, y = antibiotic, color = source)) +
    geom_pointrange(aes(xmin = lower, xmax = upper),
                    position = position_dodge(width = 0.5), size = 0.3) +
    facet_wrap(~ group_label) +
    scale_color_manual(values = c("Predicted (posterior)" = "#008080", "Observed (2023)" = "grey40"),
                       name = NULL) +
    labs(x = "P(susceptible)", y = NULL, title = species_name) +
    xlim(0, 1) +
    theme_minimal(base_size = 9) +
    theme(
      panel.border     = element_rect(color = "grey30", fill = NA, linewidth = 0.4),
      panel.grid.minor = element_blank()
    )
}

### Most abundant pathogen
species_name <- "Klebsiella pneumoniae"
post_mean_sus_whisker<-plot_species_dot_whisker(species_name)
post_mean_sus_whisker
ggsave(
  filename = file.path(output_path, "Spain_post_mean_sus_per_pathogen_whisker_most_abundant.pdf"),
  plot = post_mean_sus_whisker,
  width = 20,
  height = 18
)

### One of the least abundant pathogen
species_name <- "Haemophilus influenzae" 
post_mean_sus_whisker<-plot_species_dot_whisker(species_name)
post_mean_sus_whisker
ggsave(
  filename = file.path(output_path, "Spain_post_mean_sus_per_pathogen_whisker_least_abundant.pdf"),
  plot = post_mean_sus_whisker,
  width = 20,
  height = 18
)

## Prior vs posterior comparison, one figure per pathogen
## Refits the same compiled model per species with N_obs = 0, so the
## likelihood drops out and alpha/beta/L are sampled purely from their
## priors - this gives an exact prior comparison at the correct
## dimensionality (D antibiotics) for each species, rather than relying
## on an approximate analytic formula for the LKJ marginal.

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

### Pulls alpha, beta, and off-diagonal Omega draws into a long data frame
### with human-readable parameter labels (antibiotic / covariate names)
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
  
  ### One plot per parameter group, sized to the number of facets it actually
  ### needs, so panels stay readable instead of being crammed into one figure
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

### Save one figure per pathogen per parameter group (alpha / beta / Omega),
### each sized proportionally to how many facets it contains. Note: Given the number of parameters this is hard to visualise but good for just checking quickly etc.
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

# 10. Marginal P(susceptible | antibiotic, group), combining across pathogens
## -------------------------------------------------------------------
# P(susceptible | antibiotic, group) = sum_species theta[group,species] *
#                                       P(susceptible | species, antibiotic, group)
#
# theta_out (pathogen composition model) and the per-species susceptibility
# fits are draws from two INDEPENDENTLY run Stan models - there is no
# draw-by-draw correspondence between them. Both are resampled to a common
# length M_target and paired index-for-index, which is a valid Monte Carlo
# approach to sampling the product distribution given exchangeable draws.
# Critically, the resampling indices (idx_freq for theta, one idx_sp per
# species for susceptibility) are drawn ONCE and reused across every
# antibiotic - not resampled fresh per antibiotic - so that column m of
# every antibiotic's combined draws matrix corresponds to the same
# underlying posterior draw. This preserves the within-species
# cross-antibiotic correlation captured by Omega in the original
# per-pathogen model, which matters for anything comparing two antibiotics
# using the same draws (e.g. a non-inferiority analysis).
#
# Not every species has every antibiotic fitted (drugs with too few tested
# isolates for a species were dropped upstream). For a given antibiotic,
# species without a fitted panel entry are still included in the sum with
# their full theta weight, but contribute P(susceptible) = 0 - i.e. a
# species never successfully tested/treated with that drug is treated as
# never susceptible to it, rather than being excluded and theta
# renormalised over the remaining species. This is a more conservative
# assumption: it pulls the marginal probability down for antibiotics with
# a narrower tested panel, in proportion to how much pathogen-composition
# weight sits on the untested species.

set.seed(2026)

fit_multi <- readRDS(file.path(input_path_multi, "Spain_fitted_path_freq_model.rds"))

species_order <- df_recoded %>%
  count(species, name = "n_isolates") %>%
  arrange(n_isolates) %>%
  pull(species)   # ascending N - must match K-index order in fit_multi

G <- nrow(group_grid)          # must match G-index order in fit_multi
K <- length(species_order)

# Extract theta_out draws into an array: M_freq x G x K
theta_draws_df <- as_draws_df(fit_multi$draws("theta_out"))
M_freq <- nrow(theta_draws_df)

theta_arr <- array(NA_real_, dim = c(M_freq, G, K))
for (g in 1:G) {
  for (k in 1:K) {
    theta_arr[, g, k] <- theta_draws_df[[paste0("theta_out[", g, ",", k, "]")]]
  }
}

# Raw (unsummarised) posterior draws of the group-level linear predictor
# mu = alpha + x_g beta per species - groups x draws matrix per antibiotic,
# keyed by species. These are kept (rather than only P(susceptible)) so the
# joint, correlation-aware combination coverage can be computed downstream.
#
# Model-implied probabilities for a patient group (x_g fixed):
#   Z = mu + eps, eps ~ N(0, Omega), Y_d ~ Bernoulli(Phi(Z_d)).
# Writing Bernoulli(Phi(Z_d)) as 1[Z_d + u_d > 0] with u_d ~ N(0, 1)
# independent of eps, the effective latent W = mu + eps + u has
# Var(W_d) = 2 and Cov(W_a, W_b) = Omega[a, b], so
#   P(S to d)            = Phi(mu_d / sqrt(2))
#   P(R to a AND R to b) = Phi2(-mu_a / sqrt(2), -mu_b / sqrt(2); rho = Omega[a, b] / 2)
# The single-drug marginals below use the first expression; the
# combination analysis (non-inferiority script) uses the second.
predict_group_linpred <- function(fit, meta, group_grid) {
  D <- length(meta$antibiotics)
  covariate_cols <- meta$covariates
  X_grid <- as.matrix(group_grid[, covariate_cols])
  alpha_draws <- as_draws_matrix(fit$draws("alpha"))
  
  out <- list()
  for (d in 1:D) {
    beta_d <- as_draws_matrix(
      fit$draws(variables = paste0("beta[", seq_along(covariate_cols), ",", d, "]"))
    )
    lin_pred <- X_grid %*% t(beta_d)
    lin_pred <- sweep(lin_pred, 2, alpha_draws[, d], "+")
    out[[meta$antibiotics[d]]] <- unname(lin_pred)   # groups x draws (mu)
  }
  out
}

species_linpred <- imap(fits, function(fit, nm) {
  predict_group_linpred(fit, stan_data_list[[nm]]$meta, group_grid)
})

# P(susceptible) per species/antibiotic/group/draw, model-consistent scale
species_draws <- map(species_linpred, function(abx_list) {
  map(abx_list, function(mu) pnorm(mu / sqrt(2)))
})

# Omega draws per species, as an M_species x D x D array (antibiotic order
# = meta$antibiotics). Draw order matches the alpha/beta draws above, since
# all come from the same fit$draws() call ordering (chains x iterations).
species_omega <- imap(fits, function(fit, nm) {
  abx <- stan_data_list[[nm]]$meta$antibiotics
  D <- length(abx)
  om <- as_draws_matrix(fit$draws("Omega"))       # M_species x D^2
  arr <- array(NA_real_, dim = c(nrow(om), D, D),
               dimnames = list(NULL, abx, abx))
  for (i in 1:D) for (j in 1:D) {
    arr[, i, j] <- om[, paste0("Omega[", i, ",", j, "]")]
  }
  arr
})

# Fix resampling indices ONCE, shared across all antibiotics for matched draws
M_target <- 2000

idx_freq <- sample(seq_len(M_freq), M_target, replace = M_freq < M_target)

species_idx_map <- imap(species_draws, function(abx_list, sp) {
  M_species <- ncol(abx_list[[1]])   # all antibiotics for a species share the same draw count
  sample(seq_len(M_species), M_target, replace = M_species < M_target)
})

combine_susceptibility <- function(antibiotic) {
  
  has_drug_idx <- which(sapply(species_order, function(sp) antibiotic %in% names(species_draws[[sp]])))
  if (length(has_drug_idx) == 0) return(NULL)
  
  # theta used as-is across all K species (already sums to 1 over all
  # species per draw/group) - NOT restricted or renormalised to species
  # with this antibiotic fitted. Species without a fitted panel entry for
  # this antibiotic simply never get added into `combined` below, which
  # is equivalent to them contributing P(susceptible) = 0 while still
  # holding their full theta weight in the denominator.
  theta_sub <- theta_arr[idx_freq, , , drop = FALSE]   # M_target x G x K
  
  # susceptibility draws per species with this antibiotic fitted, using
  # the SAME per-species index for every antibiotic - this is what keeps
  # Meropenem and a comparator paired to the same underlying species-level
  # posterior draw
  combined <- matrix(0, nrow = G, ncol = M_target)
  for (sp_idx in has_drug_idx) {
    sp <- species_order[sp_idx]
    p_mat <- species_draws[[sp]][[antibiotic]]                     # G x M_species
    idx_sp <- species_idx_map[[sp]]                                # shared across antibiotics
    w <- t(theta_sub[, , sp_idx])                                  # G x M_target
    combined <- combined + w * p_mat[, idx_sp, drop = FALSE]
  }
  
  rownames(combined) <- group_grid$group_label
  
  summary_tbl <- tibble(
    antibiotic          = antibiotic,
    group_label         = group_grid$group_label,
    mean_prob           = rowMeans(combined),
    lower               = apply(combined, 1, quantile, 0.025),
    upper               = apply(combined, 1, quantile, 0.975),
    n_species_tested    = length(has_drug_idx),   # out of K total species
    n_species_total     = K
  )
  
  list(summary = summary_tbl, draws = combined)   # draws: G x M_target matrix
}

all_antibiotics <- unique(unlist(lapply(stan_data_list, function(d) d$meta$antibiotics)))

combine_results <- map(all_antibiotics, combine_susceptibility) %>% set_names(all_antibiotics)
combine_results <- compact(combine_results)   # drop antibiotics with no covering species

marginal_susceptibility <- map_dfr(combine_results, "summary")
marginal_draws <- map(combine_results, "draws")   # list of G x M_target matrices, keyed by antibiotic

## Joint (correlation-aware) posterior, aligned draw-for-draw with
## marginal_draws: column m everywhere uses theta draw idx_freq[m] and,
## for species sp, susceptibility-model draw species_idx_map[[sp]][m].
## Used by the non-inferiority script for combination coverage.
theta_target <- theta_arr[idx_freq, , , drop = FALSE]   # M_target x G x K
dimnames(theta_target) <- list(NULL, group_grid$group_label, species_order)

joint_species <- imap(species_linpred, function(mu_list, sp) {
  idx_sp <- species_idx_map[[sp]]
  list(
    antibiotics = names(mu_list),
    mu    = map(mu_list, function(mu) mu[, idx_sp, drop = FALSE]),   # G x M_target per abx
    Omega = species_omega[[sp]][idx_sp, , , drop = FALSE]           # M_target x D x D
  )
})

## Heatmap: marginal P(susceptible | antibiotic) across pathogens, by group
marginal_sus_heatmap <- ggplot(marginal_susceptibility, aes(x = group_label, y = antibiotic, fill = mean_prob)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low = "darkorange", mid = "white", high = "#008080",
    midpoint = 0.5, limits = c(0, 1), name = "P(susceptible)"
  ) +
  labs(
    x = "Patient subgroup", y = "Antibiotic",
    title = "Marginal probability of susceptibility across pathogens",
    subtitle = "P(susceptible | antibiotic, group) = sum_species theta[group,species] x P(susceptible | species, antibiotic, group)"
  ) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
marginal_sus_heatmap

ggsave(
  filename = file.path(output_path, "Spain_marginal_sus_mean_heatmap.pdf"),
  plot = marginal_sus_heatmap,
  width = 20,
  height = 18
)

## Dot-and-whisker: same information but with the 95% CrI shown explicitly
marginal_sus_whisker <- ggplot(marginal_susceptibility, aes(x = mean_prob, y = group_label)) +
  geom_pointrange(aes(xmin = lower, xmax = upper), size = 0.3, color = "#008080") +
  facet_wrap(~ antibiotic) +
  labs(
    x = "P(susceptible)", y = "Patient subgroup",
    title = "Marginal P(susceptible | antibiotic, group) with 95% CrI"
  ) +
  xlim(0, 1) +
  theme_minimal(base_size = 9)
marginal_sus_whisker

ggsave(
  filename = file.path(output_path, "Spain_marginal_sus_whisker.pdf"),
  plot = marginal_sus_whisker,
  width = 20,
  height = 18
)

# 11. Save the marginal posterior for use in a separate validation script
## -------------------------------------------------------------------
# Bundles the raw draws (needed for proper posterior predictive comparison
# against new data, e.g. 2024), the summary table, and the metadata needed
# to interpret group/antibiotic indices correctly in a fresh session.

marginal_posterior_bundle <- list(
  draws          = marginal_draws,        # list keyed by antibiotic: G x M_target matrix
  summary        = marginal_susceptibility,
  group_grid     = group_grid,            # group_label order matches draws' row order
  species_order  = species_order,         # ascending-N order used to align with fit_multi's K
  M_target       = 2000,
  created        = Sys.time()
)

saveRDS(
  marginal_posterior_bundle,
  file.path(output_path, "Spain_marginal_susceptibility_posterior.rds")
)

## Joint posterior bundle for the combination non-inferiority analysis.
## Holds per-species linear predictors (mu) and Omega draws plus the
## matching theta draws, so P(A or B) can be computed per species with the
## fitted A-B correlation and only then pooled over the pathogen mix.
joint_posterior_bundle <- list(
  species        = joint_species,         # list keyed by species: antibiotics, mu (G x M_target per abx), Omega (M_target x D x D)
  theta          = theta_target,          # M_target x G x K, K in species_order
  group_grid     = group_grid,
  species_order  = species_order,
  M_target       = M_target,
  prob_scale     = "P(S) = Phi(mu / sqrt(2)); P(R to a & b) = Phi2(-mu_a/sqrt(2), -mu_b/sqrt(2); Omega[a,b]/2)",
  created        = Sys.time()
)

saveRDS(
  joint_posterior_bundle,
  file.path(output_path, "Spain_joint_susceptibility_posterior.rds")
)


## 12. Main text subfigure: observed susceptibility heatmap (raw data)
## -------------------------------------------------------------------
# Species x focus-antibiotic heatmap of raw proportion susceptible,
# computed directly from df_recoded (not model-derived). Species ordered
# by descending abundance (most isolates at top, least at bottom).
# Colour scale fixed at 0 = red, 1 = green, matching the convention used
# elsewhere for main-text susceptibility figures. Species/antibiotic
# combinations with zero tested isolates are shown as grey rather than
# left blank.

focus_antibiotics <- c(
  "Amikacin", "Ampicillin.sulbactam", "Cefepime",
  "Gentamicin", "Piperacillin.tazobactam", "Meropenem"
)
focus_antibiotics_raw <- paste0(focus_antibiotics, "_bin")

species_abundance <- df_recoded %>%
  count(species, name = "n_isolates") %>%
  arrange(desc(n_isolates))   # most abundant first

observed_heatmap_data <- map_dfr(focus_antibiotics_raw, function(ab_col) {
  df_recoded %>%
    filter(!is.na(.data[[ab_col]])) %>%
    group_by(species) %>%
    summarise(n_tested = n(), n_susceptible = sum(.data[[ab_col]]), .groups = "drop") %>%
    mutate(antibiotic = str_remove(ab_col, "_bin$"))
}) %>%
  mutate(prop_susceptible = n_susceptible / n_tested) %>%
  complete(
    species    = species_abundance$species,
    antibiotic = focus_antibiotics
  ) %>%
  mutate(
    # rev() of a descending-abundance vector gives ascending order - the
    # last factor level (most abundant) renders at the top of the y-axis
    species    = factor(species, levels = rev(species_abundance$species)),
    antibiotic = factor(antibiotic, levels = focus_antibiotics)
  )

observed_susceptibility_heatmap <- ggplot(
  observed_heatmap_data,
  aes(x = antibiotic, y = species, fill = prop_susceptible)
) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient(
    low = "red", high = "darkgreen", limits = c(0, 1),
    name = "Proportion\nsusceptible", na.value = "white"
  ) +
  labs(
    x = "Antibiotic", y = "Pathogen species"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid  = element_blank()
  )

observed_susceptibility_heatmap

ggsave(
  filename = file.path(output_path, "Spain_observed_susceptibility_heatmap_subset.pdf"),
  plot = observed_susceptibility_heatmap,
  width = 8,
  height = pmax(4, 0.25 * nrow(species_abundance)),
  limitsize = FALSE
)

## 13. Main text subfigure: species composition bar chart
## -------------------------------------------------------------------
# Horizontal bar per species showing its proportion of the dataset, in the
# same species order as the susceptibility heatmap above (most abundant at
# top), coloured by gram stain (pink = Gram-positive, purple = Gram-negative).

species_gramstain <- df_recoded %>%
  count(species, gramstain_amr, name = "n") %>%
  group_by(species) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>%   # dominant gram stain per species, in case of any inconsistency
  ungroup() %>%
  select(species, gramstain_amr)

species_counts <- species_abundance %>%   # built in section 12: species, n_isolates, desc order
  left_join(species_gramstain, by = "species") %>%
  mutate(
    proportion = n_isolates / sum(n_isolates),
    species    = factor(species, levels = rev(species_abundance$species))   # matches heatmap y-order
  )

species_counts_plot <- ggplot(species_counts, aes(x = proportion, y = species, fill = gramstain_amr)) +
  geom_col() +
  scale_fill_manual(
    values = c("Gram-positive" = "blue", "Gram-negative" = "red"),
    name   = "Gram stain",
    na.value = "grey70"
  ) +
  labs(x = "Proportion of isolates", y = NULL, title = "Species composition") +
  theme_minimal(base_size = 9) +
  theme(panel.grid.major.y = element_blank())

species_counts_plot

ggsave(
  filename = file.path(output_path, "Spain_species_composition_bar_subset.pdf"),
  plot = species_counts_plot,
  width = 5,
  height = pmax(4, 0.25 * nrow(species_abundance)),
  limitsize = FALSE
)
