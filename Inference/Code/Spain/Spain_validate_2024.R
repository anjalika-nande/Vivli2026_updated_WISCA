## ------------------------------------------------------------------------
## Validate the marginal susceptibility posterior against 2024 data
## ------------------------------------------------------------------------
# Note on interpretation: the marginal posterior being validated here was
# built by combining a per-species susceptibility model with a pathogen
# FREQUENCY model fit on 2023 data (theta[group, species]). It therefore
# implicitly assumes 2023 pathogen composition carries over to 2024. If
# validation shows poor calibration, that could reflect either (a) a
# genuine shift in susceptibility, or (b) a shift in which pathogens are
# circulating - these are not distinguishable from this check alone. A
# useful follow-up if miscalibration shows up here is comparing observed
## 2024 species composition against theta directly.

library(dplyr)
library(tidyr)
library(purrr)
library(stringr)
library(ggplot2)

input_path_data <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/InputData/Spain"
input_path_model <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/Spain/Antibiotic_susceptibility"
output_path <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/Spain/Antibiotic_susceptibility"

bundle <- readRDS(file.path(input_path_model, "Spain_marginal_susceptibility_posterior.rds"))

group_grid       <- bundle$group_grid        # group_label order matches draws' row order
marginal_draws   <- bundle$draws             # list keyed by antibiotic: G x M_target matrix
marginal_summary <- bundle$summary           # point estimate + 95% CrI per antibiotic/group

## -------------------------------------------------------------------
## 1. Tabulate observed 2024 outcomes by patient group x antibiotic
## -------------------------------------------------------------------
# The marginal posterior already integrates over pathogen composition, so
# this comparison is against the overall (species-agnostic) proportion
# susceptible per group x antibiotic

df_spain_2024_raw <- readRDS(file.path(input_path_data, "Spain_2024_modelling_data.RDS"))

df_spain_2024 <- df_spain_2024_raw %>%
  mutate(
    age = factor(age, levels = c("60_and_under", "61_and_over")),
    gender = factor(gender, levels = c("Male", "Female")),
    icu = case_when(
      icu %in% c(1, "1", "ICU", "icu") ~ "icu",
      icu %in% c(0, "0", "non_icu", "non-icu", "nonICU") ~ "non_icu",
      TRUE ~ NA_character_
    ),
    icu = factor(icu, levels = c("non_icu", "icu")),
    species = factor(species),
    # NA (not tested) recoded to 0 (resistant/non-susceptible) across all
    # antibiotic columns, consistent with treating untested antibiotics as
    # non-susceptible in the marginal posterior model
    across(ends_with("_bin"), ~ replace_na(.x, 0))
  ) %>%
  filter(
    !is.na(species),
    !is.na(age),
    !is.na(gender),
    !is.na(icu)
  )


abx_cols <- names(df_spain_2024) %>% str_subset("_bin$")

df_2024_grouped <- df_spain_2024 %>%
  mutate(group_label = paste(gender, age, icu, sep = " / "))

observed_summary <- map_dfr(abx_cols, function(cc) {
  df_2024_grouped %>%
    filter(!is.na(.data[[cc]])) %>%
    group_by(group_label) %>%
    summarise(
      n_isolates      = n(), 
      n_susceptible = sum(.data[[cc]]),
      .groups = "drop"
    ) %>%
    mutate(antibiotic = cc)
}) %>%
  mutate(
    prop_susceptible = n_susceptible / n_isolates,
    # Jeffreys interval for the observed proportion
    ci_lower = qbeta(0.025, n_susceptible + 0.5, n_isolates - n_susceptible + 0.5),
    ci_upper = qbeta(0.975, n_susceptible + 0.5, n_isolates - n_susceptible + 0.5)
  )

## -------------------------------------------------------------------
## 2. Posterior predictive check per antibiotic x group
## -------------------------------------------------------------------
# For each posterior draw of P(susceptible), simulate a replicate count
# of susceptible isolates given the *observed* 2024 sample size, then
# check where the actually observed count falls in that predictive
# distribution. This properly accounts for sampling noise in small
# groups, rather than just comparing point estimates or comparing the
# probability CrI to a proportion CI (which ignores finite-n uncertainty
# on both sides).

set.seed(2026)

run_ppc <- function(antibiotic, group_label, n_isolates, n_susceptible) {
  
  antibiotic_clean <- str_remove(antibiotic, "_bin$")   # marginal_draws is keyed without _bin
  if (!antibiotic_clean %in% names(marginal_draws)) return(NULL)
  g_idx <- which(group_grid$group_label == group_label)
  if (length(g_idx) == 0) return(NULL)
  
  p_draws <- marginal_draws[[antibiotic_clean]][g_idx, ]
  y_rep <- rbinom(length(p_draws), size = n_isolates, prob = p_draws)
  
  tibble(
    antibiotic     = antibiotic,   # keep original (with _bin) so joins against observed_summary still work
    group_label    = group_label,
    n_isolates       = n_isolates,
    n_susceptible  = n_susceptible,
    ppc_mean       = mean(y_rep),
    ppc_lower      = quantile(y_rep, 0.025),
    ppc_upper      = quantile(y_rep, 0.975),
    # two-sided posterior predictive p-value: probability of a replicate
    # at least as extreme as what was observed, in either direction
    ppc_p_value    = 2 * min(mean(y_rep >= n_susceptible), mean(y_rep <= n_susceptible)),
    in_95pct_interval = n_susceptible >= quantile(y_rep, 0.025) &
      n_susceptible <= quantile(y_rep, 0.975)
  )
}

ppc_results <- pmap_dfr(
  observed_summary %>% select(antibiotic, group_label, n_isolates, n_susceptible),
  run_ppc
)

# Antibiotics/groups observed in 2024 but with no matching posterior
# (e.g. a drug never fitted in the 2023 model) - flagged rather than
# silently dropped
missing_from_posterior <- observed_summary %>%
  anti_join(ppc_results, by = c("antibiotic", "group_label"))

if (nrow(missing_from_posterior) > 0) {
  message(nrow(missing_from_posterior),
          " observed antibiotic/group combinations have no matching posterior estimate:")
  print(distinct(missing_from_posterior, antibiotic, group_label))
}

## -------------------------------------------------------------------
## 3. Overall calibration summary
## -------------------------------------------------------------------
# If the model is well calibrated, roughly 95% of observed counts should
# fall inside their 95% posterior predictive interval 

calibration_summary <- ppc_results %>%
  summarise(
    n_checked           = n(),
    pct_within_interval = round(100 * mean(in_95pct_interval), 1),
    n_low_ppc_pvalue     = sum(ppc_p_value < 0.05)   # flags for closer inspection
  )

print(calibration_summary)

# Which specific antibiotic/group combinations look miscalibrated
ppc_results %>%
  filter(ppc_p_value < 0.05) %>%
  arrange(ppc_p_value)

## -------------------------------------------------------------------
## 4. Visual comparison: predicted (teal) vs observed 2024 (black/red)
## -------------------------------------------------------------------
# Observed points are coloured red where the posterior predictive check
# flags miscalibration (ppc_p_value < 0.05) - i.e. the observed 2024
# count fell outside its own 95% posterior predictive interval - and
# black otherwise.

flagged <- ppc_results %>%
  transmute(
    antibiotic    = str_remove(antibiotic, "_bin$"),
    group_label,
    miscalibrated = ppc_p_value < 0.05
  )

comparison <- observed_summary %>%
  mutate(antibiotic = str_remove(antibiotic, "_bin$")) %>%
  inner_join(
    marginal_summary %>% rename(pred_mean = mean_prob, pred_lower = lower, pred_upper = upper),
    by = c("antibiotic", "group_label")
  ) %>%
  left_join(flagged, by = c("antibiotic", "group_label")) %>%
  mutate(miscalibrated = replace_na(miscalibrated, FALSE))

pred_vs_obs <- ggplot(comparison, aes(y = group_label)) +
  geom_pointrange(aes(x = pred_mean, xmin = pred_lower, xmax = pred_upper),
                  color = "#008080", position = position_nudge(y = 0.15), size = 0.3) +
  geom_pointrange(aes(x = prop_susceptible, xmin = ci_lower, xmax = ci_upper, color = miscalibrated),
                  position = position_nudge(y = -0.15), size = 0.3) +
  facet_wrap(~ antibiotic) +
  scale_color_manual(
    values = c(`FALSE` = "black", `TRUE` = "red"),
    name   = "Miscalibrated\n(PPC p < 0.05)",
    labels = c(`FALSE` = "No", `TRUE` = "Yes")
  ) +
  labs(
    x = "P(susceptible)", y = "Patient subgroup",
    title = "Predicted (teal, from 2023 model) vs observed 2024 (black/red)",
    subtitle = "Point = mean/proportion, whiskers = 95% CrI (predicted) or Jeffreys CI (observed); red = miscalibrated"
  ) +
  xlim(0, 1) +
  theme_minimal(base_size = 9) +
  theme(
    panel.border     = element_rect(color = "grey30", fill = NA, linewidth = 0.4),
    axis.line        = element_line(color = "grey30", linewidth = 0.4),
    panel.grid.minor = element_blank()
  )

pred_vs_obs
ggsave(
  filename = file.path(output_path, "Spain_pred_vs_obs_2024.pdf"),
  plot = pred_vs_obs,
  width = 20,
  height = 18
)

## -------------------------------------------------------------------
## 5. Focused view: meropenem + non-inferiority comparator subset only
## -------------------------------------------------------------------
# Same predicted-vs-observed comparison, restricted to the antibiotics
# carried forward for the non-inferiority analysis (meropenem plus its
# carbapenem-sparing, Access/Watch-category comparators).

ni_focus_antibiotics <- c(
  "Meropenem", "Amikacin", "Ampicillin.sulbactam",
  "Cefepime", "Gentamicin", "Piperacillin.tazobactam"
)

comparison_ni_focus <- comparison %>%
  filter(antibiotic %in% ni_focus_antibiotics)

pred_vs_obs_ni_focus <- ggplot(comparison_ni_focus, aes(y = group_label)) +
  geom_pointrange(aes(x = pred_mean, xmin = pred_lower, xmax = pred_upper),
                  color = "#008080", position = position_nudge(y = 0.15), size = 0.3) +
  geom_pointrange(aes(x = prop_susceptible, xmin = ci_lower, xmax = ci_upper, color = miscalibrated),
                  position = position_nudge(y = -0.15), size = 0.3) +
  facet_wrap(~ antibiotic) +
  scale_color_manual(
    values = c(`FALSE` = "black", `TRUE` = "red"),
    name   = "Miscalibrated\n(PPC p < 0.05)",
    labels = c(`FALSE` = "No", `TRUE` = "Yes")
  ) +
  labs(
    x = "P(susceptible)", y = "Patient subgroup",
    title = "Predicted (teal, from 2023 model) vs observed 2024 (black/red)",
    subtitle = "Meropenem and non-inferiority comparator subset only"
  ) +
  xlim(0, 1) +
  theme_minimal(base_size = 9) +
  theme(
    panel.border     = element_rect(color = "grey30", fill = NA, linewidth = 0.4),
    axis.line        = element_line(color = "grey30", linewidth = 0.4),
    panel.grid.minor = element_blank()
  )

pred_vs_obs_ni_focus

ggsave(
  filename = file.path(output_path, "Spain_pred_vs_obs_2024_subset.pdf"),
  plot = pred_vs_obs_ni_focus,
  width = 20,
  height = 18
)
