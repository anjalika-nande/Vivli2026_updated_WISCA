## ------------------------------------------------------------------------
## Non-inferiority analysis using the marginal susceptibility posterior
## ------------------------------------------------------------------------
# Reference antibiotic: Meropenem
# For each comparator antibiotic and patient group:
#   diff = P(susceptible | reference) - P(susceptible | comparator)
#   declared non-inferior if diff <= ni_margin for a sufficiently high
#   proportion of posterior draws (comparator's susceptibility is not
#   worse than the reference's by more than the margin)
#
# "Matched draws" here means paired by column index within the saved
# M_target draws. The marginal posterior was generated using a SHARED resampling index across
# antibiotics - one fixed idx_freq for the pathogen-frequency draws, and
# one fixed idx_sp per species for susceptibility draws, both reused for
# every antibiotic rather than resampled per antibiotic. This means
# column m of the reference's and comparator's draws matrices correspond
# to the same underlying species-level and pathogen-frequency posterior
# draws

library(dplyr)
library(tidyr)
library(purrr)
library(stringr)
library(ggplot2)

input_path_model <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/Spain/Antibiotic_susceptibility"
output_path <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/Spain/Antibiotic_susceptibility"

bundle <- readRDS(file.path(input_path_model, "Spain_marginal_susceptibility_posterior.rds"))

group_grid     <- bundle$group_grid        # group_label order matches draws' row order
marginal_draws <- bundle$draws             # list keyed by antibiotic: G x M_target matrix

## -------------------------------------------------------------------
## 1. Set reference antibiotic and non-inferiority margin
## -------------------------------------------------------------------

reference_abx <- "Meropenem"
ni_margin_strict <- 0.125   # Based on FDA guidance for CAP non-inferiority trials
ni_margin_relaxed <- 0.2 
ni_threshold  <- 0.975  # posterior probability required to declare non-inferiority

stopifnot(reference_abx %in% names(marginal_draws))

comparator_abx <- setdiff(names(marginal_draws), reference_abx)
ref_draws <- marginal_draws[[reference_abx]]   # G x M matrix

## -------------------------------------------------------------------
## 2. Compute matched-draw differences per comparator x group
## -------------------------------------------------------------------

run_ni_check <- function(comp_abx, ni_margin) {
  
  comp_draws <- marginal_draws[[comp_abx]]                  # G x M matrix
  M <- min(ncol(ref_draws), ncol(comp_draws))                # guard in case draw counts differ
  
  diff <- ref_draws[, 1:M, drop = FALSE] - comp_draws[, 1:M, drop = FALSE]  # G x M
  
  tibble(
    comparator          = comp_abx,
    group_label         = group_grid$group_label,
    mean_diff           = rowMeans(diff),
    diff_lower          = apply(diff, 1, quantile, 0.025),
    diff_upper          = apply(diff, 1, quantile, 0.975),
    prob_noninferior     = rowMeans(diff <= ni_margin),       # P(diff <= margin)
    prob_comp_better     = rowMeans(diff <= 0),               # bonus: P(comparator >= reference)
    declared_noninferior = prob_noninferior >= ni_threshold
  )
}

### Results for strict margin
ni_results_strict <- map_dfr(comparator_abx, run_ni_check, ni_margin = ni_margin_strict) %>%
  mutate(comparator = str_remove(comparator, "_bin$"))

print(ni_results_strict)

# Quick look at which comparator x group combinations clear the bar
ni_results_strict %>% filter(declared_noninferior) %>% arrange(comparator, group_label)

### Results for relaxed margin
ni_results_relaxed <- map_dfr(comparator_abx, run_ni_check, ni_margin = ni_margin_relaxed) %>%
  mutate(comparator = str_remove(comparator, "_bin$"))

print(ni_results_relaxed)

# Quick look at which comparator x group combinations clear the bar
ni_results_relaxed %>% filter(declared_noninferior) %>% arrange(comparator, group_label)

## -------------------------------------------------------------------
## 3. Forest-style plot: difference (reference - comparator) with 95% CrI
## -------------------------------------------------------------------
# Vertical lines mark 0 (no difference) and the non-inferiority margin -
# a comparator/group whose whisker stays entirely left of the margin line
# clearly demonstrates non-inferiority; one that crosses it does not.

NI_comp_strict <- ggplot(ni_results_strict, aes(x = mean_diff, y = group_label, color = declared_noninferior)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = ni_margin_strict, linetype = "dashed", color = "firebrick") +
  geom_pointrange(aes(xmin = diff_lower, xmax = diff_upper), size = 0.3) +
  facet_wrap(~ comparator) +
  scale_color_manual(
    values = c(`TRUE` = "blue", `FALSE` = "grey50"),
    name = "Non-inferior",
    labels = c(`TRUE` = "Yes", `FALSE` = "No")
  ) +
  labs(
    x = "P(susceptible | Meropenem) - P(susceptible | comparator)",
    y = "Patient subgroup",
    title = "Non-inferiority comparison vs Meropenem",
    subtitle = paste0("Dashed grey = no difference, dashed red = margin (", ni_margin_strict, ")")
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.border     = element_rect(color = "grey30", fill = NA, linewidth = 0.4),
    panel.grid.minor = element_blank()
  )
NI_comp_strict

ggsave(
  filename = file.path(output_path, "Spain_NI_whisker_strict.pdf"),
  plot = NI_comp_strict,
  width = 20,
  height = 18
)

NI_comp_relaxed <- ggplot(ni_results_relaxed, aes(x = mean_diff, y = group_label, color = declared_noninferior)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = ni_margin_relaxed, linetype = "dashed", color = "firebrick") +
  geom_pointrange(aes(xmin = diff_lower, xmax = diff_upper), size = 0.3) +
  facet_wrap(~ comparator) +
  scale_color_manual(
    values = c(`TRUE` = "blue", `FALSE` = "grey50"),
    name = "Non-inferior",
    labels = c(`TRUE` = "Yes", `FALSE` = "No")
  ) +
  labs(
    x = "P(susceptible | Meropenem) - P(susceptible | comparator)",
    y = "Patient subgroup",
    title = "Non-inferiority comparison vs Meropenem",
    subtitle = paste0("Dashed grey = no difference, dashed red = margin (", ni_margin_relaxed, ")")
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.border     = element_rect(color = "grey30", fill = NA, linewidth = 0.4),
    panel.grid.minor = element_blank()
  )
NI_comp_relaxed

ggsave(
  filename = file.path(output_path, "Spain_NI_whisker_relaxed.pdf"),
  plot = NI_comp_relaxed,
  width = 20,
  height = 18
)

## -------------------------------------------------------------------
## 4. Heatmap: posterior probability of non-inferiority
## -------------------------------------------------------------------
# Midpoint set at the decision threshold, so the colour break itself
# marks the pass/fail boundary rather than an arbitrary 0.5.

NI_heatmap_strict <- ggplot(ni_results_strict, aes(x = group_label, y = comparator, fill = prob_noninferior)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low = "grey70", mid = "blue", high = "#008080",
    midpoint = ni_threshold, limits = c(0, 1),
    name = paste0("P(non-inferior)\n(margin = ", ni_margin_strict, ")")
  ) +
  labs(
    x = "Patient subgroup", y = "Comparator antibiotic",
    title = "Posterior probability of non-inferiority to Meropenem"
  ) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

NI_heatmap_strict

ggsave(
  filename = file.path(output_path, "Spain_NI_heatmap_strict.pdf"),
  plot = NI_heatmap_strict,
  width = 20,
  height = 18
)

NI_heatmap_relaxed <- ggplot(ni_results_relaxed, aes(x = group_label, y = comparator, fill = prob_noninferior)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low = "grey70", mid = "blue", high = "#008080",
    midpoint = ni_threshold, limits = c(0, 1),
    name = paste0("P(non-inferior)\n(margin = ", ni_margin_relaxed, ")")
  ) +
  labs(
    x = "Patient subgroup", y = "Comparator antibiotic",
    title = "Posterior probability of non-inferiority to Meropenem"
  ) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

NI_heatmap_relaxed

ggsave(
  filename = file.path(output_path, "Spain_NI_heatmap_relaxed.pdf"),
  plot = NI_heatmap_relaxed,
  width = 20,
  height = 18
)

## -------------------------------------------------------------------
## 5. Focused view: comparator subset under both margins
## -------------------------------------------------------------------
# Restricted to the carbapenem-sparing, Access/Watch-category comparators
# carried forward for the non-inferiority write-up.

ni_focus_antibiotics <- c(
  "Amikacin", "Ampicillin.sulbactam", "Cefepime",
  "Gentamicin", "Piperacillin.tazobactam"
)

ni_results_strict_focus  <- ni_results_strict  %>% filter(comparator %in% ni_focus_antibiotics)
ni_results_relaxed_focus <- ni_results_relaxed %>% filter(comparator %in% ni_focus_antibiotics)

## -- Forest plots: focus comparators, strict then relaxed margin ---------

NI_comp_strict_focus <- ggplot(ni_results_strict_focus, aes(x = mean_diff, y = group_label, color = declared_noninferior)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = ni_margin_strict, linetype = "dashed", color = "firebrick") +
  geom_pointrange(aes(xmin = diff_lower, xmax = diff_upper), size = 0.3) +
  facet_wrap(~ comparator) +
  scale_color_manual(
    values = c(`TRUE` = "blue", `FALSE` = "grey50"),
    name = "Non-inferior",
    labels = c(`TRUE` = "Yes", `FALSE` = "No")
  ) +
  labs(
    x = "P(susceptible | Meropenem) - P(susceptible | comparator)",
    y = "Patient subgroup",
    title = "Non-inferiority comparison vs Meropenem: focus comparators",
    subtitle = paste0("Dashed grey = no difference, dashed red = margin (", ni_margin_strict, ")")
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.border     = element_rect(color = "grey30", fill = NA, linewidth = 0.4),
    panel.grid.minor = element_blank()
  )
NI_comp_strict_focus

ggsave(
  filename = file.path(output_path, "Spain_NI_whisker_strict_focus.pdf"),
  plot = NI_comp_strict_focus,
  width = 14,
  height = 10
)

NI_comp_relaxed_focus <- ggplot(ni_results_relaxed_focus, aes(x = mean_diff, y = group_label, color = declared_noninferior)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = ni_margin_relaxed, linetype = "dashed", color = "firebrick") +
  geom_pointrange(aes(xmin = diff_lower, xmax = diff_upper), size = 0.3) +
  facet_wrap(~ comparator) +
  scale_color_manual(
    values = c(`TRUE` = "blue", `FALSE` = "grey50"),
    name = "Non-inferior",
    labels = c(`TRUE` = "Yes", `FALSE` = "No")
  ) +
  labs(
    x = "P(susceptible | Meropenem) - P(susceptible | comparator)",
    y = "Patient subgroup",
    title = "Non-inferiority comparison vs Meropenem: focus comparators",
    subtitle = paste0("Dashed grey = no difference, dashed red = margin (", ni_margin_relaxed, ")")
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.border     = element_rect(color = "grey30", fill = NA, linewidth = 0.4),
    panel.grid.minor = element_blank()
  )
NI_comp_relaxed_focus

ggsave(
  filename = file.path(output_path, "Spain_NI_whisker_relaxed_focus.pdf"),
  plot = NI_comp_relaxed_focus,
  width = 14,
  height = 10
)

## -- Heatmaps: focus comparators, strict then relaxed margin -------------

NI_heatmap_strict_focus <- ggplot(ni_results_strict_focus, aes(x = group_label, y = comparator, fill = prob_noninferior)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low = "white", mid = "blue", high = "#008080",
    midpoint = ni_threshold, limits = c(0, 1),
    name = paste0("P(non-inferior)\n(margin = ", ni_margin_strict, ")")
  ) +
  labs(
    x = "Patient subgroup", y = "Comparator antibiotic",
    title = "Posterior probability of non-inferiority to Meropenem"
  ) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

NI_heatmap_strict_focus

ggsave(
  filename = file.path(output_path, "Spain_NI_heatmap_strict_focus.pdf"),
  plot = NI_heatmap_strict_focus,
  width = 14,
  height = 10
)

NI_heatmap_relaxed_focus <- ggplot(ni_results_relaxed_focus, aes(x = group_label, y = comparator, fill = prob_noninferior)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low = "white", mid = "blue", high = "#008080",
    midpoint = ni_threshold, limits = c(0, 1),
    name = paste0("P(non-inferior)\n(margin = ", ni_margin_relaxed, ")")
  ) +
  labs(
    x = "Patient subgroup", y = "Comparator antibiotic",
    title = "Posterior probability of non-inferiority to Meropenem: focus comparators"
  ) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

NI_heatmap_relaxed_focus

ggsave(
  filename = file.path(output_path, "Spain_NI_heatmap_relaxed_focus.pdf"),
  plot = NI_heatmap_relaxed_focus,
  width = 14,
  height = 10
)

## -------------------------------------------------------------------
## 6. Joint "either-antibiotic" coverage vs Meropenem
## -------------------------------------------------------------------
# Defines coverage by a two-drug combination as an isolate being flagged
# susceptible if it is susceptible to EITHER of the two antibiotics (an
# OR/union event), then compares that combined probability against
# Meropenem using the same non-inferiority machinery as above.
#
# Two important, separate caveats:
# 1. (Clinical) This can only reflect susceptibility to each antibiotic
#    INDIVIDUALLY, as tested. It cannot capture true synergy - isolates
#    resistant to both drugs individually but susceptible when given
#    together as combination therapy - since that isn't measurable from
#    single-antibiotic susceptibility testing. This will tend to
#    UNDERESTIMATE true combination coverage.
# 2. (Statistical) The combined probability below is
#    P(A or B) = 1 - (1 - P(A)) * (1 - P(B)), computed using the marginal
#    (pathogen-integrated) draws for A and B at the SAME shared draw
#    index m. This correctly reflects between-draw correlation induced by
#    shared pathogen composition and species-level draws, but assumes A
#    and B are conditionally independent WITHIN a single isolate of a
#    given species/draw - it does not use the residual isolate-level
#    correlation (Omega) between A and B from the original per-species
#    multivariate probit model. An exact correlation-aware version would
#    require the per-species Omega and linear predictor draws which were not saved currently due to size and would require re-running the inference again
#    This can be added as an extension at the time of the presentation for example.

combination_pairs <- list(
  "Amikacin + Piperacillin.tazobactam"   = c("Amikacin", "Piperacillin.tazobactam"),
  "Gentamicin + Piperacillin.tazobactam" = c("Gentamicin", "Piperacillin.tazobactam")
)

combine_or <- function(abx_A, abx_B) {
  pA <- marginal_draws[[abx_A]]   # G x M
  pB <- marginal_draws[[abx_B]]   # G x M
  M <- min(ncol(pA), ncol(pB))
  1 - (1 - pA[, 1:M, drop = FALSE]) * (1 - pB[, 1:M, drop = FALSE])   # G x M
}

run_ni_check_combo <- function(combo_name, ni_margin) {
  
  abx_pair    <- combination_pairs[[combo_name]]
  combo_draws <- combine_or(abx_pair[1], abx_pair[2])          # G x M
  M <- min(ncol(ref_draws), ncol(combo_draws))
  
  diff <- ref_draws[, 1:M, drop = FALSE] - combo_draws[, 1:M, drop = FALSE]
  
  tibble(
    comparator          = combo_name,
    group_label         = group_grid$group_label,
    mean_diff           = rowMeans(diff),
    diff_lower          = apply(diff, 1, quantile, 0.025),
    diff_upper          = apply(diff, 1, quantile, 0.975),
    prob_noninferior     = rowMeans(diff <= ni_margin),
    prob_comp_better     = rowMeans(diff <= 0),
    declared_noninferior = prob_noninferior >= ni_threshold
  )
}

ni_results_combo_strict <- map_dfr(names(combination_pairs), run_ni_check_combo, ni_margin = ni_margin_strict)
print(ni_results_combo_strict)

ni_results_combo_relaxed <- map_dfr(names(combination_pairs), run_ni_check_combo, ni_margin = ni_margin_relaxed)
print(ni_results_combo_relaxed)

## -- Forest plots: combination pairs, strict then relaxed margin ---------

NI_comp_combo_strict <- ggplot(ni_results_combo_strict, aes(x = mean_diff, y = group_label, color = declared_noninferior)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = ni_margin_strict, linetype = "dashed", color = "firebrick") +
  geom_pointrange(aes(xmin = diff_lower, xmax = diff_upper), size = 0.3) +
  facet_wrap(~ comparator) +
  scale_color_manual(
    values = c(`TRUE` = "blue", `FALSE` = "grey50"),
    name = "Non-inferior",
    labels = c(`TRUE` = "Yes", `FALSE` = "No")
  ) +
  labs(
    x = "P(susceptible | Meropenem) - P(susceptible | combination)",
    y = "Patient subgroup",
    title = "Non-inferiority comparison vs Meropenem: two-drug combinations",
    subtitle = paste0("Dashed grey = no difference, dashed red = margin (", ni_margin_strict, ")")
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.border     = element_rect(color = "grey30", fill = NA, linewidth = 0.4),
    panel.grid.minor = element_blank()
  )
NI_comp_combo_strict

ggsave(
  filename = file.path(output_path, "Spain_NI_whisker_strict_combo.pdf"),
  plot = NI_comp_combo_strict,
  width = 12,
  height = 8
)

NI_comp_combo_relaxed <- ggplot(ni_results_combo_relaxed, aes(x = mean_diff, y = group_label, color = declared_noninferior)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = ni_margin_relaxed, linetype = "dashed", color = "firebrick") +
  geom_pointrange(aes(xmin = diff_lower, xmax = diff_upper), size = 0.3) +
  facet_wrap(~ comparator) +
  scale_color_manual(
    values = c(`TRUE` = "blue", `FALSE` = "grey50"),
    name = "Non-inferior",
    labels = c(`TRUE` = "Yes", `FALSE` = "No")
  ) +
  labs(
    x = "P(susceptible | Meropenem) - P(susceptible | combination)",
    y = "Patient subgroup",
    title = "Non-inferiority comparison vs Meropenem: two-drug combinations",
    subtitle = paste0("Dashed grey = no difference, dashed red = margin (", ni_margin_relaxed, ")")
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.border     = element_rect(color = "grey30", fill = NA, linewidth = 0.4),
    panel.grid.minor = element_blank()
  )
NI_comp_combo_relaxed

ggsave(
  filename = file.path(output_path, "Spain_NI_whisker_relaxed_combo.pdf"),
  plot = NI_comp_combo_relaxed,
  width = 12,
  height = 8
)