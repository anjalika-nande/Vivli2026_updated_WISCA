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
library(ggplot2)

input_path_model <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/India/Antibiotic_susceptibility"
output_path <- "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/India/Antibiotic_susceptibility"

bundle <- readRDS(file.path(input_path_model, "India_marginal_susceptibility_posterior.rds"))

group_grid     <- bundle$group_grid        # group_label order matches draws' row order
marginal_draws <- bundle$draws             # list keyed by antibiotic: G x M_target matrix

## -------------------------------------------------------------------
## 1. Set reference antibiotic and non-inferiority margin
## -------------------------------------------------------------------

reference_abx <- "Meropenem_bin"
ni_margin     <- 0.10   # placeholder - set to your clinically justified margin
ni_threshold  <- 0.975  # posterior probability required to declare non-inferiority

stopifnot(reference_abx %in% names(marginal_draws))

comparator_abx <- setdiff(names(marginal_draws), reference_abx)
ref_draws <- marginal_draws[[reference_abx]]   # G x M matrix

## -------------------------------------------------------------------
## 2. Compute matched-draw differences per comparator x group
## -------------------------------------------------------------------

run_ni_check <- function(comp_abx) {
  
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

ni_results <- map_dfr(comparator_abx, run_ni_check) %>%
  mutate(comparator = str_remove(comparator, "_bin$"))

print(ni_results)

# Quick look at which comparator x group combinations clear the bar
ni_results %>% filter(declared_noninferior) %>% arrange(comparator, group_label)

## -------------------------------------------------------------------
## 3. Forest-style plot: difference (reference - comparator) with 95% CrI
## -------------------------------------------------------------------
# Vertical lines mark 0 (no difference) and the non-inferiority margin -
# a comparator/group whose whisker stays entirely left of the margin line
# clearly demonstrates non-inferiority; one that crosses it does not.

NI_comp <- ggplot(ni_results, aes(x = mean_diff, y = group_label, color = declared_noninferior)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = ni_margin, linetype = "dashed", color = "firebrick") +
  geom_pointrange(aes(xmin = diff_lower, xmax = diff_upper), size = 0.3) +
  facet_wrap(~ comparator) +
  scale_color_manual(
    values = c(`TRUE` = "red", `FALSE` = "#008080"),
    name = "Non-inferior",
    labels = c(`TRUE` = "Yes", `FALSE` = "No")
  ) +
  labs(
    x = "P(susceptible | Meropenem) - P(susceptible | comparator)",
    y = "Patient subgroup",
    title = "Non-inferiority comparison vs Meropenem",
    subtitle = paste0("Dashed grey = no difference, dashed red = margin (", ni_margin, ")")
  ) +
  theme_minimal(base_size = 9) +
  theme(
    panel.border     = element_rect(color = "grey30", fill = NA, linewidth = 0.4),
    panel.grid.minor = element_blank()
  )
NI_comp

ggsave(
  filename = file.path(output_path, "India_NI_whisker.pdf"),
  plot = NI_comp,
  width = 20,
  height = 18
)

## -------------------------------------------------------------------
## 4. Heatmap: posterior probability of non-inferiority
## -------------------------------------------------------------------
# Midpoint set at the decision threshold, so the colour break itself
# marks the pass/fail boundary rather than an arbitrary 0.5.

NI_heatmap <- ggplot(ni_results, aes(x = group_label, y = comparator, fill = prob_noninferior)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low = "darkorange", mid = "white", high = "#008080",
    midpoint = ni_threshold, limits = c(0, 1),
    name = paste0("P(non-inferior)\n(margin = ", ni_margin, ")")
  ) +
  labs(
    x = "Patient subgroup", y = "Comparator antibiotic",
    title = "Posterior probability of non-inferiority to Meropenem"
  ) +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
NI_heatmap
ggsave(
  filename = file.path(output_path, "India_NI_heatmap.pdf"),
  plot = NI_heatmap,
  width = 20,
  height = 18
)
