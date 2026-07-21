## ------------------------------------------------------------------------
## Uncertainty vs sample size: median 95% CrI width by country
## ------------------------------------------------------------------------
# For each country's saved marginal susceptibility posterior, computes the
# median (and mean, for reference) width of the 95% credible interval
# across all antibiotic x patient-subgroup combinations, alongside the
# total number of isolates that went into that country's model.

library(dplyr)
library(purrr)
library(tibble)

## -------------------------------------------------------------------
## 1. Point this at each country's saved bundle + isolate count
## -------------------------------------------------------------------
# n_isolates here is the total isolate count that went into that country's
# per-species + pathogen-frequency models (i.e. nrow(df_recoded) for that
# country after the rare-species recoding step). Fill in directly if you
# already know these numbers, or compute via nrow(df_recoded) in each
# country's own session and paste the values in here.

# Setting working directory and file paths
setwd("/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA")

country_bundles <- tribble(
  ~country,  ~bundle_path,                                                  ~n_isolates,
  "India",   "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/India/Antibiotic_susceptibility/India_marginal_susceptibility_posterior.rds",         447,
  "Spain",   "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/Spain/Antibiotic_susceptibility/Spain_marginal_susceptibility_posterior.rds",         604,
  "Canada",  "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/Canada/Antibiotic_susceptibility/Canada_marginal_susceptibility_posterior.rds",        569,
  "Brazil",   "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/Brazil/Antibiotic_susceptibility/Brazil_marginal_susceptibility_posterior.rds",         247,
  "China",   "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/China/Antibiotic_susceptibility/China_marginal_susceptibility_posterior.rds",         439,
  "Thailand",   "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/Thailand/Antibiotic_susceptibility/Thailand_marginal_susceptibility_posterior.rds", 114,
  "Safrica",   "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/Safrica/Antibiotic_susceptibility/Safrica_marginal_susceptibility_posterior.rds",    173,
  "Morocco",   "/Users/anjalikanande/Work_Oxford/Vivli2026_updated_WISCA/Inference/Outputs/Morocco/Antibiotic_susceptibility/Morocco_marginal_susceptibility_posterior.rds",    55
)

## -------------------------------------------------------------------
## 2. Compute CrI width summary per country
## -------------------------------------------------------------------

compute_cri_width_summary <- function(country, bundle_path, n_isolates) {

  bundle <- readRDS(bundle_path)
  summ   <- bundle$summary %>% mutate(cri_width = upper - lower)

  tibble(
    country            = country,
    n_isolates         = n_isolates,
    n_combinations     = nrow(summ),
    median_cri_width   = median(summ$cri_width),
    mean_cri_width     = mean(summ$cri_width),
    min_cri_width      = min(summ$cri_width),
    max_cri_width       = max(summ$cri_width)
  )
}

cri_width_by_country <- pmap_dfr(
  country_bundles,
  compute_cri_width_summary
) %>%
  arrange(n_isolates)   # smallest sample size first, easiest to eyeball the trend

print(cri_width_by_country)

## -------------------------------------------------------------------
## 3. Optional: quantify the relationship for the text
## -------------------------------------------------------------------
# Spearman rank correlation between sample size and median CrI width -
# expected to be negative (larger N -> narrower intervals). Spearman
# rather than Pearson since this is likely only a handful of countries
# (a small-N correlation) and the underlying relationship is not
# necessarily linear (uncertainty typically shrinks roughly with 1/sqrt(N)).

cor_test_result <- cor.test(
  cri_width_by_country$n_isolates,
  cri_width_by_country$median_cri_width,
  method = "spearman"
)

print(cor_test_result)

## -------------------------------------------------------------------
## 4. Optional: supplementary scatter plot
## -------------------------------------------------------------------

library(ggplot2)

ggplot(cri_width_by_country, aes(x = n_isolates, y = median_cri_width, label = country)) +
  geom_point(size = 2.5, color = "#008080") +
  geom_text(vjust = -1, size = 3) +
  scale_x_log10() +
  labs(
    x = "Total isolates (log scale)",
    y = "Median 95% CrI width",
    title = "Posterior uncertainty vs sample size, by country"
  ) +
  theme_minimal(base_size = 10)
