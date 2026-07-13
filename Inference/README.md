# Inference pipeline
This folder contains all the inference and downstream analysis input and output files arranged in country specific folders. The scripts used for inference are in the 'Code' folder and the main pipeline is as follows:

## Workflow for example country India

```text
India_pathogen_freq_model.R (Infer pathogen frequencies)
│
├── Input: India_2023_modelling_data.RDS
│   └── Modelling data saved in the data processing pipeline
│
├── Rare pathogens are grouped based on the gram stains
│
├── Fit to hierarchical multinomial model for pathogen frequencies
│   └── STAN model: pathogen_freq_multinomial_groups.stan
│
├── Diagnostic checks and visualisations
│
└── Main output (save fit model): India_fitted_path_freq_model.rds

India_antibiotic_sus_model.R (Infer per pathogen antibiotic susceptibilities)
│
├── Inputs: India_2023_modelling_data.RDS, India_fitted_path_freq_model.rds
│
├── Rare pathogens are grouped based on the gram stains
│
├── Fit to pathogen specific multivariate probit model for antibiotic susceptibilities
│   └── STAN model: multivariate_probit_abx_sus.stan
│
├── Diagnostic checks and visualisations
│
├── Compute marginal susceptibility combining across pathogens + visualisations
│
└── Main output: India_marginal_susceptibility_posterior.rds

India_validate_2024.R (Validate fit on 2024 data)
│
├── Inputs: India_2024_modelling_data.RDS, India_marginal_susceptibility_posterior.rds
│
├── Calculate antibiotic susceptibility observed in 2024 along with credible intervals
│
├── Posterior predictive checks per antibiotic x group combination to compare predicted vs observed results
│
├── Calibration summary
│
├── Box and whisker plot for visual comparison
│
└── Main output: India_pred_vs_obs_2024.pdf

India_non_inferiority_analysis.R (Identify non-inferior antibiotics compared to a reference)
│
├── Input: India_marginal_susceptibility_posterior.rds
│
├── Set reference antibiotic and non-inferiority margin
│
├── Compute matched-draw differences per comparator x group
│
├── Visualisation of results
│
└── Main output: India_NI_whisker.pdf