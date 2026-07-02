data {
  int<lower=1> G;                 // number of patient groups
  int<lower=2> K;                 // number of pathogen species
  int<lower=1> D;                 // number of covariates including intercept
  array[G, K] int<lower=0> y;     // pathogen counts: group x pathogen
  matrix[G, D] X;                 // design matrix
}

parameters {
  matrix[D, K - 1] beta;          // fixed effects for non-reference pathogens

  matrix[G, K - 1] z_u;           // standardized group-level random effects
  real<lower=0> sigma_u;          // SD of group-level random effects
}

transformed parameters {
  matrix[G, K - 1] u;             // group-level random effects
  array[G] simplex[K] theta;      // pathogen probabilities by group

  u = sigma_u * z_u;

  for (g in 1:G) {
    vector[K] eta;

    for (k in 1:(K - 1)) {
      eta[k] = dot_product(X[g], beta[, k]) + u[g, k];
    }

    // Reference pathogen
    eta[K] = 0;

    theta[g] = softmax(eta);
  }
}

model {
  // Priors for fixed effects
  to_vector(beta) ~ normal(0, 2);

  // Priors for group-level random effects
  to_vector(z_u) ~ normal(0, 1);
  sigma_u ~ normal(0, 1);

  // Multinomial likelihood
  for (g in 1:G) {
    y[g] ~ multinomial(theta[g]);
  }
}

generated quantities {
  array[G, K] int y_rep;
  matrix[G, K] theta_out;

  for (g in 1:G) {
    theta_out[g] = theta[g]';
    y_rep[g] = multinomial_rng(theta[g], sum(y[g]));
  }
}
