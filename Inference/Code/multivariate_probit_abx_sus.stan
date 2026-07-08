// Multivariate probit model for pathogen susceptibility, allowing for
// missing (untested) isolate x antibiotic combinations.
//
// Coding convention: Y = 1 is susceptible, Y = 0 is resistant (I/R).
// Phi(Z[n,d]) is therefore the probability of susceptibility, and
// pred_prob / y_rep below are on the susceptibility scale, not resistance.
// Omega (the latent correlation matrix) is unaffected by this convention -
// flipping the coding direction uniformly across all D outcomes leaves
// their pairwise correlations unchanged.
//
// Differences from the original model:
//   - Y is still passed as an NxD int array, but only as a container;
//     cells corresponding to untested combinations hold a placeholder
//     (e.g. 0) and are never used.
//   - N_obs / n_idx / d_idx / y_obs describe exactly which (isolate,
//     antibiotic) pairs were actually tested. The likelihood, log_lik,
//     and posterior predictive draws are computed only over these.
//   - Z (the latent score) is still computed densely for all N x D,
//     since it only depends on X, not on which cells of Y were tested.

data {
  int N, P, D;
  matrix[N, P] X;
  array[N, D] int<lower=0, upper=1> Y;          // placeholder-filled, unused directly
  int<lower=0> N_obs;                            // number of observed (tested) pairs
  array[N_obs] int<lower=1, upper=N> n_idx;      // isolate index for each observed pair
  array[N_obs] int<lower=1, upper=D> d_idx;      // antibiotic index for each observed pair
  array[N_obs] int<lower=0, upper=1> y_obs;      // outcome for each observed pair
}

parameters {
  vector[D] alpha;
  matrix[P, D] beta;
  cholesky_factor_corr[D] L;
  matrix[N, D] Z_raw;
}

transformed parameters {
  matrix[N, D] Z;
  for (n in 1:N) {
    Z[n] = alpha' + X[n] * beta + Z_raw[n] * L';
  }
}

model {
  // Priors
  alpha ~ normal(0, 1);
  to_vector(beta) ~ normal(0, 1);
  L ~ lkj_corr_cholesky(2);
  to_vector(Z_raw) ~ normal(0, 1);

  // Likelihood - only over observed (tested) pairs
  for (i in 1:N_obs) {
    y_obs[i] ~ bernoulli(Phi(Z[n_idx[i], d_idx[i]]));
  }
}

generated quantities {
  array[N_obs] int y_rep;
  vector[N_obs] log_lik;
  vector[N_obs] pred_prob;
  corr_matrix[D] Omega;

  Omega = multiply_lower_tri_self_transpose(L);

  for (i in 1:N_obs) {
    real p = Phi(Z[n_idx[i], d_idx[i]]);
    y_rep[i]     = bernoulli_rng(p);
    log_lik[i]   = bernoulli_lpmf(y_obs[i] | p);
    pred_prob[i] = p;
  }
}
