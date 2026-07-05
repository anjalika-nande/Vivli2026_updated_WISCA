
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
  to_vector(beta) ~ normal(0, 1);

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
    theta_out[g] = theta[g]\';
    y_rep[g] = multinomial_rng(theta[g], sum(y[g]));
  }
}

