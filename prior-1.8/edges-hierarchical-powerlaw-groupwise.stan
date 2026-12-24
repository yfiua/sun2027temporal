data {
  int<lower=1> N;         // Number of observations
  int<lower=1> I;         // Total number of unique group IDs
  array[N] int<lower=1, upper=I> id_group; // ID of the group for each observation
  array[N] int<lower=1> tau;       // Observed data
}

transformed data {
  // log(1), log(2), ..., log(K)
  int K = 1000;
  vector[K] logk;
  for (k in 1:K) logk[k] = log(k);
}

parameters {
  vector<lower=1>[I] alpha; // alpha associated with each id_group
}

transformed parameters {
  // estimate the log zeta functions for each group
  vector[I] log_z;

  for (i in 1:I) {
    // Store the log zeta function approximation
    log_z[i] = log_sum_exp(-alpha[i] * logk);
  }
}

model {
  // Priors
  // normal dist for alpha
  alpha ~ normal(1.8, 1);

  for (n in 1:N) {
    target += -alpha[id_group[n]] * log(tau[n]) - log_z[id_group[n]];       // power law
  }
}
