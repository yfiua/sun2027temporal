data {
  int<lower=1> N;         // Number of observations
  int<lower=1> I;         // Total number of unique group IDs
  array[N] int<lower=1, upper=I> id_group; // ID of the group (id_a, id_b), commutative
  array[N] int<lower=1> tau;       // Observed data
}

parameters {
  vector<lower=0>[I] y; // eta = exp(-y) associated with each group
  real<lower=0> mu;     // mean of shape parameter in gamma dist
}

model {
  for (n in 1:N) {
    // Geometric distribution; numerically stable version of the following target
    target += (tau[n] - 1) * (-y[id_group[n]]) + log1m_exp(-y[id_group[n]]);
    //target += (tau[n] - 1) * log(eta[id_group[n]]) + log1m(eta[id_group[n]]);
  }

  y ~ gamma(mu, 1);
  mu ~ normal(0.8, 1);
}
