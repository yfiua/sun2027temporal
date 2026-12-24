data {
  int<lower=1> N;           // number of observations
  array[N] int<lower=1> y;  // observations
}

transformed data {
  int K = 1000;
  vector[K] logk;
  for (k in 1:K)
    logk[k] = log(k);
}

parameters {
  real<lower=0> alpha;   // power-law exponent
  real<lower=0> lambda;  // exponential cutoff
}

transformed parameters {
  // estimate the log normalizing constant z
  vector[K] log_prob;

  for (k in 1:K) {
    log_prob[k] =
      -alpha * logk[k]
      -lambda * k;
  }

  real log_z = log_sum_exp(log_prob);
}

model {
  // target
  target += -alpha * sum(log(to_vector(y))) - N * log_z - lambda * sum(y);
}
