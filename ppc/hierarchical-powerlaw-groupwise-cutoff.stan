data {
  int<lower=1> N;
  int<lower=1> I;
  array[N] int<lower=1, upper=I> id_group;
  array[N] int<lower=1> tau;
}

transformed data {
  int K = 300;
  vector[K] logk;

  for (k in 1:K)
    logk[k] = log(k);
}

parameters {
  // Group-specific power-law exponents
  vector<lower=0, upper=5>[I] alpha;

  // Common exponential cutoff
  real<lower=0> lambda;
}

transformed parameters {
  // Group-specific log normalizing constants
  vector[I] log_z;

  for (i in 1:I) {
    vector[K] log_prob;

    for (k in 1:K) {
      log_prob[k] =
        -alpha[i] * logk[k]
        -lambda * k;
    }

    log_z[i] = log_sum_exp(log_prob);
  }
}

model {
  // Priors
  lambda ~ exponential(1);

  // Likelihood
  for (n in 1:N) {
    target +=
      -alpha[id_group[n]] * log(tau[n])
      -lambda * tau[n]
      -log_z[id_group[n]];
  }
}

generated quantities {
  array[N] int<lower=1, upper=K> tau_rep;

  for (n in 1:N) {
    vector[K] log_prob;

    for (k in 1:K) {
      log_prob[k] =
        -alpha[id_group[n]] * logk[k]
        -lambda * k;
    }

    tau_rep[n] = categorical_logit_rng(log_prob);
  }
}
