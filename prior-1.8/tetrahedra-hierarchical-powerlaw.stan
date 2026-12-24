data {
  int<lower=1> N;            // Number of observations
  int<lower=1> I;         // Total number of unique IDs
  int<lower=1> G;         // Total number of unique group IDs
  // must assume that id_a < id_b < id_c < id_d
  array[N] int<lower=1, upper=I> id_a; // First ID per observation
  array[N] int<lower=1, upper=I> id_b; // Second ID per observation
  array[N] int<lower=1, upper=I> id_c; // Third ID per observation
  array[N] int<lower=1, upper=I> id_d; // Fourth ID per observation
  array[N] int<lower=1, upper=G> id_group; // ID of the group (id_a, id_b, id_c, id_d)
  array[N] int<lower=1> tau;       // Observed data
  //# group assignments (group_id, i, j, k)
  array[G] int<lower=1, upper=I> id_a_assignment;
  array[G] int<lower=1, upper=I> id_b_assignment;
  array[G] int<lower=1, upper=I> id_c_assignment;
  array[G] int<lower=1, upper=I> id_d_assignment;
}

transformed data {
  // log(1), log(2), ..., log(K)
  int K = 1000;
  vector[K] logk;
  for (k in 1:K) logk[k] = log(k);
}

parameters {
  vector<lower=1.0/4>[I] alpha_i; // alpha_i associated with each ID
}

transformed parameters {
  // estimate the log zeta function
  vector[G] log_z;
  vector<lower=1>[G] alpha_g;

  for (i in 1:G) {
    alpha_g[i] = alpha_i[id_a_assignment[i]] + alpha_i[id_b_assignment[i]] + alpha_i[id_c_assignment[i]] + alpha_i[id_d_assignment[i]];

    // Store the log zeta function approximation
    log_z[i] = log_sum_exp(-alpha_g[i] * logk);
  }
}

model {
  // Priors
  // normal dist for alpha_g
  alpha_g ~ normal(1.8, 1.0);

  for (n in 1:N) {
    target += -alpha_g[id_group[n]] * log(tau[n]) - log_z[id_group[n]];       // power law
  }
}
