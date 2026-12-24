data {
  int<lower=1> N;            // Number of observations
  int<lower=1> I;         // Total number of unique IDs
  int<lower=1> G;         // Total number of unique group IDs
  // must assume that id_a < id_b < id_c < id_d
  array[N] int<lower=1, upper=I> id_a; // First ID per observation
  array[N] int<lower=1, upper=I> id_b; // Second ID per observation
  array[N] int<lower=1, upper=I> id_c; // Third ID per observation
  array[N] int<lower=1, upper=I> id_d; // Fourth ID per observation
  array[N] int<lower=1, upper=G> id_group; // ID of the group (id_a, id_b, id_c, id_d), with id_a < id_b < id_c < id_d
  array[N] int<lower=1> tau;       // Observed data
  //# group assignments (group_id, i, j, k, l)
  array[G] int<lower=1, upper=I> id_a_assignment;
  array[G] int<lower=1, upper=I> id_b_assignment;
  array[G] int<lower=1, upper=I> id_c_assignment;
  array[G] int<lower=1, upper=I> id_d_assignment;
}

parameters {
  vector<lower=0>[I] energy; // eta = exp(-energy) associated with each ID
  real<lower=0> mu;
}

transformed parameters {
  // sum of energies
  vector[G] sum_energy;

  for (i in 1:G) {
    sum_energy[i] = energy[id_a_assignment[i]] + energy[id_b_assignment[i]] + energy[id_c_assignment[i]] + energy[id_d_assignment[i]]; // sum_energy for each group
  }
}

model {
  for (n in 1:N) {
    target += (tau[n] - 1) * (-sum_energy[id_group[n]]) + log1m_exp(-sum_energy[id_group[n]]); // Geometric distribution
  }

  sum_energy ~ gamma(mu, 1);
  mu ~ normal(0.8, 1.0);
}
