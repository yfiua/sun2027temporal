data {
  int<lower=1> N;            // Number of observations
  int<lower=1> I;         // Total number of unique group IDs
  array[N] int<lower=1, upper=I> id_group; // ID of the group (id_a, id_b), commutative
  array[N] int<lower=1> tau;       // Observed data
}

parameters {
  vector<lower=0, upper=1>[I] eta; // eta associated with each ID
}

model {
  for (n in 1:N) {
    real eta_g = eta[id_group[n]];   // eta for the group
    target += (tau[n] - 1) * log(eta_g) + log1m(eta_g); // Geometric distribution
  }
}

generated quantities {
  array[N] int<lower=1> tau_rep;

  for (n in 1:N) {
    real u = uniform_rng(0, 1);

    tau_rep[n] = 1 + to_int(floor(
        log(u) / log(eta[id_group[n]])
      ));
  }
}
