data {
  int<lower=1> N;            // Number of observations
  int<lower=1> I;         // Total number of unique IDs
  array[N] int<lower=1, upper=I> id_a; // First ID per observation
  array[N] int<lower=1, upper=I> id_b; // Second ID per observation
  array[N] int<lower=1, upper=I> id_c; // Third ID per observation
  array[N] int<lower=1, upper=I> id_d; // Fourth ID per observation
  array[N] int<lower=1> tau;       // Observed data
}

parameters {
  vector<lower=0, upper=1>[I] eta; // eta associated with each ID
}

model {
  for (n in 1:N) {
    real eta_g = eta[id_a[n]] * eta[id_b[n]] * eta[id_c[n]] * eta[id_d[n]];
    target += (tau[n] - 1) * log(eta_g) + log1m(eta_g); // Geometric distribution
  }
}
