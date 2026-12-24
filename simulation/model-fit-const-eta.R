library(rstan)
library(readr)

# options for rstan
rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# read data
synthetic_data <- read_csv("sim-const-eta/sim-d-1.csv")
synthetic_data <- synthetic_data[synthetic_data$eta == 0, ]  # filter

stan_data <- list(N = nrow(synthetic_data),
                  y = synthetic_data$tau,
                  k_min = 1,
                  k_max = max(synthetic_data$tau))

# read stan model
stan_model_pl_cutoff <- stan_model("discrete-powerlaw-cutoff.stan")

# fit the model
fit_pl_cutoff <- sampling(
  stan_model_pl_cutoff,
  data = stan_data,
  iter = 2000,
  chains = 4,
  seed = 123
)

# power-law with exponential cutoff model:
#                      mean se_mean   sd       2.5%        25%        50%        75%      97.5% n_eff Rhat
# alpha                0.07    0.00 0.01       0.05       0.06       0.07       0.07       0.09   655 1.01
# lambda               1.17    0.00 0.01       1.16       1.17       1.17       1.18       1.18   646 1.01
