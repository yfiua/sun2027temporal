library(dplyr)
library(rstan)
library(readr)
library(bridgesampling)

# read params from command line
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript edges-model-comparison-conferences-null.R <input_file>")
}

input_file <- args[1]
n_iter <- 1000

# options for rstan
rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# read stan models
stan_model_pl <- stan_model("edges-powerlaw.stan", model_name = "powerlaw")
stan_model_hierarchical_pl_groupwise <- stan_model("edges-hierarchical-powerlaw-groupwise.stan", model_name = "hierarchical-powerlaw-groupwise")

# read data
df <- read_csv(input_file)

# filter; decide group_id by genders
df <- df %>%
  filter((gender_i %in% c(1, 2)) & (gender_j %in% c(1, 2))) %>%
  mutate(group_id = case_when(
    gender_i == 1 & gender_j == 1 ~ 1,
    gender_i == 2 & gender_j == 2 ~ 2,
    gender_i != gender_j          ~ 3
  )) 

# prepare data for Stan
stan_data <- list(
  N = nrow(df),
  tau = df$tau
)

# fit the power-law model
fit_pl <- sampling(
  stan_model_pl,
  data = stan_data,
  iter = 2000,
  chains = 4,
  seed = 123,
  refresh = 0
)

# bridge sampler
bs_pl <- bridge_sampler(fit_pl, silent = TRUE)

# null distribution of Bayes factors
for (iter in 1:n_iter) {
  # permute group assignment
  df <- df %>% mutate(group_id = sample(group_id))
  
  # prepare data for Stan
  stan_data_groupwise <- list(
                              N = nrow(df),
                              I = 3,            # 3 kinds of groups
                              id_group = df$group_id,
                              tau = df$tau
  )
  
  fit_hierarchical_pl_groupwise <- sampling(
    stan_model_hierarchical_pl_groupwise,
    data = stan_data_groupwise,
    iter = 2000,
    chains = 4,
    seed = 123,
    refresh = 0
  )
  
  # bridge sampler
  bs_hierarchical_pl_groupwise <- bridge_sampler(fit_hierarchical_pl_groupwise, silent = TRUE)
  
  # compute Bayes factors
  bf_pl_hierarchical_pl_groupwise <- bayes_factor(bs_pl, bs_hierarchical_pl_groupwise)
  
  # print Bayes factors
  sprintf("Bayes factor (power-law vs hierarchical power-law groupwise): %.4f", bf_pl_hierarchical_pl_groupwise$bf)
  
  cat(bf_pl_hierarchical_pl_groupwise$bf, sep = ', ')
  cat('\n')
}
