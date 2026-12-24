library(dplyr)
library(rstan)
library(readr)
library(bridgesampling)

# read params from command line
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript tetrahedra-ppc-conferences.R <input_file> <output_file> <n_thres> (optional: <n_thres> defaults to 0)")
}

input_file <- args[1]
output_file <- args[2]
n_thres <- ifelse(length(args) >= 3, as.numeric(args[3]), 0)

# options for rstan
rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# params
n_ppc <- 2000

# read data
df <- read_csv(input_file)

# filter
df <- df %>% add_count(group_id, name = 'n') %>% filter(n >= n_thres)

# create unique IDs for groups
all_group_ids <- unique(df$group_id)
df <- df %>% mutate(group_id = match(group_id, all_group_ids))

# create unique IDs for individuals
all_ids <- unique(c(df$i, df$j, df$k, df$l))
df <- df %>%
  mutate(
    i = match(i, all_ids),
    j = match(j, all_ids),
    k = match(k, all_ids),
    l = match(l, all_ids)
  ) %>%
  rowwise() %>%       # ensure i < j < k < l
  mutate(sorted = list(sort(c(i, j, k, l)))) %>%
  mutate(i = sorted[1], j = sorted[2], k = sorted[3], l = sorted[4]) %>%
  select(-sorted) %>%
  ungroup()

group_assignment <- df %>%
  group_by(group_id) %>%
  slice(1) %>%        # take the first row in each group
  ungroup() %>%
  select(group_id, i, j, k, l)

# prepare data for Stan
stan_data <- list(
  N = nrow(df),
  I = max(df$l),         # total unique IDs
  G = max(df$group_id),  # total unique group IDs
  id_a = df$i,
  id_b = df$j,
  id_c = df$k,
  id_d = df$l,
  id_group = df$group_id,
  tau = df$tau,
  # group assignments (group_id, i, j, k, l)
  id_a_assignment = group_assignment$i,
  id_b_assignment = group_assignment$j,
  id_c_assignment = group_assignment$k,
  id_d_assignment = group_assignment$l
)

stan_data_groupwise <- list(
  N = nrow(df),
  I = max(df$group_id), # total unique group IDs
  id_group = df$group_id,
  tau = df$tau
)

# read stan model
stan_model_hierarchical_pl <- stan_model("tetrahedra-hierarchical-powerlaw.stan", model_name = "hierarchical-powerlaw")
stan_model_hierarchical_pl_groupwise <- stan_model("hierarchical-powerlaw-groupwise.stan", model_name = "hierarchical-powerlaw-groupwise")
stan_model_hierarchical_exp_groupwise <- stan_model("hierarchical-exponential-groupwise.stan", model_name = "hierarchical-exponential-groupwise")
stan_model_hierarchical_pl_groupwise_cutoff <- stan_model("hierarchical-powerlaw-groupwise-cutoff.stan", model_name = "hierarchical-pl-groupwise-cutoff")

# fit the models
fit_hierarchical_pl <- sampling(
  stan_model_hierarchical_pl,
  data = stan_data,
  iter = 2000,
  chains = 4,
  seed = 123
)

fit_hierarchical_pl_groupwise <- sampling(
  stan_model_hierarchical_pl_groupwise,
  data = stan_data_groupwise,
  iter = 2000,
  chains = 4,
  seed = 123
)

fit_hierarchical_exp_groupwise <- sampling(
  stan_model_hierarchical_exp_groupwise,
  data = stan_data_groupwise,
  iter = 2000,
  chains = 4,
  seed = 123
)

fit_hierarchical_pl_groupwise_cutoff <- sampling(
  stan_model_hierarchical_pl_groupwise_cutoff,
  data = stan_data_groupwise,
  iter = 12000,
  chains = 4,
  seed = 123
)

# bridgesampling
bs_hierarchical_pl <- bridge_sampler(fit_hierarchical_pl, repetitions = 30, method = 'warp3', cores = 4)
bs_hierarchical_pl_groupwise <- bridge_sampler(fit_hierarchical_pl_groupwise, repetitions = 30, method = 'warp3', cores = 4)
bs_hierarchical_exp_groupwise <- bridge_sampler(fit_hierarchical_exp_groupwise, repetitions = 30, method = 'warp3', cores = 4)
bs_hierarchical_pl_groupwise_cutoff  <- bridge_sampler(fit_hierarchical_pl_groupwise_cutoff, repetitions = 30, method = 'warp3', cores = 4)

# ppc
tau_rep_hierarchical_pl <- extract(
  fit_hierarchical_pl,
  pars = 'tau_rep'
)$tau_rep[1:n_ppc, ]

# ppc
tau_rep_hierarchical_pl_groupwise <- extract(
  fit_hierarchical_pl_groupwise,
  pars = 'tau_rep'
)$tau_rep[1:n_ppc, ]

# ppc
tau_rep_hierarchical_exp_groupwise <- extract(
  fit_hierarchical_exp_groupwise,
  pars = 'tau_rep'
)$tau_rep[1:n_ppc, ]

# ppc
tau_rep_hierarchical_pl_groupwise_cutoff <- extract(
  fit_hierarchical_pl_groupwise_cutoff,
  pars = 'tau_rep'
)$tau_rep[1:n_ppc, ]

# save data
save(
  bs_hierarchical_pl,
  bs_hierarchical_pl_groupwise,
  bs_hierarchical_exp_groupwise,
  bs_hierarchical_pl_groupwise_cutoff,
  tau_rep_hierarchical_pl,
  tau_rep_hierarchical_pl_groupwise,
  tau_rep_hierarchical_exp_groupwise,
  tau_rep_hierarchical_pl_groupwise_cutoff,
  df,
  file = output_file,
  compress = "xz"
)
