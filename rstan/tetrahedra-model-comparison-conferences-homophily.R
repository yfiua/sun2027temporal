library(dplyr)
library(rstan)
library(readr)
library(bridgesampling)

# read params from command line
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript tetrahedra-model-comparison-conferences-homophily.R <input_file>")
}

input_file <- args[1]

# options for rstan
rstan_options(auto_write = TRUE)
options(mc.cores = 4)

# read stan models
stan_model_pl <- stan_model("tetrahedra-powerlaw.stan", model_name = "powerlaw")
stan_model_hierarchical_pl_groupwise <- stan_model("tetrahedra-hierarchical-powerlaw-groupwise.stan", model_name = "hierarchical-powerlaw-groupwise")

# read data
df <- read_csv(input_file)

# filter; decide group_id by genders
df <- df %>%
  filter((gender_i %in% c(1, 2)) & (gender_j %in% c(1, 2)) & (gender_k %in% c(1, 2)) & (gender_l %in% c(1, 2))) %>%
  mutate(group_id = gender_i + gender_j + gender_k + gender_l - 3)

# prepare data for Stan
stan_data <- list(
  N = nrow(df),
  tau = df$tau
)

stan_data_groupwise <- list(
  N = nrow(df),
  # number of groups (strictly speaking not correct if some groups are missing, but doesn't matter here)
  I = max(df$group_id),
  id_group = df$group_id,
  tau = df$tau
)

# fit models
fit_pl <- sampling(
  stan_model_pl,
  data = stan_data,
  iter = 2000,
  chains = 4,
  seed = 123,
  refresh = 0
)

fit_hierarchical_pl_groupwise <- sampling(
  stan_model_hierarchical_pl_groupwise,
  data = stan_data_groupwise,
  iter = 2000,
  chains = 4,
  seed = 123,
  refresh = 0
)

# bridge samplers
set.seed(456) # for reproducibility

bs_pl <- bridge_sampler(fit_pl, silent = TRUE)
bs_hierarchical_pl_groupwise <- bridge_sampler(fit_hierarchical_pl_groupwise, silent = TRUE)

# compute Bayes factor
bf_pl_hierarchical_pl_groupwise <- bayes_factor(bs_pl, bs_hierarchical_pl_groupwise)

# save results
# --- global ---
global_alpha <- summary(fit_pl, pars = "alpha")$summary
global_df <- as.data.frame(global_alpha)
global_df$group_id <- 0
global_df$count <- count(df)$n
global_df$avg_tau <- mean(df$tau)
global_df$logml <- bs_pl$logml

# --- groupwise ---
alpha_summary <- summary(fit_hierarchical_pl_groupwise, pars = "alpha")$summary
alpha_df <- as.data.frame(alpha_summary)
alpha_df$group_id <- 1:nrow(alpha_df)
alpha_df$logml <- bs_hierarchical_pl_groupwise$logml

# add group stats (count, avg_tau)
df_summary <- df %>%
  group_by(group_id) %>%
  summarise(count = n(), avg_tau = mean(tau)) %>%
  as.data.frame()

alpha_df <- merge(alpha_df, df_summary, by = "group_id")

# --- reorder columns to match ---
global_df <- global_df[, c("group_id", "count", "avg_tau",
                           "mean", "se_mean", "sd",
                           "2.5%", "25%", "50%", "75%", "97.5%",
                           "n_eff", "Rhat", "logml")]

alpha_df  <- alpha_df[,  c("group_id", "count", "avg_tau",
                           "mean", "se_mean", "sd",
                           "2.5%", "25%", "50%", "75%", "97.5%",
                           "n_eff", "Rhat", "logml")]

# --- combine ---
res <- rbind(global_df, alpha_df)

# print as csv
write.csv(res, stdout(), row.names = FALSE)
