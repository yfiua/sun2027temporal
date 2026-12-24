library(dplyr)
library(readr)
library(baymedr)

# read params from command line
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript edges-model-comparison-conferences-homophily.R <input_file>")
}

input_file <- args[1]

# read data
df <- read_csv(input_file)

# filter; decide group_id by genders
df <- df %>%
  filter((gender_i %in% c(1, 2)) & (gender_j %in% c(1, 2)) & (gender_k %in% c(1, 2)) & (gender_l %in% c(1, 2))) %>%
  mutate(group_id = gender_i + gender_j + gender_k + gender_l - 3)

# prepare data for baymedr
df_surv <- df %>%
  transmute(
    time = tau,       # survival times
    event = 1,        # all observed (no censoring)
    group = group_id
  )

# 0: 3M-1F, 1: 4M
df_surv_1 <- df_surv %>%
  filter(group %in% c(1, 2)) %>%
  mutate(group = 2 - group)

# 0: 2M-2F, 1: 3M-1F
df_surv_2 <- df_surv %>%
  filter(group %in% c(2, 3)) %>%
  mutate(group = 3 - group)

# 0: 2F-2M, 1: 3F-1M
df_surv_3 <- df_surv %>%
  filter(group %in% c(3, 4)) %>%
  mutate(group = group - 3)

# 0: 3F-1M, 1: 4F
df_surv_4 <- df_surv %>%
  filter(group %in% c(4, 5)) %>%
  mutate(group = group - 4)

# coxph models
coxph_model_1_twosided <- coxph_bf(
  df_surv_1,
  null_value = 0,
  alternative = "two.sided",
  prior_mean = 0,
  prior_sd = 1
)

coxph_model_1_high <- coxph_bf(
  df_surv_1,
  null_value = 0,
  alternative = "one.sided",
  direction = "high",
  prior_mean = 0,
  prior_sd = 1
)

coxph_model_1_low <- coxph_bf(
  df_surv_1,
  null_value = 0,
  alternative = "one.sided",
  direction = "low",
  prior_mean = 0,
  prior_sd = 1
)

coxph_model_2_twosided <- coxph_bf(
  df_surv_2,
  null_value = 0,
  alternative = "two.sided",
  prior_mean = 0,
  prior_sd = 1
)

coxph_model_2_high <- coxph_bf(
  df_surv_2,
  null_value = 0,
  alternative = "one.sided",
  direction = "high",
  prior_mean = 0,
  prior_sd = 1
)

coxph_model_2_low <- coxph_bf(
  df_surv_2,
  null_value = 0,
  alternative = "one.sided",
  direction = "low",
  prior_mean = 0,
  prior_sd = 1
)

coxph_model_3_twosided <- coxph_bf(
  df_surv_3,
  null_value = 0,
  alternative = "two.sided",
  prior_mean = 0,
  prior_sd = 1
)

coxph_model_3_high <- coxph_bf(
  df_surv_3,
  null_value = 0,
  alternative = "one.sided",
  direction = "high",
  prior_mean = 0,
  prior_sd = 1
)

coxph_model_3_low <- coxph_bf(
  df_surv_3,
  null_value = 0,
  alternative = "one.sided",
  direction = "low",
  prior_mean = 0,
  prior_sd = 1
)

coxph_model_4_twosided <- coxph_bf(
  df_surv_4,
  null_value = 0,
  alternative = "two.sided",
  prior_mean = 0,
  prior_sd = 1
)

coxph_model_4_high <- coxph_bf(
  df_surv_4,
  null_value = 0,
  alternative = "one.sided",
  direction = "high",
  prior_mean = 0,
  prior_sd = 1
)

coxph_model_4_low <- coxph_bf(
  df_surv_4,
  null_value = 0,
  alternative = "one.sided",
  direction = "low",
  prior_mean = 0,
  prior_sd = 1
)

cat(c(get_bf(coxph_model_1_twosided),
      get_bf(coxph_model_1_high),
      get_bf(coxph_model_1_low),
      get_bf(coxph_model_2_twosided),
      get_bf(coxph_model_2_high),
      get_bf(coxph_model_2_low),
      get_bf(coxph_model_3_twosided),
      get_bf(coxph_model_3_high),
      get_bf(coxph_model_3_low),
      get_bf(coxph_model_4_twosided),
      get_bf(coxph_model_4_high),
      get_bf(coxph_model_4_low)),
    sep = "\n")
