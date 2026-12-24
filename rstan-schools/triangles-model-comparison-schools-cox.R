library(dplyr)
library(readr)
library(baymedr)

# read params from command line
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript triangles-model-comparison-conferences-cox.R <input_file>")
}

input_file <- args[1]

# read data
df <- read_csv(input_file)

# filter; decide group_id by genders
df <- df %>%
  filter((gender_i %in% c(1, 2)) & (gender_j %in% c(1, 2)) & (gender_k %in% c(1, 2))) %>%
  mutate(group_id = gender_i + gender_j + gender_k - 2)

# prepare data for baymedr
df_surv <- df %>%
  transmute(
    time = tau,       # survival times
    event = 1,        # all observed (no censoring)
    group = group_id
  )

# 0: 2M-1F, 1: 3M
df_surv_1 <- df_surv %>%
  filter(group %in% c(1, 2)) %>%
  mutate(group = 2 - group)

# 0: 2F-1M, 1: 3F
df_surv_2 <- df_surv %>%
  filter(group %in% c(3, 4)) %>%
  mutate(group = group - 3)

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

cat(c(get_bf(coxph_model_1_twosided),
      get_bf(coxph_model_1_high),
      get_bf(coxph_model_1_low),
      get_bf(coxph_model_2_twosided),
      get_bf(coxph_model_2_high),
      get_bf(coxph_model_2_low)),
    sep = "\n")
