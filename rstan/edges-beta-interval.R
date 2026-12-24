library(dplyr)
library(readr)

source('../utils/beta-interval.R')

options(width = 200)

# read params from command line
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript edges-beta-interval.R <input_file>")
}

input_file <- args[1]

# read data
df <- read_csv(input_file)

# filter; decide group_id by genders
df <- df %>%
  filter((gender_i %in% c(1, 2)) & (gender_j %in% c(1, 2))) %>%
  mutate(group_id = gender_i + gender_j - 1)

# prepare data
df_surv <- df %>%
  transmute(
    time = tau,       # survival times
    event = 1,        # all observed (no censoring)
    group = group_id
  )

# 0: 1M-1F, 1: 2M
df_surv_1 <- df_surv %>%
  filter(group %in% c(1, 2)) %>%
  mutate(group = 2 - group)

# 0: 1F-1M, 1: 2F
df_surv_2 <- df_surv %>%
  filter(group %in% c(2, 3)) %>%
  mutate(group = group - 2)

# run
cat("===== N and beta interval ====== 0: 1M-1F, 1: 2M =====\n")
cat(get_beta_interval(df_surv_1))

cat("\n===== N and beta interval ====== 0: 1F-1M, 1: 2F =====\n")
cat(get_beta_interval(df_surv_2))

cat("\n")