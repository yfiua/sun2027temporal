library(dplyr)
library(readr)

source('../utils/beta-interval.R')

options(width = 200)

# read params from command line
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript triangles-beta-interval.R <input_file>")
}

input_file <- args[1]

# read data
df <- read_csv(input_file)

# filter; decide group_id by genders
df <- df %>%
  filter((gender_i %in% c(1, 2)) & (gender_j %in% c(1, 2)) & (gender_k %in% c(1, 2))) %>%
  mutate(group_id = gender_i + gender_j + gender_k - 2)

# prepare data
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

# run
cat("===== N and beta interval ====== 0: 2M-1F, 1: 3M =====\n")
cat(get_beta_interval(df_surv_1))

cat("\n===== N and beta interval ====== 0: 2F-1M, 1: 3F =====\n")
cat(get_beta_interval(df_surv_2))

cat("\n")