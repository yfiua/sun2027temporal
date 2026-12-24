library(dplyr)
library(readr)

source('../utils/beta-interval.R')

options(width = 200)

# read params from command line
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: Rscript tetrahedra-beta-interval.R <input_file>")
}

input_file <- args[1]

# read data
df <- read_csv(input_file)

# filter; decide group_id by genders
df <- df %>%
  filter((gender_i %in% c(1, 2)) & (gender_j %in% c(1, 2)) & (gender_k %in% c(1, 2)) & (gender_l %in% c(1, 2))) %>%
  mutate(group_id = gender_i + gender_j + gender_k + gender_l - 3)

# prepare data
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

# run
cat("===== N and beta interval ====== 0: 3M-1F, 1: 4M =====\n")
cat(get_beta_interval(df_surv_1))

cat("\n===== N and beta interval ====== 0: 2M-2F, 1: 3M-1F =====\n")
cat(get_beta_interval(df_surv_2))

cat("\n===== N and beta interval ====== 0: 2F-2M, 1: 3F-1M =====\n")
cat(get_beta_interval(df_surv_3))

cat("\n===== N and beta interval ====== 0: 3F-1M, 1: 4F =====\n")
# error handling for specific datasets
if (length(unique(df_surv_4$group)) == 1) cat('N/A') else cat(get_beta_interval(df_surv_4))

cat("\n")