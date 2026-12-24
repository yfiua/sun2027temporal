library(dplyr)
library(readr)

# read params from command line
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1) {
  stop("Usage: triangles-ph-test.R <input_file>")
}

input_file <- args[1]

# read data
df <- read_csv(input_file)

# filter; decide group_id by genders
df <- df %>%
  filter((gender_i %in% c(1, 2)) & (gender_j %in% c(1, 2)) & (gender_k %in% c(1, 2))) %>%
  mutate(group_id = gender_i + gender_j + gender_k - 2)

# prepare data for ph test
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

# PH test
cat("===== Proportional hazards test ====== 0: 2M-1F, 1: 3M =====\n")
df_pp <- df_surv_1 %>%
  mutate(id = row_number()) %>%
  rowwise() %>%
  do(data.frame(
    id = .$id,
    time = seq_len(.$time),
    event = as.integer(seq_len(.$time) == .$time),
    group = .$group
  )) %>%
  ungroup()

fit_nonPH <- glm(
  event ~ group * factor(time),
  family = binomial(link = "cloglog"),
  data = df_pp
)

drop1(fit_nonPH, test = "Chisq")

# test df_surv_2
cat("\n===== Proportional hazards test ====== 0: 2F-1M, 1: 3F =====\n")
df_pp <- df_surv_2 %>%
  mutate(id = row_number()) %>%
  rowwise() %>%
  do(data.frame(
    id = .$id,
    time = seq_len(.$time),
    event = as.integer(seq_len(.$time) == .$time),
    group = .$group
  )) %>%
  ungroup()

fit_nonPH <- glm(
  event ~ group * factor(time),
  family = binomial(link = "cloglog"),
  data = df_pp
)

drop1(fit_nonPH, test = "Chisq")
