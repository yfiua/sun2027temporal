library(dplyr)
library(ggplot2)

# params
k <- 5
tau_max <- 80
datasets   <- c("WS16", "ICCSS17", "ECSS18", "ECIR19")
models     <- c("Model I-G", "Model II-A", "Model TP-G")
quantiles  <- c(0.025, 0.50, 0.975)
filename_formater <- 'artifacts/tetrahedra-%s-N_THRES-10.RData'

# function to calculate empirical CCDF
empirical_ccdf <- function(z) {
  values <- sort(unique(z))

  data.frame(
    x = values,
    ccdf = sapply(values, function(v) mean(z >= v))
  )
}

# function to calculate ppc CCDF
ppc_ccdf <- function(z) {
  values <- 1:tau_max

  sapply(values, function(v) mean(z >= v))
}

## get observed and PPC CCDFs
df_lst_obs <- list()
df_lst_ppc <- list()

for (dataset in datasets) {
  # load data
  input_file <- sprintf(filename_formater, dataset)
  load(input_file)

  # pick the best fitting model in Mechanism II
  if (dataset == "ECSS18") {
    bs_mech_2 <- bs_hierarchical_pl_groupwise
    tau_rep_mech_2 <- tau_rep_hierarchical_pl_groupwise
  } else {
    bs_mech_2 <- bs_hierarchical_pl
    tau_rep_mech_2 <- tau_rep_hierarchical_pl
  }

  # print BFs
  medians <- c(
    median(bs_hierarchical_exp_groupwise$logml),
    median(bs_mech_2$logml),
    median(bs_hierarchical_pl_groupwise_cutoff$logml)
  )

  relative_diff <- medians - max(medians)

  cat(dataset, relative_diff, '\n')

  # top-k groups
  topk_groups <- df %>%
    count(group_id, name = "n_contacts") %>%
    arrange(desc(n_contacts)) %>%
    slice_head(n = k)

  for (i in 1:k) {
    g <- topk_groups$group_id[i]

    # observed CCDF for this group
    group_indices <- which(df$group_id == g)

    tau_obs <- df$tau[group_indices]
    observed_ccdf <- empirical_ccdf(tau_obs)

    df_lst_obs[[length(df_lst_obs) + 1]] <-
      data.frame(
        x = observed_ccdf$x,
        y = observed_ccdf$ccdf,
        row = dataset,
        col = sprintf("Group %s", i)
      )

    # ppc CCDFs of this group
    ppc_lst <- list(tau_rep_hierarchical_exp_groupwise[,group_indices],
                    tau_rep_mech_2[,group_indices],
                    tau_rep_hierarchical_pl_groupwise_cutoff[,group_indices])

    # loop each model
    for (j in 1:3) {
      ppc_ccdfs <- do.call(rbind, lapply(1:dim(ppc_lst[[j]])[1], function(iter) {
        ppc_ccdf(ppc_lst[[j]][iter, ])
      }))

      q <- t(apply(ppc_ccdfs, 2, quantile,
                   probs = quantiles,
                   na.rm = TRUE))

      df_lst_ppc[[length(df_lst_ppc) + 1]] <-
        data.frame(
          x = 1:tau_max,
          y = q[,2],
          lower = q[,1],
          upper = q[,3],
          model = models[j],
          row = dataset,
          col = sprintf("Group %s", i)
        )
    }
  }
}

df_obs <- bind_rows(df_lst_obs)
df_ppc <- bind_rows(df_lst_ppc)

df_ppc$row <- factor(df_ppc$row, levels = datasets)

# plot
p <- ggplot(
  df_ppc,
  aes(x = x, y = y, color = model, fill = model, linetype = model, group = model)
  ) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.18,
    color = NA
  ) +
  geom_line(linewidth = 0.8) +

  # Additional obs curve with a legend entry
  geom_line(
    data = df_obs,
    aes(
      x = x, y = y,
      group = interaction(row, col),
      color = "Observed"
    ),
    inherit.aes = FALSE,
    linewidth = 1
  ) +

  facet_grid(rows = vars(row), cols = vars(col)) +

  scale_color_manual(
    name = "",
    values = c(
      "Model I-G" = "blue",
      "Model II-A" = "red",
      "Model TP-G" = "darkgreen",
      "Observed" = "black"
    ),
    labels = c(
      "Model I-G" = paste0("Model I-G (n = ",
                           dim(tau_rep_hierarchical_exp_groupwise)[1],
                           ")"
                           ),
      "Model II-A" = paste0("Model II-A (n = ",
                            dim(tau_rep_mech_2)[1],
                            ")\nModel II-G for ECSS18"
                            ),
      "Model TP-G" = paste0("Model TP-G (n = ",
                            dim(tau_rep_hierarchical_pl_groupwise_cutoff)[1],
                            ")"
                            ),
      "Observed" = "Observed"
    ),
    breaks = c("Model I-G", "Model II-A", "Model TP-G", "Observed")
  ) +

  scale_linetype_manual(
    name = "",
    values = c(
      "Model I-G" = "solid",
      "Model II-A" = "solid",
      "Model TP-G" = "dotted",
      "Observed" = "solid"
    ),
    breaks = c("Model I-G", "Model II-A", "Model TP-G", "Observed"),
    guide = "none"
  ) +

  scale_fill_manual(
    name = "",
    values = c(
      "Model I-G" = "blue",
      "Model II-A" = "red",
      "Model TP-G" = "darkgreen"
    ),
    guide = "none"
  ) +

  scale_x_log10(limits = c(1, tau_max), expand = c(0, 0)) +
  scale_y_log10(limits = c(2e-2, 1), expand = c(0, 0)) +
  guides(
    color = guide_legend(
      override.aes = list(
        linetype = c("solid", "solid", "dotted", "solid")
      )
    ),
    linetype = "none"
  ) +

  theme_bw() +
  theme(legend.position = "bottom") +
  labs(x = expression("Timestep " * italic(tau) * ""),
       y = expression(italic(P(T >= tau))),
       title = paste0("Posterior predictive checks of tetradic models (top-", k, " groups)"))

ggsave("plot-ppc-tetrahedra.pdf", width = 12, height = 8)
