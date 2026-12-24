# function to extract diagnostics
extract_diagnostics <- function(fit, bs) {

  # -------------------------
  # ESS and Rhat
  # -------------------------

  summ <- summary(fit)$summary

  min_ESS <- min(
    summ[, "n_eff"],
    na.rm = TRUE
  )

  max_Rhat <- max(
    summ[, "Rhat"],
    na.rm = TRUE
  )


  # -------------------------
  # HMC sampler parameters
  # -------------------------

  sampler_params <- rstan::get_sampler_params(
    fit,
    inc_warmup = FALSE
  )


  # -------------------------
  # Divergences
  # -------------------------

  n_divergence <- sum(
    sapply(
      sampler_params,
      function(x) {
        sum(x[, "divergent__"])
      }
    )
  )


  # -------------------------
  # Tree depth
  # -------------------------

  n_tree_depth_geq_10 <- sum(
    sapply(
      sampler_params,
      function(x) {
        sum(x[, "treedepth__"] >= 10)
      }
    )
  )

  max_tree_depth_observed <- max(
    sapply(
      sampler_params,
      function(x) {
        max(x[, "treedepth__"])
      }
    )
  )


  # -------------------------
  # E-BFMI
  # -------------------------

  ebfmi <- sapply(
    sampler_params,
    function(x) {

      energy <- x[, "energy__"]

      mean(diff(energy)^2) / var(energy)
    }
  )

  min_E_BFMI <- min(
    ebfmi,
    na.rm = TRUE
  )


  # -------------------------
  # Bridge sampling IQR
  # -------------------------

  IQR <- error_measures(bs)$IQR


  # -------------------------
  # Return
  # -------------------------

  data.frame(
    min_ESS = min_ESS,
    max_Rhat = max_Rhat,
    n_divergence = n_divergence,
    n_tree_depth_geq_10 = n_tree_depth_geq_10,
    max_tree_depth = max_tree_depth_observed,
    min_E_BFMI = min_E_BFMI,
    IQR = IQR
  )
}


# output diagnostics and results for all models
output_diagnostics_and_results <- function(fits, bs, output_file) {
  diagnostics_df <- do.call(
    rbind,
    Map(
      extract_diagnostics,
      fits,
      bs
    )
  )

  diagnostics_df$model <- rownames(diagnostics_df)
  rownames(diagnostics_df) <- NULL

  # number of agents: take the max over all node columns present for this order
  # (edges: j; triangles: j,k; tetrahedra: j,k,l)
  n_agents <- function(df) {
    node_cols <- intersect(c("j", "k", "l"), names(df))
    max(df[, node_cols, drop = FALSE])
  }

  # =========================================================
  # Log marginal likelihood
  # =========================================================

  logml_df <- data.frame(
    model = names(bs),
    median_logml = sapply(
      bs,
      function(x) median(x$logml)
    )
  )


  # =========================================================
  # Data statistics
  # =========================================================

  stats_df <- data.frame(
    N = nrow(df),
    I = n_agents(df),
    G = max(df$group_id)
  )


  # =========================================================
  # Add N, I, G
  # =========================================================

  diagnostics_df$N <- nrow(df)
  diagnostics_df$I <- n_agents(df)
  diagnostics_df$G <- max(df$group_id)


  # =========================================================
  # Add log marginal likelihood
  # =========================================================

  diagnostics_df$median_logml <- logml_df$median_logml


  # =========================================================
  # Clean final dataframe
  # =========================================================

  res <- diagnostics_df[
    c(
      "model",
      "N",
      "I",
      "G",
      "median_logml",
      "min_ESS",
      "max_Rhat",
      "n_divergence",
      "n_tree_depth_geq_10",
      "max_tree_depth",
      "min_E_BFMI",
      "IQR"
    )
  ]


  # =========================================================
  # 1. FULL ARTIFACT -> stdout
  # =========================================================

  cat("\n================ MODEL DIAGNOSTICS ================\n\n")

  print(res, row.names = FALSE)


  cat("\n================ DATA STATISTICS ================\n\n")

  print(stats_df, row.names = FALSE)


  cat("\n================ LOG MARGINAL LIKELIHOODS ================\n\n")

  print(logml_df, row.names = FALSE)


  cat("\n================ BRIDGE SAMPLING ERROR ================\n\n")

  for (i in seq_along(bs)) {

    cat(names(bs)[i], "\n")
    print(error_measures(bs[[i]]))

    cat("\n")
  }


  cat("\n================ HMC DIAGNOSTICS ================\n\n")

  for (i in seq_along(fits)) {

    cat("\n---", names(fits)[i], "---\n")

    check_hmc_diagnostics(fits[[i]])
  }


  # =========================================================
  # 2. CLEAN DATAFRAME -> CSV
  # =========================================================

  write_csv(res, output_file)
}
