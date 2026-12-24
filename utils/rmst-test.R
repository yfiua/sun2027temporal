# extract RMST summary
rmst_summary <- function(df, taus) {
  # data preparation
  time <- df$time
  status <- df$event
  arm <- df$group
  
  # results data frame
  results <- data.frame(
    tau        = numeric(),
    diff_est   = numeric(),
    diff_lower = numeric(),
    diff_upper = numeric(),
    diff_p     = numeric(),
    ratio_est  = numeric(),
    ratio_lower= numeric(),
    ratio_upper= numeric(),
    ratio_p    = numeric(),
    n_risk_0   = numeric(),
    n_risk_1   = numeric()
  )
  
  # Loop over taus and extract statistics
  for (tau in taus) {
    res <- rmst2(time, status, arm, tau = tau)
    
    # Extract unadjusted result matrix
    mat <- res$unadjusted.result
    
    # Row names for difference and ratio
    diff_row  <- mat["RMST (arm=1)-(arm=0)", ]
    ratio_row <- mat["RMST (arm=1)/(arm=0)", ]
    
    # number of contacts still at risk in each arm at tau
    n_risk_0 <- sum(time[arm == 0] >= tau)
    n_risk_1 <- sum(time[arm == 1] >= tau)

    # Build one row
    new_row <- data.frame(
      tau        = tau,
      diff_est   = as.numeric(diff_row["Est."]),
      diff_lower = as.numeric(diff_row["lower .95"]),
      diff_upper = as.numeric(diff_row["upper .95"]),
      diff_p     = as.numeric(diff_row["p"]),
      ratio_est  = as.numeric(ratio_row["Est."]),
      ratio_lower= as.numeric(ratio_row["lower .95"]),
      ratio_upper= as.numeric(ratio_row["upper .95"]),
      ratio_p    = as.numeric(ratio_row["p"]),
      n_risk_0   = n_risk_0,
      n_risk_1   = n_risk_1
    )
    
    results <- rbind(results, new_row)
  }
  
  rownames(results) <- NULL
  return(results)
}

get_rmst_taus <- function(time) {
  # Maximum observed time (ignoring NA)
  max_time <- max(time, na.rm = TRUE)
  
  # Standard truncation times
  standard_taus <- c(5, 10, 20, 50, 100, 200)
  
  # Keep only standard taus that do not exceed max_time
  taus <- standard_taus[standard_taus <= max_time]
  
  # Add max_time itself (if not already present)
  taus <- c(taus, max_time)
  
  # Sort and remove duplicates
  taus <- sort(unique(taus))
  
  return(taus)
}
