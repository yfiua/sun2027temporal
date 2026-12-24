library("survival")

get_beta_interval <- function(df,
                              prior_mean = 0,
                              prior_sd = 1
                              ) {
    # data
    time <- df$time
    event <- df$event
    group <- df$group

    # This function computes the log of the likelihood function.
    log_likelihood <- function(beta,
                               time,
                               event,
                               group) {
        tryCatch({
            fit <- coxph(Surv(time, event) ~ offset(group * beta),
                         method = "efron")
            as.numeric(logLik(fit))
        },  error = function(msg){
            # Fallback: original implementation in baymedr

            # To get posterior hazard ratios and the corresponding posterior intervals, we
            # need to adapt functions from the baymedr package, that are not available to
            # the user (see: https://github.com/maxlinde/baymedr/blob/master/R/bayes.R).
            # For our purposes, we will compute quantiles, which would then contain the
            # median hazard ratio and the interval.
            y <- time
            delta <- event
            x <- group
            t <- unique(sort(y[delta == 1]))
            ll <- 0
            for (j in 1:(length(t))) {
                n_set <- which(y == t[j] & delta == 1)
                n <- length(n_set)
                s_set <- which(y >= t[j])
                a <- x[n_set]
                f <- a * beta
                v <- x[s_set]
                q <- v * beta
                tmp_1 <- sum(a) * beta
                tmp_2 <- 0
                if (any(q > 0) | all(q < 0)) {
                    z <- -max(v) * beta
                } else {
                    z <- 0
                }
                for (i in 1:n) {
                    tmp_2a <- sum(exp(q + z))
                    tmp_2b <- (i - 1) / n
                    tmp_2c <- sum(exp(f + z))
                    tmp_2 <- tmp_2 + log(tmp_2a - tmp_2b * tmp_2c)
                }
                ll <- ll + tmp_1 - (tmp_2 - n * z)
            }
            ll
        })
    }

    log_likelihood <- Vectorize(FUN = log_likelihood,
                                vectorize.args = "beta")

    # This function computes the log evidence (also called log marginal likelihood).
    log_evidence <- function(time,
                             event,
                             group,
                             prior_mean = 0,
                             prior_sd = 1) {
        m_lower <- -100
        m_upper <- 100
        i_lower <- -Inf
        i_upper <- Inf

        m <- optim(par = 0,
                   fn = function(x) {
                       log_likelihood(beta = x,
                                      time = time,
                                      event = event,
                                      group = group) + dnorm(x = x,
                                      mean = prior_mean,
                                      sd = prior_sd,
                                      log = TRUE)
                   },
                   lower = m_lower,
                   upper = m_upper,
                   method = "Brent",
                   control = list(fnscale = -1))$value
        i <- integrate(f = function(x) {
                           exp(log_likelihood(beta = x,
                                              time = time,
                                              event = event,
                                              group = group) + dnorm(x = x,
                                              mean = prior_mean,
                                              sd = prior_sd,
                                              log = TRUE) - m)
                   },
                   lower = i_lower,
                   upper = i_upper)$value
        m + log(i)
    }

    # This function represents the PDF of the posterior.
    d_post <- function(beta,
                       time,
                       event,
                       group,
                       prior_mean = 0,
                       prior_sd = 1,
                       log_evid) {
        exp(log_likelihood(beta = beta,
                           time = time,
                           event = event,
                           group = group) + dnorm(x = beta,
                           mean = prior_mean,
                           sd = prior_sd,
                           log = TRUE) - log_evid)
    }

    # This is the distribution (CDF) function.
    p_post <- function(q,
                       time,
                       event,
                       group,
                       prior_mean = 0,
                       prior_sd = 1,
                       log_evid) {
        integrate(f = d_post,
                  lower = -Inf,
                  # This here is one small issue: For extreme values of q, the
                  # integration does not work anymore.
                  upper = q,
                  time = time,
                  event = event,
                  group = group,
                  prior_mean = prior_mean,
                  prior_sd = prior_sd,
                  log_evid = log_evid)$value
    }

    # This is the quantile function.
    q_post <- function(p,
                       time,
                       event,
                       group,
                       prior_mean = 0,
                       prior_sd = 1,
                       log_evid) {
        uniroot(
                f = function(x) {
                    p_post(q = x,
                           time = time,
                           event = event,
                           group = group,
                           prior_mean = prior_mean,
                           prior_sd = prior_sd,
                           log_evid = log_evid) - p
                },
                # This is another issue. It is unclear how to set this. On the one hand,
                # we want to have this as broad as possible to cover all possibilities.
                # But this causes computational problems.
                interval = c(-1, 1),
                # This option allows the interval to adapt in the iterative process.
                extendInt = "upX"
                )$root
    }

    le <- log_evidence(time = time,
                       event = event,
                       group = group,
                       prior_mean = prior_mean,
                       prior_sd = prior_sd)


    # So, in essence, what we need to do to find the median HR and the corresponding
    # 95% credible interval is the following:

    # Median
    beta_0.500 <- q_post(p = 0.5,
                         time = time,
                         event = event,
                         group = group,
                         prior_mean = prior_mean,
                         prior_sd = prior_sd,
                         log_evid = le)

    # Lower bound
    beta_0.025 <- q_post(p = 0.025,
                         time = time,
                         event = event,
                         group = group,
                         prior_mean = prior_mean,
                         prior_sd = prior_sd,
                         log_evid = le)

    # Upper bound
    beta_0.975 <- q_post(p = 0.975,
                         time = time,
                         event = event,
                         group = group,
                         prior_mean = prior_mean,
                         prior_sd = prior_sd,
                         log_evid = le)

    return(c(length(time), beta_0.500, beta_0.025, beta_0.975))
}
