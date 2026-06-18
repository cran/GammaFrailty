#' @title Monte Carlo Simulation Study for Gamma Frailty Models
#' @description Evaluates MLE performance (bias, MSE, coverage, and
#'   convergence rate) for a specified gamma frailty model across multiple
#'   sample sizes and censoring settings.
#'
#' @param n_sim integer; number of Monte Carlo replicates per scenario
#'   (default 500).
#' @param n_vec integer vector; sample sizes to evaluate (default
#'   \code{c(50, 100, 200)}).
#' @param baseline character; baseline distribution.
#' @param par numeric vector of true baseline parameters.
#' @param beta numeric vector of true regression coefficients (or
#'   \code{numeric(0)} for no-covariate models).
#' @param theta positive numeric; true frailty variance.
#' @param cen_type character; censoring type passed to
#'   \code{\link{r_gamma_frailty}}.
#' @param cen_rate positive numeric; censoring rate (for right/progressive).
#' @param conf_level numeric; nominal coverage probability for CIs
#'   (default 0.95).
#' @param verbose logical; print progress (default \code{TRUE}).
#' @return A data frame summarising, for each sample size, the mean estimate,
#'   bias, MSE, and 95% CI coverage for each parameter.
#' @examples
#' \donttest{
#' set.seed(42)
#' sim_res <- simulation_study(
#'   n_sim = 100, n_vec = c(50, 100),
#'   baseline = "arvind", par = 0.5,
#'   beta = 0.5, theta = 0.3,
#'   cen_type = "right", cen_rate = 0.2
#' )
#' print(sim_res)
#' }
#' @export
simulation_study <- function(n_sim    = 500L,
                              n_vec    = c(50L, 100L, 200L),
                              baseline = "arvind",
                              par      = 0.5,
                              beta     = numeric(0),
                              theta    = 0.5,
                              cen_type = "right",
                              cen_rate = 0.2,
                              conf_level = 0.95,
                              verbose  = TRUE) {

  n_cov     <- length(beta)
  true_pars <- c(par, beta, theta)
  par_names <- c(.base_par_names(baseline),
                 if (n_cov > 0) paste0("beta", seq_len(n_cov)) else character(0),
                 "theta")
  n_par     <- length(true_pars)
  z_crit    <- stats::qnorm(1 - (1 - conf_level) / 2)

  all_rows <- vector("list", length(n_vec))

  for (ni_idx in seq_along(n_vec)) {
    n <- n_vec[ni_idx]
    if (verbose) cat(sprintf("[n = %d] Running %d simulations...\n", n, n_sim))

    ests     <- matrix(NA_real_, nrow = n_sim, ncol = n_par)
    ses      <- matrix(NA_real_, nrow = n_sim, ncol = n_par)
    cov_flag <- matrix(FALSE,    nrow = n_sim, ncol = n_par)
    n_conv   <- 0L

    for (s in seq_len(n_sim)) {
      x_mat <- if (n_cov > 0)
        matrix(stats::rnorm(n * n_cov), nrow = n, ncol = n_cov)
      else
        matrix(nrow = n, ncol = 0)

      sim_dat <- tryCatch(
        r_gamma_frailty(n, baseline, par, x_mat, beta, theta,
                        cen_type = cen_type, cen_rate = cen_rate),
        error = function(e) NULL
      )
      if (is.null(sim_dat)) next

      fit <- suppressWarnings(tryCatch(
        fit_gamma_frailty(sim_dat$time, sim_dat$status, x_mat,
                          baseline = baseline),
        error = function(e) NULL
      ))
      if (is.null(fit) || any(!is.finite(fit$coefficients$Estimate))) next

      n_conv <- n_conv + 1L
      est_v  <- fit$coefficients$Estimate   # on original scale
      se_v   <- fit$coefficients$StdErr

      ests[s, ] <- est_v
      ses[s, ]  <- se_v

      # CI coverage (for pos params use log-scale CI, for beta use normal CI)
      for (j in seq_len(n_par)) {
        lo_j <- fit$coefficients$CI_lower[j]
        hi_j <- fit$coefficients$CI_upper[j]
        cov_flag[s, j] <- !is.na(lo_j) && true_pars[j] >= lo_j && true_pars[j] <= hi_j
      }
    }

    # Keep converged rows
    ok   <- !is.na(ests[, 1])
    n_ok <- sum(ok)

    if (n_ok == 0) {
      warning(sprintf("No converged runs for n = %d", n))
      next
    }

    ests_ok <- ests[ok, , drop = FALSE]
    ses_ok  <- ses[ok, , drop = FALSE]
    cov_ok  <- cov_flag[ok, , drop = FALSE]

    mean_est <- colMeans(ests_ok)
    bias_v   <- mean_est - true_pars
    mse_v    <- colMeans(sweep(ests_ok, 2, true_pars, "-")^2)
    rmse_v   <- sqrt(mse_v)
    coverage <- colMeans(cov_ok)
    mean_se  <- colMeans(ses_ok, na.rm = TRUE)

    row_df <- data.frame(
      n           = n,
      n_converged = n_ok,
      conv_rate   = round(n_ok / n_sim, 3),
      parameter   = par_names,
      true        = true_pars,
      mean_est    = round(mean_est, 5),
      bias        = round(bias_v, 5),
      mse         = round(mse_v, 6),
      rmse        = round(rmse_v, 5),
      mean_se     = round(mean_se, 5),
      coverage    = round(coverage, 3),
      stringsAsFactors = FALSE
    )
    all_rows[[ni_idx]] <- row_df
  }

  result <- do.call(rbind, all_rows)
  rownames(result) <- NULL

  if (verbose) {
    cat("\n===== Simulation Study Results =====\n")
    print(result, digits = 4)
  }
  invisible(result)
}

#' @title Quick Simulation Performance Check
#' @description A lightweight single-scenario simulation to quickly verify
#'   MLE parameter recovery.  Prints bias and MSE for each parameter.
#'
#' @param n_sim integer; number of replicates (default 100).
#' @param n integer; sample size (default 100).
#' @param baseline character; baseline distribution.
#' @param par numeric vector of true baseline parameters.
#' @param beta numeric vector of true regression coefficients.
#' @param theta positive numeric; true frailty variance.
#' @param cen_rate numeric; exponential censoring rate.
#' @return A data frame (invisibly) with columns True, Mean, Bias, MSE.
#' @examples
#' \donttest{
#' set.seed(99)
#' simulate_mle_performance(n_sim = 50, n = 80, baseline = "pfr",
#'                           par = c(0.5, 1), theta = 0.4)
#' }
#' @export
simulate_mle_performance <- function(n_sim    = 100L,
                                      n        = 100L,
                                      baseline = "arvind",
                                      par      = 0.5,
                                      beta     = numeric(0),
                                      theta    = 0.5,
                                      cen_rate = 0.1) {

  n_cov  <- length(beta)
  n_par  <- length(par) + n_cov + 1
  ests   <- matrix(NA_real_, nrow = n_sim, ncol = n_par)

  for (s in seq_len(n_sim)) {
    x_mat <- if (n_cov > 0)
      matrix(stats::rnorm(n * n_cov), nrow = n, ncol = n_cov)
    else
      matrix(nrow = n, ncol = 0)

    sim_dat <- tryCatch(
      r_gamma_frailty(n, baseline, par, x_mat, beta, theta,
                      cen_type = if (cen_rate > 0) "right" else "none",
                      cen_rate = cen_rate),
      error = function(e) NULL
    )
    if (is.null(sim_dat)) next

    fit <- suppressWarnings(tryCatch(
      fit_gamma_frailty(sim_dat$time, sim_dat$status, x_mat, baseline),
      error = function(e) NULL
    ))
    if (!is.null(fit) && !any(is.na(fit$coefficients$Estimate)))
      ests[s, ] <- fit$coefficients$Estimate
  }

  ok   <- !is.na(ests[, 1])
  ests <- ests[ok, , drop = FALSE]
  true_v <- c(par, beta, theta)

  cat(sprintf("Converged: %d / %d\n", nrow(ests), n_sim))
  res <- data.frame(
    True     = true_v,
    Mean_Est = round(colMeans(ests), 5),
    Bias     = round(colMeans(ests) - true_v, 5),
    MSE      = round(colMeans(sweep(ests, 2, true_v, "-")^2), 6)
  )
  print(res)
  invisible(res)
}
