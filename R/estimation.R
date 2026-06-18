#' @title Fit a Gamma Frailty Regression Model
#' @description Fits a gamma frailty regression model with the chosen baseline
#'   distribution via maximum likelihood estimation (MLE). Handles
#'   uncensored and right-, left-, interval-, and progressive-censored data,
#'   with and without covariates.
#'
#' @param time positive numeric vector of event or censoring times.
#' @param status integer vector indicating the observation type:
#'   \code{1} = exact event, \code{0} = right-censored,
#'   \code{2} = left-censored, \code{3} = interval-censored.
#' @param x numeric matrix or data frame of covariates. Use an empty matrix
#'   (zero columns) for a no-covariate model. Default: \code{matrix(nrow =
#'   length(time), ncol = 0)}.
#' @param baseline character; baseline distribution. One of \code{"arvind"},
#'   \code{"lindley"}, \code{"lfr"}, \code{"pxg"}, \code{"mtl"},
#'   \code{"pfr"}.
#' @param time2 numeric vector; upper bound for interval-censored observations
#'   (required when any \code{status == 3}).
#' @param prog_cen integer vector; number of items progressively removed at
#'   the \eqn{j}-th failure time (progressive censoring adjustment).
#' @param init numeric vector of initial parameter values on the log scale
#'   for baseline parameters and log scale for \eqn{\theta}. If \code{NULL},
#'   sensible defaults are used.
#' @return An object of class \code{"gamma_frailty_fit"} (a named list)
#'   with components:
#'   \describe{
#'     \item{coefficients}{Data frame with columns Estimate, StdErr, t_stat,
#'       p_value, CI_lower, CI_upper, Signif.}
#'     \item{logLik}{Maximised log-likelihood.}
#'     \item{AIC}{Akaike Information Criterion.}
#'     \item{BIC}{Bayesian Information Criterion.}
#'     \item{vcov}{Variance-covariance matrix of estimates (log scale).}
#'     \item{baseline}{Name of the baseline distribution.}
#'     \item{theta}{Estimated frailty variance.}
#'     \item{theta_se}{Standard error of the frailty variance (delta method).}
#'     \item{VIF}{Named numeric vector of variance inflation factors
#'       (when \code{ncol(x) > 1}).}
#'     \item{Tolerance}{Tolerance = 1/VIF.}
#'     \item{F_stat}{Wald F-statistic for overall covariate significance.}
#'     \item{p_F_stat}{P-value for the F-statistic.}
#'     \item{n}{Sample size.}
#'     \item{n_cov}{Number of covariates.}
#'     \item{n_par_base}{Number of baseline parameters.}
#'     \item{time, status, x, time2, prog_cen}{Input data stored for
#'       post-fit diagnostics.}
#'     \item{raw_est}{Named numeric vector of estimates on the log/original
#'       scale used internally for prediction and diagnostics.}
#'   }
#' @examples
#' set.seed(1)
#' dat <- r_gamma_frailty(100, "arvind", par = 0.5, theta = 0.3,
#'                         cen_type = "right", cen_rate = 0.2)
#' fit <- fit_gamma_frailty(dat$time, dat$status, baseline = "arvind")
#' summary(fit)
#' @export
fit_gamma_frailty <- function(time, status,
                               x         = matrix(nrow = length(time), ncol = 0),
                               baseline  = "arvind",
                               time2     = NULL,
                               prog_cen  = NULL,
                               init      = NULL) {

  x       <- as.matrix(x)
  n       <- length(time)
  n_cov   <- ncol(x)
  n_base  <- .n_par_base(baseline)

  if (is.null(init)) {
    init <- c(rep(log(0.5), n_base), rep(0, n_cov), log(0.5))
  }

  # ---- Log-likelihood wrapper ----
  ll_func <- function(par) {
    loglik_gamma_frailty(par, time, status, x, baseline, time2, prog_cen)
  }

  # ---- Optimisation: BFGS then Nelder-Mead fallback ----
  est     <- NULL
  max_ll  <- -Inf

  fit_bfgs <- suppressWarnings(tryCatch(
    maxLik::maxLik(ll_func, start = init, method = "BFGS",
                   control = list(iterlim = 2000, tol = 1e-8)),
    error = function(e) NULL
  ))

  if (!is.null(fit_bfgs) && fit_bfgs$code <= 2 && is.finite(fit_bfgs$maximum)) {
    est    <- fit_bfgs$estimate
    max_ll <- fit_bfgs$maximum
  }

  # Nelder-Mead fallback (or refinement if BFGS failed)
  nll_func <- function(p) { v <- ll_func(p); if (!is.finite(v)) 1e12 else -v }
  opt_nm   <- suppressWarnings(tryCatch(
    stats::optim(par = if (!is.null(est)) est else init,
                 fn  = nll_func, method = "Nelder-Mead",
                 control = list(maxit = 10000, reltol = 1e-10)),
    error = function(e) NULL
  ))

  if (!is.null(opt_nm) && -opt_nm$value > max_ll) {
    est    <- opt_nm$par
    max_ll <- -opt_nm$value
  }

  if (is.null(est)) stop("Optimisation failed for all methods.")

  # ---- Numerical Hessian & variance-covariance ----
  hess <- suppressWarnings(tryCatch(
    numDeriv::hessian(func = function(p) -ll_func(p), x = est),
    error = function(e) NULL
  ))

  if (is.null(hess) || any(!is.finite(hess))) {
    vcov_mat <- matrix(NA_real_, nrow = length(est), ncol = length(est))
    se_log   <- rep(NA_real_, length(est))
  } else {
    vcov_mat <- suppressWarnings(tryCatch(
      solve(hess), error = function(e) MASS::ginv(hess)
    ))
    se_log <- sqrt(pmax(0, diag(vcov_mat)))
  }

  # ---- Parameter names on estimation (log) scale ----
  base_nm   <- paste0("log_", .base_par_names(baseline))
  cov_nm    <- if (n_cov > 0) {
    cn <- colnames(x)
    if (is.null(cn)) paste0("beta", seq_len(n_cov)) else cn
  } else character(0)
  par_nm_log <- c(base_nm, cov_nm, "log_theta")
  names(est)       <- par_nm_log
  rownames(vcov_mat) <- par_nm_log
  colnames(vcov_mat) <- par_nm_log

  # ---- Back-transform to original scale ----
  log_idx   <- c(seq_len(n_base), length(est))   # indices of log-transformed params
  est_orig  <- est
  se_orig   <- se_log

  est_orig[log_idx] <- exp(est[log_idx])
  # Delta method: SE_orig = exp(log_est) * SE_log
  se_orig[log_idx]  <- est_orig[log_idx] * se_log[log_idx]

  orig_nm <- c(.base_par_names(baseline), cov_nm, "theta")
  names(est_orig) <- orig_nm
  names(se_orig)  <- orig_nm

  # ---- Inference ----
  df_resid <- n - length(est)
  df_resid <- max(df_resid, 1L)

  t_stat <- est_orig / se_orig
  p_val  <- .pval_t(t_stat, df = df_resid)

  z975 <- stats::qnorm(0.975)
  # CI on log scale then exponentiate for positive params; normal CI for beta
  ci_lo <- ci_hi <- est_orig
  # Log-transformed params: CI on log scale then exponentiate
  ci_lo[log_idx] <- exp(est[log_idx] - z975 * se_log[log_idx])
  ci_hi[log_idx] <- exp(est[log_idx] + z975 * se_log[log_idx])
  # Beta params: symmetric normal CI
  if (n_cov > 0) {
    beta_idx <- (n_base + 1):(length(est) - 1)
    ci_lo[beta_idx] <- est_orig[beta_idx] - z975 * se_orig[beta_idx]
    ci_hi[beta_idx] <- est_orig[beta_idx] + z975 * se_orig[beta_idx]
  }

  coef_tbl <- data.frame(
    Estimate  = est_orig,
    StdErr    = se_orig,
    t_stat    = t_stat,
    p_value   = p_val,
    CI_lower  = ci_lo,
    CI_upper  = ci_hi,
    Signif    = .sig_stars(p_val),
    stringsAsFactors = FALSE
  )

  # ---- Model-fit metrics ----
  k   <- length(est)
  aic <- -2 * max_ll + 2 * k
  bic <- -2 * max_ll + k * log(n)

  # ---- Frailty variance SE (delta method) ----
  theta_se <- est_orig["theta"] * se_log[length(est)]

  # ---- VIF / Tolerance ----
  vif_vals  <- NULL
  tol_vals  <- NULL
  if (n_cov > 1) {
    cor_x <- tryCatch(stats::cor(x), error = function(e) NULL)
    if (!is.null(cor_x) && !any(is.na(cor_x)) && rcond(cor_x) > 1e-12) {
      inv_cor  <- tryCatch(solve(cor_x), error = function(e) NULL)
      if (!is.null(inv_cor)) {
        vif_vals  <- diag(inv_cor)
        tol_vals  <- 1 / vif_vals
        names(vif_vals) <- cov_nm
        names(tol_vals) <- cov_nm
      }
    }
  }

  # ---- Overall Wald F-test (covariates only) ----
  f_stat   <- NA_real_
  p_f_stat <- NA_real_
  if (n_cov > 0) {
    beta_idx  <- (n_base + 1):(length(est) - 1)
    beta_est  <- est[beta_idx]              # on log/original scale for betas
    beta_vcov <- vcov_mat[beta_idx, beta_idx, drop = FALSE]
    if (!any(is.na(beta_vcov)) && rcond(beta_vcov) > 1e-12) {
      wald_q   <- tryCatch(
        as.numeric(t(beta_est) %*% solve(beta_vcov) %*% beta_est),
        error = function(e) NA_real_
      )
      if (!is.na(wald_q)) {
        f_stat   <- wald_q / n_cov
        p_f_stat <- 1 - stats::pf(f_stat, df1 = n_cov, df2 = df_resid)
      }
    }
  }

  # ---- Assemble output ----
  structure(
    list(
      coefficients = coef_tbl,
      logLik       = max_ll,
      AIC          = aic,
      BIC          = bic,
      vcov         = vcov_mat,
      baseline     = baseline,
      theta        = unname(est_orig["theta"]),
      theta_se     = unname(theta_se),
      VIF          = vif_vals,
      Tolerance    = tol_vals,
      F_stat       = f_stat,
      p_F_stat     = p_f_stat,
      n            = n,
      n_cov        = n_cov,
      n_par_base   = n_base,
      time         = time,
      status       = status,
      x            = x,
      time2        = time2,
      prog_cen     = prog_cen,
      raw_est      = est
    ),
    class = "gamma_frailty_fit"
  )
}

# ============================================================
#  S3 methods for gamma_frailty_fit
# ============================================================

#' @export
print.gamma_frailty_fit <- function(x, ...) {
  cat("Gamma Frailty Model\n")
  cat("  Baseline :", .base_label(x$baseline), "\n")
  cat("  n        :", x$n, "\n")
  cat("  log-lik  :", round(x$logLik, 4), "\n")
  cat("  AIC / BIC:", round(x$AIC, 4), "/", round(x$BIC, 4), "\n\n")
  cat("Coefficients:\n")
  print(x$coefficients[, c("Estimate", "StdErr", "t_stat", "p_value", "Signif")])
  invisible(x)
}

#' @export
summary.gamma_frailty_fit <- function(object, ...) {
  structure(object, class = c("summary.gamma_frailty_fit", "gamma_frailty_fit"))
}

#' @export
print.summary.gamma_frailty_fit <- function(x, ...) {
  cat("=========================================================\n")
  cat(" Gamma Frailty Regression Model\n")
  cat("=========================================================\n")
  cat(" Baseline Distribution :", .base_label(x$baseline), "\n")
  cat(" Sample size           :", x$n, "\n")
  cat(" No. of covariates     :", x$n_cov, "\n")
  cat(" No. of baseline pars  :", x$n_par_base, "\n\n")

  cat("----- Parameter Estimates --------------------------------\n")
  ct <- x$coefficients
  ct_print <- ct
  ct_print$p_value <- format.pval(ct$p_value, digits = 4)
  print(ct_print, row.names = TRUE, digits = 4)

  cat("\n----- Frailty Variance -----------------------------------\n")
  cat(sprintf("  theta (frailty var) = %.4f   SE = %.4f\n",
              x$theta, ifelse(is.na(x$theta_se), NA, x$theta_se)))

  cat("\n----- Model Fit ------------------------------------------\n")
  cat(sprintf("  Log-Likelihood : %.4f\n", x$logLik))
  cat(sprintf("  AIC            : %.4f\n", x$AIC))
  cat(sprintf("  BIC            : %.4f\n", x$BIC))

  if (!is.na(x$F_stat)) {
    cat(sprintf("\n----- Overall F-test (covariates) ------------------------\n"))
    cat(sprintf("  F-stat = %.4f,  p-value = %s\n",
                x$F_stat, format.pval(x$p_F_stat, digits = 4)))
  }

  if (!is.null(x$VIF)) {
    cat("\n----- Multicollinearity Diagnostics ----------------------\n")
    vif_df <- data.frame(VIF = round(x$VIF, 3), Tolerance = round(x$Tolerance, 3))
    print(vif_df)
  }

  invisible(x)
}

#' @export
coef.gamma_frailty_fit <- function(object, ...) {
  setNames(object$coefficients$Estimate, rownames(object$coefficients))
}

#' @export
logLik.gamma_frailty_fit <- function(object, ...) {
  val <- object$logLik
  attr(val, "df") <- length(object$raw_est)
  attr(val, "nobs") <- object$n
  class(val) <- "logLik"
  val
}

#' @export
AIC.gamma_frailty_fit <- function(object, ..., k = 2) {
  k * length(object$raw_est) - 2 * object$logLik
}

#' @export
vcov.gamma_frailty_fit <- function(object, ...) {
  object$vcov
}

#' @export
nobs.gamma_frailty_fit <- function(object, ...) {
  object$n
}
