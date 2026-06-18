#' @title Bootstrap WAIC for the Gamma Frailty Model
#' @description Approximates the Widely Applicable Information Criterion
#'   (WAIC) via bootstrap re-sampling of the log-likelihood. Since the package
#'   uses frequentist MLE, this serves as a computationally tractable
#'   approximation to the Bayesian WAIC.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param B integer; number of bootstrap iterations (default 200).
#' @return A named list:
#'   \describe{
#'     \item{WAIC}{\eqn{-2 \times (\text{lppd} - p_\text{WAIC})}.}
#'     \item{lppd}{Log pointwise predictive density.}
#'     \item{p_waic}{Effective number of parameters.}
#'     \item{B_effective}{Number of successful bootstrap draws used.}
#'   }
#' @examples
#' \donttest{
#' set.seed(1)
#' dat <- r_gamma_frailty(80, "arvind", par = 0.5, theta = 0.3,
#'                         cen_type = "right")
#' fit <- fit_gamma_frailty(dat$time, dat$status, baseline = "arvind")
#' bootstrap_waic(fit, B = 50)
#' }
#' @export
bootstrap_waic <- function(fit, B = 200) {
  n      <- fit$n
  x_mat  <- fit$x
  n_cov  <- ncol(x_mat)

  # rows = observations, cols = bootstrap replicates
  loglik_mat <- matrix(NA_real_, nrow = n, ncol = B)

  for (b in seq_len(B)) {
    idx <- sample.int(n, n, replace = TRUE)

    boot_time   <- fit$time[idx]
    boot_status <- fit$status[idx]
    boot_x      <- if (n_cov > 0) x_mat[idx, , drop = FALSE] else
                     matrix(nrow = n, ncol = 0)

    boot_fit <- suppressWarnings(tryCatch(
      fit_gamma_frailty(boot_time, boot_status, boot_x,
                        baseline = fit$baseline, init = fit$raw_est),
      error = function(e) NULL
    ))

    if (is.null(boot_fit) || any(!is.finite(boot_fit$raw_est))) next

    # Evaluate log-lik of ORIGINAL data under BOOTSTRAP parameters
    p     <- .extract_params(boot_fit)
    eta_v <- .eta(x_mat, p$beta)
    funcs <- gamma_frailty_functions(fit$time, eta_v, p$theta,
                                      fit$baseline, p$par_base)
    ll <- numeric(n)
    idx_ev <- which(fit$status == 1L)
    idx_rc <- which(fit$status == 0L)
    idx_lc <- which(fit$status == 2L)
    idx_ic <- which(fit$status == 3L)

    if (length(idx_ev)) ll[idx_ev] <- .safe_log(funcs$f[idx_ev])
    if (length(idx_rc)) ll[idx_rc] <- .safe_log(funcs$S[idx_rc])
    if (length(idx_lc)) ll[idx_lc] <- .safe_log(1 - funcs$S[idx_lc])
    if (length(idx_ic) && !is.null(fit$time2)) {
      f2 <- gamma_frailty_functions(fit$time2[idx_ic], eta_v[idx_ic],
                                     p$theta, fit$baseline, p$par_base)
      ll[idx_ic] <- .safe_log(pmax(funcs$S[idx_ic] - f2$S, .Machine$double.eps))
    }

    loglik_mat[, b] <- ll
  }

  # Keep only fully valid columns
  ok       <- apply(loglik_mat, 2, function(col) all(is.finite(col)))
  loglik_mat <- loglik_mat[, ok, drop = FALSE]
  B_eff    <- ncol(loglik_mat)

  if (B_eff < 2) {
    warning("Fewer than 2 successful bootstrap draws; WAIC not computed.")
    return(list(WAIC = NA_real_, lppd = NA_real_, p_waic = NA_real_,
                B_effective = B_eff))
  }

  # Log-sum-exp trick for lppd
  lppd_i   <- apply(loglik_mat, 1, function(r) {
    mx <- max(r); mx + log(mean(exp(r - mx)))
  })
  p_waic_i <- apply(loglik_mat, 1, stats::var)

  lppd   <- sum(lppd_i)
  p_waic <- sum(p_waic_i)
  waic   <- -2 * (lppd - p_waic)

  list(WAIC = waic, lppd = lppd, p_waic = p_waic, B_effective = B_eff)
}

#' @title K-Fold Cross-Validation for the Gamma Frailty Model
#' @description Performs k-fold cross-validation and reports out-of-sample
#'   log-likelihood and RMSE.
#'
#' @param time positive numeric vector of event/censoring times.
#' @param status integer vector of censoring indicators.
#' @param x numeric matrix of covariates (may have zero columns).
#' @param baseline character; baseline distribution.
#' @param k integer; number of folds (default 5).
#' @param time2 numeric vector; upper bound for interval-censored obs.
#' @return A named list:
#'   \describe{
#'     \item{mean_oos_loglik}{Mean out-of-sample log-likelihood.}
#'     \item{sd_oos_loglik}{Standard deviation across folds.}
#'     \item{mean_oos_rmse}{Mean out-of-sample RMSE.}
#'     \item{sd_oos_rmse}{SD of RMSE across folds.}
#'     \item{fold_logliks, fold_rmses}{Per-fold values.}
#'   }
#' @examples
#' \donttest{
#' set.seed(7)
#' dat <- r_gamma_frailty(120, "lfr", par = c(0.5, 0.2), theta = 0.4,
#'                         cen_type = "right")
#' cv_frailty(dat$time, dat$status, baseline = "lfr", k = 5)
#' }
#' @export
cv_frailty <- function(time, status, x = matrix(nrow = length(time), ncol = 0),
                        baseline = "arvind", k = 5L, time2 = NULL) {
  n     <- length(time)
  x_mat <- as.matrix(x)
  folds <- sample(rep(seq_len(k), length.out = n))

  oos_ll   <- numeric(k)
  oos_rmse <- numeric(k)

  for (i in seq_len(k)) {
    tr   <- which(folds != i)
    te   <- which(folds == i)
    n_te <- length(te)

    fit_tr <- suppressWarnings(tryCatch(
      fit_gamma_frailty(time[tr], status[tr],
                        if (ncol(x_mat) > 0) x_mat[tr, , drop = FALSE] else
                          matrix(nrow = length(tr), ncol = 0),
                        baseline = baseline,
                        time2 = if (!is.null(time2)) time2[tr] else NULL),
      error = function(e) NULL
    ))

    if (is.null(fit_tr)) { oos_ll[i] <- NA; oos_rmse[i] <- NA; next }

    x_te <- if (ncol(x_mat) > 0) x_mat[te, , drop = FALSE] else
               matrix(nrow = n_te, ncol = 0)
    t2_te <- if (!is.null(time2)) time2[te] else NULL

    oos_ll[i] <- suppressWarnings(tryCatch(
      loglik_gamma_frailty(fit_tr$raw_est, time[te], status[te],
                            x_te, baseline, t2_te),
      error = function(e) NA_real_
    ))

    # RMSE: model CDF vs empirical on test fold
    pred <- suppressWarnings(tryCatch(
      predict_frailty(fit_tr, newdata = x_te, newtime = time[te],
                      type = "survival"),
      error = function(e) NULL
    ))
    if (!is.null(pred)) {
      F_mod <- 1 - diag(pred$survival)   # diagonal: subject i at their own time
      ord   <- order(time[te])
      emp   <- seq_len(n_te) / n_te
      oos_rmse[i] <- sqrt(mean((F_mod[ord] - emp)^2))
    } else {
      oos_rmse[i] <- NA
    }
  }

  list(
    mean_oos_loglik = mean(oos_ll, na.rm = TRUE),
    sd_oos_loglik   = stats::sd(oos_ll, na.rm = TRUE),
    mean_oos_rmse   = mean(oos_rmse, na.rm = TRUE),
    sd_oos_rmse     = stats::sd(oos_rmse, na.rm = TRUE),
    fold_logliks    = oos_ll,
    fold_rmses      = oos_rmse
  )
}

#' @title Compare Multiple Gamma Frailty Models
#' @description Compiles AIC, BIC, log-likelihood, frailty variance, and
#'   (optionally) WAIC for a list of fitted gamma frailty models.
#'
#' @param ... named objects of class \code{"gamma_frailty_fit"}.  Names are
#'   used as row labels in the output table.  You may also pass a single named
#'   list.
#' @param compute_waic logical; if \code{TRUE}, compute bootstrap WAIC for
#'   each model (slow; default \code{FALSE}).
#' @param waic_B integer; bootstrap iterations for WAIC (default 100).
#' @return A data frame with columns \code{Baseline}, \code{logLik},
#'   \code{K}, \code{AIC}, \code{BIC}, \code{theta}, and optionally
#'   \code{WAIC}.
#' @examples
#' set.seed(8)
#' dat <- r_gamma_frailty(100, "arvind", par = 0.5, theta = 0.3,
#'                         cen_type = "right")
#' f1 <- fit_gamma_frailty(dat$time, dat$status, baseline = "arvind")
#' f2 <- fit_gamma_frailty(dat$time, dat$status, baseline = "lindley")
#' compare_models(Arvind = f1, Lindley = f2)
#' @export
compare_models <- function(..., compute_waic = FALSE, waic_B = 100L) {
  fits <- list(...)
  # If a single named list was passed unwrap it
  if (length(fits) == 1 && is.list(fits[[1]]) &&
      !inherits(fits[[1]], "gamma_frailty_fit"))
    fits <- fits[[1]]

  if (is.null(names(fits)) || any(names(fits) == ""))
    names(fits) <- paste0("Model", seq_along(fits))

  rows <- lapply(names(fits), function(nm) {
    f   <- fits[[nm]]
    k   <- length(f$raw_est)
    row <- data.frame(
      Model    = nm,
      Baseline = .base_label(f$baseline),
      n        = f$n,
      K        = k,
      logLik   = round(f$logLik, 4),
      AIC      = round(f$AIC, 4),
      BIC      = round(f$BIC, 4),
      theta    = round(f$theta, 4),
      stringsAsFactors = FALSE
    )
    if (compute_waic) {
      w <- suppressWarnings(tryCatch(
        bootstrap_waic(f, B = waic_B), error = function(e) list(WAIC = NA)
      ))
      row$WAIC <- round(w$WAIC, 4)
    }
    row
  })

  tbl <- do.call(rbind, rows)
  rownames(tbl) <- NULL

  # Rank by AIC
  tbl$delta_AIC <- tbl$AIC - min(tbl$AIC)
  tbl$AIC_weight <- {
    w <- exp(-0.5 * tbl$delta_AIC)
    round(w / sum(w), 4)
  }

  tbl
}
