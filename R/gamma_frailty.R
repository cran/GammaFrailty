#' @title Gamma Frailty Regression Model (Formula Interface)
#' @description A formula-based interface to \code{\link{fit_gamma_frailty}},
#'   modelled after \code{\link[stats]{lm}} and \code{\link[stats]{glm}}.
#'   The response must be a \code{\link[survival]{Surv}} object.
#'
#' @param formula a \code{\link[stats]{formula}} object. The left-hand side
#'   must be a \code{Surv(time, status)} or
#'   \code{Surv(time, time2, status, type = "interval")} object.
#' @param data a data frame containing the variables in the formula.
#' @param baseline character; baseline distribution. One of \code{"arvind"},
#'   \code{"lindley"}, \code{"lfr"}, \code{"pxg"}, \code{"mtl"},
#'   \code{"pfr"}.
#' @param time2 numeric vector; upper bound for interval-censored observations.
#' @param prog_cen integer vector; progressive censoring scheme.
#' @param init numeric vector; initial parameter values.
#' @return An object of class \code{c("gamma_frailty", "gamma_frailty_fit")}
#'   with an additional \code{call} and \code{formula} component.
#' @examples
#' set.seed(1)
#' dat <- r_gamma_frailty(100, "arvind", par = 0.5, theta = 0.3,
#'                         x = matrix(rnorm(100), ncol = 1),
#'                         beta = 0.5, cen_type = "right", cen_rate = 0.2)
#' colnames(dat)[4] <- "X1"
#' fit <- gamma_frailty(survival::Surv(time, status) ~ X1,
#'                       data = dat, baseline = "arvind")
#' summary(fit)
#' @export
gamma_frailty <- function(formula, data, baseline = "arvind",
                           time2 = NULL, prog_cen = NULL, init = NULL) {
  cl <- match.call()

  mf <- stats::model.frame(formula, data = data)
  Y  <- stats::model.extract(mf, "response")
  if (!inherits(Y, "Surv"))
    stop("The response must be a Surv() object from the survival package.")

  # Handle 2- and 3-column Surv objects
  if (ncol(Y) == 2) {
    time   <- Y[, 1]
    status <- as.integer(Y[, 2])
  } else {
    time   <- Y[, 2]   # stop time for (start, stop, status)
    status <- as.integer(Y[, 3])
  }

  X <- stats::model.matrix(formula, data = data)
  if ("(Intercept)" %in% colnames(X))
    X <- X[, colnames(X) != "(Intercept)", drop = FALSE]

  fit          <- fit_gamma_frailty(time, status, X, baseline, time2, prog_cen, init)
  fit$call     <- cl
  fit$formula  <- formula
  class(fit)   <- c("gamma_frailty", "gamma_frailty_fit")
  fit
}

# ---- S3 methods for gamma_frailty ----

#' @export
print.gamma_frailty <- function(x, ...) {
  cat("Call:\n")
  print(x$call)
  cat("\n")
  NextMethod()
}

#' @export
summary.gamma_frailty <- function(object, ...) {
  res       <- NextMethod()
  class(res) <- c("summary.gamma_frailty", "summary.gamma_frailty_fit",
                  "gamma_frailty", "gamma_frailty_fit")
  res
}

#' @export
print.summary.gamma_frailty <- function(x, ...) {
  cat("Call:\n"); print(x$call); cat("\n")
  NextMethod()
}

#' @export
predict.gamma_frailty <- function(object, newdata = NULL, newtime = NULL,
                                   type = "survival", window = NULL, ...) {
  if (!is.null(newdata) && is.data.frame(newdata)) {
    X <- stats::model.matrix(object$formula[-2], data = newdata)
    if ("(Intercept)" %in% colnames(X))
      X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
    newdata <- X
  }
  predict_frailty(object, newdata = newdata, newtime = newtime,
                  type = type, window = window)
}

#' @export
residuals.gamma_frailty <- function(object,
                                     type = c("deviance", "martingale",
                                              "cox_snell", "raw",
                                              "standardized", "studentized"),
                                     ...) {
  type <- match.arg(type)
  res  <- residuals_frailty(object)
  switch(type,
    deviance     = res$deviance,
    martingale   = res$martingale,
    cox_snell    = res$cox_snell,
    raw          = res$raw,
    standardized = res$standardized,
    studentized  = res$studentized
  )
}

#' @export
plot.gamma_frailty <- function(x,
                                which = c("residuals_fitted", "qq",
                                          "scale_location", "residuals_leverage",
                                          "km", "forest", "dfbetas", "leverage"),
                                ...) {
  valid <- c("residuals_fitted", "qq", "scale_location",
             "residuals_leverage", "km", "forest", "dfbetas", "leverage")
  which <- match.arg(which, valid, several.ok = TRUE)

  if ("residuals_fitted"    %in% which) plot_residuals_fitted(x)
  if ("qq"                  %in% which) plot_qq_residuals(x)
  if ("scale_location"      %in% which) plot_scale_location(x)
  if ("residuals_leverage"  %in% which) plot_residuals_leverage(x)
  if ("km"                  %in% which) plot_survival_km(x)
  if ("forest"              %in% which) plot_coef_forest(x)
  if ("dfbetas"             %in% which) plot_dfbetas(x)
  if ("leverage"            %in% which) plot_leverage(x)
  invisible(x)
}

#' @export
confint.gamma_frailty_fit <- function(object, parm = NULL, level = 0.95, ...) {
  ct  <- object$coefficients
  rn  <- rownames(ct)
  if (!is.null(parm)) {
    idx <- match(parm, rn)
    ct  <- ct[idx, , drop = FALSE]
    rn  <- rn[idx]
  }
  alpha <- 1 - level
  z     <- stats::qnorm(1 - alpha / 2)

  # Re-compute CIs at requested level using stored log-scale SEs
  n_base  <- object$n_par_base
  n_cov   <- object$n_cov
  est_log <- object$raw_est
  se_log  <- sqrt(pmax(0, diag(object$vcov)))

  lo <- ct$Estimate - z * ct$StdErr
  hi <- ct$Estimate + z * ct$StdErr

  # exponentiated for pos params
  log_idx_names <- c(paste0("log_", .base_par_names(object$baseline)), "log_theta")
  orig_log_idx  <- which(rownames(ct) %in% gsub("log_", "", log_idx_names))
  raw_log_idx   <- seq_len(n_base + 1) + c(rep(0, n_base), n_cov)
  raw_log_idx   <- c(seq_len(n_base), length(est_log))

  for (i in seq_len(nrow(ct))) {
    nm <- rownames(ct)[i]
    # If this is a baseline or theta parameter (positive constrained)
    if (nm %in% c(.base_par_names(object$baseline), "theta")) {
      log_nm  <- paste0("log_", nm)
      log_pos <- match(log_nm, names(est_log))
      if (!is.na(log_pos)) {
        lo[i] <- exp(est_log[log_pos] - z * se_log[log_pos])
        hi[i] <- exp(est_log[log_pos] + z * se_log[log_pos])
      }
    }
  }

  ci <- cbind(lo, hi)
  colnames(ci) <- c(paste0(100 * alpha / 2, " %"),
                    paste0(100 * (1 - alpha / 2), " %"))
  rownames(ci) <- rn
  ci
}
