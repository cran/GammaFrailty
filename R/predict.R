#' @title Predictions from a Gamma Frailty Model
#' @description Computes survival probabilities, hazard rates, median survival
#'   times, expected survival in a window, risk scores, marginal survival, and
#'   forecasted survival curves for a fitted gamma frailty model.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param newdata numeric matrix or data frame of covariates for prediction.
#'   If \code{NULL} the training covariates are used.
#' @param newtime numeric vector of time points for prediction.
#'   If \code{NULL} the training times are used.
#' @param type character; the type of prediction:
#'   \describe{
#'     \item{\code{"survival"}}{Matrix of survival probabilities (subjects x times).}
#'     \item{\code{"hazard"}}{Matrix of hazard rates (subjects x times).}
#'     \item{\code{"median"}}{Numeric vector of median survival times.}
#'     \item{\code{"expected"}}{Expected survival probability drop in \code{window}.}
#'     \item{\code{"risk"}}{Risk score \eqn{\eta_j = \exp(X_j \hat\beta)}.}
#'     \item{\code{"marginal"}}{Marginal survival (population-average, averaged
#'       over frailty and observed covariates).}
#'     \item{\code{"forecast"}}{Extended survival curve beyond the training
#'       range; use \code{newtime} to specify forecast horizon.}
#'   }
#' @param window numeric vector of length 2 (\eqn{t_1, t_2}) giving the time
#'   interval for \code{type = "expected"}.
#' @return Depends on \code{type}:
#'   \itemize{
#'     \item \code{"survival"}, \code{"hazard"}, \code{"forecast"}: a list with
#'       element \code{survival} or \code{hazard} - a matrix (subjects x times).
#'     \item \code{"median"}: numeric vector (one value per subject).
#'     \item \code{"expected"}: numeric vector (one value per subject).
#'     \item \code{"risk"}: numeric vector of risk scores.
#'     \item \code{"marginal"}: numeric vector of population-average survival at
#'       each time in \code{newtime}.
#'   }
#' @examples
#' set.seed(5)
#' dat <- r_gamma_frailty(100, "pxg", par = c(1, 0.8), theta = 0.4,
#'                         x = matrix(rnorm(200), ncol = 2),
#'                         beta = c(0.3, -0.2),
#'                         cen_type = "right", cen_rate = 0.2)
#' fit <- fit_gamma_frailty(dat$time, dat$status, dat[, 4:5],
#'                           baseline = "pxg")
#' # Survival at training times
#' pred_S <- predict_frailty(fit, type = "survival")
#' # Median survival
#' med    <- predict_frailty(fit, type = "median")
#' @export
predict_frailty <- function(fit, newdata = NULL, newtime = NULL,
                             type = c("survival", "hazard", "median",
                                      "expected", "risk", "marginal",
                                      "forecast"),
                             window = NULL) {

  type <- match.arg(type)

  # ---- Resolve covariates ----
  x <- if (is.null(newdata)) fit$x else as.matrix(newdata)
  if (nrow(x) == 0) x <- matrix(nrow = 1, ncol = 0)

  # ---- Resolve time ----
  time <- if (is.null(newtime)) fit$time else newtime

  # ---- Extract estimated parameters ----
  params   <- .extract_params(fit)
  par_base <- params$par_base
  beta     <- params$beta
  theta    <- params$theta
  eta_vec  <- .eta(x, beta)

  n_subj <- length(eta_vec)
  n_time <- length(time)

  # ---- Risk score ----
  if (type == "risk") return(eta_vec)

  # ---- Expected survival in window ----
  if (type == "expected") {
    if (is.null(window) || length(window) != 2)
      stop("'window' must be a numeric vector of length 2: c(t1, t2).")
    f1 <- gamma_frailty_functions(window[1], eta_vec, theta, fit$baseline, par_base)
    f2 <- gamma_frailty_functions(window[2], eta_vec, theta, fit$baseline, par_base)
    return(f1$S - f2$S)
  }

  # ---- Median survival ----
  if (type == "median") {
    med <- vapply(seq_len(n_subj), function(i) {
      f <- function(tv)
        gamma_frailty_functions(tv, eta_vec[i], theta, fit$baseline, par_base)$S - 0.5
      res <- suppressWarnings(tryCatch(
        stats::uniroot(f, interval = c(1e-8, 1e5), tol = 1e-8),
        error = function(e) NULL
      ))
      if (is.null(res)) NA_real_ else res$root
    }, numeric(1))
    return(med)
  }

  # ---- Marginal survival (population-averaged over observed etas) ----
  if (type == "marginal") {
    # Average survival over all subjects at each time point
    marg <- vapply(time, function(tv) {
      sv <- vapply(seq_len(n_subj), function(i)
        gamma_frailty_functions(tv, eta_vec[i], theta, fit$baseline, par_base)$S,
        numeric(1))
      mean(sv)
    }, numeric(1))
    return(marg)
  }

  # ---- Survival or hazard matrix (or forecast) ----
  res_mat <- matrix(NA_real_, nrow = n_subj, ncol = n_time)
  for (j in seq_len(n_time)) {
    funcs <- gamma_frailty_functions(time[j], eta_vec, theta, fit$baseline, par_base)
    res_mat[, j] <- if (type == "hazard") funcs$h else funcs$S
  }
  colnames(res_mat) <- as.character(round(time, 4))
  rownames(res_mat) <- paste0("subj_", seq_len(n_subj))

  if (type == "hazard") return(list(hazard = res_mat))
  list(survival = res_mat)
}

#' @title Survival Probability at Specified Time Points
#' @description Returns a tidy data frame of predicted survival probabilities
#'   at user-supplied time points, one row per (subject, time) combination.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param times numeric vector of time points.
#' @param newdata optional covariate matrix / data frame for new subjects.
#' @return A data frame with columns \code{subject}, \code{time},
#'   \code{survival}.
#' @examples
#' set.seed(1)
#' dat <- r_gamma_frailty(60, "arvind", par = 0.5, theta = 0.3,
#'                         cen_type = "right")
#' fit <- fit_gamma_frailty(dat$time, dat$status, baseline = "arvind")
#' survival_at(fit, times = c(0.5, 1, 2))
#' @export
survival_at <- function(fit, times, newdata = NULL) {
  pred <- predict_frailty(fit, newdata = newdata, newtime = times,
                           type = "survival")
  mat  <- pred$survival
  n_subj <- nrow(mat)
  data.frame(
    subject  = rep(seq_len(n_subj), times = length(times)),
    time     = rep(times, each = n_subj),
    survival = as.vector(mat)
  )
}

#' @title Risk Prediction for New Subjects
#' @description Computes risk scores \eqn{\eta_j = \exp(X_j \hat\beta)} and
#'   corresponding survival curves for new observations.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param newdata numeric matrix or data frame of covariates for new subjects.
#' @param times numeric vector of time points for survival prediction.
#' @return A list with \code{risk} (risk scores) and \code{survival}
#'   (matrix of survival probabilities, subjects x times).
#' @examples
#' set.seed(4)
#' dat <- r_gamma_frailty(100, "arvind", par = 0.5, theta = 0.3,
#'                         x = matrix(rnorm(200), ncol = 2),
#'                         beta = c(0.4, -0.3),
#'                         cen_type = "right")
#' fit  <- fit_gamma_frailty(dat$time, dat$status, dat[, 4:5],
#'                            baseline = "arvind")
#' new  <- matrix(c(1, -0.5, 0.5, 1), nrow = 2)
#' risk_predict(fit, newdata = new, times = c(0.5, 1, 2))
#' @export
risk_predict <- function(fit, newdata, times = NULL) {
  if (is.null(times)) times <- quantile(fit$time, c(0.25, 0.5, 0.75))
  risk    <- predict_frailty(fit, newdata = newdata, type = "risk")
  surv    <- predict_frailty(fit, newdata = newdata, newtime = times,
                              type = "survival")
  list(risk = risk, survival = surv$survival)
}

#' @title Forecast Survival Curves
#' @description Extends the model-based survival curve beyond the observed
#'   training range to a specified forecast horizon.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @param horizon positive numeric; the maximum time to forecast to.
#' @param n_grid integer; number of equally spaced time points in
#'   \code{[0, horizon]} to evaluate (default 200).
#' @param newdata optional covariate matrix for new subjects.
#' @return A list with \code{time} (grid of time points) and \code{survival}
#'   (matrix, subjects x n_grid).
#' @examples
#' set.seed(1)
#' dat <- r_gamma_frailty(80, "arvind", par = 0.5, theta = 0.3,
#'                         cen_type = "right")
#' fit <- fit_gamma_frailty(dat$time, dat$status, baseline = "arvind")
#' fc  <- forecast_frailty(fit, horizon = 5)
#' plot(fc$time, fc$survival[1, ], type = "l", xlab = "Time",
#'      ylab = "S(t)", main = "Forecast")
#' @export
forecast_frailty <- function(fit, horizon, n_grid = 200, newdata = NULL) {
  t_grid <- seq(1e-6, horizon, length.out = n_grid)
  pred   <- predict_frailty(fit, newdata = newdata, newtime = t_grid,
                             type = "forecast")
  list(time = t_grid, survival = pred$survival)
}
