#' @title Residuals for the Gamma Frailty Model
#' @description Computes a comprehensive set of residuals and goodness-of-fit
#'   metrics for a fitted gamma frailty model.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @return A named list containing:
#'   \describe{
#'     \item{cox_snell}{Cox-Snell residuals \eqn{r_i = -\log S(t_i)}.}
#'     \item{martingale}{Martingale residuals \eqn{M_i = \delta_i - r_i}.}
#'     \item{deviance}{Deviance residuals.}
#'     \item{raw}{Raw residuals (model CDF minus empirical CDF on sorted data).}
#'     \item{standardized}{Standardized raw residuals.}
#'     \item{studentized}{Studentized (leave-one-out approximation) residuals.}
#'     \item{fitted_S}{Fitted survival probabilities.}
#'     \item{MSE, RMSE, MAE}{Mean squared / root mean squared / mean absolute
#'       error of raw residuals.}
#'     \item{R_square, Adj_R_square}{R-squared of model CDF vs empirical CDF.}
#'     \item{KS_stat, KS_pvalue}{Kolmogorov-Smirnov test statistic and p-value
#'       (Cox-Snell residuals vs Exp(1)).}
#'   }
#' @examples
#' set.seed(1)
#' dat <- r_gamma_frailty(80, "lindley", par = 1.5, theta = 0.5,
#'                         cen_type = "right", cen_rate = 0.3)
#' fit <- fit_gamma_frailty(dat$time, dat$status, baseline = "lindley")
#' res <- residuals_frailty(fit)
#' plot(res$fitted_S, res$deviance, xlab = "Fitted S(t)", ylab = "Deviance")
#' @export
residuals_frailty <- function(fit) {

  params  <- .extract_params(fit)
  n       <- fit$n
  time    <- fit$time
  status  <- fit$status
  eta_vec <- .eta(fit$x, params$beta)

  funcs   <- gamma_frailty_functions(time, eta_vec, params$theta,
                                      fit$baseline, params$par_base)
  S_t     <- .clamp01(funcs$S)

  # ---- Cox-Snell residuals ----
  cox_snell <- -log(S_t)

  # ---- Martingale residuals ----
  delta     <- as.integer(status == 1L)
  martingale <- delta - cox_snell

  # ---- Deviance residuals ----
  m_pos    <- ifelse(delta - martingale == 0, .Machine$double.eps,
                     delta - martingale)
  deviance <- sign(martingale) *
              sqrt(-2 * (martingale + delta * log(pmax(m_pos, .Machine$double.eps))))
  deviance[!is.finite(deviance)] <- 0

  # ---- Raw residuals: F_model - empirical CDF ----
  F_model  <- 1 - S_t
  ord      <- order(time)
  emp_cdf  <- seq_len(n) / n
  raw_res  <- numeric(n)
  raw_res[ord] <- F_model[ord] - emp_cdf

  # ---- Standardized residuals ----
  sd_raw   <- stats::sd(raw_res)
  sd_raw   <- if (is.na(sd_raw) || sd_raw == 0) 1 else sd_raw
  std_res  <- raw_res / sd_raw

  # ---- Studentized residuals (LOO approximation via leverage) ----
  p <- fit$n_cov
  if (p > 0) {
    xmat <- fit$x
    H_mat  <- xmat %*% tryCatch(solve(t(xmat) %*% xmat + diag(1e-8, p)),
                                  error = function(e) MASS::ginv(t(xmat) %*% xmat)) %*% t(xmat)
    h_ii   <- pmin(pmax(diag(H_mat), 0), 1 - .Machine$double.eps)
  } else {
    h_ii <- rep(1 / n, n)
  }
  df_res   <- max(n - fit$n_par_base - p - 1, 1)
  mse_res  <- mean(raw_res^2)
  stu_res  <- raw_res / (sd_raw * sqrt(pmax(1 - h_ii, .Machine$double.eps)))
  stu_res[!is.finite(stu_res)] <- 0

  # ---- Fit metrics ----
  mse_val    <- mean(raw_res^2)
  rmse_val   <- sqrt(mse_val)
  mae_val    <- mean(abs(raw_res))

  lm_r  <- stats::lm(emp_cdf ~ F_model[ord])
  sm_r  <- summary(lm_r)
  r_sq  <- sm_r$r.squared
  adj_r <- sm_r$adj.r.squared

  # ---- KS test on Cox-Snell (should ~ Exp(1)) ----
  ks_res <- suppressWarnings(
    stats::ks.test(cox_snell, "pexp", rate = 1)
  )

  list(
    cox_snell    = cox_snell,
    martingale   = martingale,
    deviance     = deviance,
    raw          = raw_res,
    standardized = std_res,
    studentized  = stu_res,
    fitted_S     = S_t,
    leverage     = h_ii,
    MSE          = mse_val,
    RMSE         = rmse_val,
    MAE          = mae_val,
    R_square     = r_sq,
    Adj_R_square = adj_r,
    KS_stat      = unname(ks_res$statistic),
    KS_pvalue    = ks_res$p.value
  )
}

#' @title Influence Diagnostics for the Gamma Frailty Model
#' @description Computes leverage values, Cook's distance, DFFITS, and
#'   DFBETAS for identifying outliers and influential observations.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @return A named list with components:
#'   \describe{
#'     \item{leverage}{Approximate hat values \eqn{h_{ii}}.}
#'     \item{std_residuals}{Standardized deviance residuals.}
#'     \item{stu_residuals}{Studentized deviance residuals (LOO approx).}
#'     \item{cooks_distance}{Cook's distance \eqn{D_i}.}
#'     \item{DFFITS}{DFFITS values.}
#'     \item{DFBETAS}{Matrix of DFBETAS, one column per covariate.}
#'   }
#' @examples
#' set.seed(2)
#' dat <- r_gamma_frailty(80, "lfr", par = c(0.5, 0.2), theta = 0.4,
#'                         x = matrix(rnorm(80), ncol = 1),
#'                         beta = 0.5, cen_type = "right")
#' fit <- fit_gamma_frailty(dat$time, dat$status, dat[, 4, drop = FALSE],
#'                           baseline = "lfr")
#' inf <- influence_frailty(fit)
#' plot(inf$cooks_distance, type = "h", main = "Cook's Distance")
#' @export
influence_frailty <- function(fit) {

  res   <- residuals_frailty(fit)
  h_ii  <- res$leverage
  dev   <- res$deviance
  n     <- fit$n
  p     <- fit$n_cov

  # ---- Standardized deviance residuals ----
  std_res <- dev / sqrt(pmax(1 - h_ii, .Machine$double.eps))
  std_res[!is.finite(std_res)] <- 0

  # ---- Studentized deviance residuals (LOO) ----
  df_err  <- max(n - fit$n_par_base - p - 1, 1)
  denom   <- n - fit$n_par_base - p - 1 - std_res^2
  denom   <- pmax(denom, .Machine$double.eps)
  stu_res <- std_res * sqrt((n - fit$n_par_base - p - 1) / denom)
  stu_res[!is.finite(stu_res)] <- std_res[!is.finite(stu_res)]

  # ---- Cook's distance ----
  p_eff  <- max(p, 1)   # denominator must be >= 1
  cooks  <- (std_res^2 * h_ii) / (p_eff * pmax(1 - h_ii, .Machine$double.eps))
  cooks[!is.finite(cooks)] <- 0

  # ---- DFFITS ----
  dffits <- std_res * sqrt(h_ii / pmax(1 - h_ii, .Machine$double.eps))
  dffits[!is.finite(dffits)] <- 0

  # ---- DFBETAS ----
  dfbetas_mat <- matrix(NA_real_, nrow = n, ncol = p)
  if (p > 0) {
    x_mat   <- fit$x
    params  <- .extract_params(fit)
    beta    <- params$beta
    se_beta <- sqrt(pmax(0, diag(fit$vcov)[(fit$n_par_base + 1):(length(fit$raw_est) - 1)]))
    se_beta <- pmax(se_beta, .Machine$double.eps)

    for (j in seq_len(p)) {
      # DFBETAS_j(i) approx = h_ii * std_res * X_ij /
      #   (X_j' X_j * se_beta[j] * (1 - h_ii))
      dfbetas_mat[, j] <- (std_res * h_ii * x_mat[, j]) /
                          (sum(x_mat[, j]^2) * se_beta[j] *
                           pmax(1 - h_ii, .Machine$double.eps))
    }
    colnames(dfbetas_mat) <- colnames(fit$x)
    if (is.null(colnames(dfbetas_mat)))
      colnames(dfbetas_mat) <- paste0("beta", seq_len(p))
  }

  list(
    leverage      = h_ii,
    std_residuals = std_res,
    stu_residuals = stu_res,
    cooks_distance = cooks,
    DFFITS        = dffits,
    DFBETAS       = dfbetas_mat
  )
}

#' @title Summary Diagnostics Table
#' @description Returns a consolidated data frame of all diagnostic measures
#'   for each observation, suitable for identifying outliers and influential
#'   points.
#'
#' @param fit An object of class \code{"gamma_frailty_fit"}.
#' @return A data frame with columns: \code{time}, \code{status},
#'   \code{cox_snell}, \code{martingale}, \code{deviance}, \code{raw},
#'   \code{standardized}, \code{studentized}, \code{leverage},
#'   \code{cooks_distance}, \code{DFFITS}, and one column per covariate for
#'   DFBETAS.
#' @examples
#' set.seed(3)
#' dat <- r_gamma_frailty(60, "pfr", par = c(0.5, 1), theta = 0.3,
#'                         cen_type = "right")
#' fit <- fit_gamma_frailty(dat$time, dat$status, baseline = "pfr")
#' diag_tbl <- diagnostics_table(fit)
#' head(diag_tbl)
#' @export
diagnostics_table <- function(fit) {
  res <- residuals_frailty(fit)
  inf <- influence_frailty(fit)

  out <- data.frame(
    time         = fit$time,
    status       = fit$status,
    fitted_S     = res$fitted_S,
    cox_snell    = res$cox_snell,
    martingale   = res$martingale,
    deviance     = res$deviance,
    raw          = res$raw,
    standardized = res$standardized,
    studentized  = res$studentized,
    leverage     = inf$leverage,
    cooks_dist   = inf$cooks_distance,
    DFFITS       = inf$DFFITS
  )

  if (!is.null(inf$DFBETAS) && ncol(inf$DFBETAS) > 0) {
    dfb_df         <- as.data.frame(inf$DFBETAS)
    names(dfb_df)  <- paste0("DFBETAS_", names(dfb_df))
    out            <- cbind(out, dfb_df)
  }
  out
}
