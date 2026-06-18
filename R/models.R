#' @title Baseline Cumulative Hazard and Hazard Functions
#' @description Computes the baseline cumulative hazard \eqn{H_0(t)} and
#'   baseline hazard \eqn{h_0(t)} for the six supported distributions.
#'
#' @param t positive numeric vector of time points.
#' @param baseline character; baseline distribution name. One of
#'   \code{"arvind"}, \code{"lindley"}, \code{"lfr"}, \code{"pxg"},
#'   \code{"mtl"}, \code{"pfr"}.
#' @param par numeric vector of baseline parameters (see Details).
#' @details
#'   **Arvind** (\code{par = c(alpha)}):
#'   \eqn{H_0(t) = \alpha t^2 + \log(1 + \alpha t)},
#'   \eqn{h_0(t) = 2\alpha t + \alpha/(1 + \alpha t)}.
#'
#'   **Lindley** (\code{par = c(lambda)}):
#'   \eqn{H_0(t) = \lambda t - \log(1 + \lambda t / (1 + \lambda))},
#'   \eqn{h_0(t) = \lambda^2(1 + t) / (1 + \lambda + \lambda t)}.
#'
#'   **LFR** (\code{par = c(a, b)}):
#'   \eqn{H_0(t) = at + bt^2/2}, \eqn{h_0(t) = a + bt}.
#'
#'   **Power Xgamma** (\code{par = c(alpha, beta)}):
#'   \eqn{H_0(t) = \alpha t^{1/\beta} + \log(1+\alpha)
#'     - \log(1 + \alpha + \alpha t^{1/\beta} + \alpha^2 t^{2/\beta}/2)}.
#'
#'   **Modified Topp-Leone** (\code{par = c(alpha)}):
#'   \eqn{H_0(t) = -\log\!\left(1 - \left(\frac{2t+t^2}{(1+t)^2}\right)^\alpha\right)}.
#'
#'   **Power Failure Rate** (\code{par = c(a, k)}):
#'   \eqn{H_0(t) = \frac{a}{k+1} t^{k+1}}, \eqn{h_0(t) = a t^k}.
#'
#' @return A list with components:
#'   \describe{
#'     \item{H0}{Numeric vector of cumulative hazard values.}
#'     \item{h0}{Numeric vector of hazard values.}
#'   }
#' @examples
#' bh <- baseline_hazard(seq(0.1, 2, by = 0.1), baseline = "arvind", par = 0.5)
#' plot(seq(0.1, 2, by = 0.1), bh$h0, type = "l", main = "Arvind hazard")
#' @export
baseline_hazard <- function(t, baseline, par) {

  eps  <- .Machine$double.eps

  if (baseline == "arvind") {
    alpha <- par[1]
    H0    <- alpha * t^2 + log1p(alpha * t)
    h0    <- 2 * alpha * t + alpha / (1 + alpha * t)

  } else if (baseline == "lindley") {
    lam   <- par[1]                         # lambda (NOT theta)
    denom <- 1 + lam * t / (1 + lam)
    H0    <- lam * t - log(pmax(denom, eps))
    h0    <- lam^2 * (1 + t) / pmax(1 + lam + lam * t, eps)

  } else if (baseline == "lfr") {
    a  <- par[1]; b <- par[2]
    H0 <- a * t + (b / 2) * t^2
    h0 <- a + b * t

  } else if (baseline == "pxg") {
    alpha <- par[1]; beta <- par[2]
    v     <- alpha * pmax(t, eps)^(1 / beta)          # alpha * t^(1/beta)
    inner <- 1 + alpha + v + (v^2 / 2)                 # 1 + alpha + v + alpha^2*t^(2/beta)/2
    inner <- pmax(inner, eps)
    H0    <- v + log(1 + alpha) - log(inner)
    H0    <- pmax(H0, 0)   # numerical guard: H0 must be >= 0
    h0    <- (alpha^2 / beta) * pmax(t, eps)^(1 / beta - 1) *
              (1 + (alpha / 2) * pmax(t, eps)^(2 / beta)) / inner

  } else if (baseline == "mtl") {
    alpha <- par[1]
    ratio <- (2 * t + t^2) / pmax((1 + t)^2, eps)
    ratio <- pmin(ratio, 1 - eps)           # clamp to [0, 1)
    inner <- 1 - ratio^alpha
    inner <- pmax(inner, eps)
    H0    <- -log(inner)

    # h0 = f(t) / S(t) where S(t) = inner = 1 - ratio^alpha
    # f(t) from MTL = 2*alpha*(t*(t+2))^(alpha-1) / ((t+1)*((1+t)^(2*alpha) - (t*(t+2))^alpha))
    tv    <- t * (t + 2)
    tv    <- pmax(tv, eps)
    num   <- 2 * alpha * tv^(alpha - 1)
    den   <- (t + 1) * pmax((1 + t)^(2 * alpha) - tv^alpha, eps)
    h0    <- num / den

  } else if (baseline == "pfr") {
    a  <- par[1]; k <- par[2]
    H0 <- (a / (k + 1)) * t^(k + 1)
    h0 <- a * pmax(t, eps)^k

  } else {
    stop(paste("Unknown baseline distribution:", baseline))
  }

  list(H0 = H0, h0 = h0)
}

#' @title Gamma Frailty Model Functions
#' @description Computes the survival function \eqn{S(t)}, density
#'   \eqn{f(t)}, hazard \eqn{h(t)}, and cumulative hazard \eqn{\mathcal{H}(t)}
#'   for the gamma frailty model.
#'
#' @param t positive numeric vector of time points.
#' @param eta positive numeric vector of linear predictors
#'   \eqn{\eta_j = e^{X_j \beta}}. Must have the same length as \code{t}
#'   or be a scalar.
#' @param theta positive numeric; frailty variance.
#' @param baseline character; baseline distribution name.
#' @param par numeric vector of baseline parameters.
#' @return A list with components \code{S}, \code{f}, \code{h}, \code{H}.
#' @details
#'   The marginal survival function (after integrating out the gamma frailty) is
#'   \deqn{S(t_j) = \left[1 + \theta \eta_j H_0(t_j)\right]^{-1/\theta}.}
#'   The corresponding density, hazard, and cumulative hazard are derived
#'   analytically from this expression.
#' @examples
#' gf <- gamma_frailty_functions(1:5, eta = 1, theta = 0.5,
#'                                baseline = "arvind", par = 0.5)
#' plot(1:5, gf$S, type = "l", main = "Survival")
#' @export
gamma_frailty_functions <- function(t, eta, theta, baseline, par) {

  eps   <- .Machine$double.eps
  base  <- baseline_hazard(t, baseline, par)
  H0    <- pmax(base$H0, 0)
  h0    <- pmax(base$h0, 0)

  inner <- 1 + theta * eta * H0    # 1 + theta*eta*H0 >= 1

  S  <- inner^(-1 / theta)
  h  <- (eta * h0) / pmax(inner, eps)
  f  <- h * S
  H  <- (1 / theta) * log(pmax(inner, eps))

  # Numerical guards
  S[!is.finite(S) | S < 0] <- eps
  S[S > 1]                  <- 1 - eps
  f[!is.finite(f) | f < 0] <- eps
  h[!is.finite(h) | h < 0] <- eps
  H[!is.finite(H) | H < 0] <- 0

  list(S = S, f = f, h = h, H = H)
}

#' @title Log-Likelihood for the Gamma Frailty Model
#' @description Internal function computing the total log-likelihood for
#'   uncensored and censored (right, left, interval, progressive) data.
#'
#' @param par_all numeric vector of ALL parameters on the estimation scale
#'   (log-transformed for positivity constraints):
#'   \code{c(log(baseline_pars), beta_covariates, log(theta))}.
#' @param time numeric vector of event or censoring times.
#' @param status integer vector: 1 = exact event, 0 = right-censored,
#'   2 = left-censored, 3 = interval-censored.
#' @param x numeric matrix of covariates (can have zero columns).
#' @param baseline character; baseline distribution name.
#' @param time2 numeric vector; upper bound for interval-censored observations
#'   (\code{status == 3}). Ignored otherwise.
#' @param prog_cen integer vector; number of items progressively removed at
#'   each observed failure time. If \code{NULL}, no progressive adjustment.
#' @return Scalar log-likelihood value (or \code{-1e12} if infeasible).
#' @export
loglik_gamma_frailty <- function(par_all, time, status, x, baseline,
                                  time2 = NULL, prog_cen = NULL) {

  n_base   <- .n_par_base(baseline)
  n        <- length(time)

  # --- Extract & back-transform parameters ---
  par_base <- exp(par_all[seq_len(n_base)])

  n_cov <- ncol(x)
  if (n_cov > 0) {
    beta <- par_all[(n_base + 1):(length(par_all) - 1)]
    eta  <- .eta(x, beta)
  } else {
    beta <- numeric(0)
    eta  <- rep(1.0, n)
  }

  theta <- exp(par_all[length(par_all)])

  if (any(!is.finite(par_base)) || any(par_base <= 0) || theta <= 0)
    return(-1e12)

  funcs <- gamma_frailty_functions(time, eta, theta, baseline, par_base)

  ll <- numeric(n)

  # 1 - Exact / Uncensored
  idx <- which(status == 1L)
  if (length(idx)) ll[idx] <- .safe_log(funcs$f[idx])

  # 0 - Right-censored
  idx <- which(status == 0L)
  if (length(idx)) ll[idx] <- .safe_log(funcs$S[idx])

  # 2 - Left-censored: contribution = log(F(t)) = log(1 - S(t))
  idx <- which(status == 2L)
  if (length(idx)) ll[idx] <- .safe_log(1 - funcs$S[idx])

  # 3 - Interval-censored: contribution = log(S(t1) - S(t2))
  idx <- which(status == 3L)
  if (length(idx)) {
    if (is.null(time2)) stop("time2 must be provided for interval censoring.")
    funcs2     <- gamma_frailty_functions(time2[idx], eta[idx], theta, baseline, par_base)
    diff_S     <- funcs$S[idx] - funcs2$S
    ll[idx]    <- .safe_log(pmax(diff_S, .Machine$double.eps))
  }

  # Progressive censoring adjustment: add R_i * log(S(t_i)) for each event
  if (!is.null(prog_cen)) {
    ev_idx   <- which(status == 1L)
    if (length(ev_idx)) {
      Ri     <- prog_cen[ev_idx]
      ll[ev_idx] <- ll[ev_idx] + Ri * .safe_log(funcs$S[ev_idx])
    }
  }

  total <- sum(ll, na.rm = TRUE)
  if (!is.finite(total)) return(-1e12)
  total
}
