#' @title Random samples from the Arvind distribution
#' @description Generates \code{n} random observations from the Arvind
#'   distribution with parameter \code{alpha} using the inverse-CDF method.
#'   The survival function is \eqn{S(t) = \exp(-\alpha t^2)/(1 + \alpha t)}.
#'
#' @param n integer; number of observations.
#' @param alpha positive numeric; shape/rate parameter.
#' @return Numeric vector of length \code{n}.
#' @references Pandey, A., Singh, R. P., Tyagi, S., & Tyagi, A. (2024).
#'   Modelling climate, COVID-19, and reliability data: A new continuous
#'   lifetime model under different methods of estimation. Stat. Appl., 22(2).
#' @examples
#' set.seed(1)
#' x <- r_arvind(50, alpha = 0.5)
#' hist(x, main = "Arvind samples")
#' @export
r_arvind <- function(n, alpha) {
  stopifnot(n > 0, alpha > 0)
  u <- stats::runif(n)
  vapply(u, function(ui) {
    f <- function(t) exp(-alpha * t^2) / (1 + alpha * t) - (1 - ui)
    res <- suppressWarnings(tryCatch(
      stats::uniroot(f, interval = c(1e-9, 1e4), tol = 1e-8),
      error = function(e) NULL
    ))
    if (is.null(res)) NA_real_ else res$root
  }, numeric(1))
}

#' @title Random samples from the Lindley distribution
#' @description Generates \code{n} random observations from the Lindley
#'   distribution with parameter \code{lambda} using a mixture representation:
#'   \eqn{X \sim p \cdot \text{Exp}(\lambda) + (1-p) \cdot \text{Gamma}(2, \lambda)}
#'   where \eqn{p = \lambda / (1 + \lambda)}.
#'
#' @param n integer; number of observations.
#' @param lambda positive numeric; rate parameter.
#' @return Numeric vector of length \code{n}.
#' @references Lindley, D. V. (1958). Fiducial distributions and Bayes'
#'   theorem. Journal of the Royal Statistical Society. Series B
#'   (Methodological), 102-107.
#' @examples
#' set.seed(1)
#' x <- r_lindley(100, lambda = 1.5)
#' hist(x, main = "Lindley samples")
#' @export
r_lindley <- function(n, lambda) {
  stopifnot(n > 0, lambda > 0)
  p  <- lambda / (1 + lambda)
  mix <- stats::rbinom(n, 1, p)
  x   <- ifelse(mix == 1,
                stats::rexp(n, rate = lambda),
                stats::rgamma(n, shape = 2, rate = lambda))
  x
}

#' @title Random samples from the Linear Failure Rate distribution
#' @description Generates \code{n} random observations from the Linear Failure
#'   Rate (LFR) distribution with parameters \code{a} and \code{b} via the
#'   inverse-CDF method. The survival function is
#'   \eqn{S(t) = \exp(-a t - b t^2 / 2)}.
#'
#' @param n integer; number of observations.
#' @param a non-negative numeric; intercept of the hazard.
#' @param b non-negative numeric; slope of the hazard.
#' @return Numeric vector of length \code{n}.
#' @references Bain, L. J. (1974). Analysis for the linear failure-rate
#'   life-testing distribution. Technometrics, 16(4), 551-559.
#' @examples
#' set.seed(1)
#' x <- r_lfr(100, a = 0.5, b = 0.2)
#' hist(x, main = "LFR samples")
#' @export
r_lfr <- function(n, a, b) {
  stopifnot(n > 0, a >= 0, b >= 0, a + b > 0)
  u <- stats::runif(n)
  if (b == 0) {
    # Exponential special case
    return(stats::rexp(n, rate = a))
  }
  # Closed-form solution via quadratic: a*t + (b/2)*t^2 = -log(1-u)
  w <- -log(1 - u)
  # (b/2)*t^2 + a*t - w = 0  =>  t = (-a + sqrt(a^2 + 2*b*w)) / b
  (-a + sqrt(a^2 + 2 * b * w)) / b
}

#' @title Random samples from the Power Xgamma distribution
#' @description Generates \code{n} random observations from the Power Xgamma
#'   distribution with parameters \code{alpha} and \code{beta} using the
#'   inverse-CDF method via numerical root-finding.
#'
#' @param n integer; number of observations.
#' @param alpha positive numeric; first shape parameter.
#' @param beta positive numeric; second shape parameter.
#' @return Numeric vector of length \code{n}.
#' @references Tyagi, S., Kumar, S., Pandey, A., Saha, M., & Bagariya, H.
#'   Power xgamma distribution: Properties and its applications to cancer data.
#'   Int J Stat Reliab Eng. 2022; 9(1): 51-60.
#' @examples
#' set.seed(1)
#' x <- r_pxg(50, alpha = 1.0, beta = 0.8)
#' hist(x, main = "Power Xgamma samples")
#' @export
r_pxg <- function(n, alpha, beta) {
  stopifnot(n > 0, alpha > 0, beta > 0)
  u <- stats::runif(n)
  vapply(u, function(ui) {
    # S(t) = (1 + alpha + alpha*t^(1/beta) + alpha^2*t^(2/beta)/2)*
    #         exp(-alpha*t^(1/beta)) / (1+alpha)
    f <- function(t) {
      v  <- alpha * t^(1 / beta)
      St <- (1 + alpha + v + v^2 / 2) * exp(-v) / (1 + alpha)
      St - (1 - ui)
    }
    res <- suppressWarnings(tryCatch(
      stats::uniroot(f, interval = c(1e-9, 1e4), tol = 1e-8),
      error = function(e) NULL
    ))
    if (is.null(res)) NA_real_ else res$root
  }, numeric(1))
}

#' @title Random samples from the Modified Topp-Leone distribution
#' @description Generates \code{n} random observations from the Modified
#'   Topp-Leone (MTL) distribution with parameter \code{alpha} using the
#'   inverse-CDF method via numerical root-finding.
#'
#' @param n integer; number of observations.
#' @param alpha positive numeric; shape parameter.
#' @return Numeric vector of length \code{n}.
#' @references Singh, B., Tyagi, S., Singh, R. P., & Tyagi, A. (2025).
#'   Modified Topp-Leone distribution: properties, classical and Bayesian
#'   estimation with application to COVID-19 and reliability data.
#'   Thailand Statistician, 23(1), 72-96.
#' @examples
#' set.seed(1)
#' x <- r_mtl(50, alpha = 2.0)
#' hist(x, main = "Modified Topp-Leone samples")
#' @export
r_mtl <- function(n, alpha) {
  stopifnot(n > 0, alpha > 0)
  u <- stats::runif(n)
  vapply(u, function(ui) {
    # F(t) = ((2t + t^2)/(1+t)^2)^alpha => invert numerically
    f <- function(t) {
      ((2 * t + t^2) / (1 + t)^2)^alpha - ui
    }
    res <- suppressWarnings(tryCatch(
      stats::uniroot(f, interval = c(1e-9, 1e4), tol = 1e-8),
      error = function(e) NULL
    ))
    if (is.null(res)) NA_real_ else res$root
  }, numeric(1))
}

#' @title Random samples from the Power Failure Rate distribution
#' @description Generates \code{n} random observations from the Power Failure
#'   Rate (PFR) distribution with parameters \code{a} and \code{k} using the
#'   closed-form inverse-CDF:
#'   \eqn{t = \left(\frac{(k+1)(-\log U)}{a}\right)^{1/(k+1)}}.
#'
#' @param n integer; number of observations.
#' @param a positive numeric; scale parameter.
#' @param k non-negative numeric; shape parameter (\eqn{k \neq -1}).
#' @return Numeric vector of length \code{n}.
#' @references Mugdadi, A. R. (2005). The least squares type estimation of
#'   the parameters in the power hazard function. Applied Mathematics and
#'   Computation, 169(2), 737-748.
#' @examples
#' set.seed(1)
#' x <- r_pfr(100, a = 0.5, k = 1.0)
#' hist(x, main = "Power Failure Rate samples")
#' @export
r_pfr <- function(n, a, k) {
  stopifnot(n > 0, a > 0, k != -1)
  u <- stats::runif(n)
  ((k + 1) * (-log(u)) / a)^(1 / (k + 1))
}

#' @title Generate Random Survival Times from the Gamma Frailty Model
#' @description Generates \code{n} random survival times from the specified
#'   gamma frailty model using the inverse-CDF method.  Seven censoring
#'   mechanisms are supported:
#'   \describe{
#'     \item{\code{"none"}}{Complete (uncensored) data.}
#'     \item{\code{"right"}}{Random right censoring with exponential censoring
#'       times at rate \code{cen_rate}.}
#'     \item{\code{"left"}}{Left censoring at a fixed threshold
#'       \code{left_threshold}.}
#'     \item{\code{"interval"}}{Interval censoring with window width
#'       \code{int_width}.}
#'     \item{\code{"type1"}}{Type-I (time-terminated) censoring: all subjects
#'       observed up to a fixed time \code{cen_time}; those who have not
#'       failed by \code{cen_time} are right-censored at \code{cen_time}.}
#'     \item{\code{"type2"}}{Type-II (failure-terminated) censoring: the
#'       experiment terminates at the \code{r_failures}-th observed failure;
#'       the remaining \eqn{n - r} subjects are right-censored at that time.}
#'     \item{\code{"progressive"}}{Progressive Type-II censoring: at each of
#'       the first \code{length(prog_scheme)} failure times, \code{prog_scheme[j]}
#'       surviving units are randomly withdrawn.}
#'     \item{\code{"progressive_type1"}}{Progressive Type-I censoring: at each
#'       pre-specified time in \code{prog_times}, \code{prog_scheme[j]} surviving
#'       units are randomly withdrawn; the rest are observed until failure.}
#'   }
#'
#' @param n integer; number of subjects.
#' @param baseline character; baseline distribution name. One of
#'   \code{"arvind"}, \code{"lindley"}, \code{"lfr"}, \code{"pxg"},
#'   \code{"mtl"}, \code{"pfr"}.
#' @param par numeric vector of true baseline parameters.
#' @param x numeric matrix of covariates (default: no covariates).
#' @param beta numeric vector of true regression coefficients.
#' @param theta positive numeric; true frailty variance.
#' @param cen_type character; censoring mechanism. One of \code{"none"},
#'   \code{"right"}, \code{"left"}, \code{"interval"}, \code{"type1"},
#'   \code{"type2"}, \code{"progressive"}, \code{"progressive_type1"}.
#' @param cen_rate positive numeric; exponential censoring rate used for
#'   \code{"right"} and \code{"progressive"} censoring (default 0.2).
#' @param left_threshold numeric; fixed left-censoring threshold (used when
#'   \code{cen_type = "left"}).  Defaults to the 20th percentile of the
#'   true event times.
#' @param int_width positive numeric; width of interval-censoring windows
#'   (used when \code{cen_type = "interval"}).  Defaults to the 15th
#'   percentile of the true event times.
#' @param cen_time positive numeric; fixed censoring time for Type-I
#'   censoring (\code{cen_type = "type1"}).  Defaults to the 70th percentile
#'   of the true event times.
#' @param r_failures positive integer; number of failures to observe before
#'   terminating the study for Type-II censoring
#'   (\code{cen_type = "type2"}).  Defaults to \eqn{\lfloor 0.7n \rfloor}.
#' @param prog_scheme integer vector; for \code{cen_type = "progressive"},
#'   the number of units withdrawn at each of the first
#'   \code{length(prog_scheme)} failure times.  For
#'   \code{cen_type = "progressive_type1"}, the number of units withdrawn at
#'   each time in \code{prog_times}.  Defaults to a vector of 1s.
#' @param prog_times positive numeric vector; pre-specified withdrawal times
#'   for Progressive Type-I censoring (\code{cen_type = "progressive_type1"}).
#'   Defaults to the 25th, 50th, and 75th percentiles of the true event times.
#' @return A data frame with columns:
#'   \describe{
#'     \item{time}{event or censoring time.}
#'     \item{time2}{right end of interval (only for
#'       \code{cen_type = "interval"}, otherwise \code{NA}).}
#'     \item{status}{\code{1} = exact event, \code{0} = right-censored
#'       (includes Type-I, Type-II, and progressive withdrawals),
#'       \code{2} = left-censored, \code{3} = interval-censored.}
#'   }
#'   plus any covariate columns from \code{x}.
#' @examples
#' set.seed(42)
#' # Random right censoring
#' dat <- r_gamma_frailty(n = 100, baseline = "arvind", par = 0.5,
#'                         theta = 0.3, cen_type = "right", cen_rate = 0.2)
#' head(dat)
#'
#' # Type-I censoring (fixed censoring time)
#' dat_t1 <- r_gamma_frailty(n = 100, baseline = "arvind", par = 0.5,
#'                            theta = 0.3, cen_type = "type1", cen_time = 2.0)
#' table(dat_t1$status)   # 0 = censored at 2.0, 1 = failed before 2.0
#'
#' # Type-II censoring (fixed failure count)
#' dat_t2 <- r_gamma_frailty(n = 100, baseline = "arvind", par = 0.5,
#'                            theta = 0.3, cen_type = "type2", r_failures = 70L)
#' table(dat_t2$status)   # exactly 70 events (status=1)
#'
#' # Progressive Type-I censoring
#' dat_pt1 <- r_gamma_frailty(n = 100, baseline = "arvind", par = 0.5,
#'                             theta = 0.3, cen_type = "progressive_type1",
#'                             prog_times = c(1, 2, 3), prog_scheme = c(5L, 5L, 5L))
#' table(dat_pt1$status)
#' @export
r_gamma_frailty <- function(n, baseline, par, x = matrix(nrow = n, ncol = 0),
                             beta = numeric(0), theta,
                             cen_type  = c("none", "right", "left",
                                           "interval", "type1", "type2",
                                           "progressive", "progressive_type1"),
                             cen_rate        = 0.2,
                             left_threshold  = NULL,
                             int_width       = NULL,
                             cen_time        = NULL,
                             r_failures      = NULL,
                             prog_scheme     = NULL,
                             prog_times      = NULL) {

  cen_type <- match.arg(cen_type)
  x        <- as.matrix(x)
  eta      <- .eta(x, beta)

  # --- Generate true event times via inverse-CDF ---
  u      <- stats::runif(n)
  t_true <- vapply(seq_len(n), function(i) {
    f <- function(tv) {
      gamma_frailty_functions(tv, eta[i], theta, baseline, par)$S - (1 - u[i])
    }
    res <- suppressWarnings(tryCatch(
      stats::uniroot(f, interval = c(1e-9, 1e5), tol = 1e-8),
      error = function(e) NULL
    ))
    if (is.null(res)) NA_real_ else res$root
  }, numeric(1))

  # Replace failed draws with max observed (treat as right-censored later)
  na_idx           <- is.na(t_true)
  t_true[na_idx]   <- max(t_true, na.rm = TRUE) * 1.1

  # --- Apply censoring ---
  time   <- t_true
  time2  <- rep(NA_real_, n)
  status <- rep(1L, n)

  if (cen_type == "right") {
    c_time <- stats::rexp(n, rate = cen_rate)
    cen    <- t_true > c_time
    time[cen]   <- c_time[cen]
    status[cen] <- 0L

  } else if (cen_type == "left") {
    lt <- if (is.null(left_threshold)) stats::quantile(t_true, 0.2) else left_threshold
    cen <- t_true < lt
    time[cen]   <- lt
    status[cen] <- 2L

  } else if (cen_type == "interval") {
    iw <- if (is.null(int_width)) stats::quantile(t_true, 0.15) else int_width
    # Randomly assign ~30% as interval-censored
    int_idx <- sample(n, size = floor(0.3 * n))
    # right-censor ~20%
    rc_idx  <- sample(setdiff(seq_len(n), int_idx), size = floor(0.2 * n))
    # interval: [floor(t/iw)*iw, ceil(t/iw)*iw]
    t1         <- floor(t_true[int_idx] / iw) * iw
    t2_val     <- t1 + iw
    time[int_idx]  <- pmax(t1, 1e-9)
    time2[int_idx] <- t2_val
    status[int_idx] <- 3L
    # right censoring
    c_time_rc       <- stats::rexp(length(rc_idx), rate = cen_rate)
    time[rc_idx]    <- pmin(t_true[rc_idx], c_time_rc)
    status[rc_idx]  <- ifelse(t_true[rc_idx] <= c_time_rc, 1L, 0L)

  } else if (cen_type == "type1") {
    # Type-I (time-terminated) censoring: all subjects censored at fixed time cen_time
    if (is.null(cen_time))
      cen_time <- unname(stats::quantile(t_true, 0.7))
    cen <- t_true > cen_time
    time[cen]   <- cen_time
    status[cen] <- 0L

  } else if (cen_type == "type2") {
    # Type-II (failure-terminated) censoring: terminate after r_failures-th event
    if (is.null(r_failures))
      r_failures <- max(1L, floor(0.7 * n))
    r_failures <- min(as.integer(r_failures), n)
    ord        <- order(t_true)
    # Time of the r_failures-th failure
    r_th_time  <- t_true[ord[r_failures]]
    cen        <- t_true > r_th_time
    time[cen]   <- r_th_time
    status[cen] <- 0L

  } else if (cen_type == "progressive") {
    # Progressive Type-II: pre-specified scheme removes items at observed failures
    if (is.null(prog_scheme)) prog_scheme <- rep(1L, min(10L, n %/% 5L))
    # Sort by t_true; at each of the first m failure times, remove prog_scheme[j] units
    ord    <- order(t_true)
    m      <- length(prog_scheme)
    removed <- logical(n)
    for (j in seq_len(m)) {
      fail_pos <- ord[j]
      # Find the next prog_scheme[j] not-yet-removed units after this failure
      remaining_idx <- ord[which(!removed[ord] & ord > fail_pos)]
      to_remove     <- head(remaining_idx, prog_scheme[j])
      removed[to_remove] <- TRUE
    }
    status[removed] <- 0L
    time[removed]   <- t_true[removed]  # censored at their (unobserved) time

  } else if (cen_type == "progressive_type1") {
    # Progressive Type-I (time-terminated): withdraw units at pre-specified times
    if (is.null(prog_times))
      prog_times <- unname(stats::quantile(t_true, c(0.25, 0.50, 0.75)))
    prog_times <- sort(prog_times)
    m <- length(prog_times)
    if (is.null(prog_scheme))
      prog_scheme <- rep(max(1L, floor(n / (3L * m))), m)
    prog_scheme <- as.integer(prog_scheme)

    # Track which units are still at risk (neither failed nor previously withdrawn)
    still_at_risk <- rep(TRUE, n)

    for (jj in seq_len(m)) {
      tau_j <- prog_times[jj]
      # Mark units that failed before tau_j as no longer at risk
      still_at_risk[t_true <= tau_j & status == 1L] <- FALSE
      # Eligible: still at risk AND would fail AFTER tau_j
      eligible  <- which(still_at_risk & t_true > tau_j)
      n_remove  <- min(prog_scheme[jj], length(eligible))
      if (n_remove > 0L) {
        to_remove <- sample(eligible, n_remove)
        time[to_remove]   <- tau_j
        status[to_remove] <- 0L              # right-censored at tau_j
        still_at_risk[to_remove] <- FALSE    # no longer at risk
      }
    }
    # Remaining at-risk units keep their true failure times (status stays 1)
  }

  # Mark originally failed draws as right-censored
  status[na_idx] <- 0L

  res <- data.frame(time = time, time2 = time2, status = status)
  if (ncol(x) > 0) {
    xdf <- as.data.frame(x)
    colnames(xdf) <- if (!is.null(colnames(x))) colnames(x) else paste0("X", seq_len(ncol(x)))
    res <- cbind(res, xdf)
  }
  res
}
