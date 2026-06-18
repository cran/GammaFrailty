# Internal utility helpers for GammaFrailty package
# These functions are NOT exported.

## ---- Parameter bookkeeping ----

# Number of baseline parameters
.n_par_base <- function(baseline) {
  switch(baseline,
    arvind  = 1L,
    lindley = 1L,
    mtl     = 1L,
    lfr     = 2L,
    pxg     = 2L,
    pfr     = 2L,
    stop(paste("Unknown baseline:", baseline))
  )
}

# Names of baseline parameters (on original scale)
.base_par_names <- function(baseline) {
  switch(baseline,
    arvind  = "alpha",
    lindley = "lambda",
    mtl     = "alpha",
    lfr     = c("a", "b"),
    pxg     = c("alpha", "beta"),
    pfr     = c("a", "k"),
    stop(paste("Unknown baseline:", baseline))
  )
}

# Human-readable baseline name
.base_label <- function(baseline) {
  switch(baseline,
    arvind  = "Arvind",
    lindley = "Lindley",
    mtl     = "Modified Topp-Leone",
    lfr     = "Linear Failure Rate",
    pxg     = "Power Xgamma",
    pfr     = "Power Failure Rate",
    baseline
  )
}

## ---- Safe math ----

# Numerically safe log (avoids -Inf)
.safe_log <- function(x, eps = .Machine$double.eps) {
  log(pmax(x, eps))
}

# Clamp x to (eps, 1 - eps)
.clamp01 <- function(x, eps = .Machine$double.eps) {
  pmax(eps, pmin(1 - eps, x))
}

## ---- Extract fitted parameters from a gamma_frailty_fit object ----

.extract_params <- function(fit) {
  est       <- fit$raw_est
  n_base    <- .n_par_base(fit$baseline)
  n_cov     <- ncol(fit$x)
  par_base  <- exp(est[seq_len(n_base)])
  beta      <- if (n_cov > 0) est[(n_base + 1):(length(est) - 1)] else numeric(0)
  theta     <- exp(est[length(est)])
  list(par_base = par_base, beta = beta, theta = theta,
       n_base = n_base, n_cov = n_cov)
}

## ---- Compute eta (linear predictor) ----

.eta <- function(x, beta) {
  x <- as.matrix(x)
  if (length(beta) == 0 || ncol(x) == 0) {
    return(rep(1.0, nrow(x)))
  }
  as.vector(exp(x %*% beta))
}

## ---- P-value from t-statistic ----

.pval_t <- function(t_stat, df) {
  2 * stats::pt(-abs(t_stat), df = df)
}

## ---- Significance stars ----

.sig_stars <- function(pvals) {
  vapply(pvals, function(p) {
    if (is.na(p))   return(" ")
    if (p < 0.001)  return("***")
    if (p < 0.01)   return("**")
    if (p < 0.05)   return("*")
    if (p < 0.1)    return(".")
    " "
  }, character(1))
}
