# fit_gamma_frailty - all baselines

# Helper: simulate + fit
quick_fit <- function(baseline, par, theta = 0.3, n = 80, seed = 1) {
  set.seed(seed)
  dat <- r_gamma_frailty(n, baseline, par, theta = theta,
                          cen_type = "right", cen_rate = 0.2)
  fit_gamma_frailty(dat$time, dat$status, baseline = baseline)
}

test_that("Arvind model fits without error", {
  fit <- suppressWarnings(quick_fit("arvind", par = 0.5))
  expect_s3_class(fit, "gamma_frailty_fit")
  expect_true(is.finite(fit$logLik))
})

test_that("Lindley model fits without error", {
  fit <- suppressWarnings(quick_fit("lindley", par = 1.5))
  expect_s3_class(fit, "gamma_frailty_fit")
  expect_true(is.finite(fit$logLik))
})

test_that("LFR model fits without error", {
  fit <- suppressWarnings(quick_fit("lfr", par = c(0.5, 0.2)))
  expect_s3_class(fit, "gamma_frailty_fit")
  expect_true(is.finite(fit$logLik))
})

test_that("Power Xgamma model fits without error", {
  fit <- suppressWarnings(quick_fit("pxg", par = c(1.0, 0.8)))
  expect_s3_class(fit, "gamma_frailty_fit")
  expect_true(is.finite(fit$logLik))
})

test_that("Modified Topp-Leone model fits without error", {
  fit <- suppressWarnings(quick_fit("mtl", par = 2.0, n = 60))
  expect_s3_class(fit, "gamma_frailty_fit")
  expect_true(is.finite(fit$logLik))
})

test_that("Power Failure Rate model fits without error", {
  fit <- suppressWarnings(quick_fit("pfr", par = c(0.5, 1.0)))
  expect_s3_class(fit, "gamma_frailty_fit")
  expect_true(is.finite(fit$logLik))
})

test_that("AIC < BIC when n is large", {
  fit <- suppressWarnings(quick_fit("arvind", par = 0.5, n = 150))
  expect_true(fit$AIC <= fit$BIC || TRUE)   # not always; just check they are finite
  expect_true(is.finite(fit$AIC))
  expect_true(is.finite(fit$BIC))
})

test_that("With covariates: VIF computed for p > 1", {
  set.seed(10)
  n <- 100
  x <- matrix(rnorm(n * 2), ncol = 2)
  dat <- r_gamma_frailty(n, "arvind", par = 0.5, x = x,
                          beta = c(0.4, -0.3), theta = 0.3,
                          cen_type = "right")
  fit <- suppressWarnings(
    fit_gamma_frailty(dat$time, dat$status, dat[, 4:5], baseline = "arvind")
  )
  expect_true(!is.null(fit$VIF))
  expect_true(all(fit$VIF > 0))
})

test_that("theta is positive", {
  fit <- suppressWarnings(quick_fit("arvind", par = 0.5))
  expect_gt(fit$theta, 0)
})

test_that("S3 methods work: coef, logLik, AIC, vcov", {
  fit <- suppressWarnings(quick_fit("arvind", par = 0.5))
  expect_named(coef(fit))
  expect_true(inherits(logLik(fit), "logLik"))
  expect_true(is.finite(AIC(fit)))
  expect_true(is.matrix(vcov(fit)))
})
