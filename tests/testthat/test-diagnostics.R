# residuals_frailty and influence_frailty

make_fit_diag <- function(seed = 5) {
  set.seed(seed)
  dat <- r_gamma_frailty(80, "lfr", par = c(0.5, 0.2), theta = 0.4,
                          x = matrix(rnorm(80), ncol = 1),
                          beta = 0.5,
                          cen_type = "right", cen_rate = 0.25)
  suppressWarnings(
    fit_gamma_frailty(dat$time, dat$status, dat[, 4, drop = FALSE],
                       baseline = "lfr")
  )
}

test_that("residuals_frailty returns list of correct length vectors", {
  fit <- make_fit_diag()
  res <- residuals_frailty(fit)
  n   <- fit$n
  expect_length(res$cox_snell,    n)
  expect_length(res$martingale,   n)
  expect_length(res$deviance,     n)
  expect_length(res$raw,          n)
  expect_length(res$standardized, n)
  expect_length(res$studentized,  n)
  expect_length(res$fitted_S,     n)
})

test_that("Cox-Snell residuals are non-negative", {
  fit <- make_fit_diag()
  res <- residuals_frailty(fit)
  expect_true(all(res$cox_snell >= 0))
})

test_that("Fitted survival is in [0, 1]", {
  fit <- make_fit_diag()
  res <- residuals_frailty(fit)
  expect_true(all(res$fitted_S >= 0 & res$fitted_S <= 1))
})

test_that("Fit metrics are finite", {
  fit <- make_fit_diag()
  res <- residuals_frailty(fit)
  expect_true(is.finite(res$MSE))
  expect_true(is.finite(res$RMSE))
  expect_true(is.finite(res$MAE))
  expect_true(is.finite(res$R_square))
  expect_true(is.finite(res$KS_stat))
})

test_that("influence_frailty returns correct lengths", {
  fit <- make_fit_diag()
  inf <- influence_frailty(fit)
  n   <- fit$n
  expect_length(inf$leverage,       n)
  expect_length(inf$std_residuals,  n)
  expect_length(inf$stu_residuals,  n)
  expect_length(inf$cooks_distance, n)
  expect_length(inf$DFFITS,         n)
})

test_that("Leverage values are in [0, 1]", {
  fit <- make_fit_diag()
  inf <- influence_frailty(fit)
  expect_true(all(inf$leverage >= 0 & inf$leverage <= 1 + 1e-8))
})

test_that("Cook's distances are non-negative", {
  fit <- make_fit_diag()
  inf <- influence_frailty(fit)
  expect_true(all(inf$cooks_distance >= 0 | !is.finite(inf$cooks_distance)))
})

test_that("DFBETAS matrix has correct dimensions when covariates present", {
  fit <- make_fit_diag()
  inf <- influence_frailty(fit)
  expect_equal(dim(inf$DFBETAS), c(fit$n, fit$n_cov))
})

test_that("diagnostics_table has correct number of columns", {
  fit <- make_fit_diag()
  tbl <- diagnostics_table(fit)
  expect_s3_class(tbl, "data.frame")
  expect_equal(nrow(tbl), fit$n)
  # At minimum: time, status, fitted_S, 4 residual types, leverage, cooks, DFFITS
  expect_gte(ncol(tbl), 11)
})
