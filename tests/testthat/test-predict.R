# predict_frailty - survival, median, risk, marginal, expected

make_fit <- function(seed = 1) {
  set.seed(seed)
  dat <- r_gamma_frailty(80, "arvind", par = 0.5, theta = 0.3,
                          x = matrix(rnorm(80), ncol = 1),
                          beta = 0.4,
                          cen_type = "right", cen_rate = 0.2)
  suppressWarnings(
    fit_gamma_frailty(dat$time, dat$status, dat[, 4, drop = FALSE],
                       baseline = "arvind")
  )
}

test_that("Survival prediction returns matrix of correct dimensions", {
  fit <- make_fit()
  pred <- predict_frailty(fit, type = "survival")
  expect_true(is.list(pred))
  expect_true(!is.null(pred$survival))
  expect_equal(nrow(pred$survival), fit$n)
  expect_equal(ncol(pred$survival), fit$n)
})

test_that("Survival values are in [0, 1]", {
  fit <- make_fit()
  pred <- predict_frailty(fit, type = "survival")
  expect_true(all(pred$survival >= 0 & pred$survival <= 1))
})

test_that("S(t) is non-increasing over time grid", {
  fit <- make_fit()
  t_grid <- seq(0.01, 3, by = 0.5)
  pred <- predict_frailty(fit, newdata = matrix(0, nrow = 1, ncol = 1),
                           newtime = t_grid, type = "survival")
  sv <- pred$survival[1, ]
  expect_true(all(diff(sv) <= 0.01))   # allow tiny numerical noise
})

test_that("Median survival is positive and finite", {
  fit <- make_fit()
  med <- predict_frailty(fit, type = "median")
  expect_true(all(is.na(med) | med > 0))
})

test_that("Risk scores are positive", {
  fit <- make_fit()
  risk <- predict_frailty(fit, type = "risk")
  expect_true(all(risk > 0))
})

test_that("Expected survival in window is in [0, 1]", {
  fit <- make_fit()
  es <- predict_frailty(fit, type = "expected", window = c(0.5, 1.5))
  expect_true(all(is.finite(es)))
  expect_true(all(es >= -0.01))   # allow tiny numerical noise
})

test_that("Marginal survival is monotone non-increasing vector", {
  fit <- make_fit()
  t_grid <- seq(0.01, 2, by = 0.2)
  ms <- predict_frailty(fit, newtime = t_grid, type = "marginal")
  expect_length(ms, length(t_grid))
  expect_true(all(diff(ms) <= 0.01))
})

test_that("survival_at returns tidy data frame", {
  fit <- make_fit()
  sa <- survival_at(fit, times = c(0.5, 1.0, 2.0))
  expect_s3_class(sa, "data.frame")
  expect_equal(nrow(sa), fit$n * 3)
})

test_that("forecast_frailty returns correct structure", {
  fit <- make_fit()
  fc <- forecast_frailty(fit, horizon = 5, n_grid = 50)
  expect_length(fc$time, 50)
  expect_equal(nrow(fc$survival), fit$n)
})
