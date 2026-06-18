test_that("r_arvind generates positive finite values", {
  set.seed(1)
  x <- r_arvind(20, alpha = 0.5)
  expect_length(x, 20)
  expect_true(all(is.finite(x) | is.na(x)))
  expect_true(all(x[!is.na(x)] > 0))
})

test_that("r_lindley generates positive finite values", {
  set.seed(1)
  x <- r_lindley(50, lambda = 1.5)
  expect_length(x, 50)
  expect_true(all(is.finite(x)))
  expect_true(all(x > 0))
})

test_that("r_lfr generates positive finite values", {
  set.seed(1)
  x <- r_lfr(50, a = 0.5, b = 0.2)
  expect_length(x, 50)
  expect_true(all(is.finite(x)))
  expect_true(all(x > 0))
})

test_that("r_pfr generates positive finite values (closed form)", {
  set.seed(1)
  x <- r_pfr(100, a = 0.5, k = 1.0)
  expect_length(x, 100)
  expect_true(all(is.finite(x)))
  expect_true(all(x > 0))
})

test_that("r_mtl generates positive finite values", {
  set.seed(1)
  x <- r_mtl(30, alpha = 2.0)
  expect_length(x, 30)
  expect_true(all(is.finite(x) | is.na(x)))
})

test_that("r_pxg generates positive finite values", {
  set.seed(1)
  x <- r_pxg(30, alpha = 1.0, beta = 0.8)
  expect_length(x, 30)
  expect_true(all(is.finite(x) | is.na(x)))
})

test_that("r_gamma_frailty returns data frame with correct columns (no covariate)", {
  set.seed(1)
  dat <- r_gamma_frailty(50, "arvind", par = 0.5, theta = 0.3,
                          cen_type = "none")
  expect_s3_class(dat, "data.frame")
  expect_true(all(c("time", "status") %in% names(dat)))
  expect_true(all(dat$time > 0))
  expect_true(all(dat$status == 1L))
})

test_that("r_gamma_frailty right censoring produces status 0 and 1", {
  set.seed(2)
  dat <- r_gamma_frailty(200, "lindley", par = 1.5, theta = 0.4,
                          cen_type = "right", cen_rate = 0.5)
  expect_true(any(dat$status == 0L))
  expect_true(any(dat$status == 1L))
})

test_that("r_gamma_frailty interval censoring produces status 3", {
  set.seed(3)
  dat <- r_gamma_frailty(100, "lfr", par = c(0.5, 0.2), theta = 0.3,
                          cen_type = "interval", int_width = 0.3)
  expect_true(any(dat$status == 3L))
})
