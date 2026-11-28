test_that("recursive_drift matches the explicit sum when gamma_k = 1/k", {
  obs_test <- c(0, 0.2, -0.1, 0.3, 1e6)
  x_test <- c(0, 0.1, 1e9)
  fit <- recursive_drift(obs_test, x_test, a = 0.1, d = 0.45,
                         c_gamma = 1, return_history = TRUE)
  W <- vapply(seq_len(fit$n), function(k) {
    kernel_epanechnikov((x_test - obs_test[k]) / fit$h_k[k]) / fit$h_k[k]
  }, numeric(length(x_test)))
  m_ref <- as.vector(W %*% diff(obs_test)) / fit$n
  f_ref <- rowMeans(W)
  b_ref <- rep(NA_real_, length(x_test))
  b_ref[f_ref > 0] <- m_ref[f_ref > 0] / (fit$delta * f_ref[f_ref > 0])

  expect_s3_class(fit, "recursive_stable_drift")
  expect_equal(fit$m_n, m_ref)
  expect_equal(fit$f_n, f_ref)
  expect_equal(fit$b_n, b_ref)
  expect_true(is.na(fit$b_n[3L]))
  expect_equal(dim(fit$b_history), c(4L, 3L))
  expect_equal(fit$b_history[4L, ], fit$b_n, ignore_attr = TRUE)

  # The value of alpha does not change the estimator
  fit_known <- recursive_drift(obs_test, x_test, alpha = 1.7, a = 0.1, d = 0.45)
  expect_identical(fit$b_n, fit_known$b_n)
})

test_that("a very small but positive density is not excluded", {
  expect_equal(EstimStableSDE:::.drift_ratio(2e-15, 1e-15, 0.5), 4)
  expect_true(is.na(EstimStableSDE:::.drift_ratio(1, 0, 0.5)))
})

test_that("kernel_drift_batch is the Nadaraya-Watson ratio", {
  obs <- c(0, 0.2, -0.1, 0.3, 0.1)
  x <- c(0, 0.1)
  h <- 0.5; delta <- 0.2
  nw <- kernel_drift_batch(obs, x, h = h, delta = delta)
  W <- vapply(1:4, function(k) kernel_epanechnikov((x - obs[k]) / h), numeric(2))
  expect_equal(nw$b_n, as.vector(W %*% diff(obs)) / (delta * rowSums(W)))
})

test_that("error measures do not silently drop undefined estimates", {
  expect_true(is.na(drift_error_metrics(c(1, NA_real_), c(0, 0))$RMSE))
  expect_identical(
    drift_error_metrics(c(1, NA_real_), c(0, 0), na.rm = TRUE)$RMSE, 1
  )
  m <- drift_error_metrics(c(0.1, 0.9, 2.2, 3), c(0, 1, 2, 3))
  expect_equal(m$RMSE, sqrt(mean(c(0.1, -0.1, 0.2, 0)^2)))
  expect_equal(m$MAE, 0.1)
  expect_equal(m$MaxAE, 0.2)
})

test_that("the conditions on the tuning sequences are checked", {
  expect_silent(validate_assumption_2_5(alpha = 1.7, a = 0.2, d = 0.5))
  expect_silent(validate_assumption_2_5(a = 0.2, d = 0.5))
  expect_error(validate_assumption_2_5(alpha = 2.5, a = 0.2, d = 0.5))
  expect_error(validate_assumption_2_5(alpha = 1.7, a = 0.3, d = 0.5))
  expect_error(validate_assumption_2_5(a = 0.2, d = 0.3))
  expect_error(validate_assumption_2_5(a = 0.2, d = 0.5, c_gamma = 0.3))
  expect_error(validate_assumption_2_5(a = 0.2, d = 0.5, c_h = 0))

  tun <- drift_tuning_sequences(n = 10, a = 0.2, d = 0.5, c_h = 0.3)
  expect_equal(tun$delta, 10^(-0.5))
  expect_equal(tun$gamma_k, 1 / (1:10))
  expect_equal(tun$h_k, 0.3 * (1:10)^(-0.2))
  expect_error(recursive_drift(c(0, 1, 2, 3), 0, a = 0.2, d = 0.5, delta = 0.1))
})

test_that("kernels are vectorised and non-negative", {
  u <- c(-2, -1, 0, 0.5, 1, 2)
  expect_equal(kernel_epanechnikov(u), c(0, 0, 0.75, 0.5625, 0, 0))
  expect_equal(kernel_uniform(u), c(0, 0.5, 0.5, 0.5, 0.5, 0))
  expect_equal(kernel_gaussian(u), dnorm(u))
})
