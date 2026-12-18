test_that("the recursive characteristic function matches its closed form", {
  u <- seq(0.1, 1, length.out = 20L)
  y <- c(-3, -1, 0, 1, 8)
  cf <- stable_cf_recursive(y, c(0, u), c_gain = 1, c_h = 0.2, a_h = 0.2)
  expected <- vapply(c(0, u), function(t) {
    mean(exp(1i * t * y) * exp(-0.5 * (t * 0.2 * seq_along(y)^(-0.2))^2))
  }, complex(1L))
  expect_equal(cf$phi, expected)
  expect_identical(cf$phi[1], 1 + 0i)
  expect_equal(cf$weight, 1)
})

test_that("Fourier transforms of the kernels are continuous near zero", {
  z <- c(0.0799, 0.0801)
  for (k in c("epanechnikov", "uniform")) {
    v <- stable_kernel_fourier(z, k)
    expect_lt(abs(diff(v)), 1e-4)
  }
  expect_equal(stable_kernel_fourier(0, "gaussian"), 1)
  expect_equal(stable_kernel_fourier(0, "uniform"), 1)
  expect_equal(stable_kernel_fourier(0, "epanechnikov"), 1)
})

test_that("the phase regression is exact and never projected", {
  u <- seq(0.1, 1, length.out = 20L)
  phase <- 1.2 * 0.7^1.7 * tanpi(1.7 / 2) * u^1.7
  fit <- EstimStableSDE:::.stable_phase_regression(u, phase, 1.7, 0.7,
                                                   location = "zero")
  expect_equal(fit$beta, 1.2)
})

test_that("the phase is unwrapped", {
  u <- seq(0, 6, length.out = 60)
  expect_equal(stable_unwrap_phase(exp(2i * u)), 2 * u)
  expect_error(stable_unwrap_phase(c(1 + 0i, 0 + 0i)))
})

test_that("Euler residuals keep the large increments", {
  r <- make_euler_residuals(c(0, 1, 1001), 0.1, b_hat = c(0, 0),
                            phi = function(x) 1)
  expect_equal(r$H, c(1, 1000))
  r2 <- make_euler_residuals(c(0, 1, 3), 0.5, b_hat = function(x) 2 * x,
                             phi = function(x) 2)
  expect_equal(r2$H, c((1 - 0) / 2, (2 - 2 * 1 * 0.5) / 2))
  expect_error(make_euler_residuals(c(0, 1, 3), 0.5, b_hat = 1))
  expect_error(make_euler_residuals(c(0, 1, 3), 0.5, b_hat = c(0, 0),
                                    phi = function(x) 0))
})

test_that("the empirical and theoretical characteristic functions agree", {
  set.seed(42)
  y <- stabledist::rstable(4000, alpha = 1.6, beta = 0.3, gamma = 1,
                           delta = 0, pm = 1)
  u <- c(0.25, 0.5, 1)
  expect_lt(max(Mod(stable_cf_empirical(y, u) -
                      stable_cf_true(u, 1.6, 0.3, 1))), 0.06)
})

test_that("the parameters of a stable sample are recovered", {
  set.seed(42)
  y <- stabledist::rstable(4000, alpha = 1.6, beta = 0.3, gamma = 2,
                           delta = 1, pm = 1)
  for (method in c("empirical", "recursive")) {
    fit <- estimate_stable_cf(y, method = method, location = "free")
    expect_lt(abs(fit$alpha - 1.6), 0.15)
    expect_lt(abs(fit$gamma - 2), 0.3)
    expect_true(fit$diagnostics$valid_model)
    expect_identical(fit$n, 4000L)
  }
  expect_error(estimate_stable_cf(y[1:10]))
})

test_that("the scale of the noise is deduced from the residuals", {
  set.seed(1)
  dt <- 0.01
  H <- 0.3 * stabledist::rstable(3000, alpha = 1.7, beta = 0,
                                 gamma = dt^(1 / 1.7), delta = 0, pm = 1)
  fit <- estimate_stable_noise(H, dt, method = "empirical")
  expect_equal(fit$rho, fit$gamma / dt^(1 / fit$alpha))
  expect_lt(abs(fit$alpha - 1.7), 0.15)
  expect_lt(abs(fit$rho - 0.3), 0.1)
  expect_identical(fit$delta, 0)
})
