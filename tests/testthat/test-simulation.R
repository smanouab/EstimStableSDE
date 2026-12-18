test_that("rstable_process returns a consistent path", {
  sim <- rstable_process(n_steps = 1000L, a = 1.7, b = 0.5, g = 1, m = 0,
                         seed = 124)
  expect_length(sim$time, 1001L)
  expect_length(sim$path, 1001L)
  expect_length(sim$increments, 1000L)
  expect_identical(sim$path[1], 0)
  expect_equal(diff(sim$time), rep(sim$dt, 1000L))
  expect_equal(diff(sim$path), sim$increments)
  expect_true(all(is.finite(sim$path)))
})

test_that("S1 and S0 parameterisations describe the same increments", {
  sim <- rstable_process(n_steps = 100L, a = 1.7, b = 0.5, seed = 124)
  p <- sim$increment_parameters
  q <- c(-2, 0, 2)
  p_s1 <- stabledist::pstable(q, alpha = p$alpha, beta = p$beta,
                              gamma = p$gamma, delta = p$delta_s1, pm = 1)
  p_s0 <- stabledist::pstable(
    q, alpha = p$alpha, beta = p$beta, gamma = p$gamma, pm = 0,
    delta = p$delta_s1 + p$beta * p$gamma * tan(pi * p$alpha / 2)
  )
  expect_equal(p_s1, p_s0, tolerance = 1e-6)

  sim0 <- rstable_process(n_steps = 100L, a = 1.7, b = 0.5, pm = 0, seed = 124)
  expect_equal(sim0$increment_parameters$delta_sim,
               p$beta * p$gamma * tan(pi * p$alpha / 2))
})

test_that("rstable_process validates its arguments", {
  expect_error(rstable_process(n_steps = 0))
  expect_error(rstable_process(a = 2.5))
  expect_error(rstable_process(b = 2))
  expect_error(rstable_process(start = 1, stop = 0))
  expect_error(rstable_process(seed = -1))
})

test_that("Euler_scheme satisfies the Euler recursion", {
  b <- function(x, t) 2.5 * (0.05 - x)
  sig <- function(x) 0.2
  n <- 500L
  sim <- Euler_scheme(b, sig, N = n, dt = n^(-0.45), alpha = 1.7,
                      x0 = 0.05, seed = 124)
  expect_s3_class(sim, "stable_euler_simulation")
  expect_length(sim$X, n + 1L)
  expect_length(sim$time, n + 1L)
  expect_identical(sim$X[1L], 0.05)
  expect_equal(diff(sim$time), rep(sim$dt, n))
  expect_identical(sim$increments, sim$increments_original)
  expect_identical(sim$increments, sim$increments_used)
  expect_equal(diff(sim$X),
               sim$drift_left * sim$dt + sim$sigma_left * sim$increments)

  # Same path when the same increments are supplied
  sim2 <- Euler_scheme(b, sig, N = n, dt = sim$dt, alpha = 1.7,
                       x0 = 0.05, increments = sim$increments)
  expect_equal(sim$X, sim2$X)
})

test_that("Euler_scheme keeps all the increments, including large jumps", {
  z <- c(0.1, -100, 200, -0.3)
  test <- Euler_scheme(function(x, t) 0, function(x) 2,
                       N = length(z), dt = 0.1, increments = z)
  expect_identical(test$increments, z)
  expect_equal(test$X, c(0, cumsum(2 * z)))
})

test_that("Euler_scheme validates its arguments", {
  b <- function(x, t) -x
  sig <- function(x) 1
  expect_error(Euler_scheme(b, sig, stop = 1, dt = 0.1))
  expect_error(Euler_scheme(1, sig))
  expect_error(Euler_scheme(b, sig, hist = TRUE))
  expect_warning(Euler_scheme(b, sig, N = 3, increments = c(1, 2, 3), seed = 1))
})
