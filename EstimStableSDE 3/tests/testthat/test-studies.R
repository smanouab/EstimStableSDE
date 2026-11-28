test_that("drift_rmse_study returns the documented structure", {
  res <- drift_rmse_study(
    n_values = c(200, 300), d_values = c(0.40, 0.45), M = 2,
    alpha_true = 1.7, beta_true = 0,
    drift = function(x, t) 0.5 - x, sig = function(x) 0.2,
    b_true = function(x) 0.5 - x, x0 = 0.5,
    a = 0.15, c_gamma = 1, c_h = 1, seed = 1
  )
  expect_s3_class(res, "drift_rmse_study")
  expect_named(res, c("summary", "repetitions", "errors", "configuration"))
  expect_equal(nrow(res$summary), 4L)
  expect_equal(nrow(res$repetitions), 8L)
  expect_identical(res$repetitions$seed, 1:8)
  expect_named(drift_rmse_table(res),
               c("d", "n", "RMSE_recursive", "RMSE_nadaraya"))
  expect_equal(nrow(drift_rmse_table_for_d(res, 0.45)), 2L)
  expect_error(drift_rmse_table_for_d(res, 0.99))
  expect_named(drift_coverage_table(res),
               c("d", "n", "valid_repetitions", "M", "mean_coverage"))
  expect_equal(nrow(drift_coverage_table_for_d(res, 0.40)), 2L)

  # The summary columns are means of the squared spatial errors
  first <- res$repetitions[res$repetitions$d == 0.40 &
                             res$repetitions$n == 200, ]
  expect_equal(res$summary$RMSE_recursive[1],
               mean(first$RMSE_recursive[first$valid]^2))
})

test_that("drift_rmse_study checks the grid arguments", {
  args <- list(
    n_values = 200, d_values = 0.45, M = 1,
    alpha_true = 1.7, beta_true = 0,
    drift = function(x, t) 0.5 - x, sig = function(x) 0.2,
    b_true = function(x) 0.5 - x, x0 = 0.5,
    a = 0.15, c_gamma = 1, c_h = 1
  )
  expect_error(do.call(drift_rmse_study, c(args, list(grid = "fixed"))))
  expect_error(do.call(drift_rmse_study, c(args, list(x_grid = c(0, 1)))))
  res <- do.call(drift_rmse_study,
                 c(args, list(grid = "fixed", x_grid = seq(0.3, 0.7, 0.1))))
  expect_identical(res$configuration$grid, "fixed")
})

test_that("stable_parameters_study returns the documented structure", {
  res <- stable_parameters_study(
    n_values = c(200, 300), d_values = 0.45, M = 2,
    alpha_true = 1.7, beta_true = 0, rho_true = 0.2,
    b_true = function(x) 0.5 - x, phi_known = function(x) 1, x0 = 0.5,
    a = 0.15, c_gamma = 1, c_h = 1, seed = 1
  )
  expect_named(res, c("summary", "estimates", "errors"))
  expect_named(res$summary, c("d", "n", "alpha_rec", "beta_rec", "rho_rec",
                              "RMSE2_global", "n_valid"))
  expect_equal(nrow(res$summary), 2L)
  expect_equal(nrow(res$estimates), 4L)
  expect_true(all(res$summary$n_valid <= 2L))
  expect_error(stable_parameters_study(
    n_values = 10, d_values = 0.45, M = 1,
    alpha_true = 1.7, beta_true = 0, rho_true = 0.2,
    b_true = function(x) -x, phi_known = function(x) 1, x0 = 0,
    a = 0.15, c_gamma = 1, c_h = 1
  ))
})
