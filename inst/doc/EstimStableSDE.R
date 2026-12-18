## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>",
                      fig.width = 7, fig.height = 4.2)

## -----------------------------------------------------------------------------
library(EstimStableSDE)

## ----model--------------------------------------------------------------------
alpha_true <- 1.2
beta_true  <- 0
rho_true   <- 0.05

b_true    <- function(x) -2.5 * x + 0.25 * sin(2 * pi * x)
phi_known <- function(x) 1 + 0.35 * tanh(x)

# Interfaces expected by the Euler scheme
drift <- function(x, t) b_true(x)
sig   <- function(x) rho_true * phi_known(x)

## ----tuning-------------------------------------------------------------------
n <- 2000      # number of increments
d <- 0.55
a <- 0.18
c_gamma <- 1
c_h <- 0.35

validate_assumption_2_5(a = a, d = d, c_gamma = c_gamma, c_h = c_h)

c(step = n^(-d), horizon = n * n^(-d))

## ----simulation---------------------------------------------------------------
sim <- Euler_scheme(
  drift = drift, sig = sig,
  alpha = alpha_true, beta = beta_true, gamma = 1, loc = 0,
  N = n, dt = n^(-d), x0 = 0, seed = 2026
)

plot(sim$time, sim$X, type = "l", lwd = 0.7,
     xlab = "Time", ylab = "X(t)", main = "Simulated trajectory")

## ----drift--------------------------------------------------------------------
x_grid <- seq(min(sim$X), max(sim$X), length.out = 101)

fit_rec <- recursive_drift(
  obs = sim$X, x_values = x_grid,
  a = a, d = d, c_gamma = c_gamma, c_h = c_h,
  kernel = kernel_epanechnikov, delta = sim$dt
)
fit_nw <- kernel_drift_batch(
  obs = sim$X, x_values = x_grid,
  h = n^(-1/5), delta = sim$dt, kernel = kernel_epanechnikov
)

plot(x_grid, b_true(x_grid), type = "l", lwd = 2,
     xlab = "x", ylab = "b(x)", main = "Drift: true and estimated")
lines(x_grid, fit_rec$b_n, col = "blue", lwd = 1.7)
lines(x_grid, fit_nw$b_n, col = "red", lwd = 1.7, lty = 2)
legend("topright", c("True", "Recursive", "Nadaraya-Watson"),
       col = c("black", "blue", "red"), lty = c(1, 1, 2), bty = "n")

## ----drift-errors-------------------------------------------------------------
m_rec <- drift_error_metrics(fit_rec$b_n, b_true(x_grid))
m_nw  <- drift_error_metrics(fit_nw$b_n, b_true(x_grid))

data.frame(
  estimator = c("Recursive", "Nadaraya-Watson"),
  RMSE = c(m_rec$RMSE, m_nw$RMSE),
  MAE = c(m_rec$MAE, m_nw$MAE),
  coverage = c(m_rec$fraction_evaluated, m_nw$fraction_evaluated)
)

## ----residuals----------------------------------------------------------------
x_left <- sim$X[-length(sim$X)]

fit_left <- recursive_drift(
  obs = sim$X, x_values = x_left,
  a = a, d = d, c_gamma = c_gamma, c_h = c_h, delta = sim$dt
)
res_est <- make_euler_residuals(sim$X, sim$dt,
                                b_hat = fit_left$b_n, phi = phi_known)

# For comparison only: residuals computed with the true drift
res_oracle <- make_euler_residuals(sim$X, sim$dt,
                                   b_hat = b_true, phi = phi_known)

mean(abs(res_est$H - res_oracle$H))

## ----noise--------------------------------------------------------------------
methods <- c("empirical", "recursive")
fits_oracle <- lapply(methods, function(m)
  estimate_stable_noise(res_oracle$H, sim$dt, method = m))
fits_est <- lapply(methods, function(m)
  estimate_stable_noise(res_est$H, sim$dt, method = m))

extract <- function(fit) c(alpha = fit$alpha, beta = fit$beta, rho = fit$rho)
round(rbind(
  "True values" = c(alpha_true, beta_true, rho_true),
  "Empirical, true drift" = extract(fits_oracle[[1]]),
  "Recursive, true drift" = extract(fits_oracle[[2]]),
  "Empirical, estimated drift" = extract(fits_est[[1]]),
  "Recursive, estimated drift" = extract(fits_est[[2]])
), 4)

## ----cf, fig.height = 3.8-----------------------------------------------------
fit <- fits_est[[2]]
u <- seq(-2, 2, length.out = 151)
y_std <- fit$standardization$sample_standardized

cf_emp <- stable_cf_empirical(y_std, u)
cf_rec <- stable_cf_recursive(y_std, u)$phi
cf_fit <- stable_cf_true(u, alpha = fit$alpha, beta = fit$beta,
                         gamma = fit$standardized_parameters$gamma,
                         delta = fit$standardized_parameters$delta)

plot(u, Re(cf_emp), type = "l", xlab = "Frequency u", ylab = "Real part",
     main = "Characteristic function of the standardised residuals")
lines(u, Re(cf_rec), col = "blue")
lines(u, Re(cf_fit), col = "red", lty = 2)
legend("topright", c("Empirical", "Recursive", "Fitted stable"),
       col = c("black", "blue", "red"), lty = c(1, 1, 2), bty = "n")

## ----study-drift--------------------------------------------------------------
study_drift <- drift_rmse_study(
  n_values = c(500, 1000), d_values = c(0.45, 0.55), M = 5,
  alpha_true = alpha_true, beta_true = beta_true,
  drift = drift, sig = sig, b_true = b_true, x0 = 0,
  a = a, c_gamma = c_gamma, c_h = c_h, seed = 2026
)
drift_rmse_table(study_drift)
drift_coverage_table(study_drift)

## ----study-noise--------------------------------------------------------------
study_noise <- stable_parameters_study(
  n_values = c(500, 1000), d_values = c(0.45, 0.55), M = 5,
  alpha_true = alpha_true, beta_true = beta_true, rho_true = rho_true,
  b_true = b_true, phi_known = phi_known, x0 = 0,
  a = a, c_gamma = c_gamma, c_h = c_h, seed = 2026
)
study_noise$summary

