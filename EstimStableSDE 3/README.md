# EstimStableSDE

Simulation and nonparametric estimation for stochastic differential
equations (SDEs) driven by an alpha-stable Levy process,

    dX_t = b(X_t) dt + rho * phi(X_{t-}) dZ_t,    1 < alpha < 2,

observed at discrete times with step `Delta_n = n^(-d)`.

## Main features

* `rstable_process()` and `Euler_scheme()`: simulation of the stable noise
  and of the solution of the SDE (Euler scheme, increments never truncated).
* `recursive_drift()`: recursive kernel estimator of the drift `b`, with
  `kernel_drift_batch()` (Nadaraya-Watson) as a benchmark.
* `make_euler_residuals()` and `estimate_stable_noise()`: estimation of the
  stability index, skewness and scale of the noise by regression on the
  empirical or recursive characteristic function of the Euler residuals.
* `drift_rmse_study()` and `stable_parameters_study()`: Monte Carlo studies
  of the estimation errors for several sample sizes and sampling steps.

## Installation

```r
# Released version
install.packages("EstimStableSDE")

# Development version
# install.packages("remotes")
remotes::install_github("smanouab/EstimStableSDE")
```

## Example

```r
library(EstimStableSDE)

b_true <- function(x) -2.5 * x + 0.25 * sin(2 * pi * x)
phi    <- function(x) 1 + 0.35 * tanh(x)
n <- 2000; d <- 0.55; a <- 0.18

sim <- Euler_scheme(drift = function(x, t) b_true(x),
                    sig = function(x) 0.05 * phi(x),
                    alpha = 1.2, N = n, dt = n^(-d), seed = 2026)

# Drift
x_grid <- seq(min(sim$X), max(sim$X), length.out = 101)
fit <- recursive_drift(sim$X, x_grid, a = a, d = d, c_h = 0.35)

# Parameters of the noise
x_left <- sim$X[-length(sim$X)]
fit_left <- recursive_drift(sim$X, x_left, a = a, d = d, c_h = 0.35)
res <- make_euler_residuals(sim$X, sim$dt, b_hat = fit_left$b_n, phi = phi)
est <- estimate_stable_noise(res$H, sim$dt, method = "recursive")
c(alpha = est$alpha, beta = est$beta, rho = est$rho)
```

See `vignette("EstimStableSDE")` for a complete walk-through.

## Reference

Dansou, N. Gc., Manou-Abi, S. M. and Slaoui, Y. Nonparametric recursive
estimation for stable-driven stochastic differential equations. Preprint.
