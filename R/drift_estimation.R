# ============================================================================
# Recursive kernel estimation of the drift b(x)
# ============================================================================
# Model: dX_t = b(X_t) dt + rho * phi(X_{t-}) dZ_t.
# n = number of increments; length(obs) = n + 1.
# Delta_n = n^(-d) is fixed for the whole trajectory.
# gamma_k = c_gamma/k; h_k = c_h*k^(-a).
# Initialisation: m_0(x) = f_0(x) = 0.
# b_n(x) = m_n(x)/(Delta_n*f_n(x)) if f_n(x) > 0.
# No modification of the increments or of the finite estimates.
# If f_n(x) = 0, the estimator is not defined (NA).
# No external package required.
# ============================================================================

# Main kernel: Epanechnikov, Lipschitz, support [-1, 1].
#' Kernel Functions
#'
#' Vectorised kernels used by the drift estimators.
#' \code{kernel_epanechnikov} is Lipschitz with compact support
#' \code{[-1, 1]} and is the default choice. \code{kernel_gaussian} (not
#' compactly supported) and \code{kernel_uniform} (not Lipschitz at the
#' boundary of its support) are provided for numerical comparisons.
#'
#' @param u Numeric vector.
#' @return A numeric vector of the same length as \code{u} with the values
#'   of the kernel.
#' @examples
#' u <- seq(-1.5, 1.5, by = 0.5)
#' kernel_epanechnikov(u)
#' kernel_gaussian(u)
#' kernel_uniform(u)
#' @name kernels
#' @export
kernel_epanechnikov <- function(u) {
  0.75 * pmax(1 - u^2, 0)
}

# Kernels for comparison (outside the assumptions: no compact support for
# the Gaussian kernel, no regularity for the uniform kernel).
#' @rdname kernels
#' @export
kernel_gaussian <- function(u) {
  stats::dnorm(u)
}

#' @rdname kernels
#' @export
kernel_uniform <- function(u) {
  0.5 * as.numeric(abs(u) <= 1)
}

.drift_scalar <- function(z) {
  is.numeric(z) && length(z) == 1L && is.finite(z)
}

.drift_valid_vector <- function(z, min_length = 1L) {
  is.numeric(z) && is.null(dim(z)) && length(z) >= min_length &&
    all(is.finite(z))
}

.drift_flag <- function(z) {
  is.logical(z) && length(z) == 1L && !is.na(z)
}

# Conditions on the sequences h_n and Delta_n: Assumption 2.5.
# a < 1/4 and 2*a < d < 1-2*a are sufficient for every alpha in (1,2).
#' Check the Conditions on the Tuning Sequences
#'
#' Checks that the constants defining the step sizes
#' \eqn{\gamma_k = c_\gamma / k}, the bandwidths \eqn{h_k = c_h k^{-a}} and
#' the sampling step \eqn{\Delta_n = n^{-d}} satisfy
#' \deqn{0 < a < \frac{1}{\alpha + 2}, \qquad \alpha a < d < 1 - 2a, \qquad
#'   \max\{2a, (1 - a)/2\} < c_\gamma \le 1, \qquad c_h > 0}{0 < a < 1/(alpha + 2),  alpha * a < d < 1 - 2a,  max(2a, (1 - a)/2) < c_gamma <= 1,  c_h > 0}
#' (Assumption 2.5 of the reference below). An error is raised if one of the
#' conditions fails.
#'
#' @param alpha Stability index in \code{(1, 2)}, or \code{NULL} (default)
#'   if it is unknown. In the latter case \eqn{\alpha = 2} is used as a
#'   bound, which gives conditions that are sufficient for every
#'   \eqn{\alpha} in \code{(1, 2)}: \eqn{a < 1/4} and \eqn{2a < d < 1 - 2a}.
#' @param a Exponent of the bandwidths \eqn{h_k = c_h k^{-a}}.
#' @param d Exponent of the sampling step \eqn{\Delta_n = n^{-d}}.
#' @param c_gamma Constant of the step sizes \eqn{\gamma_k = c_\gamma / k}.
#' @param c_h Constant of the bandwidths.
#'
#' @return Invisibly, a list with the values checked (\code{alpha},
#'   \code{a}, \code{d}, \code{c_gamma}, \code{c_h}) and the bounds used
#'   (\code{upper_a}, \code{lower_d}, \code{upper_d},
#'   \code{lower_c_gamma}).
#'
#' @references Dansou, N. Gc., Manou-Abi, S. M. and Slaoui, Y.
#'   Nonparametric recursive estimation for stable-driven stochastic
#'   differential equations. Preprint.
#' @examples
#' res <- validate_assumption_2_5(alpha = 1.7, a = 0.2, d = 0.5)
#' str(res)
#' # alpha unknown: sufficient conditions for all alpha in (1, 2)
#' validate_assumption_2_5(a = 0.2, d = 0.5)
#' # a condition that fails
#' try(validate_assumption_2_5(alpha = 1.7, a = 0.3, d = 0.5))
#' @export
validate_assumption_2_5 <- function(alpha = NULL, a, d,
                                    c_gamma = 1, c_h = 1) {
  if (!is.null(alpha) &&
      (!.drift_scalar(alpha) || alpha <= 1 || alpha >= 2)) {
    stop("alpha must lie in (1, 2) when it is supplied.")
  }
  alpha_bound <- if (is.null(alpha)) 2 else alpha
  if (!.drift_scalar(a) || a <= 0 || a >= 1 / (alpha_bound + 2)) {
    stop("0 < a < 1/(alpha+2) is required, with alpha = 2 as a bound if unknown.")
  }
  if (!.drift_scalar(d) || d <= alpha_bound * a || d >= 1 - 2 * a) {
    stop("alpha*a < d < 1-2*a is required (2*a < d if alpha is unknown).")
  }
  bound_gamma <- max(2 * a, (1 - a) / 2)
  if (!.drift_scalar(c_gamma) || c_gamma <= bound_gamma || c_gamma > 1) {
    stop("max(2*a, (1-a)/2) < c_gamma <= 1 is required.")
  }
  if (!.drift_scalar(c_h) || c_h <= 0) {
    stop("c_h > 0 is required.")
  }
  invisible(list(alpha = alpha, a = a, d = d,
                 c_gamma = c_gamma, c_h = c_h,
                 upper_a = 1 / (alpha_bound + 2),
                 lower_d = alpha_bound * a, upper_d = 1 - 2 * a,
                 lower_c_gamma = bound_gamma))
}

# Deterministic sequences for an experiment of size n.
#' Tuning Sequences of the Recursive Drift Estimator
#'
#' Computes, for a sample of \code{n} increments, the sampling step
#' \eqn{\Delta_n = n^{-d}}, the step sizes \eqn{\gamma_k = c_\gamma / k} and
#' the bandwidths \eqn{h_k = c_h k^{-a}}, \eqn{k = 1, \dots, n}, after
#' checking the conditions with \code{\link{validate_assumption_2_5}}.
#'
#' @param n Number of increments (integer at least 2).
#' @inheritParams validate_assumption_2_5
#'
#' @return A list with components \code{n}, \code{delta} (the step
#'   \eqn{\Delta_n}), \code{gamma_k} and \code{h_k} (numeric vectors of
#'   length \code{n}), and the constants \code{alpha}, \code{a}, \code{d},
#'   \code{c_gamma}, \code{c_h}.
#'
#' @examples
#' tun <- drift_tuning_sequences(n = 1000, a = 0.2, d = 0.5, c_h = 0.3)
#' tun$delta
#' head(tun$h_k)
#' @export
drift_tuning_sequences <- function(n, alpha = NULL, a, d,
                                   c_gamma = 1, c_h = 1) {
  validate_assumption_2_5(alpha, a, d, c_gamma, c_h)
  if (!.drift_scalar(n) || n < 2 || n != floor(n) ||
      n > .Machine$integer.max - 1) {
    stop("n must be an integer >= 2.")
  }
  n <- as.integer(n)
  k <- seq_len(n)
  delta_n <- n^(-d)
  gamma_k <- c_gamma / k
  h_k <- c_h * k^(-a)
  if (!is.finite(delta_n) || delta_n <= 0 ||
      any(!is.finite(h_k)) || any(h_k <= 0)) {
    stop("Sampling step or bandwidths cannot be represented.")
  }
  list(n = n, delta = delta_n, gamma_k = gamma_k, h_k = h_k,
       alpha = alpha, a = a, d = d, c_gamma = c_gamma, c_h = c_h)
}

# Exact ratio when the denominator is strictly positive.
# No density threshold, no correction of the estimated values.
# A numerical error is reported, not replaced by a value.
.drift_ratio <- function(m, f, delta) {
  if (any(!is.finite(m)) || any(!is.finite(f)) || any(f < 0)) {
    stop("Numerically invalid numerator or denominator.")
  }
  b <- rep(NA_real_, length(f))
  defined <- f > 0
  b[defined] <- (m[defined] / f[defined]) / delta
  if (any(!is.finite(b[defined]))) {
    stop("The ratio of the estimator cannot be represented numerically.")
  }
  b
}

.drift_kernel_weights <- function(kernel, u, p, k) {
  w <- kernel(u)
  if (!is.numeric(w) || !is.null(dim(w)) || length(w) != p ||
      any(!is.finite(w)) || any(w < 0)) {
    stop(sprintf("The kernel must return %d finite non-negative weights (step %d).", p, k))
  }
  w
}

# Recursive estimator: one loop over k, vectorised over x_values.
# Complexity: O(n*p), p = length(x_values). Optional history.
#' Recursive Kernel Estimator of the Drift
#'
#' Estimates the drift \eqn{b} of
#' \eqn{dX_t = b(X_t)\,dt + \rho\,\varphi(X_{t^-})\,dZ_t}, where \eqn{Z} is
#' an \eqn{\alpha}-stable Levy process, from \eqn{n + 1} equidistant
#' observations with step \eqn{\Delta_n = n^{-d}}. Starting from
#' \eqn{m_0 = f_0 = 0}, the estimator is defined by the recursions
#' \deqn{m_k(x) = (1 - \gamma_k) m_{k-1}(x) + \frac{\gamma_k}{h_k}
#'   K\left(\frac{x - X_{k-1}}{h_k}\right) (X_k - X_{k-1}),}{m_k(x) = (1 - gamma_k) m_(k-1)(x) + (gamma_k / h_k) K((x - X_(k-1)) / h_k) (X_k - X_(k-1)),}
#' \deqn{f_k(x) = (1 - \gamma_k) f_{k-1}(x) + \frac{\gamma_k}{h_k}
#'   K\left(\frac{x - X_{k-1}}{h_k}\right),}{f_k(x) = (1 - gamma_k) f_(k-1)(x) + (gamma_k / h_k) K((x - X_(k-1)) / h_k),}
#' and \eqn{b_n(x) = m_n(x) / (\Delta_n f_n(x))}, with
#' \eqn{\gamma_k = c_\gamma / k} and \eqn{h_k = c_h k^{-a}}. The estimator
#' is not defined (\code{NA}) at the points where \eqn{f_n(x) = 0}. The
#' increments are never truncated.
#'
#' @param obs Numeric vector of the \eqn{n + 1} observations
#'   \eqn{X_0, \dots, X_n} (at least 3).
#' @param x_values Numeric vector of the points where the drift is
#'   estimated.
#' @param alpha Stability index in \code{(1, 2)} if it is known, or
#'   \code{NULL} (default). It is only used to check the conditions on
#'   \code{a} and \code{d}; the value of the estimator does not depend on
#'   it.
#' @param a,d,c_gamma,c_h Constants of the tuning sequences; see
#'   \code{\link{validate_assumption_2_5}}.
#' @param kernel Vectorised kernel function \code{K(u)} returning finite
#'   non-negative values; see \code{\link{kernels}}.
#' @param delta Optional sampling step of the observations. If given, it
#'   must be equal to \eqn{n^{-d}}, with \eqn{n} the number of increments
#'   (this is checked).
#' @param return_history Logical. If \code{TRUE}, the estimates
#'   \eqn{b_k(x)} obtained after each step are also returned.
#'
#' @return An object of class \code{"recursive_stable_drift"}, a list with
#'   components
#'   \item{x_values}{evaluation points;}
#'   \item{b_n}{estimated drift at \code{x_values} (\code{NA} where it is
#'     not defined);}
#'   \item{m_n, f_n}{final values of the two recursions;}
#'   \item{delta}{sampling step;}
#'   \item{gamma_k, h_k}{step sizes and bandwidths;}
#'   \item{n}{number of increments;}
#'   \item{b_history}{matrix with \code{n} rows and \code{length(x_values)}
#'     columns if \code{return_history = TRUE}, otherwise \code{NULL};}
#'   \item{diagnostics}{list with the number and the fraction of points
#'     where the estimator is defined;}
#'   \item{parameters}{list of the constants used.}
#'
#' @references Dansou, N. Gc., Manou-Abi, S. M. and Slaoui, Y.
#'   Nonparametric recursive estimation for stable-driven stochastic
#'   differential equations. Preprint.
#' @seealso \code{\link{kernel_drift_batch}}, \code{\link{drift_error_metrics}},
#'   \code{\link{Euler_scheme}}
#' @examples
#' b_true <- function(x) -2.5 * x
#' n <- 2000; d <- 0.5; a <- 0.2
#' sim <- Euler_scheme(drift = function(x, t) b_true(x),
#'                     sig = function(x) 0.05,
#'                     alpha = 1.7, N = n, dt = n^(-d), seed = 1)
#' x_grid <- seq(min(sim$X), max(sim$X), length.out = 51)
#'
#' fit <- recursive_drift(sim$X, x_grid, a = a, d = d, c_h = 0.3,
#'                        delta = sim$dt)
#' nw <- kernel_drift_batch(sim$X, x_grid, h = n^(-1/5), delta = sim$dt)
#'
#' plot(x_grid, b_true(x_grid), type = "l", xlab = "x", ylab = "b(x)")
#' lines(x_grid, fit$b_n, col = "blue")
#' lines(x_grid, nw$b_n, col = "red", lty = 2)
#' legend("topright", c("true", "recursive", "Nadaraya-Watson"),
#'        col = c("black", "blue", "red"), lty = c(1, 1, 2), bty = "n")
#'
#' drift_error_metrics(fit$b_n, b_true(x_grid), na.rm = TRUE)$RMSE
#' @export
recursive_drift <- function(obs, x_values, alpha = NULL, a, d,
                            c_h = 1, c_gamma = 1,
                            kernel = kernel_epanechnikov,
                            delta = NULL, return_history = FALSE) {
  if (!.drift_valid_vector(obs, 3L)) {
    stop("obs must be a finite numeric vector of at least 3 observations.")
  }
  if (!.drift_valid_vector(x_values)) {
    stop("x_values must be a non-empty finite numeric vector.")
  }
  if (!is.function(kernel)) {
    stop("kernel must be a vectorised function K(u).")
  }
  if (!.drift_flag(return_history)) {
    stop("return_history must be TRUE or FALSE.")
  }

  n <- length(obs) - 1L
  tuning <- drift_tuning_sequences(n, alpha, a, d, c_gamma, c_h)
  delta_n <- tuning$delta
  if (!is.null(delta)) {
    if (!.drift_scalar(delta) || delta <= 0 ||
        abs(delta / delta_n - 1) > 1e-9) {
      stop("delta must be equal to n^(-d), n = length(obs)-1.")
    }
    delta_n <- delta
  }

  p <- length(x_values)
  if (return_history && as.double(n) * p > 5e6) {
    warning("Large history: n * length(x_values) values are stored.",
            call. = FALSE)
  }
  b_history <- if (return_history) {
    matrix(NA_real_, nrow = n, ncol = p,
           dimnames = list(NULL, paste0("x_", x_values)))
  } else NULL

  X_left <- obs[-length(obs)]
  dX <- diff(obs)
  if (any(!is.finite(dX))) {
    stop("Some increments cannot be represented numerically.")
  }
  m <- numeric(p)
  f <- numeric(p)

  for (k in seq_len(n)) {
    hk <- tuning$h_k[k]
    gain <- tuning$gamma_k[k]
    K_eval <- .drift_kernel_weights(kernel, (x_values - X_left[k]) / hk, p, k)
    w <- (gain / hk) * K_eval
    m <- (1 - gain) * m + w * dX[k]
    f <- (1 - gain) * f + w
    if (return_history) {
      b_history[k, ] <- .drift_ratio(m, f, delta_n)
    }
  }

  b_final <- .drift_ratio(m, f, delta_n)
  result <- list(
    x_values = as.numeric(x_values), b_n = b_final,
    m_n = m, f_n = f, delta = delta_n,
    gamma_k = tuning$gamma_k, h_k = tuning$h_k, n = n,
    b_history = b_history,
    diagnostics = list(n_defined = sum(!is.na(b_final)),
                       fraction_defined = mean(!is.na(b_final))),
    parameters = list(alpha = alpha, a = a, d = d,
                      c_h = c_h, c_gamma = c_gamma,
                      kernel = deparse(substitute(kernel)))
  )
  class(result) <- c("recursive_stable_drift", "list")
  result
}

# Classical Nadaraya-Watson estimator with a fixed bandwidth.
# Same grid, same observations at the left end points and same Delta_n.
# A possible choice: h = n^(-1/5).
#' Nadaraya-Watson Estimator of the Drift
#'
#' Classical kernel estimator of the drift with a fixed bandwidth, used as
#' a benchmark for \code{\link{recursive_drift}}:
#' \deqn{b(x) = \frac{\sum_k K\{(x - X_{k-1})/h\} (X_k - X_{k-1})}
#'   {\Delta \sum_k K\{(x - X_{k-1})/h\}}.}{b(x) = sum_k K((x - X_(k-1))/h) (X_k - X_(k-1)) / (Delta sum_k K((x - X_(k-1))/h)).}
#' The estimator is not defined (\code{NA}) where the denominator is zero.
#'
#' @param obs Numeric vector of the observations (at least 3).
#' @param x_values Numeric vector of the points where the drift is
#'   estimated.
#' @param h Bandwidth (strictly positive), for instance \code{n^(-1/5)}.
#' @param delta Sampling step of the observations (strictly positive).
#' @param kernel Vectorised kernel function; see \code{\link{kernels}}.
#'
#' @return A list with components \code{x_values}, \code{b_n} (estimated
#'   drift), \code{h}, \code{delta}, \code{numerator}, \code{denominator}
#'   and \code{diagnostics} (number and fraction of points where the
#'   estimator is defined).
#'
#' @seealso \code{\link{recursive_drift}}
#' @examples
#' n <- 1000
#' sim <- Euler_scheme(drift = function(x, t) -2.5 * x,
#'                     sig = function(x) 0.05,
#'                     alpha = 1.7, N = n, dt = n^(-0.5), seed = 1)
#' x_grid <- seq(min(sim$X), max(sim$X), length.out = 21)
#' nw <- kernel_drift_batch(sim$X, x_grid, h = n^(-1/5), delta = sim$dt)
#' cbind(x = x_grid, estimate = nw$b_n, truth = -2.5 * x_grid)[1:5, ]
#' @export
kernel_drift_batch <- function(obs, x_values, h, delta,
                               kernel = kernel_epanechnikov) {
  if (!.drift_valid_vector(obs, 3L) || !.drift_valid_vector(x_values)) {
    stop("obs and x_values must be finite numeric vectors.")
  }
  if (!.drift_scalar(h) || h <= 0 || !.drift_scalar(delta) || delta <= 0 ||
      !is.function(kernel)) {
    stop("Check h > 0, delta > 0 and kernel.")
  }
  n <- length(obs) - 1L
  p <- length(x_values)
  X_left <- obs[-length(obs)]
  dX <- diff(obs)
  if (any(!is.finite(dX))) {
    stop("Some increments cannot be represented numerically.")
  }
  numerator <- numeric(p)
  denominator <- numeric(p)

  for (k in seq_len(n)) {
    w <- .drift_kernel_weights(kernel, (x_values - X_left[k]) / h, p, k)
    numerator <- numerator + w * dX[k]
    denominator <- denominator + w
  }
  b <- .drift_ratio(numerator, denominator, delta)
  list(x_values = as.numeric(x_values), b_n = b,
       h = h, delta = delta, numerator = numerator, denominator = denominator,
       diagnostics = list(n_defined = sum(!is.na(b)),
                          fraction_defined = mean(!is.na(b))))
}

# Descriptive evaluation on a grid for one trajectory.
# The true values of b are only used in this function.
# By default, an undefined estimate makes the global measures NA.
# With na.rm = TRUE, only the undefined values are left out; to compare
# the recursive and Nadaraya-Watson estimators, use the same grid of
# defined points.
# Spatial RMSE and MAE, not integrated risks averaged over trajectories.
#' Error Measures on a Grid
#'
#' Compares an estimate of the drift with the true values on a grid of
#' points, for one trajectory. These are spatial errors on the grid, not
#' integrated risks averaged over trajectories.
#'
#' @param estimate Numeric vector of estimates; \code{NA} marks the points
#'   where the estimator is not defined.
#' @param truth Numeric vector of true values, finite and of the same
#'   length as \code{estimate}.
#' @param na.rm Logical. If \code{FALSE} (default), the three error
#'   measures are \code{NA} as soon as one estimate is \code{NA}. If
#'   \code{TRUE}, the points where the estimate is \code{NA} are left out.
#'
#' @return A list with components \code{RMSE} (root mean squared error),
#'   \code{MAE} (mean absolute error), \code{MaxAE} (maximal absolute
#'   error), \code{n_evaluated} and \code{fraction_evaluated} (points used
#'   in the three measures), \code{n_defined} and \code{fraction_defined}
#'   (points where the estimate is not \code{NA}).
#'
#' @examples
#' truth <- c(0, 1, 2, 3)
#' drift_error_metrics(c(0.1, 0.9, 2.2, 3), truth)
#' drift_error_metrics(c(0.1, NA, 2.2, 3), truth)$RMSE
#' drift_error_metrics(c(0.1, NA, 2.2, 3), truth, na.rm = TRUE)$RMSE
#' @export
drift_error_metrics <- function(estimate, truth, na.rm = FALSE) {
  if (!is.numeric(estimate) || !is.null(dim(estimate)) ||
      !.drift_valid_vector(truth) || length(estimate) != length(truth)) {
    stop("estimate and truth must be vectors of the same non-zero length; truth must be finite.")
  }
  if (!.drift_flag(na.rm)) stop("na.rm must be TRUE or FALSE.")
  if (any(is.infinite(estimate)) || any(is.nan(estimate))) {
    stop("The estimate contains numerically invalid values.")
  }
  keep <- !is.na(estimate)
  n_defined <- sum(keep)
  n_evaluated <- 0L
  RMSE <- MAE <- MaxAE <- NA_real_
  if (n_defined > 0L && (all(keep) || na.rm)) {
    err <- estimate[keep] - truth[keep]
    if (any(!is.finite(err))) stop("Errors cannot be represented numerically.")
    MaxAE <- max(abs(err))
    # Equivalent computation that avoids overflow when squaring.
    RMSE <- if (MaxAE == 0) 0 else MaxAE * sqrt(mean((err / MaxAE)^2))
    MAE <- if (MaxAE == 0) 0 else MaxAE * mean(abs(err) / MaxAE)
    n_evaluated <- n_defined
  }
  list(RMSE = RMSE, MAE = MAE, MaxAE = MaxAE,
       n_evaluated = n_evaluated,
       fraction_evaluated = n_evaluated / length(estimate),
       n_defined = n_defined,
       fraction_defined = mean(keep))
}
