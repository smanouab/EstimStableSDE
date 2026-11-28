# =============================================================================
# Characteristic function and parameters of an alpha-stable distribution
# =============================================================================
# Model (S1 of Nolan), 1 < alpha < 2, gamma > 0, beta in [-1,1]:
# E exp(iuY) = exp(i delta u - (gamma |u|)^alpha
#                       * [1 - i beta sign(u) tan(pi alpha / 2)]).
#
# 1. iid sample: estimate_stable_cf(y, location = "free")
# 2. Euler residuals: estimate_stable_noise(H, dt, location = "zero")
#    H_i = [Delta X_i - b_hat(X_{i-1}) dt] / phi(X_{i-1})
#    ~ rho Delta Z_i; Z standardised (gamma=1, loc=0), rho>0.
#
# WARNING: with b_hat estimated from the same data, the H_i are not iid.
# The estimates based on the H_i are meant for numerical studies; the
# asymptotic properties require additional assumptions.
#
# No clipping of the observations or of the parameter estimates.
# No external dependency for the estimation; "stabledist" is only used for
# the simulations.
# =============================================================================

.stable_scalar <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x)
}

.stable_numeric_vector <- function(x, n_min = 1L) {
  is.numeric(x) && is.null(dim(x)) && length(x) >= n_min &&
    all(is.finite(x))
}

# Theoretical characteristic function in the S1 parameterisation.
#' Characteristic Function of a Stable Distribution
#'
#' Characteristic function of the stable distribution with stability index
#' \eqn{1 < \alpha < 2}, skewness \eqn{\beta}, scale \eqn{\gamma} and
#' location \eqn{\delta} in the S1 parameterisation of Nolan:
#' \deqn{E\,e^{iuY} = \exp\{i \delta u - (\gamma |u|)^\alpha
#'   [1 - i \beta\,\mathrm{sign}(u) \tan(\pi \alpha / 2)]\}.}{E exp(iuY) = exp(i delta u - (gamma |u|)^alpha [1 - i beta sign(u) tan(pi alpha / 2)]).}
#'
#' @param u Numeric vector of frequencies.
#' @param alpha Stability index, in \code{(1, 2)}.
#' @param beta Skewness parameter, in \code{[-1, 1]}.
#' @param gamma Scale parameter (strictly positive).
#' @param delta Location parameter.
#'
#' @return A complex vector of the same length as \code{u}.
#'
#' @seealso \code{\link{stable_cf_empirical}}, \code{\link{stable_cf_recursive}}
#' @examples
#' u <- seq(-2, 2, length.out = 9)
#' stable_cf_true(u, alpha = 1.7, beta = 0.5, gamma = 1)
#' @export
stable_cf_true <- function(u, alpha, beta, gamma, delta = 0) {
  if (!.stable_numeric_vector(u) || !.stable_scalar(alpha) ||
      alpha <= 1 || alpha >= 2 || !.stable_scalar(beta) || abs(beta) > 1 ||
      !.stable_scalar(gamma) || gamma <= 0 || !.stable_scalar(delta)) {
    stop("Check u, 1 < alpha < 2, |beta| <= 1, gamma > 0 and delta finite.")
  }
  exp(1i * delta * u - (gamma * abs(u))^alpha *
        (1 - 1i * beta * sign(u) * tan(pi * alpha / 2)))
}

# Fourier transform of K: int exp(i z v) K(v) dv.
# The transforms are exact (with a Taylor expansion near zero), which
# avoids a numerical integration for each observation.
#' Fourier Transform of a Kernel
#'
#' Exact Fourier transform \eqn{\int e^{izv} K(v)\,dv}{int exp(izv) K(v) dv}
#' of the Gaussian, Epanechnikov and uniform kernels, used by
#' \code{\link{stable_cf_recursive}}. A Taylor expansion is used near zero
#' for the compactly supported kernels.
#'
#' @param z Numeric vector.
#' @param kernel Name of the kernel: \code{"gaussian"} (default),
#'   \code{"epanechnikov"} or \code{"uniform"}.
#'
#' @return A numeric vector of the same length as \code{z}.
#'
#' @examples
#' z <- c(0, 0.05, 0.5, 2)
#' stable_kernel_fourier(z)
#' stable_kernel_fourier(z, "epanechnikov")
#' stable_kernel_fourier(z, "uniform")
#' @export
stable_kernel_fourier <- function(z,
                                  kernel = c("gaussian", "epanechnikov", "uniform")) {
  kernel <- match.arg(kernel)
  if (!.stable_numeric_vector(z)) stop("z must be a finite numeric vector.")
  if (kernel == "gaussian") return(exp(-0.5 * z^2))

  val <- numeric(length(z))
  small <- abs(z) < 0.08
  if (kernel == "uniform") {
    val[small] <- 1 - z[small]^2 / 6 + z[small]^4 / 120
    val[!small] <- sin(z[!small]) / z[!small]
  } else {
    # Epanechnikov: 3 (sin(z) - z*cos(z)) / z^3.
    val[small] <- 1 - z[small]^2 / 10 + z[small]^4 / 280
    large_z <- z[!small]
    val[!small] <- 3 * (sin(large_z) - large_z * cos(large_z)) / large_z^3
  }
  val
}

# Empirical characteristic function (benchmark estimator).
#' Empirical Characteristic Function
#'
#' Computes \eqn{n^{-1} \sum_k e^{iuY_k}}{mean(exp(i u Y_k))} for each
#' frequency.
#'
#' @param y Numeric vector of observations (at least 2).
#' @param u Numeric vector of frequencies.
#'
#' @return A complex vector of the same length as \code{u}.
#'
#' @seealso \code{\link{stable_cf_recursive}}
#' @examples
#' y <- c(-3, -1, 0, 1, 8)
#' stable_cf_empirical(y, u = c(0, 0.5, 1))
#' @export
stable_cf_empirical <- function(y, u) {
  if (!.stable_numeric_vector(y, 2L) || !.stable_numeric_vector(u)) {
    stop("y must have at least 2 finite values; u must be finite and non-empty.")
  }
  vapply(u, function(t) mean(exp(1i * t * y)), complex(1L))
}

# Recursive estimator derived from the kernel estimator:
# psi_k(u) = (1-g_k)*psi_(k-1)(u) + g_k exp(iuY_k) Khat(h_k u).
# g_k = c_gain/k, h_k = c_h*k^(-a_h).
# Initialisation psi_0 = 0. If c_gain < 1, psi_n(0) != 1; by default the
# result is normalised by the recursive sum of the weights W_n, so that
# phi(0) = 1. The recursion before normalisation is returned in
# $phi_recursive. For c_gain = 1, the two versions coincide.
#' Recursive Kernel Estimator of a Characteristic Function
#'
#' Estimates the characteristic function of a sample with the recursion
#' \deqn{\psi_k(u) = (1 - g_k) \psi_{k-1}(u) + g_k\,e^{iuY_k}\,\hat K(h_k u),
#'   \qquad \psi_0 = 0,}{psi_k(u) = (1 - g_k) psi_(k-1)(u) + g_k exp(i u Y_k) Khat(h_k u),  psi_0 = 0,}
#' where \eqn{g_k = c_{gain} / k}, \eqn{h_k = c_h k^{-a_h}} and
#' \eqn{\hat K} is the Fourier transform of the kernel. The result is
#' divided by the recursive sum of the weights, so that the estimate equals
#' 1 at \eqn{u = 0}; for \code{c_gain = 1} this changes nothing.
#'
#' @param y Numeric vector of observations (at least 2).
#' @param u Numeric vector of frequencies.
#' @param c_gain Constant of the gains, in \code{(0, 1]}.
#' @param c_h Constant of the bandwidths (strictly positive).
#' @param a_h Exponent of the bandwidths (strictly positive).
#' @param kernel Name of the kernel; see
#'   \code{\link{stable_kernel_fourier}}.
#'
#' @return A list with components \code{u}, \code{phi} (normalised
#'   estimate, complex vector), \code{phi_recursive} (value of the
#'   recursion before normalisation), \code{weight} (recursive sum of the
#'   weights) and the constants \code{c_gain}, \code{c_h}, \code{a_h},
#'   \code{kernel}.
#'
#' @seealso \code{\link{stable_cf_empirical}}, \code{\link{estimate_stable_cf}}
#' @examples
#' set.seed(1)
#' y <- stabledist::rstable(500, alpha = 1.6, beta = 0, pm = 1)
#' u <- seq(-2, 2, length.out = 41)
#' rec <- stable_cf_recursive(y, u)
#' plot(u, Re(rec$phi), type = "l", ylab = "real part")
#' lines(u, Re(stable_cf_empirical(y, u)), lty = 2)
#' lines(u, Re(stable_cf_true(u, 1.6, 0, 1)), col = "red")
#' @export
stable_cf_recursive <- function(y, u, c_gain = 1, c_h = 0.20, a_h = 0.20,
                                kernel = c("gaussian", "epanechnikov", "uniform")) {
  kernel <- match.arg(kernel)
  if (!.stable_numeric_vector(y, 2L) || !.stable_numeric_vector(u) ||
      !.stable_scalar(c_gain) || c_gain <= 0 || c_gain > 1 ||
      !.stable_scalar(c_h) || c_h <= 0 ||
      !.stable_scalar(a_h) || a_h <= 0) {
    stop("Check y, u, 0 < c_gain <= 1, c_h > 0 and a_h > 0.")
  }
  n <- length(y)
  phi_recursive <- rep(0 + 0i, length(u))
  total_weight <- 0
  for (k in seq_len(n)) {
    gain <- c_gain / k
    h <- c_h * k^(-a_h)
    term <- exp(1i * u * y[k]) * stable_kernel_fourier(u * h, kernel)
    phi_recursive <- (1 - gain) * phi_recursive + gain * term
    total_weight <- (1 - gain) * total_weight + gain
  }
  phi <- phi_recursive / total_weight
  if (any(!is.finite(Re(phi))) || any(!is.finite(Im(phi)))) {
    stop("The recursive characteristic function is not finite.")
  }
  list(u = u, phi = phi, phi_recursive = phi_recursive, weight = total_weight,
       c_gain = c_gain, c_h = c_h, a_h = a_h, kernel = kernel)
}

# Unwrapping of the phase on an increasing grid of positive frequencies.
# The true phase must vary by less than pi between two consecutive points.
#' Unwrap the Phase of a Characteristic Function
#'
#' Returns the argument of the complex numbers \code{z}, corrected by
#' multiples of \eqn{2\pi} so that two consecutive values differ by less
#' than \eqn{\pi}. The values must correspond to an increasing grid of
#' frequencies that is fine enough for this to hold for the true phase.
#'
#' @param z Complex vector with finite, non-zero values.
#'
#' @return A numeric vector of the same length as \code{z}.
#'
#' @examples
#' u <- seq(0, 6, length.out = 60)
#' z <- exp(2i * u)
#' range(Arg(z))
#' range(stable_unwrap_phase(z) - 2 * u)
#' @export
stable_unwrap_phase <- function(z) {
  if (!is.complex(z) || !length(z) ||
      any(!is.finite(Re(z))) || any(!is.finite(Im(z)))) {
    stop("z must be a non-empty finite complex vector.")
  }
  if (any(Mod(z) == 0)) stop("The phase is not defined where the characteristic function is zero.")
  out <- Arg(z)
  if (length(out) >= 2L) {
    for (j in 2:length(out)) {
      out[j] <- out[j] - 2 * pi * round((out[j] - out[j - 1L]) / (2 * pi))
    }
  }
  out
}

# Phase regression: s(u) = delta*u + beta*gamma^alpha*tan(pi*alpha/2)*u^alpha.
# delta = 0 is an assumption of the strictly stable model, not a threshold.
# The regression coefficients are never projected on the stable domain.
.stable_phase_regression <- function(u, phase, alpha, gamma,
                                     location = c("zero", "free")) {
  location <- match.arg(location)
  if (!.stable_numeric_vector(u, 3L) || any(u <= 0) ||
      any(diff(u) <= 0) || !.stable_numeric_vector(phase, 3L) ||
      length(u) != length(phase) || !.stable_scalar(alpha) ||
      alpha <= 0 || !.stable_scalar(gamma) || gamma <= 0) {
    stop("Invalid arguments for the phase regression.")
  }

  z <- u^alpha
  if (any(!is.finite(z)) || any(z <= 0)) {
    stop("Powers of the frequencies cannot be represented.")
  }
  if (location == "zero") {
    denom <- sum(z^2)
    if (!is.finite(denom) || denom <= 0) {
      stop("Phase regression cannot be represented.")
    }
    coeff <- sum(z * phase) / denom
    delta_hat <- 0
    design_kappa <- 1
  } else {
    X <- cbind(u, z)
    design_kappa <- kappa(X)
    coeffs <- stats::lm.fit(x = X, y = phase)$coefficients
    if (any(!is.finite(coeffs))) {
      stop("Singular phase regression; change the frequencies.")
    }
    delta_hat <- unname(coeffs[1L])
    coeff <- unname(coeffs[2L])
  }

  # tanpi avoids a non-zero approximation of tan(pi) for alpha = 2.
  factor <- gamma^alpha * tanpi(alpha / 2)
  if (!is.finite(factor) || factor == 0) {
    stop("Beta is not identifiable with this value of alpha (zero or non-finite factor).")
  }
  beta_hat <- unname(coeff / factor)
  if (!is.finite(beta_hat)) stop("Non-finite estimate of beta.")

  fitted <- delta_hat * u + coeff * z
  list(beta = beta_hat, delta = delta_hat, fitted = fitted,
       kappa_design = design_kappa,
       phase_rmse = sqrt(mean((phase - fitted)^2)))
}

# Regression fit of the empirical or recursive characteristic function.
# Robust standardisation, without modifying or removing observations.
# The frequencies are expressed in the units of the standardised sample.
# No arbitrary bound on the modulus and no projection of alpha or beta.
# Only the mathematical conditions of the transformations are imposed.
#' Regression Estimation of the Parameters of a Stable Distribution
#'
#' Estimates the parameters of a stable distribution with
#' \eqn{1 < \alpha < 2} (S1 parameterisation) from an estimate of its
#' characteristic function, either empirical or recursive. The sample is
#' first standardised with a robust scale (half the interquartile range,
#' or the median absolute deviation if it is zero) and, if
#' \code{location = "free"}, centred at its median. The stability index and
#' the scale are obtained from the linear regression of
#' \eqn{\log(-\log|\phi(u)|)}{log(-log|phi(u)|)} on \eqn{\log u}{log(u)},
#' and the skewness (and the location if \code{location = "free"}) from
#' the regression of the unwrapped phase of \eqn{\phi(u)}{phi(u)} on
#' \eqn{u^\alpha}{u^alpha} (and \eqn{u}).
#'
#' The observations are neither modified nor removed, and the estimates
#' are not projected on the domain of the parameters: a warning is issued
#' if the estimates of \eqn{\alpha} or \eqn{\beta} fall outside
#' \code{(1, 2)} or \code{[-1, 1]}.
#'
#' @param y Numeric vector of at least 30 observations.
#' @param method Estimator of the characteristic function:
#'   \code{"empirical"} (\code{\link{stable_cf_empirical}}) or
#'   \code{"recursive"} (\code{\link{stable_cf_recursive}}).
#' @param location \code{"free"} to estimate the location, or
#'   \code{"zero"} if the distribution is strictly stable with location 0.
#' @param u_mod,u_phase Increasing grids of strictly positive frequencies
#'   (at least 5 values each) used for the regression of the modulus and of
#'   the phase, in the units of the standardised sample.
#' @param cf_gain,cf_h,cf_a Constants \code{c_gain}, \code{c_h} and
#'   \code{a_h} of \code{\link{stable_cf_recursive}} (used if
#'   \code{method = "recursive"}).
#' @param kernel Name of the kernel of the recursive estimator.
#'
#' @return A list with components
#'   \item{alpha, beta, gamma, delta}{estimates of the stability index,
#'     skewness, scale and location, in the units of \code{y};}
#'   \item{method, location, n}{the choices made and the sample size;}
#'   \item{standardization}{list with the centre, the robust scale and the
#'     standardised sample;}
#'   \item{standardized_parameters}{scale and location of the standardised
#'     sample;}
#'   \item{frequencies}{the two grids of frequencies;}
#'   \item{cf}{list with the frequencies, the estimated characteristic
#'     function and the weight of the recursive estimator;}
#'   \item{diagnostics}{list: \code{valid_model} (are the estimates in the
#'     domain of the model), number of frequencies used, excluded
#'     frequencies, conditioning and root mean squared error of the
#'     regression of the phase.}
#'
#' @seealso \code{\link{estimate_stable_noise}}
#' @examples
#' set.seed(1)
#' y <- stabledist::rstable(2000, alpha = 1.6, beta = 0.3, gamma = 2,
#'                          delta = 1, pm = 1)
#' fit_emp <- estimate_stable_cf(y, method = "empirical")
#' fit_rec <- estimate_stable_cf(y, method = "recursive")
#' rbind(empirical = unlist(fit_emp[c("alpha", "beta", "gamma", "delta")]),
#'       recursive = unlist(fit_rec[c("alpha", "beta", "gamma", "delta")]))
#' @export
estimate_stable_cf <- function(y, method = c("empirical", "recursive"),
                               location = c("free", "zero"),
                               u_mod = seq(0.15, 1.60, length.out = 45L),
                               u_phase = seq(0.15, 1.30, length.out = 45L),
                               cf_gain = 1, cf_h = 0.20, cf_a = 0.20,
                               kernel = "gaussian") {
  method <- match.arg(method)
  location <- match.arg(location)
  if (!.stable_numeric_vector(y, 30L)) {
    stop("At least 30 finite real observations are required.")
  }
  if (!.stable_numeric_vector(u_mod, 5L) || any(u_mod <= 0) ||
      any(diff(u_mod) <= 0) ||
      !.stable_numeric_vector(u_phase, 5L) || any(u_phase <= 0) ||
      any(diff(u_phase) <= 0)) {
    stop("u_mod and u_phase must be increasing grids of positive frequencies.")
  }

  # Robust scale: no assumption of finite variance.
  robust_scale <- unname(stats::IQR(y) / 2)
  if (!is.finite(robust_scale) || robust_scale <= 0) {
    robust_scale <- stats::mad(y)
  }
  if (!is.finite(robust_scale) || robust_scale <= 0) {
    stop("Degenerate sample: the robust scale is not strictly positive.")
  }

  center <- if (location == "free") stats::median(y) else 0
  y_std <- (y - center) / robust_scale
  if (any(!is.finite(y_std))) stop("Standardisation cannot be represented.")
  u_all <- sort(unique(c(u_mod, u_phase)))

  cf <- if (method == "empirical") {
    list(phi = stable_cf_empirical(y_std, u_all), weight = 1)
  } else {
    stable_cf_recursive(y_std, u_all, cf_gain, cf_h, cf_a, kernel)
  }

  phi_mod <- cf$phi[match(u_mod, u_all)]
  phi_phase <- cf$phi[match(u_phase, u_all)]
  abs_phi <- Mod(phi_mod)

  # log(-log(|phi|)) is only defined if 0 < |phi| < 1.
  good_mod <- is.finite(abs_phi) & abs_phi > 0 & abs_phi < 1
  if (sum(good_mod) < 5L) {
    stop("Fewer than five frequencies in the domain of log(-log(|phi|)).")
  }
  if (any(!good_mod)) {
    warning(sprintf("%d frequency(ies) excluded: logarithmic transformation not defined.",
                    sum(!good_mod)), call. = FALSE)
  }

  x_reg <- log(u_mod[good_mod])
  y_reg <- log(-log(abs_phi[good_mod]))
  mod_fit <- stats::lm.fit(cbind(1, x_reg), y_reg)
  if (any(!is.finite(mod_fit$coefficients))) {
    stop("Singular modulus regression; adapt the grid of frequencies.")
  }

  # Direct estimates of the slope and of the intercept.
  alpha_hat <- unname(mod_fit$coefficients[2L])
  intercept <- unname(mod_fit$coefficients[1L])
  if (alpha_hat <= 0) {
    stop(sprintf("Non-positive slope alpha = %.8g: stable fit impossible.",
                 alpha_hat))
  }
  sigma_std <- exp(intercept / alpha_hat)
  if (!is.finite(sigma_std) || sigma_std <= 0) {
    stop("Fitted scale cannot be represented.")
  }

  # Phase anchored at u = 0, where the normalised characteristic function
  # equals 1. Unwrapping requires a fine enough grid and a defined phase.
  phase_all <- stable_unwrap_phase(c(1 + 0i, phi_phase))[-1L]
  phase_fit <- .stable_phase_regression(
    u_phase, phase_all, alpha = alpha_hat, gamma = sigma_std,
    location = location
  )
  if (phase_fit$kappa_design > 1e3) {
    warning("Ill-conditioned phase regression: beta and delta are hard to separate.", call. = FALSE)
  }

  beta_hat <- phase_fit$beta
  valid_model <- alpha_hat > 1 && alpha_hat < 2 && abs(beta_hat) <= 1
  if (!valid_model) {
    warning(sprintf(paste0("Estimates outside the domain of the model: alpha = %.8g, ",
                           "beta = %.8g. Values kept without projection."),
                    alpha_hat, beta_hat), call. = FALSE)
  }

  sigma_y <- robust_scale * sigma_std
  delta_y <- if (location == "free") {
    center + robust_scale * phase_fit$delta
  } else 0
  if (!is.finite(sigma_y) || sigma_y <= 0 || !is.finite(delta_y)) {
    stop("Parameters in the original units cannot be represented.")
  }

  list(
    alpha = alpha_hat, beta = beta_hat,
    gamma = sigma_y, delta = delta_y,
    method = method, location = location, n = length(y),
    standardization = list(center = center, scale = robust_scale,
                           sample_standardized = y_std),
    standardized_parameters = list(gamma = sigma_std, delta = phase_fit$delta),
    frequencies = list(modulus = u_mod, phase = u_phase),
    cf = list(u = u_all, value = cf$phi, weight = cf$weight),
    diagnostics = list(
      valid_model = valid_model,
      n_mod = sum(good_mod), n_phase = length(u_phase),
      excluded_mod_frequencies = u_mod[!good_mod],
      phase_kappa = phase_fit$kappa_design,
      phase_rmse = phase_fit$phase_rmse
    )
  )
}

# Scale rho of the noise (gamma of the driving noise = 1; S1 location = 0).
# The residuals H_i are not divided by dt^(1/alpha).
#' Estimate the Parameters of the Stable Noise of the Equation
#'
#' Estimates the stability index \eqn{\alpha}, the skewness \eqn{\beta}
#' and the scale \eqn{\rho} of the noise of
#' \eqn{dX_t = b(X_t)\,dt + \rho\,\varphi(X_{t^-})\,dZ_t} from the Euler
#' residuals \eqn{H_i} computed by \code{\link{make_euler_residuals}},
#' which behave like \eqn{\rho\,\Delta Z_i}. The parameters of the law of
#' the residuals are estimated with \code{\link{estimate_stable_cf}} and
#' the scale is converted into
#' \eqn{\hat\rho = \hat\gamma / \Delta^{1/\hat\alpha}}{rho = gamma / dt^(1/alpha)},
#' the driving process \eqn{Z} being standardised (scale 1, location 0).
#' The residuals are not divided by
#' \eqn{\Delta^{1/\alpha}}{dt^(1/alpha)} before the estimation.
#'
#' When the drift is estimated from the same observations the residuals
#' are not independent; the estimates are then meant for numerical
#' studies.
#'
#' @param H Numeric vector of Euler residuals (at least 30).
#' @param dt Sampling step (strictly positive).
#' @param method,location See \code{\link{estimate_stable_cf}}. The
#'   default \code{location = "zero"} corresponds to a strictly stable
#'   noise.
#' @param ... Further arguments passed to \code{\link{estimate_stable_cf}}
#'   (\code{u_mod}, \code{u_phase}, \code{cf_gain}, \code{cf_h},
#'   \code{cf_a}, \code{kernel}).
#'
#' @return The list returned by \code{\link{estimate_stable_cf}}, with the
#'   additional components \code{rho} (estimated scale of the noise),
#'   \code{dt} and \code{interpretation} (a character string).
#'
#' @seealso \code{\link{make_euler_residuals}}, \code{\link{recursive_drift}}
#' @examples
#' b_true <- function(x) -2.5 * x
#' n <- 1000; d <- 0.5; a <- 0.2
#' sim <- Euler_scheme(drift = function(x, t) b_true(x),
#'                     sig = function(x) 0.05,
#'                     alpha = 1.7, beta = 0, N = n, dt = n^(-d), seed = 1)
#'
#' # Drift estimated at the left end points, then residuals
#' x_left <- sim$X[-length(sim$X)]
#' fit_b <- recursive_drift(sim$X, x_left, a = a, d = d, c_h = 0.3)
#' res <- make_euler_residuals(sim$X, sim$dt, b_hat = fit_b$b_n)
#'
#' fit <- estimate_stable_noise(res$H, sim$dt, method = "recursive")
#' c(alpha = fit$alpha, beta = fit$beta, rho = fit$rho)
#' @export
estimate_stable_noise <- function(H, dt,
                                  method = c("empirical", "recursive"),
                                  location = c("zero", "free"), ...) {
  method <- match.arg(method)
  location <- match.arg(location)
  if (!.stable_scalar(dt) || dt <= 0) stop("dt must be strictly positive.")
  fit <- estimate_stable_cf(H, method = method, location = location, ...)
  fit$rho <- fit$gamma / dt^(1 / fit$alpha)
  if (!is.finite(fit$rho) || fit$rho <= 0) {
    stop("Estimate of rho cannot be represented.")
  }
  fit$dt <- dt
  fit$interpretation <- if (location == "zero") {
    "Standardised strictly stable noise (S1, gamma_Z = 1)."
  } else {
    "Scale under gamma_Z = 1 (S1); location estimated freely."
  }
  fit
}

# Euler residuals computed at the right time position (left end point).
# b_hat can be a function b(x) OR a vector of length n, for instance
# fit_drift$b_n if fit_drift was evaluated at x_values = X_left.
# phi must be a known function that does NOT vanish on the trajectory.
#' Euler Residuals
#'
#' Computes the residuals
#' \deqn{H_i = \frac{X_i - X_{i-1} - \hat b(X_{i-1})\,\Delta}
#'   {\varphi(X_{i-1})}, \qquad i = 1, \dots, n,}{H_i = (X_i - X_(i-1) - bhat(X_(i-1)) dt) / phi(X_(i-1)),  i = 1, ..., n,}
#' with the drift and the function \eqn{\varphi}{phi} evaluated at the left
#' end point of each step.
#'
#' @param obs Numeric vector of the \eqn{n + 1} observations (at least 3).
#' @param dt Sampling step (strictly positive).
#' @param b_hat Drift: either a function \code{b(x)}, or a numeric vector
#'   of length \eqn{n} with its values at the left end points
#'   \code{obs[-length(obs)]}, for instance the component \code{b_n} of
#'   \code{\link{recursive_drift}} evaluated at these points.
#' @param phi Known function \eqn{\varphi}{phi}, which must not vanish on
#'   the trajectory. Defaults to the constant 1.
#'
#' @return A list with components \code{H} (residuals), \code{X_left}
#'   (left end points), \code{b_hat_left} and \code{phi_left} (values of
#'   the drift and of \eqn{\varphi}{phi} at these points), \code{dt} and
#'   \code{n}.
#'
#' @seealso \code{\link{estimate_stable_noise}}
#' @examples
#' r <- make_euler_residuals(c(0, 1, 1001), dt = 0.1, b_hat = c(0, 0))
#' r$H
#' r2 <- make_euler_residuals(c(0, 0.5, 0.2, 0.4), dt = 0.1,
#'                            b_hat = function(x) -x,
#'                            phi = function(x) 1 + 0.25 * tanh(x))
#' r2$H
#' @export
make_euler_residuals <- function(obs, dt, b_hat, phi = function(x) 1) {
  if (!.stable_numeric_vector(obs, 3L) || !.stable_scalar(dt) || dt <= 0 ||
      !is.function(phi)) {
    stop("Check obs, dt and phi (known function).")
  }
  left <- obs[-length(obs)]
  n <- length(left)
  if (is.function(b_hat)) {
    b_values <- vapply(left, b_hat, numeric(1L))
  } else {
    b_values <- b_hat
  }
  if (!.stable_numeric_vector(b_values) || length(b_values) != n) {
    stop("b_hat must provide exactly one finite value per left end point.")
  }
  phi_values <- vapply(left, phi, numeric(1L))
  if (any(!is.finite(phi_values)) || any(phi_values == 0)) {
    stop("phi(X_{i-1}) must be finite and non-zero for each i.")
  }
  H <- (diff(obs) - b_values * dt) / phi_values
  if (any(!is.finite(H))) stop("Non-finite residuals.")
  list(H = H, X_left = left, b_hat_left = b_values,
       phi_left = phi_values, dt = dt, n = n)
}
