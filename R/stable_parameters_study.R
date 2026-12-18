# =============================================================================
# Recursive estimation of the stable parameters as a function of (n, d)
# =============================================================================
# Delta_n = n^(-d), gamma_Z = 1, S1 location = 0.
# The true drift and the true parameters are used for the simulation;
# the true parameters are also used to compute the error.
# The residuals are built from X, Delta_n, b_n and the known phi only.
# No projection of the estimates and no modification of the increments.
# RMSE2_global = mean of the squared errors over the three parameters and
# over the repetitions that gave three finite estimates.
# =============================================================================

#' Monte Carlo Study of the Estimators of the Noise Parameters
#'
#' For each pair \eqn{(n, d)}, simulates \code{M} trajectories of
#' \eqn{dX_t = b(X_t)\,dt + \rho\,\varphi(X_{t^-})\,dZ_t} with step
#' \eqn{\Delta_n = n^{-d}}, estimates the drift at the left end points
#' with \code{\link{recursive_drift}}, computes the Euler residuals with
#' \code{\link{make_euler_residuals}} and estimates
#' \eqn{(\alpha, \beta, \rho)} with \code{\link{estimate_stable_noise}}
#' (recursive characteristic function, location zero). The true drift and
#' the true parameters are used for the simulation, and the true
#' parameters for the computation of the errors; the residuals are built
#' from the observations, the estimated drift and the known function
#' \eqn{\varphi}{phi} only. The estimates are not projected on the domain
#' of the parameters.
#'
#' @param n_values Integer vector of numbers of increments (at least 30).
#' @param d_values Numeric vector of exponents \eqn{d} of the sampling
#'   step; see \code{\link{validate_assumption_2_5}}.
#' @param M Number of independent repetitions for each pair \eqn{(n, d)}.
#' @param alpha_true,beta_true,rho_true True stability index (in
#'   \code{(1, 2)}), skewness and scale of the noise.
#' @param b_true True drift \code{b(x)}.
#' @param phi_known Known function \eqn{\varphi}{phi}, which must not
#'   vanish.
#' @param x0 Initial value of the trajectories.
#' @param a,c_gamma,c_h Constants of the tuning sequences of the recursive
#'   drift estimator.
#' @param cf_gain,cf_h,cf_a Constants of the recursive estimator of the
#'   characteristic function; see \code{\link{stable_cf_recursive}}.
#' @param drift_kernel Kernel function of the drift estimator; see
#'   \code{\link{kernels}}.
#' @param seed Non-negative integer. The repetitions use the seeds
#'   \code{seed}, \code{seed + 1}, ...; the state of the random number
#'   generator of the session is therefore modified.
#'
#' @return A list with components
#'   \item{summary}{data frame with one row per pair \eqn{(n, d)}:
#'     \code{d}, \code{n}, the means \code{alpha_rec}, \code{beta_rec},
#'     \code{rho_rec} of the estimates, \code{RMSE2_global} (mean, over the
#'     three parameters and the valid repetitions, of the squared errors)
#'     and \code{n_valid} (number of repetitions with three finite
#'     estimates);}
#'   \item{estimates}{data frame with the estimates of each repetition and
#'     a logical column \code{admissible} (are they in the domain of the
#'     model);}
#'   \item{errors}{data frame describing the repetitions that failed.}
#'
#' @seealso \code{\link{drift_rmse_study}}
#' @examples
#' res <- stable_parameters_study(
#'   n_values = c(300, 600), d_values = 0.45, M = 2,
#'   alpha_true = 1.7, beta_true = 0, rho_true = 0.2,
#'   b_true = function(x) 0.5 - x, phi_known = function(x) 1, x0 = 0.5,
#'   a = 0.15, c_gamma = 1, c_h = 1
#' )
#' res$summary
#' res$estimates
#' @export
stable_parameters_study <- function(
    n_values = c(500L, 1000L, 3000L, 5000L),
    d_values = c(0.40, 0.45, 0.50, 0.55),
    M = 10L,
    alpha_true, beta_true, rho_true,
    b_true, phi_known, x0,
    a, c_gamma, c_h,
    cf_gain = 1, cf_h = 0.20, cf_a = 0.20,
    drift_kernel = kernel_epanechnikov,
    seed = 2026L) {

  # 1. Validation of the arguments
  is_scalar <- function(z) is.numeric(z) && length(z) == 1L && is.finite(z)
  is_vector <- function(z) is.numeric(z) && is.null(dim(z)) &&
    length(z) > 0L && all(is.finite(z))
  if (!is.function(b_true) || !is.function(phi_known) || !is.function(drift_kernel)) {
    stop("b_true, phi_known and drift_kernel must be functions.")
  }
  if (!is_vector(n_values) || any(n_values < 30) ||
      any(n_values != floor(n_values)) || any(n_values >= .Machine$integer.max)) {
    stop("n_values: valid integers >= 30 are required.")
  }
  if (!is_vector(d_values)) stop("Invalid d_values.")
  if (!is_scalar(M) || M < 1 || M != floor(M) || M > .Machine$integer.max) {
    stop("M must be a valid strictly positive integer.")
  }
  if (!is_scalar(alpha_true) || alpha_true <= 1 || alpha_true >= 2 ||
      !is_scalar(beta_true) || abs(beta_true) > 1 ||
      !is_scalar(rho_true) || rho_true <= 0 || !is_scalar(x0)) {
    stop("Check 1 < alpha_true < 2, |beta_true| <= 1, rho_true > 0 and x0 finite.")
  }
  if (!is_scalar(cf_gain) || cf_gain <= 0 || cf_gain > 1 ||
      !is_scalar(cf_h) || cf_h <= 0 || !is_scalar(cf_a) || cf_a <= 0) {
    stop("Check 0 < cf_gain <= 1, cf_h > 0 and cf_a > 0.")
  }
  if (!is_scalar(seed) || seed < 0 || seed != floor(seed) ||
      seed + as.double(length(n_values)) * length(d_values) * M - 1 >
      .Machine$integer.max) {
    stop("Invalid seed or sequence of seeds.")
  }
  M <- as.integer(M)

  # Sufficient conditions for every alpha in (1, 2): alpha = NULL is used,
  # neither the true value nor an arbitrary bound.
  for (di in d_values) {
    validate_assumption_2_5(a = a, d = di, c_gamma = c_gamma, c_h = c_h)
  }

  # 2. Simulation model, independent of external drift/sig objects
  b_model <- b_true
  phi_model <- phi_known
  rho_model <- rho_true
  drift_euler <- function(x, t) b_model(x)
  sig_euler <- function(x) rho_model * phi_model(x)
  true_values <- c(alpha = alpha_true, beta = beta_true, rho = rho_true)

  summary_rows <- vector("list", length(d_values) * length(n_values))
  detail <- vector("list", length(summary_rows))
  failures <- list()
  i <- 0L

  # 3. Numerical experiments
  for (di in d_values) {
    for (ni in n_values) {
      i <- i + 1L
      ni <- as.integer(ni)
      delta_n <- ni^(-di)
      est <- matrix(NA_real_, nrow = M, ncol = 3L,
                    dimnames = list(NULL, c("alpha", "beta", "rho")))
      admissible <- rep(NA, M)

      for (r in seq_len(M)) {
        seed_r <- as.integer(seed + (as.double(i) - 1) * M + r - 1)
        # A failure of the simulation stops the study with its context.
        sim <- tryCatch(
          Euler_scheme(
            drift = drift_euler, sig = sig_euler,
            alpha = alpha_true, beta = beta_true,
            gamma = 1, loc = 0, pm = 1L,
            N = ni, start = 0, dt = delta_n, x0 = x0,
            seed = seed_r, graph = FALSE
          ),
          error = function(e) {
            stop(sprintf("Simulation: n=%d, d=%g, repetition=%d: %s",
                         ni, di, r, conditionMessage(e)), call. = FALSE)
          }
        )

        # No subsampling of the residuals. A failure is recorded.
        val <- tryCatch({
          left <- utils::head(sim$X, -1L)
          fit_b <- recursive_drift(
            obs = sim$X, x_values = left,
            a = a, d = di, c_gamma = c_gamma, c_h = c_h,
            kernel = drift_kernel, delta = sim$dt,
            return_history = FALSE
          )
          if (!all(is.finite(fit_b$b_n))) {
            stop("Drift estimator undefined at some left end points.")
          }
          H <- make_euler_residuals(
            obs = sim$X, dt = sim$dt,
            b_hat = fit_b$b_n, phi = phi_model
          )$H
          fit <- estimate_stable_noise(
            H = H, dt = sim$dt,
            method = "recursive", location = "zero",
            cf_gain = cf_gain, cf_h = cf_h, cf_a = cf_a
          )
          param <- c(alpha = fit$alpha, beta = fit$beta, rho = fit$rho)
          if (length(param) != 3L || any(!is.finite(param))) {
            stop("Three finite estimates are required.")
          }
          param
        }, error = function(e) {
          failures[[length(failures) + 1L]] <<- data.frame(
            d = di, n = ni, repetition = r, seed = seed_r,
            message = conditionMessage(e), stringsAsFactors = FALSE
          )
          NULL
        })
        if (!is.null(val)) {
          est[r, ] <- val
          # Diagnostic only: changes neither the value nor its inclusion.
          admissible[r] <- val[1L] > 1 && val[1L] < 2 &&
            abs(val[2L]) <= 1 && val[3L] > 0
        }
      }

      # 4. Aggregation over the repetitions with three finite estimates
      ok <- rowSums(is.finite(est)) == 3L
      m_valid <- sum(ok)
      means <- if (m_valid > 0L) {
        colMeans(est[ok, , drop = FALSE])
      } else {
        c(alpha = NA_real_, beta = NA_real_, rho = NA_real_)
      }
      squared_error <- if (m_valid > 0L) {
        deviations <- sweep(est[ok, , drop = FALSE], 2L, true_values, "-")
        mean(rowMeans(deviations^2))
      } else NA_real_

      summary_rows[[i]] <- data.frame(
        d = di, n = ni,
        alpha_rec = unname(means[1L]),
        beta_rec = unname(means[2L]),
        rho_rec = unname(means[3L]),
        RMSE2_global = squared_error,
        n_valid = m_valid
      )
      detail[[i]] <- data.frame(
        d = di, n = ni, repetition = seq_len(M),
        alpha_rec = est[, 1L], beta_rec = est[, 2L], rho_rec = est[, 3L],
        admissible = admissible
      )
      if (m_valid < M) {
        warning(sprintf("n=%d, d=%g: %d/%d repetitions can be evaluated; see $errors.",
                        ni, di, m_valid, M), call. = FALSE)
      }
      if (m_valid > 0L && !is.finite(squared_error)) {
        warning(sprintf("n=%d, d=%g: squared error cannot be represented.", ni, di),
                call. = FALSE)
      }
    }
  }

  list(
    summary = do.call(rbind, summary_rows),
    estimates = do.call(rbind, detail),
    errors = if (length(failures)) do.call(rbind, failures) else data.frame(
      d = numeric(), n = integer(), repetition = integer(), seed = integer(),
      message = character()
    )
  )
}
