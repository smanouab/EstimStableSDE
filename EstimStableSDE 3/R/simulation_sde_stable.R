# ============================================================================
# Simulation of an SDE with alpha-stable noise by the Euler scheme
# ============================================================================
# Model: dX_t = b(X_t, t) dt + sigma(X_{t-}) dL_t.
# For the model of the paper: gamma = 1, loc = 0, sig(x) = rho * phi(x).
# rstable_process() provides the noise (S1 parameterisation by default).
# drift(x, t) takes two arguments; sig(x) takes one argument.
# N increments correspond to N + 1 observations.
# All the increments are kept without modification.
# ============================================================================

#' Euler Scheme for a Stable-Driven Stochastic Differential Equation
#'
#' Simulates the solution of
#' \deqn{dX_t = b(X_t, t)\,dt + \sigma(X_{t^-})\,dL_t,}{dX_t = b(X_t, t) dt + sigma(X_t-) dL_t,}
#' where \eqn{L} is an \eqn{\alpha}-stable Levy process, with the Euler
#' scheme \eqn{X_{i+1} = X_i + b(X_i, t_i)\,\Delta + \sigma(X_i)\,\Delta L_i}.
#' The coefficients are evaluated at the left end point of each step and the
#' increments of the noise are used without any truncation. For the model
#' \eqn{dX_t = b(X_t)\,dt + \rho\,\varphi(X_{t^-})\,dZ_t} studied in the
#' package, use \code{gamma = 1}, \code{loc = 0} and
#' \code{sig = function(x) rho * phi(x)}.
#'
#' @param drift Function \code{b(x, t)} of two arguments returning one
#'   finite number.
#' @param sig Function \code{sigma(x)} of one argument returning one finite
#'   number.
#' @param alpha,beta,gamma,loc Stability index, skewness, scale and location
#'   (S1 parameterisation) of the driving Levy process; see
#'   \code{\link{rstable_process}}.
#' @param N Number of increments (positive integer). The path has
#'   \code{N + 1} observations.
#' @param start Initial time.
#' @param stop,dt Final time or time step. Give one or the other, not both.
#'   If both are \code{NULL}, \code{stop = 1} is used.
#' @param x0 Initial value \eqn{X_0}.
#' @param pm Parameterisation used for the simulation of the noise, \code{1}
#'   (S1, default) or \code{0} (S0).
#' @param seed Optional non-negative integer passed to
#'   \code{\link{rstable_process}}; if not \code{NULL} the state of the
#'   random number generator of the session is modified.
#' @param increments Optional numeric vector of length \code{N} with the
#'   increments of the Levy process to use instead of simulating them, for
#'   instance to reuse the same noise. In that case \code{seed} has no
#'   effect.
#' @param graph Logical. If \code{TRUE}, the path is plotted with
#'   \pkg{ggplot2}.
#' @param hist Logical. If \code{TRUE} (and \code{graph = TRUE}), a
#'   histogram of the values taken by the path is also plotted.
#'
#' @return An object of class \code{"stable_euler_simulation"}, a list with
#'   components
#'   \item{time}{time grid, of length \code{N + 1};}
#'   \item{X}{simulated path;}
#'   \item{dt}{time step actually used;}
#'   \item{increments, increments_original, increments_used}{the increments
#'     of the Levy process (three names for the same unmodified vector, kept
#'     for compatibility);}
#'   \item{drift_left, sigma_left}{values of the coefficients at the left
#'     end points;}
#'   \item{parameters}{list of the parameters of the simulation.}
#'
#' @seealso \code{\link{rstable_process}}, \code{\link{recursive_drift}}
#' @examples
#' b <- function(x, t) 2.5 * (0.05 - x)
#' sig <- function(x) 0.2
#' n <- 1000
#' sim <- Euler_scheme(b, sig, alpha = 1.7, N = n, dt = n^(-0.45),
#'                     x0 = 0.05, seed = 124)
#' plot(sim$time, sim$X, type = "l", xlab = "t", ylab = "X(t)")
#'
#' # Same path obtained from the same increments
#' sim2 <- Euler_scheme(b, sig, alpha = 1.7, N = n, dt = sim$dt,
#'                      x0 = 0.05, increments = sim$increments)
#' all.equal(sim$X, sim2$X)
#' @export
Euler_scheme <- function(drift, sig,
                         alpha = 1.7, beta = 0, gamma = 1, loc = 0,
                         N = 1000L, start = 0, stop = NULL, dt = NULL,
                         x0 = 0, pm = 1L, seed = NULL,
                         increments = NULL,
                         graph = FALSE, hist = FALSE) {

  # 1. Validation of the arguments
  scalar_finite <- function(z) {
    is.numeric(z) && length(z) == 1L && is.finite(z)
  }

  if (!is.function(drift) || !is.function(sig)) {
    base::stop("'drift' and 'sig' must be functions b(x, t) and sigma(x).")
  }
  if (!scalar_finite(N) || N < 1 || N != floor(N) ||
      N >= .Machine$integer.max) {
    base::stop("'N' must be a valid strictly positive integer.")
  }
  if (!scalar_finite(start) || !scalar_finite(x0)) {
    base::stop("'start' and 'x0' must be finite.")
  }
  if (!scalar_finite(alpha) || alpha <= 0 || alpha > 2 ||
      !scalar_finite(beta) || abs(beta) > 1 ||
      !scalar_finite(gamma) || gamma <= 0 || !scalar_finite(loc)) {
    base::stop("Check: 0 < alpha <= 2, |beta| <= 1, gamma > 0, loc finite.")
  }
  if (!scalar_finite(pm) || !(pm %in% c(0, 1))) {
    base::stop("'pm' must be 0 or 1.")
  }
  if (!is.logical(graph) || length(graph) != 1L || is.na(graph) ||
      !is.logical(hist) || length(hist) != 1L || is.na(hist)) {
    base::stop("'graph' and 'hist' must be TRUE or FALSE.")
  }
  if (hist && !graph) {
    base::stop("Use graph = TRUE to display a histogram.")
  }

  N <- as.integer(N)
  pm <- as.integer(pm)

  # 2. Time grid: choose stop or dt
  if (is.null(stop) && is.null(dt)) stop <- 1
  if (!is.null(stop) && !is.null(dt)) {
    base::stop("Give 'stop' or 'dt', but not both.")
  }
  if (!is.null(stop)) {
    if (!scalar_finite(stop) || stop <= start) {
      base::stop("'stop' must be finite and strictly greater than 'start'.")
    }
    end_time <- stop
    dt_used <- (end_time - start) / N
  } else {
    if (!scalar_finite(dt) || dt <= 0) {
      base::stop("'dt' must be finite and strictly positive.")
    }
    end_time <- start + N * dt
    # Same convention for the step as in rstable_process(), including in
    # floating point arithmetic.
    dt_used <- (end_time - start) / N
  }
  if (!is.finite(end_time) || end_time <= start ||
      !is.finite(dt_used) || dt_used <= 0) {
    base::stop("The time step or the final time cannot be represented.")
  }
  time <- seq(from = start, to = end_time, length.out = N + 1L)
  if (any(!is.finite(time)) || any(diff(time) <= 0)) {
    base::stop("The time grid cannot be represented numerically.")
  }

  # 3. Increments of the Levy process
  if (is.null(increments)) {
    noise <- rstable_process(
      n_steps = N, a = alpha, b = beta, g = gamma, m = loc,
      start = start, stop = end_time, pm = pm,
      seed = seed, graph = FALSE
    )
    time <- noise$time
    dt_used <- noise$dt
    dL <- noise$increments
  } else {
    # The increments supplied must correspond to the chosen step and law.
    # Their law cannot be checked from the vector alone.
    if (!is.null(seed)) {
      warning("'seed' has no effect when the increments are supplied.",
              call. = FALSE)
    }
    if (!is.numeric(increments) || !is.null(dim(increments)) ||
        length(increments) != N || any(!is.finite(increments))) {
      base::stop("'increments' must be a finite numeric vector of length N.")
    }
    dL <- as.numeric(increments)
  }

  # 4. Euler scheme: coefficients evaluated at the left end point
  X <- numeric(N + 1L)
  drift_left <- numeric(N)
  sigma_left <- numeric(N)
  X[1L] <- x0

  for (i in seq_len(N)) {
    bi <- drift(X[i], time[i])
    si <- sig(X[i])
    if (!scalar_finite(bi) || !scalar_finite(si)) {
      base::stop(sprintf("Non-finite or non-scalar coefficients at step %d.", i))
    }
    drift_left[i] <- bi
    sigma_left[i] <- si
    X[i + 1L] <- X[i] + bi * dt_used + si * dL[i]
    if (!is.finite(X[i + 1L])) {
      base::stop(sprintf("Non-finite path at step %d.", i))
    }
  }

  # 5. Results
  # The exact coefficients stored here are only used for the simulation and
  # for diagnostics; they must not be fed to the estimators.
  # The two former names of the increments are kept for compatibility.
  # The three components are exactly the same unmodified vector.
  result <- list(
    time = time,
    X = X,
    dt = dt_used,
    increments = dL,
    increments_original = dL,
    increments_used = dL,
    drift_left = drift_left,
    sigma_left = sigma_left,
    parameters = list(alpha = alpha, beta = beta, gamma = gamma,
                      loc = loc, pm = pm, x0 = x0,
                      N = N, start = start, stop = end_time)
  )
  class(result) <- c("stable_euler_simulation", "list")

  # 6. Optional display
  if (graph) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      base::stop("Package 'ggplot2' is required to use graph = TRUE.")
    }
    df <- data.frame(time = time, X = X)
    p <- ggplot2::ggplot(df, ggplot2::aes(x = time, y = X)) +
      ggplot2::geom_line(color = "purple", linewidth = 0.5) +
      ggplot2::labs(title = "Euler path with alpha-stable noise",
                    x = "Time", y = "X(t)") +
      ggplot2::theme_minimal()
    print(p)

    if (hist) {
      # Empirical occupation distribution, not a density at a fixed time.
      p_hist <- ggplot2::ggplot(df, ggplot2::aes(x = X)) +
        ggplot2::geom_histogram(
          ggplot2::aes(y = ggplot2::after_stat(density)),
          bins = 40, fill = "lightblue", color = "white"
        ) +
        ggplot2::labs(title = "Empirical occupation of the path",
                      x = "X", y = "Empirical density") +
        ggplot2::theme_minimal()
      print(p_hist)
    }
  }

  return(result)
}
