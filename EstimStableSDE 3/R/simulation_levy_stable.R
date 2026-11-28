# ================================================================
# Simulation of an alpha-stable Levy process
# ================================================================
# For 1 < alpha <= 2: L_t = Z_t + mu*t, with Z strictly stable.
# The increments are defined in the S1 parameterisation of Nolan.
# In the simulations of the SDE: g = 1, m = 0 (rho comes in afterwards).
# No thresholding and no truncation of the increments.
# ================================================================

#' Simulate an Alpha-Stable Levy Process
#'
#' Simulates a path of \eqn{L_t = Z_t + m t} on a regular grid of
#' \code{[start, stop]}, where \eqn{Z} is a strictly \eqn{\alpha}-stable
#' Levy process with stability index \code{a}, skewness \code{b} and scale
#' \code{g} (S1 parameterisation of Nolan). Over a step of length \code{dt}
#' the increments are independent stable variables with scale
#' \eqn{g\,dt^{1/a}} and S1 location \eqn{m\,dt}. The path starts at 0 and
#' the increments are never truncated.
#'
#' @param n_steps Number of increments (positive integer). The path has
#'   \code{n_steps + 1} points.
#' @param a Stability index \eqn{\alpha} in \code{(0, 2]}. The estimation
#'   functions of the package assume \eqn{1 < \alpha < 2}.
#' @param b Skewness parameter \eqn{\beta} in \code{[-1, 1]}.
#' @param g Scale parameter of the process (strictly positive).
#' @param m Deterministic drift (S1 location per unit of time).
#' @param start,stop Bounds of the time interval, with \code{stop > start}.
#' @param pm Parameterisation passed to \code{\link[stabledist]{rstable}}:
#'   \code{1} (S1, default) or \code{0} (S0). The law of the increments is
#'   the same in both cases; with \code{pm = 0} the location is converted.
#' @param seed Optional non-negative integer. If not \code{NULL},
#'   \code{set.seed(seed)} is called before simulating, which modifies the
#'   state of the random number generator of the session.
#' @param graph Logical. If \code{TRUE}, the path is plotted with
#'   \pkg{ggplot2}.
#' @param hist_density Logical. If \code{TRUE} (and \code{graph = TRUE}), a
#'   histogram of the centred and normalised increments is also plotted.
#'
#' @return A list with components
#'   \item{time}{time grid, of length \code{n_steps + 1};}
#'   \item{path}{simulated path, starting at 0;}
#'   \item{increments}{the \code{n_steps} simulated increments;}
#'   \item{dt}{time step;}
#'   \item{increment_parameters}{list with the parameters of the law of one
#'     increment (\code{alpha}, \code{beta}, \code{gamma}, \code{delta_s1},
#'     \code{delta_sim}, \code{pm});}
#'   \item{parameters}{list with the parameters of the process and of the
#'     grid.}
#'
#' @seealso \code{\link{Euler_scheme}}
#' @examples
#' sim <- rstable_process(n_steps = 500, a = 1.7, b = 0.5, seed = 124)
#' plot(sim$time, sim$path, type = "l", xlab = "t", ylab = "L(t)")
#' sim$increment_parameters
#'
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   sim <- rstable_process(n_steps = 500, a = 1.7, seed = 124,
#'                          graph = TRUE, hist_density = TRUE)
#' }
#' @export
rstable_process <- function(n_steps = 1000L,
                            a = 1.85, b = 0, g = 1, m = 0,
                            start = 0, stop = 1,
                            pm = 1L, seed = NULL,
                            graph = FALSE, hist_density = FALSE) {

  # 1. Validation of the arguments
  scalar_finite <- function(z) {
    is.numeric(z) && length(z) == 1L && is.finite(z)
  }

  if (!scalar_finite(n_steps) || n_steps < 1 ||
      n_steps != floor(n_steps) || n_steps >= .Machine$integer.max) {
    stop("'n_steps' must be a valid strictly positive integer.")
  }
  if (!scalar_finite(a) || a <= 0|| a > 2) {
    stop("The stability index 'a' must lie in (0, 2].")
  }
  if (!scalar_finite(b) || abs(b) > 1) {
    stop("The skewness parameter 'b' must lie in [-1, 1].")
  }
  if (!scalar_finite(g) || g <= 0) {
    stop("The scale parameter 'g' must be strictly positive.")
  }
  if (!scalar_finite(m)) {
    stop("The deterministic drift 'm' must be finite.")
  }
  if (!scalar_finite(start) || !scalar_finite(stop) || stop <= start) {
    stop("The time bounds must satisfy stop > start.")
  }
  if (!scalar_finite(pm) || !(pm %in% c(0, 1))) {
    stop("'pm' must be 0 (S0) or 1 (S1).")
  }
  if (!requireNamespace("stabledist", quietly = TRUE)) {
    stop("Package 'stabledist' is required.")
  }
  if (!is.null(seed)) {
    if (!scalar_finite(seed) || seed < 0 || seed != floor(seed) ||
        seed > .Machine$integer.max) {
      stop("'seed' must be NULL or a valid non-negative integer.")
    }
    set.seed(seed)
  }

  n_steps <- as.integer(n_steps)
  pm <- as.integer(pm)

  # 2. Time grid and parameters of the increments
  dt <- (stop - start) / n_steps
  time <- seq(start, stop, length.out = n_steps + 1L)
  scale_dt <- g * dt^(1 / a)
  location_s1 <- m * dt

  # Conversion from S1 to S0 without changing the law of the increments
  location_sim <- location_s1
  if (pm == 0L && a < 2) {
    location_sim <- location_s1 + b * scale_dt * tan(pi * a / 2)
  }

  # 3. Simulation of the independent increments and of the path
  increments <- stabledist::rstable(
    n = n_steps, alpha = a, beta = b,
    gamma = scale_dt, delta = location_sim, pm = pm
  )
  path <- c(0, cumsum(increments))

  if (any(!is.finite(increments)) || any(!is.finite(path))) {
    stop("The simulation contains non-finite values.")
  }

  # 4. Results (structure used by the other functions of the package)
  result <- list(
    time = time,
    path = path,
    increments = increments,
    dt = dt,
    increment_parameters = list(
      alpha = a, beta = b, gamma = scale_dt,
      delta_s1 = location_s1, delta_sim = location_sim, pm = pm
    ),
    parameters = list(
      alpha = a, beta = b, gamma = g, mu = m,
      start = start, stop = stop, n_steps = n_steps
    )
  )

  # 5. Optional display
  if (graph) {
    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      stop("Package 'ggplot2' is required to display the plots.")
    }

    trajectory <- data.frame(time = time, value = path)
    p <- ggplot2::ggplot(trajectory, ggplot2::aes(x = time, y = value)) +
      ggplot2::geom_line(linewidth = 0.5, color = "purple") +
      ggplot2::labs(
        title = "Path of the stable Levy process",
        x = "Time", y = "L(t)"
      ) +
      ggplot2::theme_minimal()
    print(p)

    if (hist_density) {
      normalized <- (increments - m * dt) / dt^(1 / a)
      data_increments <- data.frame(value = normalized)

      p_hist <- ggplot2::ggplot(data_increments, ggplot2::aes(x = value)) +
        ggplot2::geom_histogram(
          ggplot2::aes(y = ggplot2::after_stat(density)),
          bins = 50, fill = "lightblue", color = "white"
        ) +
        ggplot2::labs(
          title = "Centred and normalised increments",
          x = "(Delta L - mu*dt) / dt^(1/alpha)", y = "Density"
        ) +
        ggplot2::theme_minimal()
      print(p_hist)
    }
  }

  return(result)
}
