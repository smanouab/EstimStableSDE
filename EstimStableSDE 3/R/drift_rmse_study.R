# =============================================================================
# Error of the drift estimators as a function of (n, d)
# =============================================================================
# Comparison of the recursive kernel and Nadaraya-Watson estimators on the
# same trajectories and evaluation points.
# The true parameters are used for the simulation; b_true for the evaluation.
# The smoothing sequences are fixed before the simulation.
# No choice of the smoothing parameters from the observed errors.
# By default: grid of 101 points between min(X) and max(X), for each
# simulation. Points without common support are reported by the coverage.
# This empirical score on random domains is not a MISE.
# =============================================================================

#' Monte Carlo Study of the Drift Estimators
#'
#' For each pair \eqn{(n, d)}, simulates \code{M} trajectories of the
#' equation with step \eqn{\Delta_n = n^{-d}} using
#' \code{\link{Euler_scheme}}, estimates the drift with the recursive
#' kernel estimator (\code{\link{recursive_drift}}) and with the
#' Nadaraya-Watson estimator with bandwidth \eqn{n^{-1/5}}
#' (\code{\link{kernel_drift_batch}}), and compares both with the true
#' drift on the same grid of points. The tuning constants are fixed before
#' the simulations, and the true drift is used only to evaluate the errors.
#'
#' For each trajectory the spatial root mean squared error of each
#' estimator is computed on the points of the grid where both estimators
#' are defined. The columns \code{RMSE_recursive} and \code{RMSE_nadaraya}
#' of the summary contain the mean, over the valid repetitions, of the
#' squares of these errors (that is, a mean squared error: no square root
#' is taken). Since the grid depends on each trajectory when
#' \code{grid = "trajectory"}, this empirical score is not a mean
#' integrated squared error.
#'
#' @param n_values Integer vector of numbers of increments (at least 3).
#' @param d_values Numeric vector of exponents \eqn{d} of the sampling
#'   step. Each value must satisfy the conditions of
#'   \code{\link{validate_assumption_2_5}} with \code{alpha = NULL}.
#' @param M Number of independent repetitions for each pair \eqn{(n, d)}.
#' @param alpha_true,beta_true Stability index (in \code{(1, 2)}) and
#'   skewness of the simulated noise.
#' @param drift,sig Functions \code{b(x, t)} and \code{sigma(x)} passed to
#'   \code{\link{Euler_scheme}}.
#' @param b_true Vectorised function \code{b(x)}: the true drift, used
#'   only to evaluate the errors.
#' @param x0 Initial value of the trajectories.
#' @param a,c_gamma,c_h Constants of the tuning sequences of the recursive
#'   estimator.
#' @param x_grid Strictly increasing grid of evaluation points, required
#'   if \code{grid = "fixed"} and not allowed otherwise.
#' @param grid \code{"trajectory"} (default): for each simulation, a
#'   regular grid of \code{n_grid} points between the minimum and the
#'   maximum of the trajectory; \code{"fixed"}: the grid \code{x_grid}.
#' @param n_grid Number of points of the grid when
#'   \code{grid = "trajectory"}.
#' @param kernel Kernel function used by both estimators; see
#'   \code{\link{kernels}}.
#' @param seed Non-negative integer. The repetitions use the seeds
#'   \code{seed}, \code{seed + 1}, ...; the state of the random number
#'   generator of the session is therefore modified.
#' @param verbose Logical. If \code{TRUE}, a message is printed for each
#'   pair \eqn{(n, d)}.
#'
#' @return An object of class \code{"drift_rmse_study"}, a list with
#'   components
#'   \item{summary}{data frame with one row per pair \eqn{(n, d)}:
#'     \code{d}, \code{n}, \code{RMSE_recursive}, \code{RMSE_nadaraya},
#'     \code{valid_repetitions}, \code{M}, \code{mean_coverage} (mean
#'     fraction of grid points where both estimators are defined);}
#'   \item{repetitions}{data frame with one row per repetition (seed,
#'     spatial root mean squared errors, coverage);}
#'   \item{errors}{data frame describing the repetitions that failed;}
#'   \item{configuration}{list of the settings of the study.}
#'
#' @seealso \code{\link{drift_rmse_table}}, \code{\link{stable_parameters_study}}
#' @examples
#' res <- drift_rmse_study(
#'   n_values = c(300, 600), d_values = 0.45, M = 2,
#'   alpha_true = 1.7, beta_true = 0,
#'   drift = function(x, t) 0.5 - x, sig = function(x) 0.2,
#'   b_true = function(x) 0.5 - x, x0 = 0.5,
#'   a = 0.15, c_gamma = 1, c_h = 1
#' )
#' drift_rmse_table(res)
#' drift_coverage_table(res)
#' res$errors
#' @export
drift_rmse_study <- function(
    n_values = c(500L, 1000L, 2000L, 3000L),
    d_values = c(0.40, 0.45, 0.50, 0.55),
    M = 10L,
    alpha_true, beta_true, drift, sig, b_true, x0,
    a, c_gamma, c_h,
    x_grid = NULL,
    grid = c("trajectory", "fixed"),
    n_grid = 101L,
    kernel = kernel_epanechnikov,
    seed = 2026L,
    verbose = FALSE) {

  is_scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  is_vector <- function(x) is.numeric(x) && is.null(dim(x)) &&
    length(x) > 0L && all(is.finite(x))
  is_integer <- function(x, minimum) is_scalar(x) && x >= minimum &&
    x == floor(x) && x <= .Machine$integer.max - 1

  grid <- match.arg(grid)
  if (!is_vector(n_values) || any(n_values < 3) ||
      any(n_values != floor(n_values)) ||
      any(n_values > .Machine$integer.max - 1)) {
    stop("n_values: integers >= 3 are required.")
  }
  if (!is_vector(d_values)) stop("Invalid d_values.")
  if (!is_integer(M, 1)) stop("M must be an integer >= 1.")
  if (!is_integer(n_grid, 2)) stop("n_grid must be an integer >= 2.")
  if (!is_scalar(alpha_true) || alpha_true <= 1 || alpha_true >= 2 ||
      !is_scalar(beta_true) || abs(beta_true) > 1) {
    stop("Check 1 < alpha_true < 2 and |beta_true| <= 1.")
  }
  if (!is.function(drift) || !is.function(sig) ||
      !is.function(b_true) || !is.function(kernel)) {
    stop("drift, sig, b_true and kernel must be functions.")
  }
  if (!is_scalar(x0)) stop("x0 must be a finite number.")
  if (grid == "fixed" && (!is_vector(x_grid) || length(x_grid) < 2L ||
                          any(diff(x_grid) <= 0))) {
    stop("For grid = 'fixed', supply a strictly increasing x_grid.")
  }
  if (grid == "trajectory" && !is.null(x_grid)) {
    stop("x_grid is reserved for grid = 'fixed'.")
  }
  if (!is_scalar(seed) || seed < 0 || seed != floor(seed) ||
      seed > .Machine$integer.max) stop("Invalid seed.")
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.")
  }

  n_values <- unique(as.integer(n_values))
  d_values <- unique(as.numeric(d_values))
  M <- as.integer(M)
  n_grid <- as.integer(n_grid)
  n_config <- as.double(length(n_values)) * length(d_values)
  if (seed + n_config * M - 1 > .Machine$integer.max) {
    stop("Random seeds too large.")
  }

  # Sufficient conditions for every alpha in (1,2), without the true value.
  for (dd in d_values) {
    validate_assumption_2_5(a = a, d = dd, c_gamma = c_gamma, c_h = c_h)
  }

  grid_for_simulation <- function(X) {
    if (grid == "fixed") return(as.numeric(x_grid))
    I <- range(X)
    if (any(!is.finite(I)) || I[1L] >= I[2L]) {
      stop("The trajectory does not allow a non-degenerate grid to be built.")
    }
    seq(I[1L], I[2L], length.out = n_grid)
  }

  # Root mean square, without intermediate overflow.
  rms <- function(x) {
    if (!length(x)) return(NA_real_)
    s <- max(abs(x))
    if (s == 0) return(0)
    s * sqrt(mean((x / s)^2))
  }

  rows <- vector("list", n_config)
  details <- vector("list", n_config)
  failures <- list()
  config_index <- 0L
  seed_index <- 0

  for (dd in d_values) for (nn in n_values) {
    config_index <- config_index + 1L
    if (verbose) message(sprintf("RMSE: n=%d, d=%.2f", nn, dd))
    delta_n <- nn^(-dd)
    rmse_rec <- rmse_nw <- coverage <- rep(NA_real_, M)
    n_common <- n_points <- rep(NA_integer_, M)
    seeds <- integer(M)

    for (r in seq_len(M)) {
      seed_r <- as.integer(seed + seed_index)
      seeds[r] <- seed_r
      seed_index <- seed_index + 1

      trial <- tryCatch({
        sim_r <- Euler_scheme(
          drift = drift, sig = sig,
          alpha = alpha_true, beta = beta_true,
          gamma = 1, loc = 0,
          N = nn, start = 0, dt = delta_n, x0 = x0,
          pm = 1L, seed = seed_r, graph = FALSE
        )
        if (!isTRUE(all.equal(sim_r$dt, delta_n, tolerance = 1e-9))) {
          stop("Simulation step different from n^(-d).")
        }

        x_grid_r <- grid_for_simulation(sim_r$X)
        # The estimation only receives the observations and the fixed tuning.
        b_rec <- recursive_drift(
          obs = sim_r$X, x_values = x_grid_r,
          a = a, d = dd, c_gamma = c_gamma, c_h = c_h,
          kernel = kernel, delta = sim_r$dt, return_history = FALSE
        )
        b_nw <- kernel_drift_batch(
          obs = sim_r$X, x_values = x_grid_r,
          h = nn^(-1/5), delta = sim_r$dt, kernel = kernel
        )

        # The true drift is only used at this stage: evaluation.
        b_true_r <- b_true(x_grid_r)
        if (!is_vector(b_true_r) || length(b_true_r) != length(x_grid_r)) {
          stop("b_true(x_grid_r) must provide one finite value per point.")
        }
        # Compare on the common support, without a coverage threshold.
        # Undefined estimates are neither corrected nor replaced.
        common <- is.finite(b_rec$b_n) & is.finite(b_nw$b_n)
        nb <- sum(common)
        rec <- nw <- NA_real_
        if (nb > 0L) {
          rec <- drift_error_metrics(b_rec$b_n[common], b_true_r[common])$RMSE
          nw <- drift_error_metrics(b_nw$b_n[common], b_true_r[common])$RMSE
        }
        list(rec = rec, nw = nw, coverage = mean(common),
             n_common = nb, n_points = length(x_grid_r))
      }, error = function(e) {
        failures[[length(failures) + 1L]] <<- data.frame(
          d = dd, n = nn, repetition = r, seed = seed_r,
          message = conditionMessage(e), stringsAsFactors = FALSE
        )
        NULL
      })

      if (!is.null(trial)) {
        coverage[r] <- trial$coverage
        n_common[r] <- trial$n_common
        n_points[r] <- trial$n_points
        rmse_rec[r] <- trial$rec
        rmse_nw[r] <- trial$nw
        if (!is.finite(trial$rec) || !is.finite(trial$nw)) {
          failures[[length(failures) + 1L]] <- data.frame(
            d = dd, n = nn, repetition = r, seed = seed_r,
            message = "No common RMSE can be computed.", stringsAsFactors = FALSE
          )
        }
      }
    }

    kept <- is.finite(rmse_rec) & is.finite(rmse_nw)
    rows[[config_index]] <- data.frame(
      d = dd, n = nn,
      RMSE_recursive = mean(rmse_rec[kept]^2),
      RMSE_nadaraya = mean(rmse_nw[kept]^2),
      valid_repetitions = sum(kept), M = M,
      mean_coverage = if (all(is.na(coverage))) NA_real_
      else mean(coverage, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
    details[[config_index]] <- data.frame(
      d = dd, n = nn, repetition = seq_len(M), seed = seeds,
      RMSE_recursive = rmse_rec, RMSE_nadaraya = rmse_nw,
      n_common = n_common, n_points = n_points,
      coverage = coverage, valid = kept
    )
  }

  summary_table <- do.call(rbind, rows)
  repetitions <- do.call(rbind, details)
  if (any(!repetitions$valid)) {
    warning("Some repetitions cannot be evaluated; see $errors and $repetitions.",
            call. = FALSE)
  }
  if (any(repetitions$coverage < 1, na.rm = TRUE)) {
    warning("Some grids have incomplete coverage; errors computed on the common points.",
            call. = FALSE)
  }
  structure(list(
    summary = summary_table,
    repetitions = repetitions,
    errors = if (length(failures)) do.call(rbind, failures) else data.frame(
      d = numeric(), n = integer(), repetition = integer(), seed = integer(),
      message = character()),
    configuration = list(n_values = n_values, d_values = d_values, M = M,
                         grid = grid, n_grid = n_grid,
                         x_grid = if (grid == "fixed") x_grid else NULL,
                         a = a, c_gamma = c_gamma, c_h = c_h,
                         h_nw = "n^(-1/5)", seed = seed)
  ), class = "drift_rmse_study")
}

# Main table.
#' Summary Tables of a Study of the Drift Estimators
#'
#' Extract tables from the result of \code{\link{drift_rmse_study}}:
#' \code{drift_rmse_table} gives the errors of the two estimators for all
#' pairs \eqn{(n, d)}, \code{drift_rmse_table_for_d} the same for one value
#' of \eqn{d}, \code{drift_coverage_table} the number of valid repetitions
#' and the mean coverage, and \code{drift_coverage_table_for_d} the latter
#' for one value of \eqn{d}.
#'
#' @param result Object returned by \code{\link{drift_rmse_study}}.
#' @param d One of the values of \code{d_values} used in the study.
#'
#' @return A data frame. \code{drift_rmse_table} has columns \code{d},
#'   \code{n}, \code{RMSE_recursive}, \code{RMSE_nadaraya} (see the details
#'   of \code{\link{drift_rmse_study}} for their definition);
#'   \code{drift_rmse_table_for_d} has the same columns without \code{d};
#'   \code{drift_coverage_table} and \code{drift_coverage_table_for_d} have
#'   columns \code{d}, \code{n}, \code{valid_repetitions}, \code{M},
#'   \code{mean_coverage}.
#'
#' @examples
#' res <- drift_rmse_study(
#'   n_values = c(300, 600), d_values = c(0.40, 0.45), M = 1,
#'   alpha_true = 1.7, beta_true = 0,
#'   drift = function(x, t) 0.5 - x, sig = function(x) 0.2,
#'   b_true = function(x) 0.5 - x, x0 = 0.5,
#'   a = 0.15, c_gamma = 1, c_h = 1
#' )
#' drift_rmse_table(res)
#' drift_rmse_table_for_d(res, 0.45)
#' drift_coverage_table(res)
#' drift_coverage_table_for_d(res, 0.45)
#' @name drift_rmse_tables
#' @export
drift_rmse_table <- function(result) {
  out <- result$summary[, c("d", "n", "RMSE_recursive", "RMSE_nadaraya"), drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @rdname drift_rmse_tables
#' @export
drift_rmse_table_for_d <- function(result, d) {
  tab <- drift_rmse_table(result)
  out <- tab[abs(tab$d - d) < 1e-10,
             c("n", "RMSE_recursive", "RMSE_nadaraya"), drop = FALSE]
  if (!nrow(out)) stop("Value of d absent from the results.")
  rownames(out) <- NULL
  out
}

# Diagnostics kept apart from the main table.
#' @rdname drift_rmse_tables
#' @export
drift_coverage_table <- function(result) {
  result$summary[, c("d", "n", "valid_repetitions", "M",
                     "mean_coverage"), drop = FALSE]
}

#' @rdname drift_rmse_tables
#' @export
drift_coverage_table_for_d <- function(result, d) {
  tab <- drift_coverage_table(result)
  out <- tab[abs(tab$d - d) < 1e-10, , drop = FALSE]
  rownames(out) <- NULL
  out
}
