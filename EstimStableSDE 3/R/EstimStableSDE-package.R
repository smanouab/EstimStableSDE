#' EstimStableSDE: Estimation for Stable-Driven Stochastic Differential
#' Equations
#'
#' Tools to simulate and estimate the stochastic differential equation
#' \deqn{dX_t = b(X_t)\,dt + \rho\,\varphi(X_{t^-})\,dZ_t,}{dX_t = b(X_t) dt + rho phi(X_t-) dZ_t,}
#' where \eqn{Z} is a strictly \eqn{\alpha}-stable Levy process with
#' \eqn{1 < \alpha < 2}, observed at discrete times with step
#' \eqn{\Delta_n = n^{-d}}.
#'
#' @section Main functions:
#' \describe{
#'   \item{Simulation}{\code{\link{rstable_process}},
#'     \code{\link{Euler_scheme}}.}
#'   \item{Drift}{\code{\link{recursive_drift}} (recursive kernel
#'     estimator), \code{\link{kernel_drift_batch}} (Nadaraya-Watson
#'     benchmark), \code{\link{drift_error_metrics}},
#'     \code{\link{validate_assumption_2_5}}.}
#'   \item{Noise parameters}{\code{\link{make_euler_residuals}},
#'     \code{\link{estimate_stable_noise}},
#'     \code{\link{estimate_stable_cf}},
#'     \code{\link{stable_cf_recursive}}.}
#'   \item{Monte Carlo studies}{\code{\link{drift_rmse_study}},
#'     \code{\link{stable_parameters_study}}.}
#' }
#'
#' @references Dansou, N. Gc., Manou-Abi, S. M. and Slaoui, Y.
#'   Nonparametric recursive estimation for stable-driven stochastic
#'   differential equations. Preprint.
#'
#' @keywords internal
"_PACKAGE"

# Variables used inside ggplot2::aes() in the optional plots.
utils::globalVariables(c("value", "density"))
