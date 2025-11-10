#' Estimateur robuste de Nadaraya-Watson
#'
#' @param obs Observations du processus
#' @param x_values Points x où estimer la dérive
#' @param alpha Paramètre alpha pour normalisation des incréments
#' @param beta Paramètre beta pour ajuster l'échelle
#'
#' @return Un vecteur des estimations robustes b_n
#' @export
nadaraya_robust <- function(obs, x_values, alpha = 1.7, beta = 0.5) {
  require(MASS)
  obs <- na.omit(obs)
  n <- length(obs)
  
  dX <- diff(obs)
  q <- quantile(abs(dX), 0.99)
  dX[abs(dX) > q] <- sign(dX[abs(dX) > q]) * q
  Y <- n^(1/alpha) * dX
  
  scale_Y <- mad(Y)
  h <- scale_Y * n^(-1/(alpha + 1))
  
  b_n <- numeric(length(x_values))
  
  for (j in seq_along(x_values)) {
    xi <- x_values[j]
    w <- dnorm((xi - obs[-1]) / h)
    if (length(w) != length(Y)) stop("Dimensions incompatibles : w et Y doivent avoir la même taille")
    fit <- MASS::rlm(Y ~ 1, weights = w, psi = "huber")
    b_n[j] <- fit$coefficients[1]
  }
  b_n
}
