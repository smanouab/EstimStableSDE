#' Estimateur Nadaraya-Watson avec bande passante adaptative
#'
#' @param obs Observations du processus
#' @param x_values Points x où estimer la dérive
#' @param kernel Fonction noyau (par défaut kernel_gauss)
#' @param alpha Paramètre alpha pour normalisation des incréments
#'
#' @return Un vecteur des estimations b_n
#' @export
nadaraya_1 <- function(obs, x_values, kernel = kernel_gauss, alpha = 1.5) {
  n <- length(obs)
  if (n < 2) stop("Le vecteur 'obs' doit contenir au moins deux observations.")
  
  Y <- n^(1/alpha) * diff(obs)
  h <- adaptive_bandwidth(obs)
  
  if (length(h) > 1 && length(h) != (n - 1)) stop("La bande passante adaptative doit être scalaire ou de longueur n - 1.")
  
  if (length(h) == 1) {
    K_mat <- outer(x_values, obs[-1], function(xi, obs_i) kernel((xi - obs_i) / h))
  } else {
    K_mat <- sapply(seq_along(obs[-1]), function(i) kernel((x_values - obs[i + 0]) / h[i]))
  }
  
  K_mat <- K_mat / h
  num <- K_mat %*% Y
  den <- rowSums(K_mat)
  
  b_n <- ifelse(den == 0, NA, num / den)
  names(b_n) <- paste0("x_", x_values)
  b_n
}
