#' Estimateur de Nadaraya-Watson (vectorisé)
#'
#' @param obs Observations du processus
#' @param x_values Points x où estimer la dérive
#' @param kernel Fonction noyau (par défaut kernel_gauss)
#' @param alpha Paramètre alpha pour normalisation des incréments
#'
#' @return Un vecteur des estimations b_n pour chaque x_values
#' @export
nadaraya <- function(obs, x_values, kernel = kernel_gauss, alpha = 1.5) {
  n <- length(obs)
  Y <- n^(1/alpha) * diff(obs)
  h <- bandwidth_plug(obs)
  
  K_mat <- outer(x_values, obs[-1], function(xi, obs_i) kernel((xi - obs_i) / h))
  
  b_n <- rowSums(K_mat * matrix(Y, nrow = length(x_values), ncol = length(Y), byrow = TRUE)) /
         rowSums(K_mat)
  
  names(b_n) <- paste0("x_", x_values)
  b_n
}
