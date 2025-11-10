#' Fonction caractéristique empirique Monte Carlo
#'
#' @param t_values Vecteur de valeurs t
#' @param obs Observations
#' @return Vecteur complexe de phi(t)
#' @export
phi_emp <- function(t_values, obs) {
  sapply(t_values, function(t) mean(exp(1i * t * obs)))
}
