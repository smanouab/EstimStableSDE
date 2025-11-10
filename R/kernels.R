#' Fonctions de noyaux usuels
#'
#' Implémentations standards de noyaux utilisés pour l'estimation de densité 
#' et la régression à noyau.
#'
#' @param u Valeur numérique ou vecteur.
#' @return Valeur du noyau en chaque point.
#' @export
#'
#' @examples
#' kernel_gauss(0)
#' kernel_epach(0.5)
#' kernel_unif(0.8)

# Noyau Gaussien
kernel_gauss <- function(u) {
  (1 / sqrt(2 * pi)) * exp(-0.5 * u^2)
}

# Noyau d'Epanechnikov
kernel_epach <- function(u) {
  ifelse(abs(u) <= 1, (3/4) * (1 - u^2), 0)
}

# Noyau Uniforme
kernel_unif <- function(u) {
  ifelse(abs(u) <= 1, 0.5, 0)
}