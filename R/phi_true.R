#' Fonction caractéristique théorique d'une loi alpha-stable
#'
#' @param t_values Vecteur de valeurs t
#' @param a Paramètre alpha
#' @param b Paramètre beta
#' @param g Paramètre gamma
#' @param m Paramètre delta
#' @return Vecteur complexe de phi(t)
#' @export
phi_true <- function(t_values, a = 1.75, b = 1, g = 1, m = 3) {
  phi <- complex(length = length(t_values))
  for (i in seq_along(t_values)) {
    t <- t_values[i]
    s <- ifelse(t > 0, 1, ifelse(t == 0, 0, -1))
    if (a == 1) {
      phi[i] <- exp(1i * m * t - g * abs(t) * (1 + 1i * (2 / pi) * b * s * log(abs(t))))
    } else {
      phi[i] <- exp(1i * m * t - (g * abs(t))^a * (1 - 1i * tan(a * pi / 2) * b * s))
    }
  }
  return(phi)
}
