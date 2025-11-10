#' Normalisation pour les graphiques
#'
#' @param x Vecteur ou nombre complexe
#' @return Vecteur normalisé (0,1) ou complexe normalisé
#' @export
scale_plot_drift <- function(x) {
  if (is.complex(x)) {
    real_scaled <- (Re(x) - min(Re(x))) / (max(Re(x)) - min(Re(x)))
    imag_scaled <- (Im(x) - min(Im(x))) / (max(Im(x)) - min(Im(x)))
    return(real_scaled + 1i * imag_scaled)
  } else {
    return((x - min(x)) / (max(x) - min(x)))
  }
}
