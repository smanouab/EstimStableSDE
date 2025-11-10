#' Préparation des données pour ggplot
#'
#' @param t_grid Vecteur de t
#' @param phi_th Valeurs théoriques
#' @param phi_rec Valeurs récursives
#' @param phi_mc Valeurs Monte Carlo
#' @return Data frame long pour ggplot
#' @export
prepare_plot_data <- function(t_grid, phi_th, phi_rec, phi_mc) {
  df <- data.frame(
    t = rep(t_grid, 3),
    Method = factor(rep(c("Théorique", "Récursive", "Monte Carlo"), each = length(t_grid))),
    Real_Part = c(Re(phi_th), Re(phi_rec), Re(phi_mc)),
    Imaginary_Part = c(Im(phi_th), Im(phi_rec), Im(phi_mc))
  )
  
  df_long <- reshape2::melt(df, id.vars = c("t", "Method"), measure.vars = c("Real_Part", "Imaginary_Part"),
                            variable.name = "Partie", value.name = "Valeur")
  
  return(df_long)
}
