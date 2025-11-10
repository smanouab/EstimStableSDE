#' Évaluer la performance des estimateurs de dérive
#'
#' Calcule l'IMSE (Integrated Mean Squared Error) pour un estimateur récursif
#' et un estimateur de type Nadaraya-Watson.
#'
#' @param true_drift Vecteur de la vraie fonction de dérive
#' @param recur_drift Vecteur de l'estimateur récursif
#' @param nada_drift Vecteur de l'estimateur Nadaraya-Watson
#'
#' @return Une liste contenant IMSE pour chaque estimateur
#' @export
evaluate_estimators <- function(true_drift, recur_drift, nada_drift = NULL) {
  err_recur <- recur_drift - true_drift
  imse_recur <- mean(err_recur^2, na.rm = TRUE)
  
  result <- list(IMSE_recursive = imse_recur)
  
  if (!is.null(nada_drift)) {
    err_nada <- nada_drift - true_drift
    imse_nada <- mean(err_nada^2, na.rm = TRUE)
    result$IMSE_nada <- imse_nada
  }
  
  return(result)
}
