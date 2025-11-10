#' Tracer les estimateurs de dérive avec la vraie fonction
#'
#' @param x Vecteur de points x
#' @param recur_drift Estimateur récursif (normalisé si souhaité)
#' @param nada_drift Estimateur Nadaraya-Watson (normalisé si souhaité)
#' @param true_drift Vraie fonction de dérive (normalisée si souhaité)
#' @param normalize Logical, normaliser toutes les courbes sur [0,1]
#'
#' @return Un objet ggplot
#' @export
plot_estimators <- function(x, recur_drift, nada_drift = NULL, true_drift, normalize = TRUE) {
  
  scale_plot_drift <- function(v) (v - min(v)) / (max(v) - min(v))
  
  if (normalize) {
    x_val <- scale_plot_drift(x)
    recur_b <- scale_plot_drift(recur_drift)
    if (!is.null(nada_drift)) nada_b <- scale_plot_drift(nada_drift)
    true_b <- scale_plot_drift(true_drift)
  } else {
    x_val <- x
    recur_b <- recur_drift
    if (!is.null(nada_drift)) nada_b <- nada_drift
    true_b <- true_drift
  }
  
  df_plot <- data.frame(
    x = x_val,
    Recursive = recur_b,
    True = true_b
  )
  
  if (!is.null(nada_drift)) {
    df_plot$Nadaraya <- nada_b
  }
  
  df_plot <- df_plot %>%
    tidyr::pivot_longer(cols = -x, names_to = "Estimator", values_to = "Value")
  
  ggplot2::ggplot(df_plot, ggplot2::aes(x = x, y = Value, color = Estimator)) +
    ggplot2::geom_line(size = 0.65) +
    ggplot2::theme_minimal() +
    ggplot2::scale_color_manual(values = c("Recursive" = "purple",
                                           "Nadaraya" = "blue",
                                           "True" = "red")) +
    ggplot2::labs(x = "x", y = "Fonction de dérive normalisée",
                  title = "Performance des estimateurs de la dérive")
}
