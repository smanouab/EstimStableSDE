#' Estimation récursive stabilisée de b_n
#'
#' @param obs Observations du processus
#' @param x_values Valeurs de x où estimer b_n
#' @param kernel Fonction noyau (par défaut kernel_gauss)
#' @param ga_0 Paramètre initial gamma
#' @param gamma_type Type de décroissance du pas ("log" ou autre)
#' @param alpha Paramètre alpha pour normalisation des incréments
#' @param beta_h Coefficient pour ajuster la fenêtre adaptative
#' @param min_h Taille minimale de la fenêtre
#'
#' @return Une matrice b_n (lignes = pas de temps, colonnes = x_values)
#' @export
recursive_b_n_stable <- function(obs, x_values, kernel = kernel_gauss,
                                 ga_0 = 2/3,
                                 gamma_type = "log", alpha = 1.5,
                                 beta_h = 0.5, min_h = 1e-3) {
  
  n <- length(obs)
  Y <- n^(1/alpha) * diff(obs)
  m_x <- length(x_values)
  
  gammas <- if (gamma_type == "log") {
    (ga_0 / seq_along(Y)) * (log(seq_along(Y))^0.03)
  } else {
    (ga_0 + 0.05) / seq_along(Y)
  }
  
  base_h <- bandwidth_plug(obs)
  h_seq <- adaptive_bandwidth(obs[1:length(Y)], base_h = base_h,
                              beta = beta_h, min_h = min_h)
  
  b_mat <- matrix(0, nrow = length(Y), ncol = m_x)
  
  for (xi in seq_along(x_values)) {
    x <- x_values[xi]
    K_h <- kernel((x - obs[1:length(Y)]) / h_seq) / h_seq
    
    state <- list(m = 0, f = 0)
    res <- Reduce(
      f = function(s, i) {
        m_new <- (1 - gammas[i]) * s$m + gammas[i] * K_h[i] * Y[i]
        f_new <- (1 - gammas[i]) * s$f + gammas[i] * K_h[i]
        list(m = m_new, f = f_new)
      },
      x = seq_along(Y),
      init = state,
      accumulate = TRUE
    )
    
    b_mat[, xi] <- sapply(res[-1], function(s) s$m / s$f)
  }
  
  colnames(b_mat) <- paste0("x_", x_values)
  b_mat
}