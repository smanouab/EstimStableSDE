#' Version vectorisée ultra-rapide de b_n
#'
#' @param obs Observations du processus
#' @param x_values Valeurs de x où estimer b_n
#' @param kernel Fonction noyau (par défaut kernel_gauss)
#' @param ga_0 Paramètre initial gamma
#' @param update_every Nombre de pas entre mises à jour de h
#' @param gamma_type Type de décroissance du pas ("log" ou autre)
#' @param alpha Paramètre alpha pour normalisation des incréments
#'
#' @return Une matrice b_n (lignes = pas de temps, colonnes = x_values)
#' @export
recursive_b_n_fast <- function(obs, x_values, kernel = kernel_gauss,
                               ga_0 = 2/3, update_every = 20,
                               gamma_type = "log", alpha = 1.5) {
  
  n <- length(obs)
  Y <- n^(1/alpha) * diff(obs)
  m_x <- length(x_values)
  
  gammas <- if (gamma_type == "log") {
    (ga_0 / seq_along(Y)) * (log(seq_along(Y))^0.03)
  } else {
    (ga_0 + 0.05) / seq_along(Y)
  }
  
  h_seq <- sapply(seq_along(Y), function(i) {
    if (i %% update_every == 0 && i > 1) adaptive_bandwidth(obs[1:i]) else NA
  })
  h_seq[1] <- adaptive_bandwidth(obs[1:min(update_every, n)])
  h_seq <- zoo::na.locf(h_seq)
  h_seq <- h_seq[seq_along(Y)]
  
  K_mat <- outer(x_values, obs[1:length(Y)], function(xi, obs_i) kernel((xi - obs_i) / h_seq) / h_seq)
  
  m_mat <- matrix(0, nrow = length(Y), ncol = m_x)
  f_mat <- matrix(0, nrow = length(Y), ncol = m_x)
  
  for (i in seq_len(length(Y))) {
    if (i == 1) {
      m_mat[i, ] <- gammas[i] * K_mat[, i] * Y[i]
      f_mat[i, ] <- gammas[i] * K_mat[, i]
    } else {
      m_mat[i, ] <- (1 - gammas[i]) * m_mat[i - 1, ] + gammas[i] * K_mat[, i] * Y[i]
      f_mat[i, ] <- (1 - gammas[i]) * f_mat[i - 1, ] + gammas[i] * K_mat[, i]
    }
  }
  
  b_mat <- m_mat / f_mat
  colnames(b_mat) <- paste0("x_", x_values)
  b_mat
}
