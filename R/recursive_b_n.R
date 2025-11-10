#' Estimation récursive de b_n (version classique avec choix de fenêtre par CV)
#'
#' @param obs Observations du processus
#' @param x_values Valeurs de x où estimer b_n
#' @param kernel Fonction noyau (par défaut kernel_gauss)
#' @param ga_0 Paramètre initial gamma
#' @param update_every Nombre de pas entre mises à jour de h
#' @param gamma_type Type de décroissance du pas ("log" ou autre)
#' @param alpha Paramètre alpha pour normalisation des incréments
#'
#' @return Un vecteur des estimations b_n pour chaque x_values
#' @export
recursive_b_n <- function(obs, x_values, kernel = kernel_gauss,
                          ga_0 = 2/3, update_every = 20,
                          gamma_type = "log", alpha = 1.5) {
  
  n <- length(obs)
  Y <- n^(1/alpha) * diff(obs)
  
  gammas <- if (gamma_type == "log") {
    (ga_0 / seq_along(Y)) * (log(seq_along(Y))^0.03)
  } else {
    (ga_0 + 0.05) / seq_along(Y)
  }
  
  h_seq <- rep(NA, length(Y))
  h_seq[1] <- bandwidth(obs[1:min(update_every, n)])
  for (i in seq_along(Y)[-1]) {
    if (i %% update_every == 0) h_seq[i] <- bandwidth(obs[1:i])
  }
  h_seq <- zoo::na.locf(h_seq)
  
  b_last <- sapply(x_values, function(x) {
    m <- 0; f <- 0
    K_h <- kernel((x - obs[1:length(Y)]) / h_seq) / h_seq
    for (i in seq_along(Y)) {
      m <- (1 - gammas[i]) * m + gammas[i] * K_h[i] * Y[i]
      f <- (1 - gammas[i]) * f + gammas[i] * K_h[i]
    }
    m / f
  })
  
  as.numeric(b_last)
}