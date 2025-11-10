#' Calcul des incréments H_k à partir des trajectoires simulées
#'
#' @param X_traj Trajectoire simulée
#' @param b_n_rec Estimateur récursif de la dérive
#' @param dt Pas de temps
#' @return Vecteur H_k
#' @export
compute_H <- function(X_traj, b_n_rec, dt) {
  X_raw <- X_traj
  b_interp <- approx(x = sort(X_traj), y = b_n_rec, xout = X_raw, rule = 2)$y
  H <- diff(X_raw) - b_interp[-1] * dt
  return(H)
}

#' Estimation des paramètres alpha-stable
#'
#' @param H Incréments H_k
#' @param phi_rec Boolean, si TRUE utiliser MDPDE, sinon méthode classique
#' @param delta0 Valeur initiale pour gamma
#' @return Liste contenant alpha, beta, gamma, mu
#' @export
estimate_stable_from_H <- function(H, phi_rec = FALSE, delta0 = 1.0, dt = 1) {
  estim_params <- estimate_stable_params(Delta_Z = H, phi_rec = phi_rec, delta0 = delta0)
  estim_params$rho <- estim_params$gamma / (dt^(1/estim_params$alpha))
  return(estim_params)
}
