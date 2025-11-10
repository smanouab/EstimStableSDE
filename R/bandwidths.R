#' Méthodes de sélection de fenêtre (bandwidth) pour les estimateurs à noyau
#'
#' Ensemble de fonctions permettant de déterminer la bande passante
#' optimale pour les estimateurs de densité à noyau.
#'
#' @param obs Échantillon numérique.
#' @param method Méthode de sélection : `"ucv"`, `"bcv"`, etc.
#' @param base_h Largeur de bande globale (pour la méthode adaptative).
#' @param beta Paramètre d'adaptation pour la méthode d'Abramson.
#' @param min_h Largeur de bande minimale autorisée.
#'
#' @return Largeur(s) de bande (scalaire ou vecteur).
#' @export
#'
#' @examples
#' x <- rnorm(100)
#' bandwidth_silver(x)
#' bandwidth(x)
#' bandwidth_plug(x)
#' adaptive_bandwidth(x)
#'

# --- Fenêtre avec Silverman ---
bandwidth_silver <- function(obs) {
  stats::bw.nrd0(obs)
}

# --- Fenêtre par cross-validation ---
bandwidth <- function(obs, method = "ucv") {
  if (length(obs) > 5) {
    bw <- tryCatch(stats::density(obs, bw = method)$bw, error = function(e) NULL)
    if (is.null(bw)) bw <- stats::bw.nrd0(obs)  # fallback
  } else {
    bw <- length(obs)^(-1/5)
  }
  bw
}

# --- Fenêtre avec Plug-in ---
bandwidth_plug <- function(obs) {
  f_plugin <- kde1d::kde1d(obs)
  f_plugin$bw
}

# --- Fenêtre avec Abramson (adaptative) ---
adaptive_bandwidth <- function(obs, base_h = NULL, beta = 0.5, min_h = 1e-3) {
  obs <- stats::na.omit(obs)
  n <- length(obs)
  if (n < 2) stop("adaptive_bandwidth: trop peu de données")

  if (is.null(base_h)) {
    dens <- stats::density(obs, bw = "ucv", n = 512)
    base_h <- dens$bw
  } else {
    dens <- stats::density(obs, bw = base_h, n = 512)
  }

  f_hat <- approx(dens$x, dens$y, xout = obs, rule = 2)$y
  f_hat[f_hat <= 0] <- min(f_hat[f_hat > 0])
  h_adapt <- base_h * (f_hat / exp(mean(log(f_hat))))^(-beta)
  pmax(h_adapt, min_h)
}