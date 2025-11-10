#' Schéma d'Euler tronqué pour une EDS avec bruit alpha-stable
#'
#' Cette fonction simule une équation différentielle stochastique (EDS) 
#' dirigée par un bruit alpha-stable, en appliquant une troncature 
#' des grands sauts basée sur un quantile des incréments.
#'
#' @param b_fun Fonction de dérive \(b(x, t)\).
#' @param sigma_fun Fonction de diffusion \(\sigma(x)\).
#' @param alpha, beta, gamma, loc Paramètres du bruit alpha-stable.
#' @param N Nombre de pas de discrétisation.
#' @param start, stop Bornes de l'intervalle de simulation.
#' @param x0 Condition initiale.
#' @param trunc_quantile Quantile utilisé pour la troncature des grands sauts (par défaut 0.995).
#' @param eps Exposant d'ajustement dans la troncature (\(u_n = q_\alpha \, dt^{1/\alpha + \varepsilon}\)).
#' @param graph Si TRUE, affiche la trajectoire simulée.
#' @param hist Si TRUE, affiche aussi l'histogramme et la densité.
#' @param seed Graine aléatoire.
#' @param pm Paramétrisation du générateur `rstable`.
#'
#' @details
#' La troncature réduit l’influence des grands sauts du bruit α-stable.
#' Pour chaque incrément \(\Delta L_i\), on applique :
#' \deqn{
#' \Delta L_i^{(tr)} = 
#' \text{sign}(\Delta L_i) \cdot \min(|\Delta L_i|, u_n)
#' }
#' où \(u_n = q_\alpha \cdot dt^{1/\alpha + \varepsilon}\)
#' et \(q_\alpha\) est le quantile absolu des incréments.
#'
#' @return
#' Un vecteur numérique représentant la trajectoire simulée (si `graph = FALSE`).
#'
#' @export
#'
#' @examples
#' drift <- function(x, t) -x
#' sigma <- function(x) 1
#' X <- Euler_scheme_tronque_old(drift, sigma, alpha = 1.5, beta = 0, gamma = 1, loc = 0,
#'                               N = 500, trunc_quantile = 0.99, graph = TRUE)
Euler_scheme_tronque_old <- function(b_fun, sigma_fun, alpha, beta, gamma, loc,
                         N = 500, start = 0, stop = 1, x0 = 0,
                         trunc_quantile = 0.995,
                         graph = TRUE, hist = FALSE,
                         seed = 0, pm = 1, eps = 0.1) {

  # Exposant de troncature
  trunc_exp <- (1 / alpha) + eps

  # Pas de temps
  dt <- (stop - start) / N
  temps <- seq(start, stop, length.out = N)
  X <- numeric(N)
  X[1] <- x0

  # Incréments alpha-stables
  dL <- rstable_process(
    n_steps = N, a = alpha, b = beta,
    g = gamma, m = loc,
    start = start, stop = stop,
    graph = FALSE, seed = seed, pm = pm
  )

  # Nettoyage des valeurs non finies
  if (any(!is.finite(dL))) {
    warning("Des incréments non finis détectés — suppression automatique.")
    dL <- dL[is.finite(dL)]
  }
  if (length(dL) < N)
    stop("Trop de valeurs non-finies dans les incréments.")

  # Incréments ΔL_i
  dL_incr <- diff(dL)

  # --- Troncature des grands sauts ---
  trunc_const <- as.numeric(quantile(abs(dL_incr), trunc_quantile))
  u_n <- trunc_const * (dt ^ trunc_exp)

  dL_incr[abs(dL_incr) > u_n] <-
    sign(dL_incr[abs(dL_incr) > u_n]) * u_n

  # --- Schéma d'Euler tronqué ---
  for (i in 1:(N - 1)) {
    X[i + 1] <- X[i] + b_fun(X[i], temps[i]) * dt + sigma_fun(X[i]) * dL_incr[i]
  }

  # --- Sortie ---
  if (!graph) return(X)

  # --- Graphiques ---
  df_traj <- data.frame(time = temps, X = X)
  g1 <- ggplot2::ggplot(df_traj, ggplot2::aes(x = time, y = X)) +
    ggplot2::geom_line(color = "purple", size = 0.3) +
    ggplot2::theme_minimal(base_size = 12)

  if (!hist) {
    print(g1)
  } else {
    df_hist <- data.frame(X = X)
    g2 <- ggplot2::ggplot(df_hist, ggplot2::aes(x = X)) +
      ggplot2::geom_histogram(ggplot2::aes(y = ..density..),
                              bins = 30, fill = "skyblue",
                              color = "white", alpha = 0.9) +
      ggplot2::geom_density(color = "red", size = 0.7) +
      ggplot2::theme_minimal(base_size = 12)

    if (requireNamespace("patchwork", quietly = TRUE)) {
      print(g1 + g2)
    } else {
      print(g1); print(g2)
    }
  }

  invisible(X)
}