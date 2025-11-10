#' Schéma d'Euler pour une EDS avec bruit alpha-stable
#'
#' Simule une équation différentielle stochastique (EDS) dont le bruit est un
#' processus alpha-stable, à l'aide d'un schéma d'Euler.
#'
#' @param drift Fonction de dérive.
#' @param sig Fonction de diffusion.
#' @param alpha, beta, gamma, loc Paramètres du bruit alpha-stable.
#' @param N Nombre de pas de discrétisation.
#' @param start, stop Intervalle temporel.
#' @param x0 Condition initiale.
#' @param graph Si TRUE, affiche la trajectoire simulée.
#' @param hist Si TRUE, affiche aussi l'histogramme et la densité.
#' @param seed Graine aléatoire.
#' @param pm Paramétrisation pour `rstable_process`.
#'
#' @return Un vecteur numérique de la trajectoire simulée (si graph = FALSE).
#' @export
#'
#' @examples
#' drift <- function(x, t) -x
#' sig <- function(x) 1
#' Euler_scheme(drift, sig, alpha = 1.5, beta = 0, gamma = 1, loc = 0, graph = TRUE)
Euler_scheme <- function(drift, sig, alpha, beta, gamma, loc,
                         N = 500, start = 0, stop = 1, x0 = 0,
                         graph = TRUE, hist = FALSE,
                         seed = 0, pm = 1) {
  dt <- (stop - start) / N
  temps <- seq(start, stop, length.out = N)
  X <- numeric(N)
  X[1] <- x0

  dL <- rstable_process(n_steps = N, a = alpha, b = beta,
                        g = gamma, m = loc,
                        start = start, stop = stop,
                        graph = FALSE, seed = seed, pm = pm)

  if (length(dL) < N) stop("Trop de valeurs non-finies dans les incréments.")

  for (i in 1:(N - 1)) {
    X[i + 1] <- X[i] + drift(X[i], temps[i]) * dt + sig(X[i]) * diff(dL)[i]
  }

  if (!graph) return(X)

  df_traj <- data.frame(time = temps, X = X)
  g1 <- ggplot2::ggplot(df_traj, ggplot2::aes(x = time, y = X)) +
    ggplot2::geom_line(color = "purple", size = 0.15) +
    ggplot2::labs(title = "Simulation d'une EDS avec bruit α-stable",
                  x = "Temps", y = "X(t)") +
    ggplot2::theme_minimal()

  if (!hist) {
    print(g1)
  } else {
    df_hist <- data.frame(X = X)
    g2 <- ggplot2::ggplot(df_hist, ggplot2::aes(x = X)) +
      ggplot2::geom_histogram(ggplot2::aes(y = ..density..), bins = 30,
                              fill = "skyblue", color = "white", alpha = 1) +
      ggplot2::geom_density(color = "red", size = 0.5) +
      ggplot2::labs(title = "Histogramme et densité", x = "X", y = "Densité") +
      ggplot2::theme_minimal()

    if (requireNamespace("patchwork", quietly = TRUE)) {
      print(g1 + g2)
    } else {
      print(g1); print(g2)
    }
  }

  invisible(NULL)
}
