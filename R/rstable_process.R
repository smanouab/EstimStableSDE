#' Simulation d'un processus alpha-stable
#'
#' Cette fonction simule un processus de Lévy alpha-stable en utilisant
#' le package `stabledist` et affiche la trajectoire ou sa densité.
#'
#' @param n_steps Nombre d'étapes de simulation.
#' @param a, b, g, m Paramètres du processus alpha-stable (alpha, beta, gamma, mu).
#' @param start, stop Bornes de l'intervalle de temps.
#' @param graph Si TRUE, affiche la trajectoire.
#' @param hist_density Si TRUE, affiche aussi l'histogramme et la densité.
#' @param seed Graine aléatoire.
#' @param pm Paramétrisation (1 ou 0) pour `rstable`.
#'
#' @return Un vecteur numérique représentant le processus simulé (si graph = FALSE).
#' @export
#'
#' @examples
#' process <- rstable_process(graph = FALSE)
#' length(diff(process))
rstable_process <- function(n_steps = 1000, a = 1.65, b = 1.0, g = 1.0, m = 0.0,
                            start = 1, stop = 2.0, graph = TRUE, 
                            hist_density = FALSE, seed = 43, pm = 1) {
  step <- (stop - start) / n_steps
  time <- seq(from = start, to = stop, length.out = n_steps)
  set.seed(seed)

  increments <- c(0, stabledist::rstable(n = n_steps - 1, alpha = a, beta = b,
                                         gamma = g, delta = m, pm = pm) * step^(1 / a))
  process <- cumsum(increments)

  # Nettoyage
  process <- process[is.finite(process)]
  time <- time[is.finite(process)]

  if (!graph) return(process)

  df_trajectory <- data.frame(x = time, y = process, Type = "Trajectoire")

  if (hist_density) {
    df_hist <- data.frame(x = process, Type = "Histogramme / Densité")
    p <- ggplot2::ggplot() +
      ggplot2::geom_line(data = df_trajectory, ggplot2::aes(x = x, y = y),
                         color = "purple", size = 0.5) +
      ggplot2::geom_histogram(data = df_hist, ggplot2::aes(x = x, y = ..density..),
                              bins = 50, fill = "lightblue", color = "black", alpha = 0.6) +
      ggplot2::geom_density(data = df_hist, ggplot2::aes(x = x), color = "red", size = 0.5) +
      ggplot2::facet_wrap(~Type, ncol = 2, scales = "free") +
      ggplot2::labs(title = sprintf("Processus de Lévy alpha-stable : α=%.2f, β=%.2f, γ=%.2f, μ=%.2f",
                                    a, b, g, m),
                    x = "Temps / Valeur", y = "Valeur / Densité") +
      ggplot2::theme_minimal()
    print(p)
  } else {
    p <- ggplot2::ggplot(df_trajectory, ggplot2::aes(x = x, y = y)) +
      ggplot2::geom_line(color = "purple", size = 0.5) +
      ggplot2::labs(title = sprintf("Processus de Lévy alpha-stable : α=%.2f, β=%.2f, γ=%.2f, μ=%.2f",
                                    a, b, g, m),
                    x = "Temps", y = "Valeur du processus") +
      ggplot2::theme_minimal()
    print(p)
  }

  invisible(NULL)
}