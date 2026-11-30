# =============================================================================
# MODULE 7 — Estimation de phi(x) par moments absolus fractionnaires
# =============================================================================
# Modele : dX_t = b(X_t) dt + rho * phi(X_{t-}) dZ_t,
# avec Z_1 ~ S_alpha(1, beta, 0; 1) dans la parametrisation S1 de Nolan.
# Parametres (alpha, beta, rho) connus ou fournis par une estimation EXTERNE.
# Hypothese d'identification : phi(x) >= 0 sur le domaine considere.
# Sans cette condition, les moments absolus identifient seulement |phi(x)|.
#
# Pour 0 < p < alpha, C(alpha,beta,p) = E|Z_1|^p.
#
#   phi_hat_n(x) = [sum_i K((x-X_(i-1))/h) |DeltaX_i - b_hat(X_(i-1))*dt|^p
#                    / sum_i K((x-X_(i-1))/h) / C(alpha,beta,p)]^(1/p)
#                    / [rho * dt^(1/alpha)].
#
# Le module utilise exclusivement R de base ; le noyau peut provenir du module 3.
# =============================================================================

# Constante des moments absolus de la loi stable standardisee S1, alpha != 1.
# Ecriture en lgamma, continue notamment en p=1 (evite 0/0 dans d'autres
# representations avec Gamma(1-p)*cos(pi*p/2)).
# La partie beta=0 est la formule symetrique ; le facteur suivant traite l'asymetrie.
stable_fractional_C <- function(alpha, beta, p) {
  valid <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!valid(alpha) || alpha <= 1 || alpha >= 2 ||
      !valid(beta) || abs(beta) > 1 ||
      !valid(p) || p <= 0 || p >= alpha) {
    stop("Il faut 1 < alpha < 2, |beta| <= 1 et 0 < p < alpha.")
  }
  
  B <- beta * tan(pi * alpha / 2)
  theta <- atan(B)
  log_C_sym <- p * log(2) + lgamma((1 + p) / 2) +
    lgamma(1 - p / alpha) - 0.5 * log(pi) - lgamma(1 - p / 2)
  log_C <- log_C_sym + (p / (2 * alpha)) * log1p(B^2) +
    log(cos((p / alpha) * theta))
  C <- exp(log_C)
  if (!is.finite(C) || C <= 0) stop("C(alpha,beta,p) non representable.")
  C
}

# Estimation de phi sur une grille spatiale via une regression Nadaraya--Watson.
# b_hat est un vecteur de n estimations aux points gauches ou une fonction b_hat(x).
# IMPORTANT : la vraie fonction phi n'est PAS utilisee dans cette fonction.
estimate_phi_fractional <- function(obs, x_values, b_hat,
                                    alpha, beta, rho, p, delta, h,
                                    kernel = function(u) 0.75 * pmax(1 - u^2, 0),
                                    weight_tol = 1e-12,
                                    min_effective_n = 1) {
  scalar <- function(z) is.numeric(z) && length(z) == 1L && is.finite(z)
  if (!is.numeric(obs) || length(obs) < 3L || any(!is.finite(obs)) ||
      !is.numeric(x_values) || length(x_values) == 0L ||
      any(!is.finite(x_values))) {
    stop("obs (>= 3 valeurs) et x_values doivent etre des vecteurs finis.")
  }
  if (!scalar(rho) || rho <= 0 || !scalar(delta) || delta <= 0 ||
      !scalar(h) || h <= 0 || !scalar(weight_tol) || weight_tol < 0 ||
      !scalar(min_effective_n) || min_effective_n < 1 ||
      !is.function(kernel)) {
    stop("Verifier rho>0, delta>0, h>0, weight_tol>=0 et min_effective_n>=1.")
  }
  C <- stable_fractional_C(alpha, beta, p)
  n <- length(obs) - 1L
  x_left <- head(obs, -1L)
  delta_x <- diff(obs)
  
  if (is.function(b_hat)) {
    b_left <- vapply(x_left, b_hat, numeric(1L))
  } else {
    b_left <- b_hat
  }
  if (!is.numeric(b_left) || length(b_left) != n ||
      any(!is.finite(b_left))) {
    stop("b_hat doit fournir n valeurs finies aux points gauches X_(i-1).")
  }
  
  residual <- delta_x - delta * b_left
  if (any(!is.finite(residual))) stop("Residus de derivee non finis.")
  powers <- abs(residual)^p
  if (any(!is.finite(powers))) stop("Moments fractionnaires non finis.")
  
  # Chaque ligne correspond a un point d'evaluation x ; chaque colonne
  # correspond a un point gauche X_(i-1).
  W <- kernel(outer(x_values, x_left, "-") / h)
  if (!is.matrix(W) || any(!is.finite(W)) || any(W < 0)) {
    stop("Le noyau doit etre vectorise, fini et non negatif.")
  }
  denominator <- rowSums(W)
  square_weights <- rowSums(W^2)
  effective_n <- rep(0, length(x_values))
  have_weight <- square_weights > 0
  effective_n[have_weight] <- denominator[have_weight]^2 / square_weights[have_weight]
  valid <- denominator > weight_tol & effective_n >= min_effective_n
  
  moment_hat <- rep(NA_real_, length(x_values))
  phi_hat <- rep(NA_real_, length(x_values))
  if (any(valid)) {
    moment_hat[valid] <- drop(W[valid, , drop = FALSE] %*% powers) / denominator[valid]
    phi_hat[valid] <- (moment_hat[valid] / C)^(1 / p) /
      (rho * delta^(1 / alpha))
  }
  
  list(
    x = as.numeric(x_values),
    phi_hat = phi_hat,
    moment_hat = moment_hat,
    C = C,
    p = p,
    alpha = alpha,
    beta = beta,
    rho = rho,
    delta = delta,
    h = h,
    weights_sum = denominator,
    effective_n = effective_n,
    residuals = residual,
    coverage = mean(is.finite(phi_hat))
  )
}
