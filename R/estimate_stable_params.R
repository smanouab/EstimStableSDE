# -----------------------------------------
# Fonction auxiliaire : rolling variance
# -----------------------------------------
rolling_variance <- function(x, window = 20) {
  n <- length(x)
  var_seq <- rep(NA, n)
  for (i in seq(window, n)) {
    var_seq[i] <- var(x[(i - window + 1):i])
  }
  return(var_seq)
}

# -----------------------------------------
# Fonction auxiliaire : eta0
# -----------------------------------------
eta0 <- function(u, alpha, gamma, eps = 0.05) {
  if (abs(alpha - 1) < eps) {
    y <- (2 / pi) * u * log(gamma * abs(u))
    y[u == 0] <- 0.0
  } else {
    y <- tan(pi * alpha / 2) * sign(u) * ((abs(gamma * u))^(alpha - 1)) 
  }
  return(y)
}

# -----------------------------------------
# Fonction principale : estimation des paramètres alpha-stables
# -----------------------------------------
estimate_stable_params <- function(Delta_Z, K = 50, L = 50, seed = 0, phi_rec = TRUE, delta0 = 0.0) {
  set.seed(seed)
  
  # --- Génération des valeurs de t ---
  u <- seq(0.1, 1, length = K)
  u1 <- seq(0.1, 1, length = L)
  
  # --- Initialisation des paramètres de départ ---
  init_fit <- stable_fit_init(Delta_Z)
  gamma0 <- init_fit[3]
  if (delta0 != 0.0) {
    delta0 <- init_fit[4]
  }
  X <- (Delta_Z - delta0) / gamma0
  
  # --- Variance des observations locales ---
  var_obs <- rolling_variance(X)
  var_obs[!is.finite(var_obs)] <- mean(var_obs, na.rm = TRUE)
  w_obs <- 1 / var_obs
  w_obs <- w_obs[seq_len(length(X))]
  
  # --- Calcul des fonctions caractéristiques récursives ---
  if (phi_rec){
    phi_n <- recursive_phi(t_values = u, obs = X)
    phi_n1 <- recursive_phi(t_values = u1, obs = X)
  } else {
    phi_n <- sapply(u, FUN = function(u_i) mean(exp(1i * u_i * X)))
    phi_n1 <- sapply(u1, FUN = function(u_i) mean(exp(1i * u_i * X)))
  }
  
  # Suppression des valeurs non finies
  phi_n[!is.finite(phi_n)] <- 0
  phi_n1[!is.finite(phi_n1)] <- 0
  
  # --- Estimation de alpha et gamma ---
  y <- log(-log(Mod(phi_n)))
  w <- log(abs(u))
  valid_idx <- which(is.finite(y) & is.finite(w) & is.finite(w_obs))
  y <- y[valid_idx]
  w <- w[valid_idx]
  w_obs <- w_obs[valid_idx]
  
  fit_alpha <- lm(y ~ w, weights = w_obs)
  alpha_hat <- fit_alpha$coef[2]
  alpha_hat <- min(max(alpha_hat, 0.1), 2)  # bornes : [0.1, 2]
  intercept <- fit_alpha$coef[1]
  gamma_hat <- exp(intercept / alpha_hat)
  
  # --- Estimation de beta et delta ---
  s <- Arg(phi_n1)
  b_vec <- -gamma_hat^alpha_hat * eta0(u1, alpha_hat, gamma_hat)
  df_phase <- data.frame(s = s, b_vec = b_vec, u1 = u1, w = w_obs[seq_along(u1)])
  fit_beta <- lm(s ~ 0 + b_vec + u1, data = df_phase, weights = w)
  
  beta_hat <- fit_beta$coef[1]
  delta_hat <- fit_beta$coef[2]
  beta_hat <- min(max(beta_hat, -1), 1)
  
  # --- Retour final ---
  return(list(
    alpha = alpha_hat,
    gamma = gamma_hat * gamma0,
    beta = beta_hat,
    delta = delta_hat * gamma0 + delta0
  ))
}