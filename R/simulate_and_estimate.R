# Fonction pour simuler et estimer les paramètres alpha-stables
simulate_and_estimate <- function(T, n = 500, alpha = 1.7, beta = 0, gamma = 1, loc = 0,
                                  x0 = 0.05, trunc_quantile = 0.995, eps = 0.1,
                                  seed = 124, pm = 0, dt = NULL) {
  
  if (is.null(dt)) dt <- T / n
  
  # 1. Simulation du processus tronqué
  X_traj <- Euler_scheme_tronque_old(
    b_fun = drift, sigma_fun = sig, alpha = alpha, beta = beta,
    gamma = gamma, loc = loc, N = n, start = 0, stop = T, x0 = x0,
    trunc_quantile = trunc_quantile, eps = eps, graph = FALSE, hist = FALSE,
    seed = seed, pm = pm
  )
  
  X.ordered <- sort(X_traj)
  
  # 2. Estimation récursive de la dérive
  b_n_rec <- recursive_b_n_stable(
    obs = X_traj, x_values = X.ordered, kernel = kernel_gauss, alpha = alpha
  )
  b_n_rec <- b_n_rec[nrow(b_n_rec), ]
  
  # 3. Simulation du processus non tronqué pour calcul de H
  X_raw <- Euler_scheme(
    drift = drift, sig = sig, alpha = alpha, beta = beta, gamma = gamma, loc = loc,
    N = n, start = 0, stop = T, x0 = x0, graph = FALSE, hist = FALSE,
    seed = seed, pm = pm
  )
  X.raw <- sort(X_raw)
  
  # 4. Interpolation de la dérive sur la trajectoire
  b_interp <- approx(x = X_traj, y = b_n_rec, xout = X_raw, rule = 2)$y
  
  # 5. Calcul des incréments H
  H <- diff(X_raw) - b_interp[-1] * dt
  
  # 6. Estimation des paramètres alpha-stables
  estim_params <- estimate_stable_params(Delta_Z = H, phi_rec = FALSE, delta0 = 1.0)
  rho <- estim_params$gamma / (dt^(1 / estim_params$alpha))
  
  list(T = T, estim_params = estim_params, rho = rho)
}
