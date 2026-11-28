# EstimStableSDE 0.1.0

* Initial CRAN release.
* Simulation of alpha-stable Levy processes (`rstable_process()`) and of
  stable-driven stochastic differential equations (`Euler_scheme()`).
* Recursive kernel estimator of the drift (`recursive_drift()`) and
  Nadaraya-Watson benchmark (`kernel_drift_batch()`).
* Estimation of the parameters of the stable noise from the Euler residuals
  (`make_euler_residuals()`, `estimate_stable_noise()`,
  `estimate_stable_cf()`).
* Monte Carlo studies (`drift_rmse_study()`, `stable_parameters_study()`).
