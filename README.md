📘 Parameter Estimation for Stable-Driven Stochastic Differential Equations
🔍 Overview

The EstimStableSDE package provides tools for estimating the drift and diffusion parameters of stochastic differential equations (SDEs) driven by a stable process observed at discrete time points.
🌋 For more details, see : Gilles Christ Dansou, Solym M. Manou-Abi and Yousri Slaoui (2025). Nonparametric Recursive Estimation for the coefficients of Stable-Driven Stochastic Differential Equations.

⚙️ Main Features

📈 Recursive kernel estimator for the drift coefficient.

🔁 Regression-based approach combined with a recursive estimation of the characteristic function for diffusion parameters.

🧮 Theoretical guarantees: under suitable regularity conditions, the recursive estimators are consistent and we quantify the error distribution.

🎯 Bias reduction: achieves significant bias reduction compared to classical estimators such as Nadaraya–Watson and local linear estimators.

🧩 Access performance across various sampling schemes and  kernel functions.

🧠 Theoretical Background

The methods implemented in EstimStableSDE are designed for SDEs driven by stable processes, where traditional Gaussian-based estimation techniques fail to capture heavy-tailed or asymmetric dynamics.
By combining recursive algorithms with kernel smoothing, the package enables efficient  estimation and analysis of such  non-Gaussian  stable stochastic dynamics.

