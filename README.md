📘 Parameter Estimation for Stable-Driven Stochastic Differential Equations
🔍 Overview

The EstimStableSDE package provides tools for estimating the drift and diffusion parameters of stochastic differential equations (SDEs) driven by a stable process observed at discrete time points.

⚙️ Main Features

📈 Recursive kernel estimator for the drift coefficient.

🔁 Regression-based approach combined with a recursive estimation of the characteristic function for diffusion parameters.

🧮 Theoretical guarantees: under suitable regularity conditions, the recursive estimators are consistent and satisfy a Central Limit Theorem (CLT).

🎯 Bias reduction: achieves significant bias reduction compared to classical estimators such as Nadaraya–Watson and local linear estimators.

🧩 Robust performance across various sampling schemes, regardless of whether the kernel function is symmetric or not.

🧠 Theoretical Background

The methods implemented in EstimStableSDE are designed for SDEs driven by α-stable processes, where traditional Gaussian-based estimation techniques fail to capture heavy-tailed or asymmetric dynamics.
By combining recursive algorithms with kernel smoothing, the package enables efficient online estimation and analysis of non-Gaussian stochastic dynamics.

