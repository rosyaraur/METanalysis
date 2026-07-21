# Spatial Mixed Model ($AR1 \times AR1$) for Field Trials

This repository provides an efficient R and C++ implementation of a two-dimensional spatial autoregressive ($AR1 \times AR1$) mixed model. It is designed to correct for localized spatial field trends (e.g., soil fertility, moisture gradients) in agricultural multi-environment trials (MET), thereby improving the accuracy of variety selection.

This implementation relies on **RcppArmadillo** to handle the computationally intensive matrix algebra (Kronecker products and matrix construction) while using **R** for the Maximum Likelihood Estimation (MLE) optimization.

## Features

* **Efficient Matrix Algebra:** Uses Armadillo C++ for rapid generation of large row and column correlation matrices.
* **$AR1 \times AR1$ Spatial Correction:** Accurately models residual correlation decay based on physical row and column distances between experimental plots.
* **Flexible Optimization:** Employs the `L-BFGS-B` algorithm in R to fit bounded variance components safely.
* **MET Ready:** Easily integratable into larger Linear Mixed Model (LMM) pipelines for multi-environment trials.

## Prerequisites

To run the code in this repository, you need R installed along with a functional C++ compiler (e.g., Rtools for Windows, Xcode Command Line Tools for macOS).

Required R packages:

```R
install.packages(c("Rcpp", "RcppArmadillo"))

```

## Repository Structure

* `spatial_cov.cpp`: The C++ script containing functions to build the 1D AR1 correlation matrices and compute their direct (Kronecker) product.
* `fit_model.R`: The main R script containing the negative log-likelihood function, the model fitting wrapper (`fit_spatial_ar1`), and a simulated data example.
* `methodology.md`: Detailed documentation of the statistical framework and experimental design assumptions.

## Quick Start

**1. Clone the repository:**

```bash
git clone https://github.com/yourusername/spatial-ar1-mixed-model.git
cd spatial-ar1-mixed-model

```

**2. Run the simulation script:**
Open R or RStudio and source the main script to compile the C++ code and run a test with simulated field trial data:

```R
# Load libraries
library(Rcpp)
library(RcppArmadillo)

# Compile C++ functions
sourceCpp("spatial_cov.cpp")

# Source the fitting functions
source("fit_model.R")

# Run the simulated example
# (Assuming trial_data and X_matrix are pre-generated as shown in fit_model.R)
results <- fit_spatial_ar1(
  y = trial_data$Yield, 
  X = X_matrix, 
  n_rows = 10, 
  n_cols = 15
)

print(results$variance_components)

```

## Methodology Summary

In standard field trials, ordinary ANOVA assumes residuals are independent and identically distributed. However, plots closer to one another share micro-environmental similarities.

This model partitions the variance by fitting a separable first-order autoregressive structure in both the row and column dimensions. The residual variance-covariance matrix $\mathbf{R}$ is constructed as:

$$\mathbf{R} = \sigma^2_e [\Sigma_c(\rho_c) \otimes \Sigma_r(\rho_r)]$$

Where:

* $\sigma^2_e$ is the spatial residual error variance.
* $\Sigma_c(\rho_c)$ and $\Sigma_r(\rho_r)$ are the column and row correlation matrices, respectively.
* $\otimes$ denotes the Kronecker product.

For this methodology to be mathematically valid, the experimental data **must** be sorted strictly by rows within columns prior to building the $\mathbf{R}$ matrix.

## References

The methodology implemented in this repository is heavily inspired by spatial mixed model applications in agricultural research, including:

* Argaw T, Fenta BA, Assefa E (2024). *Application of factor analytic and spatial mixed models for the analysis of multi-environment trials in common bean (Phaseolus vulgaris L.) in Ethiopia*. PLOS ONE 19(4): e0301534. [https://doi.org/10.1371/journal.pone.0301534](https://www.google.com/search?q=https://doi.org/10.1371/journal.pone.0301534)

## License

This project is licensed under the MIT License - see the [LICENSE](https://www.google.com/search?q=LICENSE) file for details.
