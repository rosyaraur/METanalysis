# ==============================================================================
# SPATIAL MIXED MODEL IMPLEMENTATION (AR1 x AR1)
# ==============================================================================

# 1. Load Required Libraries
# Ensure you have installed these packages: install.packages(c("Rcpp", "RcppArmadillo"))
library(Rcpp)
library(RcppArmadillo)

# 2. Define and Compile C++ Functions Inline
# This uses Armadillo to efficiently build the correlation matrices and 
# calculate their direct (Kronecker) product.
cat("Compiling C++ spatial functions...\n")
cpp_code <- "
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace arma;

// Build a 1D AR1 correlation matrix
// [[Rcpp::export]]
mat build_ar1_matrix(int n, double rho) {
    mat A(n, n, fill::ones);
    for(int i = 0; i < n; i++) {
        for(int j = 0; j < n; j++) {
            A(i, j) = std::pow(rho, std::abs(i - j));
        }
    }
    return A;
}

// Build the full residual covariance matrix R
// [[Rcpp::export]]
mat build_R_matrix(int n_rows, int n_cols, double rho_r, double rho_c, double sigma2_e) {
    mat Sigma_r = build_ar1_matrix(n_rows, rho_r);
    mat Sigma_c = build_ar1_matrix(n_cols, rho_c);
    return sigma2_e * kron(Sigma_c, Sigma_r);
}
"
sourceCpp(code = cpp_code)


# 3. Define the R Wrapper Functions
# Negative Log-Likelihood Function
spatial_neg_loglik <- function(params, y, X, n_rows, n_cols) {
  rho_r <- params[1]
  rho_c <- params[2]
  sigma2_e <- params[3]
  
  # Build the R matrix using the compiled C++ function
  R <- build_R_matrix(n_rows, n_cols, rho_r, rho_c, sigma2_e)
  
  # Cholesky decomposition for stable inversion and determinant calculation
  chol_R <- tryCatch(chol(R), error = function(e) NULL)
  
  # Penalize invalid/singular matrices to guide the optimizer away
  if(is.null(chol_R)) return(1e9) 
  
  # Calculate R inverse
  R_inv <- chol2inv(chol_R)
  
  # Profile out the fixed effects (beta) using Generalized Least Squares (GLS)
  beta_hat <- solve(t(X) %*% R_inv %*% X, t(X) %*% R_inv %*% y)
  residuals <- y - X %*% beta_hat
  
  # Calculate log-likelihood
  n <- length(y)
  log_det_R <- 2 * sum(log(diag(chol_R)))
  
  ll <- -0.5 * (n * log(2 * pi) + log_det_R + t(residuals) %*% R_inv %*% residuals)
  
  return(-as.numeric(ll)) 
}

# Main Model Fitting Function
fit_spatial_ar1 <- function(y, X, n_rows, n_cols) {
  # Initial parameter guesses
  init_params <- c(rho_r = 0.1, rho_c = 0.1, sigma2_e = var(y))
  
  cat("Fitting AR1 x AR1 Spatial Model...\n")
  # Optimize using L-BFGS-B to apply logical bounds to parameters
  fit <- optim(par = init_params, 
               fn = spatial_neg_loglik,
               y = y, 
               X = X, 
               n_rows = n_rows, 
               n_cols = n_cols,
               method = "L-BFGS-B",
               lower = c(-0.95, -0.95, 1e-5), # Keep rho slightly away from exactly -1/1
               upper = c(0.95, 0.95, Inf),
               hessian = TRUE)
  
  # Calculate standard errors from the Hessian
  se <- tryCatch(sqrt(diag(solve(fit$hessian))), error = function(e) rep(NA, 3))
  
  # Extract fixed effects estimates based on final spatial parameters
  R_final <- build_R_matrix(n_rows, n_cols, fit$par[1], fit$par[2], fit$par[3])
  R_inv_final <- chol2inv(chol(R_final))
  beta_hat <- solve(t(X) %*% R_inv_final %*% X, t(X) %*% R_inv_final %*% y)
  
  list(
    variance_components = data.frame(
      Parameter = c("rho_row", "rho_col", "sigma2_e"),
      Estimate = fit$par,
      Std_Error = se
    ),
    fixed_effects = beta_hat,
    logLik = -fit$value,
    convergence = fit$convergence # 0 indicates successful convergence
  )
}

# ==============================================================================
# 4. Usage Example: Simulated Field Trial Data
# ==============================================================================

# Set trial dimensions (e.g., 10 rows by 15 columns)
n_r <- 10
n_c <- 15
n_total <- n_r * n_c

# Simulate a design matrix for a fixed effect (e.g., an overall mean and a treatment gradient)
set.seed(42)
X_matrix <- cbind(Intercept = 1, Gradient = runif(n_total, 0, 1))

# Simulate true spatial parameters
true_rho_r <- 0.6
true_rho_c <- 0.3
true_sigma2 <- 2.5
true_beta <- c(15, 3) # Intercept of 15, Gradient effect of 3

# Generate correlated errors using the C++ function
R_true <- build_R_matrix(n_r, n_c, true_rho_r, true_rho_c, true_sigma2)
L_true <- t(chol(R_true))
errors <- L_true %*% rnorm(n_total)

# Generate response variable (e.g., Yield)
yield <- X_matrix %*% true_beta + errors

# Ensure data is sorted rows within columns (as required by the Kronecker product assumption)
trial_data <- data.frame(
  Column = rep(1:n_c, each = n_r),
  Row = rep(1:n_r, times = n_c),
  Yield = as.numeric(yield)
)
# Sort just to be safe
trial_data <- trial_data[order(trial_data$Column, trial_data$Row), ]

# ==============================================================================
# 5. Fit the Model to the Simulated Data
# ==============================================================================

results <- fit_spatial_ar1(
  y = trial_data$Yield, 
  X = X_matrix, 
  n_rows = n_r, 
  n_cols = n_c
)

# Print Results
cat("\n--- MODEL RESULTS ---\n")
print(results$variance_components)
cat("\nFixed Effects (Beta):\n")
print(results$fixed_effects)
cat("\nLog-Likelihood:", results$logLik, "\n")