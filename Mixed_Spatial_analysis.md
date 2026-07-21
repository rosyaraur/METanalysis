## Methodology Documentation: Spatial Mixed Model Analysis of Multi-Environment Trials

### 1. Overview and Experimental Design

The objective of this methodology is to evaluate the performance of distinct genotypes across multiple environments while properly accounting for localized spatial field trends. The experimental design is structured to handle multi-environment trials (MET) employing incomplete block designs.

* **Plant Material:** The evaluation consists of distinct genotypes (e.g., introduced lines and local checks).
* **Trial Layout:** Trials are laid out using either triple lattice or alpha lattice designs, dependent on the number of entries.
* **Spatial Arrangement:** Within each trial/environment, experimental plots are arranged in a contiguous rectangular or square array defined by rows and columns. This grid layout is a strict prerequisite for the application of the two-dimensional spatial correlation models.

### 2. Data Collection

Phenotypic data is collected at both the plot and plant levels to capture physiological and agronomic traits.

* **Plot-Based Traits:**
* **Days to Flowering (DTF):** Recorded as the number of days from planting until 50% of the plants in a plot display at least one open flower.
* **Days to Maturity (DTM):** Recorded when at least 90% of the pods on 85% of the plants turn yellow.
* **Adjusted Grain Yield:** Harvested from the central rows of each plot, tested for moisture content, and adjusted to a standard 12.5% moisture level.


* **Plant-Based Traits:**
* **Yield Components:** Measurements such as the number of mature pods per plant, averaged across randomly selected plants within the harvestable area.



---

### 3. Statistical Modeling Framework

To accurately rank genotypes and separate true genetic effects from field heterogeneity, a Linear Mixed Model (LMM) is employed. The standard LMM is defined as:

$$\mathbf{y} = \mathbf{X}\boldsymbol{\beta} + \mathbf{Z}\mathbf{u} + \boldsymbol{\epsilon}$$

Where:

* $\mathbf{y}$ is the vector of phenotypic observations (sorted strictly by rows within columns).
* $\boldsymbol{\beta}$ represents the vector of fixed effects (e.g., overall mean, location effects).
* $\mathbf{u}$ represents the vector of random effects (e.g., genotypic effects, incomplete blocks).
* $\mathbf{X}$ and $\mathbf{Z}$ are the design matrices for the fixed and random effects, respectively.
* $\boldsymbol{\epsilon}$ is the vector of random residual errors.

#### 3.1 Two-Dimensional Spatial Correction ($AR1 \times AR1$)

Traditional ANOVA assumes that residuals are independent and identically distributed ($\boldsymbol{\epsilon} \sim N(0, \sigma^2_e \mathbf{I})$). However, because experimental plots situated closer to one another are more likely to share micro-environmental similarities (e.g., soil fertility, moisture gradients), spatial correlations must be modeled.

We utilize a separable first-order autoregressive model in both the row and column dimensions. The full variance-covariance matrix of the residuals, $\mathbf{R}$, is constructed using the direct (Kronecker) product of the column and row correlation matrices:

$$\mathbf{R} = \sigma^2_e [\Sigma_c(\rho_c) \otimes \Sigma_r(\rho_r)]$$

Where:

* $\sigma^2_e$ is the spatial residual error variance.
* $\Sigma_c(\rho_c)$ is the correlation matrix for the column direction.
* $\Sigma_r(\rho_r)$ is the correlation matrix for the row direction.
* $\otimes$ denotes the Kronecker product.

For any two plots separated by $d$ units (rows or columns), the correlation decays exponentially as distance increases. The elements of the row correlation matrix $\Sigma_r$ are defined as:

$$\Sigma_r[i, j] = \rho_r^{\vert{}i - j\vert{}}$$

This structure ensures that the correlation between residuals on adjacent plots is maximized and approaches zero as the physical distance between plots increases.

---

### 4. Computational Implementation

Due to the computational intensity of performing matrix algebra on large datasets (specifically the Kronecker product and subsequent matrix inversion), the methodology relies on a hybrid programming approach.

| Component | Implementation Tool | Description |
| --- | --- | --- |
| **Matrix Algebra** | `C++` (via `RcppArmadillo`) | Compiles highly optimized functions to build the $AR1$ matrices and execute the Kronecker product to form $\mathbf{R}$. |
| **Model Optimization** | `R` (`optim` function) | Estimates the parameters ($\rho_r$, $\rho_c$, and $\sigma^2_e$) by minimizing the negative log-likelihood via the L-BFGS-B algorithm, allowing for strict parameter boundaries ($-0.99 \le \rho \le 0.99$). |
| **Parameter Estimation** | Generalized Least Squares | Profiles out the fixed effects $\boldsymbol{\beta}$ conditionally on the variance parameters using $\hat{\boldsymbol{\beta}} = (\mathbf{X}^T \mathbf{R}^{-1} \mathbf{X})^{-1} \mathbf{X}^T \mathbf{R}^{-1} \mathbf{y}$. |

This integrated statistical and computational pipeline provides a robust framework for recovering true genotypic values in the presence of complex spatial field trends, ultimately yielding higher precision in variety selection.