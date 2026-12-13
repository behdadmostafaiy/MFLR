# spectralMFLR

An R package for the model in *Spectral Regularization in Multiple Functional Linear Regression*, by Behdad Mostafaiy. The response is a number; each predictor is a curve. The coefficient curves can share a few shapes without being identical or proportional. The package estimates those curves without requiring a rank or a list of active predictors.

## Install

Download the source package `spectralMFLR_0.1.1.tar.gz`. In R (4.1 or later), choose the **tar.gz** file; leave it compressed.

```r
install.packages(file.choose(), repos = NULL, type = "source")
library(spectralMFLR)
```

The package is written in R and uses only packages supplied with R. No compiler, Rtools, or separate simulation folder is required.

## Fit and predict

Here six curves are observed on the same grid. The true coefficient has two common directions; the estimator is not given that information. We reserve the last 20 observations for testing and keep the simulation's sine kernel fixed during tuning.

```r
d <- simulate_mflr(80, "dense_shared", "nonseparable", seed = 41,
                   modes = 16, n_grid = 33)
dev <- 1:60
test <- 61:80
fit <- cv_mflr(d$x[dev, , , drop = FALSE], d$y[dev], d$grid,
               method = "EN", kernels = "sine",
               ratios = c(.3, .1, .03), u = c(.03, 1),
               fold_id = rep(1:5, length.out = length(dev)))
fit$selected
pred <- predict(fit, d$x[test, , , drop = FALSE])
sqrt(mean((d$y[test] - pred)^2))

beta <- coef(fit)                      # time points by predictors
shared <- coef_shapes(fit, metric = "L2")
shared$share                           # fraction of squared coefficient size
fit$certificate[c("primal", "dual", "gap")]
```

For new data supply an observations-by-times-by-predictors array, a list of named observations-by-times matrices, or one matrix for a single predictor. The grid may be uneven. It must be shared across subjects and predictors, be strictly increasing and have no missing curve values. Aligning or smoothing sparsely sampled curves is a separate preprocessing decision. Name your predictor channels if they might be reordered. Integrals use trapezoidal weights in the original time units.

| Method | Matrix penalty before profiling | Penalty on the fitted coefficient |
|---|---|---|
| SF | Squared Frobenius | Sum of the singular values raised to the 4/3 power |
| UF | Unsquared Frobenius | Schatten 4/3 norm |
| EN | Squared Frobenius plus trace | Sum of the paper's scalar penalties, with shape parameter u; u = 0 recovers SF |

Use `mflr(..., method = "UF", mu = .05)` to specify the effective penalty outright, or `ratio = .1` to scale the penalty to a training sample. For EN, specify `u` as well. The coupling matrix in `fit$coupling` uses the normalization a = 1. A low coefficient rank can involve every predictor; `coef_shapes()` does not select variables. Shape shares refer to the coefficient curves and should not be read as response variance explained.

## Which kernel?

For the acetone and ozone applications, `kernel = "sobolev"` uses the full space $H^1[0,1]$.
Neither endpoint value is fixed. With squared norm $\int_0^1 f(t)^2\,dt+\pi^{-2}\int_0^1 f'(t)^2\,dt$, its reproducing kernel is

$$
K(s,t)=\frac{\pi\cosh(\pi\min(s,t))\cosh(\pi(1-\max(s,t)))}{\sinh(\pi)}.
$$

This formula follows from [Tutaj (2019), Section 2.2, equation (12)](https://doi.org/10.1007/s11785-019-00893-3) on $[0,\pi]$ by setting $x=\pi t$ and rescaling the inner product.
The factor $\pi^{-2}$ makes the kernel eigenvalues $1/(1+j^2)$ in the orthonormal cosine basis, including the constant mode at $j=0$.

For the paper's simulation, use `kernel = "sine"`. It uses the same weights for the sine modes starting at $j=1$ and sets both endpoint values to zero. On the paper's 257 equally spaced grid points, the default expansion contains 255 modes.

Gaussian and Matérn 3/2 kernels are also available. Their bandwidth is a fraction of the interval length. To use your own kernel, supply its symmetric positive semidefinite grid matrix or a function that computes it. Built-in kernels rescale the time grid to the unit interval; a custom function receives the original times.

To let validation choose the kernel, use the same development sample and validation splits:

```r
candidates <- list(Sobolev = "sobolev", Sine = "sine",
                   Matern = function(t) mflr_kernel(t, "matern32", bandwidth = .3))
fit2 <- cv_mflr(d$x[dev, , , drop = FALSE], d$y[dev], d$grid, "UF",
                kernels = candidates, ratios = c(.3, .1, .03),
                splits = fit$splits)
```

Compare a short, scientifically plausible list on development data. Supply the same splits to all candidates and methods. Every split estimates its own centering constants and penalty scale. Kernels supplied as functions must depend only on the common time grid and fixed hyperparameters. Select by pooled validation mean squared error; use a separate test set for the final RMSE. The paper's rates concern a fixed kernel and deterministic tuning; they are not a guarantee for this optional kernel search.

## Reproduce the article's settings

| Setting | Kernel | Validation |
|---|---|---|
| Simulation | Finite sine expansion | Five folds on the training sample; supply the original fold labels for a numerical replication |
| Acetone concentration | First-order Sobolev | Fit on the training batches and validate on the next batch; reserve the final batch |
| Next-day Sacramento ozone | First-order Sobolev | Use only earlier summers to predict each validation summer; reserve 2009 |

`mflr_grid("simulation")`, `mflr_grid("acetone")`, and `mflr_grid("ozone")` return the paper's penalty grids; the default grid is shorter. The simulator covers dense shared, sparse shared, sparse independent, and dense full-rank coefficients under both columnwise and nonseparable predictor covariance. The default has six predictors, 64 predictor modes, 257 grid points and signal-to-noise ratio three. The paper's sample sizes are 100, 200 and 400. See `?simulate_mflr`. Real input data and examples with different grid sizes do not change these defaults.

The two prepared datasets are included. To inspect them, use `mflr_data("acetone")` or `mflr_data("ozone")`. The acetone curves are derived from Ziyatdinov and Fonollosa's [UCI dataset](https://doi.org/10.24432/C5BG7G) (CC BY 4.0); ozone measurements come from [US EPA AirData](https://www.epa.gov/outdoor-air-quality-data). Source acknowledgements and transformations are in `inst/extdata/NOTICE`. The study archive contains the separate competitor implementations.

To refit the three estimators and compute held-out RMSE, run:

```r
source(system.file("examples", "applications.R", package = "spectralMFLR"))
application_rmse()                 # use the paper's selected settings
# application_rmse(retune = TRUE)  # repeat the development-set search (slower)
```

The original application RMSEs, shown to the precision of the manuscript table, are:

| Method | Acetone (8 held-out measurements) | Ozone (67 held-out days, ppb) |
|---|---:|---:|
| SF | 0.13116 | 13.378 |
| UF | 0.13107 | 13.384 |
| EN | 0.13121 | 13.346 |

## Convergence and inference

Inspect `fit$converged` and `fit$certificate` before using a numerical fit. A small duality gap bounds error in the discretized objective; it does not bound the statistical prediction error or certify a population rank. With nearly singular kernels, check sensitivity to the grid and the eigenvalue cutoff. For the estimated design, `fit$zero_rule` checks whether the exact solution is zero by comparing the loss gradient at zero to the penalty threshold. The returned numerical rank can depend on the fitting and display tolerances. The finite-dimensional example in `examples/rank-and-design.R` illustrates both points. During validation, a configuration that fails a split is flagged in `fit$fold_errors` and is ineligible; a failed selected refit stops with an error.

`mflr_contrast()` implements the single, prespecified integrated contrast with unrestricted spectral pilots from the paper. Its interval is for independent observations, a regular contrast and prespecified tuning, under the stated model conditions. It is not a time-series interval for the ozone example. See `?mflr_contrast` for the required decay exponent, weights and fold construction.

For function help type `help(package = "spectralMFLR")`; for a software citation use `citation("spectralMFLR")`.
