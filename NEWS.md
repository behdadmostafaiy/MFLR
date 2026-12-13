# spectralMFLR 0.1.1

- Document how the application kernel follows by rescaling the Sobolev kernel in Tutaj (2019, Section 2.2, equation 12), and distinguish it from the finite sine kernel used in the simulation. The implementation is unchanged.

# spectralMFLR 0.1.0

- Fit the squared Frobenius, unsquared Frobenius and matrix elastic net estimators on a common observation grid.
- Choose penalties with ordinary folds, grouped observations or forward validation. Compare a prespecified set of kernels on identical splits.
- Inspect fitted coefficient directions, numerical rank and the optimization certificate.
- Simulate the paper's eight coefficient/covariance combinations and estimate a prespecified integrated contrast.
