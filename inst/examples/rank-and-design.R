library(spectralMFLR)

# Finite Gaussian model from the rank section. Sine products integrate exactly
# under the trapezoidal rule on this regular grid, for the frequencies below.
set.seed(137)
n <- 60L; m <- 3L; d <- 5L
t <- seq(0, 1, length.out = 33)
rho <- 1/(1+seq_len(d)^2)
psi <- sqrt(2)*sin(outer(t, pi*seq_len(d)))
phi <- sweep(psi, 2, sqrt(rho), "*")
K <- tcrossprod(phi)
Z <- array(rnorm(n*d*m), c(n,d,m))
B0 <- tcrossprod(c(1, .4, 0, 0, 0), c(1, -.4, .8))  # rank one, all columns active
X <- array(0, c(n,length(t),m))
for (j in seq_len(m)) X[,,j] <- Z[,,j] %*% t(sweep(psi, 2, sqrt(rho), "/"))
y <- c(matrix(Z, n) %*% c(B0)) + rnorm(n, sd = .3)
fit <- mflr(X, y, t, "EN", mu = n^(-2/3), u = .03, kernel = K)
print(fit$zero_rule)
print(coef_shapes(fit, "RKHS")$singular_values)

# If two predictor curves coincide, only their combined effect is identified
# by the design. Prediction is still well-defined under regularization.
X[,,3] <- X[,,1]
singular_fit <- mflr(X, y, t, "SF", ratio = .1, kernel = K)
print(singular_fit$certificate)
