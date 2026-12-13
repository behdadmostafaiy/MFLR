library(spectralMFLR)
a <- simulate_mflr(55, "sparse_shared", "nonseparable", seed = 12, modes = 12, n_grid = 25)
dev <- 1:40; test <- 41:55
candidate_kernels <- list(Sobolev = "sobolev", Sine = "sine",
                          Matern = function(t) mflr_kernel(t, "matern32", bandwidth = .3))
fit <- cv_mflr(a$x[dev, , , drop = FALSE], a$y[dev], a$grid, method = "EN",
               kernels = candidate_kernels, ratios = c(.3, .1, .03), u = c(.03, 1),
               fold_id = rep(1:5, length.out = length(dev)))
print(fit$selected)
pred <- predict(fit, a$x[test, , , drop = FALSE])
print(sqrt(mean((a$y[test] - pred)^2)))
print(coef_shapes(fit, metric = "L2")$share)
