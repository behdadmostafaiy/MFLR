# Source this file after loading spectralMFLR. Run application_rmse() for the
# six published settings or application_rmse(retune = TRUE) for validation.
application_rmse <- function(retune = FALSE) {
    library(spectralMFLR)
    settings <- mflr_control(tol = 1e-10)
    analyze <- function(x, y, grid, dev, test, splits, study, ratio, shape) {
        g <- mflr_grid(study)
        do.call(rbind, lapply(c("SF", "UF", "EN"), function(method) {
            xd <- x[dev, , , drop = FALSE]; yd <- unname(y[dev])
            fit <- if (retune) {
                cv_mflr(xd, yd, grid, method, kernels = "sobolev", ratios = g$ratios,
                        u = g$u, splits = splits, control = settings)
            } else {
                mflr(xd, yd, grid, method, ratio = ratio, u = shape,
                     kernel = "sobolev", control = settings)
            }
            if (!fit$converged) stop("Fit did not converge: ", study, ", ", method)
            data.frame(application = study, method = method, n_test = length(test),
                ratio = if (retune) fit$selected$ratio else ratio,
                u = if (method == "EN") fit$u else NA_real_,
                RMSE = sqrt(mean((y[test] - predict(fit, x[test, , , drop = FALSE]))^2)))
        }))
    }
    a <- mflr_data("acetone")
    dev <- which(a$split %in% c("train", "validation")); test <- which(a$split == "test")
    split <- a$split[dev]
    acetone <- analyze(a$x, a$y, a$grid, dev, test,
                  list(list(train = which(split == "train"), validation = which(split == "validation"))),
                  "acetone", .01, .03)
    o <- mflr_data("ozone")
    yr <- o$meta$year; dev <- which(yr < 2009L); test <- which(yr == 2009L)
    ozone <- analyze(o$x, o$y, o$grid, dev, test, forward_splits(yr[dev], 2006:2008),
                     "ozone", 10^(-1.5), 30)
    rbind(acetone, ozone)
}
