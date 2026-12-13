shape_parameter <- function(method, u) {
    if (method == "EN") return(number(u, "u for EN"))
    0
}

fit_object <- function(z, p, map, y, nm, method, mu, u) {
    beta <- map$phi %*% z$B
    colnames(beta) <- nm
    L <- coupling(z$B, method, u)
    dimnames(L) <- list(nm, nm)
    fitted <- p$ybar + c(p$D %*% c(z$B))
    # At zero the loss gradient is -G. Its dual norm determines the exact
    # zero condition for this grid problem, independently of the stopping tolerance.
    singular <- svals(p$G)
    gradient_norm <- switch(method, UF = snorm(singular, 4), max(c(0, singular)))
    threshold <- switch(method, UF = mu, SF = 0, EN = mu * 2 * sqrt(2/3) * sqrt(u))
    zero_rule <- list(gradient_norm = unname(gradient_norm), threshold = unname(threshold),
                      norm = if (method == "UF") "Schatten-4" else "operator",
                      satisfied = unname(gradient_norm <= threshold))
    structure(c(z, list(method = method, mu = unname(mu), u = u,
        intercept = p$ybar - sum(p$mean * c(z$B)), coefficients = beta,
        coupling = L, zero_rule = zero_rule, grid = map$grid, weights = map$weights, basis = map$phi,
        kernel_rank = map$kept, discarded_positive = map$discarded_positive,
        predictor_names = nm, fitted.values = fitted, residuals = y - fitted)), class = "mflr")
}

mflr <- function(x, y, grid = NULL, method = c("SF", "UF", "EN"), mu = NULL,
                 u = 1, kernel = "sobolev", control = mflr_control(), ratio = NULL) {
    data <- design_data(x, y, grid)
    method <- match.arg(method); u <- shape_parameter(method, u)
    if (is.null(mu) == is.null(ratio)) stop("Supply exactly one of mu and ratio.")
    control <- check_control(control)
    map <- grid_map(data$grid, kernel, control$eigen_tol)
    p <- training_design(curve_design(data$x, map$map), data$y, map$kept, dim(data$x)[3L])
    mu <- if (is.null(ratio)) number(mu, "mu", strict = TRUE) else
        effective_mu(p, number(ratio, "ratio", strict = TRUE), method, u)
    z <- fit_spectral(p, mu, method, u, control)
    if (!z$converged) warning("The requested objective gap was not reached. Inspect $certificate and $target.", call. = FALSE)
    fit_object(z, p, map, data$y, dimnames(data$x)[[3L]], method, mu, u)
}

coef.mflr <- function(object, ...) object$coefficients

predict.mflr <- function(object, newdata, grid = object$grid, ...) {
    if (missing(newdata)) return(object$fitted.values)
    x <- as_curves(newdata); grid <- valid_grid(grid)
    if (!identical(grid, as.numeric(object$grid)) || dim(x)[2L] != length(grid) ||
        dim(x)[3L] != ncol(object$coefficients))
        stop("New curves must have the training time grid and number of predictors.")
    nm <- object$predictor_names; new_names <- dimnames(x)[[3L]]
    if (length(nm) && length(new_names)) {
        if (!setequal(nm, new_names)) stop("New predictor names differ from those used for training.")
        x <- x[, , match(nm, new_names), drop = FALSE]
    } else if (length(nm) > 1L) stop("Supply predictor names to match the fitted model.")
    object$intercept + c(matrix(x, dim(x)[1L]) %*% c(object$weights * coef(object)))
}

print.mflr <- function(x, ...) {
    cat("Multiple functional linear regression (", x$method, ")\n", sep = "")
    cat("Subjects:", length(x$fitted.values), " Predictors:", ncol(coef(x)),
        " Kernel dimension:", x$kernel_rank, "\n")
    cat("mu =", format(x$mu), if (x$method == "EN") paste(" u =", format(x$u)), "\n")
    cat("Objective gap:", format(unname(x$certificate["gap"])), "  Converged:", x$converged, "\n")
    invisible(x)
}

coef_shapes <- function(object, metric = c("L2", "RKHS"), tol = 1e-6) {
    if (!inherits(object, "mflr")) stop("object must be a fitted mflr model.")
    metric <- match.arg(metric); number(tol, "tol")
    if (tol >= 1) stop("tol must be smaller than one.")
    C <- if (metric == "L2") sqrt(object$weights) * coef(object) else object$B
    if (length(C)) { S <- svd(C); s <- S$d } else s <- numeric()
    keep <- which(s > tol * max(c(s, 0)))
    g <- length(object$grid); m <- ncol(coef(object))
    shapes <- matrix(0, g, 0L); loadings <- matrix(0, m, 0L)
    if (length(keep)) {
        v <- S$v[, keep, drop = FALSE]
        signs <- sign(v[cbind(max.col(t(abs(v)), ties.method = "first"), seq_along(keep))])
        a <- sweep(S$u[, keep, drop = FALSE], 2L, signs, "*")
        shapes <- if (metric == "L2") a / sqrt(object$weights) else object$basis %*% a
        loadings <- sweep(v, 2L, s[keep] * signs, "*")
    }
    rownames(loadings) <- object$predictor_names
    list(metric = metric, rank = length(keep), singular_values = s,
         share = if (any(s > 0)) (s / snorm(s, 2))^2 else rep(NA_real_, length(s)),
         shapes = shapes, loadings = loadings, grid = object$grid)
}
