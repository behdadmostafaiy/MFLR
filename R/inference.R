riesz_solve <- function(D, h) {
    s <- nrow(D)
    if (!length(h)) return(numeric())
    small <- ncol(D) <= s
    A <- if (small) crossprod(D) else tcrossprod(D)
    diag(A) <- diag(A) + 1
    U <- chol(A)
    v <- backsolve(U, forwardsolve(t(U), if (small) h else D %*% h))
    if (!small) v <- h - crossprod(D, v)
    c(s * v)
}

mflr_contrast <- function(x, y, weights, b, constant = 1, grid = NULL,
                          method = c("SF", "UF", "EN"), u = 1, kernel = "sobolev",
                          fold_id = NULL, level = 0.95, control = mflr_control()) {
    data <- design_data(x, y, grid); n <- length(data$y); m <- dim(data$x)[3L]
    method <- match.arg(method); u <- shape_parameter(method, u); control <- check_control(control)
    number(b, "decay exponent b", 1, strict = TRUE); number(constant, "constant", strict = TRUE)
    number(level, "level", strict = TRUE)
    if (level >= 1 || n < 4L) stop("Require 0 < level < 1 and at least four subjects.")
    if (m == 1L && is.numeric(weights) && is.null(dim(weights))) weights <- matrix(weights)
    if (!is.numeric(weights) || !is.matrix(weights) || any(!is.finite(weights)) ||
        !identical(dim(weights), c(length(data$grid), m)))
        stop("weights must be a finite matrix: time points by predictors.")
    nw <- colnames(weights); nx <- dimnames(data$x)[[3L]]
    if (length(nx) && length(nw)) {
        if (anyDuplicated(nw) || !setequal(nx, nw)) stop("Contrast columns must match predictor names.")
        weights <- weights[, match(nx, nw), drop = FALSE]
    }
    if (is.null(fold_id)) fold_id <- rep(seq_len(min(5L, n)), length.out = n)
    splits <- make_splits(n, 5L, fold_id, NULL)
    map <- grid_map(data$grid, kernel, control$eigen_tol)
    h <- c(crossprod(map$map, weights))
    D0 <- curve_design(data$x, map$map)
    score <- residual <- plugin <- numeric(n); diagnostics <- vector("list", length(splits))
    for (i in seq_along(splits)) {
        tr <- splits[[i]]$train; va <- splits[[i]]$validation; s <- length(tr)
        if (s < 2L) stop("Each pilot needs at least two training subjects.")
        p <- training_design(D0[tr, , drop = FALSE], data$y[tr], map$kept, m)
        mu <- constant * s^(-b / (b + 1)); ctl <- control
        ctl$tol <- min(ctl$tol, mu / max(p$variance, 1e-12))
        fit <- fit_spectral(p, mu, method, u, ctl)
        if (!fit$converged) stop("The spectral pilot in fold ", i, " did not attain its gap target.")
        v <- riesz_solve(p$D, h)
        err <- h - (v + c(crossprod(p$D, p$D %*% v))) / s
        norm_err <- snorm(err, 2)
        if (norm_err > max(1, snorm(h, 2)) / s)
            stop("The Riesz solve in fold ", i, " did not attain its residual bound.")
        Dv <- if (length(h)) sweep(D0[va, , drop = FALSE], 2L, p$mean) else D0[va, , drop = FALSE]
        score[va] <- c(Dv %*% v); residual[va] <- data$y[va] - p$ybar - c(Dv %*% c(fit$B))
        plugin[va] <- sum(h * c(fit$B))
        diagnostics[[i]] <- data.frame(fold = i, training_size = s, mu = mu,
                                   gap = unname(fit$certificate["gap"]), dual_residual = norm_err)
    }
    correction <- score * residual
    estimate <- mean(plugin + correction); se <- sqrt(mean(correction^2) / n)
    ci <- if (se > 0) estimate + c(-1, 1) * stats::qnorm((1 + level) / 2) * se else c(NA_real_, NA_real_)
    if (se == 0) warning("The variance estimate is zero; no confidence interval is returned.", call. = FALSE)
    list(estimate = estimate, std_error = se, conf_int = stats::setNames(ci, c("lower", "upper")),
         level = level, diagnostics = do.call(rbind, diagnostics), fold_id = fold_id,
         score = score, residual = residual, plugin = plugin)
}
