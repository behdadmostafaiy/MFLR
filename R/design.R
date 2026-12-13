number <- function(x, name, lower = 0, strict = FALSE) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
        if (strict) x <= lower else x < lower)
        stop("Invalid ", name, ".", call. = FALSE)
    x
}

count <- function(x, name, min = 1L) {
    number(x, name, min)
    if (x != floor(x) || x > .Machine$integer.max)
        stop(name, " must be a whole number.", call. = FALSE)
    as.integer(x)
}

valid_grid <- function(grid) {
    if (!is.numeric(grid) || !is.null(dim(grid)) || length(grid) < 2L ||
        any(!is.finite(grid)) || any(diff(grid) <= 0))
        stop("grid must contain at least two finite, strictly increasing times.", call. = FALSE)
    as.numeric(grid)
}

as_curves <- function(x) {
    if (is.list(x) && !is.data.frame(x) && is.null(dim(x)) && length(x)) {
        ok <- vapply(x, function(z) is.matrix(z) && is.numeric(z) &&
                     identical(dim(z), dim(x[[1L]])), logical(1))
        if (!all(ok)) stop("Each predictor must be a numeric subjects-by-times matrix of the same size.")
        x <- array(unlist(x, use.names = FALSE), c(dim(x[[1L]]), length(x)),
                   dimnames = list(rownames(x[[1L]]), colnames(x[[1L]]), names(x)))
    } else if (is.matrix(x)) {
        x <- array(x, c(dim(x), 1L), dimnames = list(rownames(x), colnames(x), NULL))
    }
    if (!is.numeric(x) || length(dim(x)) != 3L || any(dim(x) < c(1L, 2L, 1L)) ||
        any(!is.finite(x)))
        stop("x must contain finite curves: subjects x grid points x predictors. Align or handle missing measurements before fitting.", call. = FALSE)
    nm <- dimnames(x)[[3L]]
    if (length(nm) && (anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm)))
        stop("Predictor names must be distinct and nonempty.")
    x
}

design_data <- function(x, y, grid) {
    x <- as_curves(x)
    if (!is.numeric(y) || !is.null(dim(y)) || length(y) != dim(x)[1L] || any(!is.finite(y)))
        stop("Supply one finite numeric response per subject.", call. = FALSE)
    if (is.null(grid)) grid <- seq(0, 1, length.out = dim(x)[2L])
    grid <- valid_grid(grid)
    if (length(grid) != dim(x)[2L]) stop("The time dimension of x and length(grid) differ.")
    list(x = x, y = as.numeric(y), grid = grid)
}

mflr_kernel <- function(grid, type = c("sobolev", "sine", "gaussian", "matern32"),
                        bandwidth = 0.25, modes = NULL) {
    grid <- valid_grid(grid)
    type <- match.arg(type)
    t <- (grid - grid[1L]) / diff(range(grid))
    if (type == "sobolev")
        return(pi / sinh(pi) * cosh(pi * outer(t, t, pmin)) *
               cosh(pi * (1 - outer(t, t, pmax))))
    if (type == "sine") {
        if (is.null(modes)) modes <- max(1L, length(t) - 2L)
        j <- seq_len(count(modes, "modes"))
        psi <- sqrt(2) * sin(outer(t, pi * j))
        return(tcrossprod(sweep(psi, 2L, sqrt(1 + j^2), "/")))
    }
    d <- abs(outer(t, t, "-")) / number(bandwidth, "bandwidth", strict = TRUE)
    if (type == "gaussian") return(exp(-0.5 * d^2))
    r <- sqrt(3) * d
    ans <- (1 + r) * exp(-r)
    ans[!is.finite(r)] <- 0
    ans
}

grid_map <- function(grid, kernel, eigen_tol) {
    K <- if (is.function(kernel)) kernel(grid) else if (is.character(kernel) && length(kernel) == 1L)
        mflr_kernel(grid, kernel) else kernel
    g <- length(grid)
    if (!is.numeric(K) || !is.matrix(K) || !identical(dim(K), c(g, g)) || any(!is.finite(K)))
        stop("The kernel must give a finite grid-by-grid matrix.")
    if (max(abs(K - t(K))) > 1e-10 * max(abs(K))) stop("The kernel matrix is not symmetric.")
    e <- eigen((K + t(K)) / 2, symmetric = TRUE)
    scale <- max(abs(e$values))
    if (min(e$values) < -100 * g * .Machine$double.eps * scale)
        stop("The kernel matrix is not positive semidefinite.")
    keep <- e$values > eigen_tol * scale
    phi <- e$vectors[, keep, drop = FALSE]
    if (any(keep)) phi <- sweep(phi, 2L, sqrt(e$values[keep]), "*")
    dx <- diff(grid)
    w <- (c(0, dx) + c(dx, 0)) / 2
    list(phi = phi, weights = w, map = w * phi, grid = grid,
         eigenvalues = e$values, kept = sum(keep), discarded_positive = sum(!keep & e$values > 0))
}

curve_design <- function(x, map) {
    n <- dim(x)[1L]; g <- dim(x)[2L]; m <- dim(x)[3L]
    if (!ncol(map)) return(matrix(numeric(0), n, 0L))
    do.call(cbind, lapply(seq_len(m), function(j) matrix(x[, , j], n, g) %*% map))
}

mflr_control <- function(tol = 1e-8, maxit = 5000L, eigen_tol = 1e-12) {
    number(tol, "tol", strict = TRUE)
    maxit <- count(maxit, "maxit")
    number(eigen_tol, "eigen_tol")
    if (eigen_tol >= 1) stop("eigen_tol must be smaller than one.")
    list(tol = tol, maxit = maxit, eigen_tol = eigen_tol)
}

check_control <- function(control) {
    if (!is.list(control) || is.null(names(control)) || anyDuplicated(names(control)) ||
        !all(names(control) %in% names(formals(mflr_control)))) stop("Use mflr_control() for control.")
    do.call(mflr_control, control)
}
