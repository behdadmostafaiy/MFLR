mflr_grid <- function(study = c("general", "simulation", "acetone", "ozone")) {
    switch(match.arg(study),
        general = list(ratios = 10^seq(0, -3, length.out = 7L), u = c(0.03, 1, 30)),
        simulation = list(ratios = 10^seq(2, -6, length.out = 25L),
                          u = (10^(-3:3))^(-2/3) / 54^(1/3)),
        acetone = list(ratios = 10^(1:-11), u = c(0.03, 1, 30)),
        ozone = list(ratios = 10^seq(1, -6, by = -0.5), u = c(0.03, 1, 30)))
}

forward_splits <- function(period, validate = NULL) {
    if (!(is.numeric(period) || inherits(period, "Date")) || !is.null(dim(period)) || any(!is.finite(as.numeric(period))))
        stop("period must contain numeric periods or dates.")
    times <- sort(unique(period))
    if (length(times) < 2L) stop("At least two periods are required.")
    if (is.null(validate)) validate <- times[-1L]
    if (!length(validate) || anyNA(validate) || anyDuplicated(validate) ||
        any(!validate %in% times[-1L])) stop("Each validation period must have earlier training observations.")
    lapply(seq_along(validate), function(k) list(train = which(period < validate[k]),
                                                 validation = which(period == validate[k])))
}

make_splits <- function(n, folds, fold_id, splits) {
    if (n < 2L) stop("Validation needs at least two subjects.")
    if (!is.null(fold_id) && !is.null(splits)) stop("Supply either fold_id or splits.")
    if (is.null(splits)) {
        if (is.null(fold_id)) {
            k <- min(count(folds, "folds", 2L), n)
            fold_id <- sample(rep(seq_len(k), length.out = n))
        }
        if (!is.atomic(fold_id) || !is.null(dim(fold_id)) || length(fold_id) != n ||
            anyNA(fold_id) || length(unique(fold_id)) < 2L) stop("Invalid fold_id.")
        splits <- lapply(unique(fold_id), function(i) list(train = which(fold_id != i),
                                                            validation = which(fold_id == i)))
    }
    if (!is.list(splits) || !length(splits)) stop("Supply a nonempty list of splits.")
    ok_id <- function(i) is.numeric(i) && length(i) > 0 && !anyNA(i) &&
        all(is.finite(i) & i >= 1 & i <= n & i == floor(i)) && !anyDuplicated(i)
    for (s in splits) {
        if (!is.list(s) || !all(c("train", "validation") %in% names(s)) ||
            !ok_id(s$train) || !ok_id(s$validation) || length(intersect(s$train, s$validation)))
            stop("Each split needs distinct, disjoint training and validation indices.")
    }
    used <- unique(unlist(lapply(splits, function(s) c(s$train, s$validation)), use.names = FALSE))
    if (length(used) != n) stop("Some rows occur in no split. Keep external test rows out of cv_mflr().")
    splits
}

kernel_list <- function(kernels) {
    if (is.character(kernels)) {
        n <- names(kernels)
        if (is.null(n)) n <- kernels
        kernels <- as.list(kernels); names(kernels) <- n
    }
    if (!is.list(kernels) || !length(kernels) || is.null(names(kernels)) ||
        anyNA(names(kernels)) || any(!nzchar(names(kernels))) || anyDuplicated(names(kernels)))
        stop("kernels must be a vector of kernel names or a distinctly named list of kernels.")
    kernels
}

effective_mu <- function(p, ratio, method, u) {
    unit <- if (method == "EN") penalty_value(1, method, u) else 1
    ratio * max(unname(p$scales[method]), 1e-12) / unit
}

cv_mflr <- function(x, y, grid = NULL, method = c("SF", "UF", "EN"),
                    kernels = "sobolev", ratios = mflr_grid()$ratios, u = mflr_grid()$u,
                    folds = 5L, fold_id = NULL, splits = NULL, control = mflr_control()) {
    data <- design_data(x, y, grid); method <- match.arg(method); control <- check_control(control)
    kernels <- kernel_list(kernels)
    if (!is.numeric(ratios) || !length(ratios) || any(!is.finite(ratios) | ratios <= 0))
        stop("ratios must contain positive finite penalty multipliers.")
    ratios <- sort(unique(ratios), decreasing = TRUE)
    if (method != "EN") u <- 0 else if (!is.numeric(u) || !length(u) || any(!is.finite(u) | u < 0))
        stop("EN shape values must be finite and nonnegative.")
    splits <- make_splits(length(data$y), folds, fold_id, splits)
    candidates <- expand.grid(ratio = ratios, u = unique(u), kernel = names(kernels),
                              KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    sse <- matrix(NA_real_, nrow(candidates), length(splits))
    errors <- matrix("", nrow(sse), ncol(sse))
    dims <- dim(data$x); sizes <- vapply(splits, function(s) length(s$validation), integer(1))
    for (k in names(kernels)) {
        map <- grid_map(data$grid, kernels[[k]], control$eigen_tol)
        D <- curve_design(data$x, map$map)
        for (f in seq_along(splits)) {
            tr <- splits[[f]]$train; va <- splits[[f]]$validation
            p <- training_design(D[tr, , drop = FALSE], data$y[tr], map$kept, dims[3L])
            for (shape in unique(u)) {
                B <- NULL
                for (j in which(candidates$kernel == k & candidates$u == shape)) {
                    mu <- effective_mu(p, candidates$ratio[j], method, shape)
                    result <- tryCatch({
                        z <- fit_spectral(p, mu, method, shape, control, B)
                        if (!z$converged) stop("Objective gap exceeded its tolerance.")
                        pred <- p$ybar - sum(p$mean * c(z$B)) + c(D[va, , drop = FALSE] %*% c(z$B))
                        list(B = z$B, sse = sum((data$y[va] - pred)^2))
                    }, error = identity)
                    if (inherits(result, "error")) {
                        errors[j, f] <- conditionMessage(result); B <- NULL
                    } else { B <- result$B; sse[j, f] <- result$sse }
                }
            }
        }
    }
    candidates$mse <- rowSums(sse) / sum(sizes)
    candidates$eligible <- is.finite(candidates$mse)
    if (!any(candidates$eligible)) stop("No candidate passed all validation splits: ", paste(unique(errors[nzchar(errors)]), collapse = "; "))
    if (!all(candidates$eligible)) warning(sum(!candidates$eligible), " candidate(s) failed; see $fold_errors.", call. = FALSE)
    j <- which.min(replace(candidates$mse, !candidates$eligible, Inf))
    best <- candidates[j, , drop = FALSE]
    map <- grid_map(data$grid, kernels[[best$kernel]], control$eigen_tol)
    p <- training_design(curve_design(data$x, map$map), data$y, map$kept, dims[3L])
    mu <- effective_mu(p, best$ratio, method, best$u)
    z <- fit_spectral(p, mu, method, best$u, control)
    if (!z$converged) stop("Selected configuration did not reach the objective gap on the full development sample.")
    fit <- fit_object(z, p, map, data$y, dimnames(data$x)[[3L]], method, mu, best$u)
    fit$selected <- best; fit$cv <- candidates; fit$fold_sse <- sse; fit$fold_errors <- errors
    fit$splits <- splits; fit$validation_sizes <- sizes; class(fit) <- c("cv_mflr", "mflr")
    fit
}

print.cv_mflr <- function(x, ...) {
    print.mflr(x)
    cat("Selected kernel:", x$selected$kernel, " Ratio:", format(x$selected$ratio),
        " Validation RMSE:", format(sqrt(x$selected$mse)), "\n")
    invisible(x)
}
