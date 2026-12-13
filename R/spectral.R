snorm <- function(s, p) {
    a <- max(c(0, abs(s)))
    if (a == 0) return(0)
    a * sum((abs(s) / a)^p)^(1 / p)
}

svals <- function(B) if (length(B)) svd(B, nu = 0L, nv = 0L)$d else numeric()
restore_svd <- function(v, s) tcrossprod(sweep(v$u, 2L, s, "*"), v$v)

# The positive solution of l^3 + (3u/2)l^2 = s^2. Scale each equation first.
ell <- function(s, u) {
    if (u == 0) return(s^(2/3))
    out <- numeric(length(s)); k <- which(s > 0)
    if (!length(k)) return(out)
    z <- s[k]; c <- sqrt(1.5 * u); b <- pmin(z^(2/3), z / c)
    a3 <- (b / z^(2/3))^3; a2 <- (c * b / z)^2
    r <- rep(1, length(z))
    for (i in seq_len(8L)) r <- r - ((a3 * r + a2) * r^2 - 1) / ((3 * a3 * r + 2 * a2) * r)
    out[k] <- b * r
    out
}

penalty_value <- function(s, method, u) {
    if (method == "UF") return(snorm(s, 4/3))
    if (method == "SF" || u == 0) return(sum(s^(4/3)))
    k <- s[s > 0]
    l <- ell(k, u)
    sum((2/3) * (k / sqrt(l))^2 + l^2 / 3 + u * l)
}

prox_spectral <- function(B, tau, method, u) {
    if (!length(B) || !any(B != 0)) return(B)
    S <- svd(B); z <- S$d
    if (method == "UF") {
        if (snorm(z, 4) <= tau) return(B * 0)
        a <- max(z); scaled <- z / a; radius <- tau / a
        # Moreau projection onto an S4 ball; each coordinate solves q + lambda*q^3 = z.
        project <- function(t) {
            if (t == 0) return(scaled)
            b <- sqrt(3 * expm1(t))
            (2 / b) * sinh(asinh(1.5 * b * scaled) / 3)
        }
        f <- function(t) log(snorm(project(t), 4)) - log(radius)
        hi <- 1
        while (hi < 700 && f(hi) > 0) hi <- min(2 * hi, 700)
        if (f(hi) > 0) stop("S4 projection outside numeric range; rescale the data.")
        root <- stats::uniroot(f, c(0, hi), tol = 1e-12)$root
        return(restore_svd(S, pmax(z - a * project(root), 0)))
    }
    offset <- if (method == "SF") 0 else 1.5 * u
    c <- 4 * tau / 3; threshold <- c * sqrt(offset)
    keep <- z > threshold
    if (!any(keep)) return(B * 0)
    a <- z[keep]; hi <- pmin(a^(2/3), (a / c)^2)
    if (offset > 0) hi <- pmin(hi, (a - threshold) / sqrt(offset))
    if (any(hi <= 0 | !is.finite(hi))) stop("Proximal root outside numeric range; rescale the data.")
    lo <- numeric(length(hi)); hi <- hi * (1 + 8 * .Machine$double.eps)
    for (i in seq_len(49L)) {
        mid <- lo + (hi - lo) / 2
        left <- (mid + c) * sqrt(mid + offset) < a
        lo[left] <- mid[left]; hi[!left] <- mid[!left]
    }
    r <- (lo + hi) / 2; value <- numeric(length(z))
    value[keep] <- a * (r / (r + c))
    restore_svd(S, value)
}

coupling <- function(B, method, u) {
    m <- ncol(B)
    if (!length(B) || !any(B != 0)) return(matrix(0, m, m))
    v <- svd(B, nu = 0)
    w <- if (method == "UF") snorm(v$d, 4/3)^(1/3) * v$d^(2/3) else
        ell(v$d, if (method == "SF") 0 else u)
    tcrossprod(sweep(v$v, 2L, w, "*"), v$v)
}

training_design <- function(D, y, d, m) {
    n <- length(y); dm <- colMeans(D); yc <- y - mean(y)
    Dc <- if (ncol(D)) sweep(D, 2L, dm) else D
    small <- ncol(D) < n
    H <- if (!length(Dc)) NULL else if (small) crossprod(Dc) / n else tcrossprod(Dc) / n
    L <- if (is.null(H)) 0 else 2 * max(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
    G <- matrix(2 * crossprod(Dc, yc) / n, d, m)
    list(D = Dc, y = yc, mean = dm, ybar = mean(y), n = n, d = d, m = m, L = L,
         H = if (small) H else NULL, G = G, variance = mean(yc^2),
         scales = c(SF = snorm(G, 2), UF = snorm(svals(G), 4), EN = snorm(G, 2)))
}

gradient <- function(p, B) {
    if (!is.null(p$H)) return(matrix(2 * p$H %*% c(B), p$d, p$m) - p$G)
    matrix(2 * crossprod(p$D, p$D %*% c(B) - p$y) / p$n, p$d, p$m)
}

certificate <- function(p, B, mu, method, u) {
    resid <- p$y - c(p$D %*% c(B))
    primal <- mean(resid^2) + mu * penalty_value(svals(B), method, u)
    v <- 2 * resid / p$n
    s <- svals(matrix(crossprod(p$D, v), p$d, p$m))
    if (method == "UF") {
        n4 <- snorm(s, 4)
        if (n4 > 0) v <- v * min(1, mu / (n4 * (1 + 64 * .Machine$double.eps)))
        conjugate <- 0
    } else {
        shape <- if (method == "SF") 0 else u
        conjugate <- 0.75 * sum(pmax(3/8 * (s / mu)^2 - shape, 0)^2)
    }
    dual <- sum(p$y * v) - p$n / 4 * sum(v^2) - mu * conjugate
    gap <- primal - dual
    rounding <- 256 * .Machine$double.eps * max(abs(primal), abs(dual), p$variance)
    if (is.na(gap) || (is.finite(gap) && gap < -rounding))
        stop("The objective gap could not be evaluated reliably; check the data scale.")
    c(primal = primal, dual = dual, gap = max(0, gap), rounding = rounding)
}

# Conditional quadratic update in predictor coordinates. Acceptance always
# uses the original (unmodified) spectral objective and its dual bound.
quadratic_step <- function(p, T, mu) {
    n <- p$n; d <- p$d; m <- p$m
    X <- matrix(matrix(p$D, n*d, m) %*% T, n, d*m)
    small <- ncol(X) <= n
    A <- if (small) crossprod(X) else tcrossprod(X)
    diag(A) <- diag(A) + n * mu
    U <- chol(A)
    a <- backsolve(U, forwardsolve(t(U), if (small) crossprod(X, p$y) else p$y))
    if (!small) a <- crossprod(X, a)
    matrix(a, d, m) %*% t(T)
}

fit_spectral <- function(p, mu, method, u, control, initial = NULL) {
    if (method == "EN" && u == 0) method <- "SF"
    B <- matrix(0, p$d, p$m)
    target <- control$tol * max(p$variance, 1e-12)
    finish <- function(B, cc, it) list(B = B, certificate = cc, iterations = it,
        target = target, converged = isTRUE(max(cc[c("gap", "rounding")]) <= target))
    cc <- certificate(p, B, mu, method, u)
    ans <- finish(B, cc, 0L)
    if (ans$converged || p$L == 0) return(ans)
    if (!is.null(initial)) B <- initial
    # A few reweighted ridge updates give useful starts on weakly penalized paths.
    # A positive floor only affects these trial updates, never the gap test.
    used <- 0L
    for (i in seq_len(min(30L, control$maxit %/% 2L))) {
        if (!any(B != 0)) T <- diag(p$m) else {
            sv <- svd(B, nu = 0L)
            floor <- max(1e-14, max(sv$d) * 1e-10)
            weight <- function(s) if (method == "UF")
                sqrt(2 * snorm(sv$d, 4/3)^(1/3) * s^(2/3)) else
                sqrt(1.5 * ell(s, if (method == "EN") u else 0))
            base <- weight(floor)
            T <- diag(base, p$m) + tcrossprod(sweep(sv$v, 2L,
                                weight(pmax(sv$d, floor)) - base, "*"), sv$v)
        }
        nextB <- tryCatch(quadratic_step(p, T, mu), error = function(e) NULL)
        if (is.null(nextB) || any(!is.finite(nextB))) break
        B <- nextB; used <- i
        cc <- certificate(p, B, mu, method, u)
        if (max(cc[c("gap", "rounding")]) <= target) {
            if (method == "EN") {
                # Apply the threshold in the stated proximal map before returning.
                sharp <- prox_spectral(B - gradient(p, B)/p$L, mu/p$L, method, u)
                polished <- finish(sharp, certificate(p, sharp, mu, method, u), i)
                if (polished$converged) return(polished)
            }
            return(finish(B, cc, i))
        }
    }
    Y <- B; momentum <- 1
    for (i in seq.int(used + 1L, control$maxit)) {
        old <- B; B <- prox_spectral(Y - gradient(p, Y)/p$L, mu/p$L, method, u)
        if (sum((Y - B) * (B - old)) > 0) momentum <- 1
        next_momentum <- (1 + sqrt(1 + 4 * momentum^2)) / 2
        Y <- B + ((momentum - 1) / next_momentum) * (B - old); momentum <- next_momentum
        if (i %% 10L == 0L || i == control$maxit) {
            ans <- finish(B, certificate(p, B, mu, method, u), i)
            if (ans$converged) return(ans)
        }
    }
    ans
}
