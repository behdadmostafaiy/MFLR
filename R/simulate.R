with_seed <- function(seed, draw) {
    if (is.null(seed)) return(draw())
    seed <- count(seed, "seed", 0L)
    saved <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
    if (saved) previous <- get(".Random.seed", .GlobalEnv)
    on.exit(if (saved) assign(".Random.seed", previous, .GlobalEnv)
            else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv))
    set.seed(seed)
    draw()
}

sim_truth <- function(structure) {
    ranks <- c(dense_shared = 2L, sparse_independent = 3L, sparse_shared = 1L, dense_full = 6L)
    r <- ranks[[structure]]
    active <- if (startsWith(structure, "sparse")) c(1L, 3L, 5L) else seq_len(6L)
    frame <- function(n) {
        z <- qr(matrix(stats::rnorm(n * r), n, r))
        s <- sign(diag(qr.R(z))); s[s == 0] <- 1
        sweep(qr.Q(z), 2L, s, "*")
    }
    with_seed(41200L + match(structure, names(ranks)), function() {
        U <- frame(12L); V <- matrix(0, 6L, r); V[active, ] <- frame(length(active))
        s <- seq_len(r)^(-0.5); s <- s / sqrt(sum(s^2))
        list(B = tcrossprod(sweep(U, 2L, s, "*"), V), rank = r, active = active)
    })
}

simulate_mflr <- function(n = 100L, structure = c("dense_shared", "sparse_independent",
                         "sparse_shared", "dense_full"), design = c("columnwise", "nonseparable"),
                         seed = NULL, modes = 64L, n_grid = 257L, snr = 3) {
    n <- count(n, "n"); modes <- count(modes, "modes", 12L)
    n_grid <- count(n_grid, "n_grid", modes + 2); number(snr, "snr", strict = TRUE)
    structure <- match.arg(structure); design <- match.arg(design)
    t <- seq(0, 1, length.out = n_grid); j <- seq_len(modes)
    rho <- 1 / (1 + j^2); psi <- sqrt(2) * sin(outer(t, pi * j))
    truth <- sim_truth(structure)
    B <- matrix(0, modes, 6L); B[seq_len(12L), ] <- truth$B
    nm <- paste0("X", seq_len(6L)); colnames(B) <- nm
    distances <- abs(outer(seq_len(6L), seq_len(6L), "-"))
    with_seed(seed, function() {
        scores <- array(0, c(n, modes, 6L)); variance <- 0
        for (k in j) {
            S <- if (design == "columnwise") diag(6L) else (if (k %% 2L) 0.2 else 0.6)^distances
            scores[, k, ] <- sqrt(rho[k]) * matrix(stats::rnorm(n * 6L), n) %*% chol(S)
            variance <- variance + rho[k]^2 * sum(B[k, ] * (S %*% B[k, ]))
        }
        x <- array(0, c(n, n_grid, 6L), dimnames = list(NULL, NULL, nm)); signal <- numeric(n)
        for (p in seq_len(6L)) {
            a <- matrix(scores[, , p], n, modes)
            x[, , p] <- tcrossprod(a, psi)
            signal <- signal + c(a %*% (sqrt(rho) * B[, p]))
        }
        list(x = x, y = signal + stats::rnorm(n, sd = sqrt(variance / snr)),
             grid = t, beta = psi %*% (sqrt(rho) * B), signal = signal,
             signal_variance = variance, noise_variance = variance / snr,
             B = B, rank = truth$rank, active = truth$active, structure = structure, design = design)
    })
}
