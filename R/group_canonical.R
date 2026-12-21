# A block consists of the rows belonging to a term, across all simplex
# coordinates. Each row has the same group in every coordinate.
angle_groups <- function(groups, p, q, main = FALSE) {
    id <- if (is.null(groups)) seq_len(p) else match(groups, unique(groups))
    if (main) id <- c(1L, id + 1L)
    list(id = id, p = length(id), q = q, merged = anyDuplicated(id) > 0L)
}

block_norms <- function(b, blocks) {
    ss <- .rowSums(b^2, blocks$p, blocks$q)
    if (blocks$merged) ss <- as.vector(rowsum(ss, blocks$id, reorder = FALSE))
    sqrt(ss)
}

block_shrink <- function(b, blocks, penalty) {
    norm <- block_norms(b, blocks)
    factor <- pmax.int(0, 1 - penalty / pmax.int(norm, .Machine$double.xmin))
    b * factor[blocks$id]
}

block_kkt <- function(b, gradient, blocks, penalty) {
    norm <- block_norms(b, blocks)
    inactive <- norm == 0
    norm[inactive] <- Inf
    residual <- block_norms(gradient + b * (penalty / norm)[blocks$id], blocks)
    max(0, residual - inactive * penalty)
}

# With a linear correction the working response can be outside the support
# of Y. Retain a positive quadratic penalty on all coefficients, including
# the treatment main effects. Only slopes enter the group penalty.
canonical_angle_path <- function(x, y, v, w, grid, relative, thresh, maxit, standardize,
                                 groups, family, offset, ridge) {
    p <- ncol(x)
    q <- ncol(v)
    if (standardize) {
        center <- colMeans(x)
        x <- sweep(x, 2L, center)
        scale <- sqrt(colSums(x^2) / (nrow(x) - 1L))
        scale[scale == 0] <- 1
        x <- sweep(x, 2L, scale, "/")
    }
    z <- angle_design(x, v)
    blocks <- angle_groups(groups, p, q, main = TRUE)
    total <- sum(w)
    wt <- w / total
    beta <- numeric(ncol(z))
    if (relative) {
        # At the null solution the norm of each slope gradient must be at
        # most lambda. The treatment main effects solve a ridge regression.
        main <- seq(1L, ncol(z), by = p + 1L)
        init <- augmented_ridge(v, y, wt, ridge / total, thresh / (10 * nrow(x) * sqrt(q)),
                                maxit, family, offset)
        beta[main] <- init$beta
        eta <- drop(v %*% init$beta)
        if (!is.null(offset)) eta <- eta + offset
        mu <- if (family == "binomial") stats::plogis(eta) else exp(eta)
        gradient <- drop(crossprod(z, wt * (mu - y)))
        grid <- grid * max(block_norms(gradient, blocks)[-1L])
    }
    path <- matrix(0, ncol(z), length(grid))
    kkt <- objective <- numeric(length(grid))
    iterations <- integer(length(grid))
    L <- 1
    for (i in seq_along(grid)) {
        penalty <- c(0, rep(grid[i], max(blocks$id) - 1L))
        if (relative && i == 1L) {
            # Retain the exact zero slopes at the top of the path.
            error <- block_kkt(beta, gradient + ridge / total * beta, blocks, penalty)
            value <- sum(wt * canonical_loss(eta, y, family)) + ridge / (2 * total) * sum(beta^2)
            fit <- list(beta = beta, iterations = 0L, kkt = error, objective = value, L = L)
        } else {
            fit <- corrected_step(z, y, wt, family, beta, penalty, ridge / total,
                                  L, thresh, maxit, blocks, offset)
        }
        beta <- fit$beta
        L <- fit$L
        if (standardize) {
            b <- matrix(beta, ncol = q)
            slopes <- b[-1L, , drop = FALSE] / scale
            path[, i] <- rbind(b[1L, ] - colSums(center * slopes), slopes)
        } else path[, i] <- beta
        kkt[i] <- fit$kkt
        iterations[i] <- fit$iterations
        objective[i] <- fit$objective
    }
    list(beta = path, lambda = grid, iterations = iterations, kkt = kkt, objective = objective,
         ridge = ridge)
}
