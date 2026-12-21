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
                                 groups, family, offset, ridge, penalties = NULL) {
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
    l1 <- c(0, if (is.null(penalties)) rep(1, max(blocks$id) - 1L) else penalties$l1)
    l2 <- if (is.null(penalties)) 0 else c(0, penalties$l2)[blocks$id]
    total <- sum(w)
    wt <- w / total
    beta <- numeric(ncol(z))
    if (relative) {
        # The stabilizing ridge also applies to groups with factor zero.
        free <- which(rep(l1[blocks$id] == 0, q))
        null <- if (length(free) == q) v else z[, free, drop = FALSE]
        init <- augmented_ridge(null, y, wt, ridge / total, thresh / (10 * nrow(x) * sqrt(length(free))),
                                maxit, family, offset)
        beta[free] <- init$beta
        eta <- drop(null %*% init$beta)
        if (!is.null(offset)) eta <- eta + offset
        mu <- if (family == "binomial") stats::plogis(eta) else exp(eta)
        gradient <- drop(crossprod(z, wt * (mu - y)))
        grid <- grid * group_lambda_max(block_norms(gradient, blocks)[-1L], penalties)
    }
    path <- matrix(0, ncol(z), length(grid))
    kkt <- objective <- numeric(length(grid))
    iterations <- integer(length(grid))
    L <- 1
    for (i in seq_along(grid)) {
        penalty <- grid[i] * l1
        if (relative && i == 1L) {
            # Retain the exact zero slopes at the top of the path.
            error <- block_kkt(beta, gradient + ridge / total * beta, blocks, penalty)
            value <- sum(wt * canonical_loss(eta, y, family)) + ridge / (2 * total) * sum(beta^2)
            fit <- list(beta = beta, iterations = 0L, kkt = error, objective = value, L = L)
        } else {
            fit <- corrected_step(z, y, wt, family, beta, penalty, ridge / total + grid[i] * l2,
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
