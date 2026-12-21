# Columns of u and p follow the treatment levels, independently of which
# treatment is used to report the contrasts.
logistic_pilot <- function(u, p, method) {
    k <- ncol(u)
    if (k == 2L && method == "weighting") return(rowMeans(u) - 0.5)

    # At the unrestricted pilot, u_a - c is the inverse link of the
    # centered arm score. Its logit has mean zero under the assignment
    # probabilities for A-learning or equal probabilities for the simplex.
    # Solve for c directly, including the limiting case of a fitted
    # contrast of magnitude one (both bounds are then zero).
    lo <- hi <- u[, 1L]
    for (j in 2:k) {
        lo <- pmax(lo, u[, j])
        hi <- pmin(hi, u[, j])
    }
    lo <- lo - 1
    complement <- 1 - u
    idx <- seq_len(nrow(u))
    for (i in seq_len(55L)) {
        mid <- (lo[idx] + hi[idx]) / 2
        active <- mid > lo[idx] & mid < hi[idx]
        # Keep the working matrices intact until an interval has no
        # representable interior point. Each row is removed at most once.
        if (!all(active)) {
            if (!any(active)) break
            idx <- idx[active]
            mid <- mid[active]
            u <- u[active, , drop = FALSE]
            complement <- complement[active, , drop = FALSE]
            if (method == "a_learning") p <- p[active]
        }
        # Computing the two distances separately avoids rounding 1-eps
        # to 1 near the upper endpoint.
        logits <- log(u - mid) - log(complement + mid)
        above <- if (method == "a_learning") {
            (1 - p) * logits[, 1L] + p * logits[, 2L] > 0
        } else rowSums(logits) > 0
        lo[idx[above]] <- mid[above]
        hi[idx[!above]] <- mid[!above]
    }
    (lo + hi) / 2
}

# Y - c may be negative or exceed one. A positive ridge penalty on every coefficient
# makes the objective coercive even when an empirical contrast separates.
augmented_ridge <- function(z, response, w, lambda, thresh, maxit, family, offset = NULL) {
    logistic <- family == "binomial"
    # Stable softplus and curvature for large predictors of either sign.
    cumulant <- if (logistic) function(v) pmax.int(v, 0) + log1p(exp(-abs(v))) else exp
    b <- numeric(ncol(z))
    value <- function(v, beta) sum(w * (cumulant(v) - response * v)) + lambda * sum(beta^2) / 2
    v <- if (is.null(offset)) numeric(nrow(z)) else offset
    old <- value(v, b)
    for (i in 0:maxit) {
        mu <- if (logistic) stats::plogis(v) else exp(v)
        gradient <- drop(crossprod(z, w * (mu - response))) + lambda * b
        error <- max(abs(gradient)) / nrow(z)
        if (!is.finite(error) || !is.finite(old)) stop("Non-finite augmented loss objective or gradient")
        if (error <= thresh)
            return(list(beta = b, lambda = lambda, iterations = i, gradient = error, objective = old))
        if (i == maxit) break
        variance <- if (logistic) mu * stats::plogis(-v) else mu
        h <- z * sqrt(w * variance)
        if (ncol(z) <= nrow(z)) {
            H <- crossprod(h)
            diag(H) <- diag(H) + lambda
            step <- solve(H, gradient)
        } else {
            # Woodbury identity for a wide design.
            H <- tcrossprod(h)
            diag(H) <- diag(H) + lambda
            step <- drop(gradient - crossprod(h, solve(H, h %*% gradient))) / lambda
        }
        descent <- sum(gradient * step)
        if (!is.finite(descent) || descent <= 0) stop("Invalid augmented loss Newton step")
        size <- 1
        repeat {
            next.b <- b - size * step
            next.v <- drop(z %*% next.b)
            if (!is.null(offset)) next.v <- next.v + offset
            new <- value(next.v, next.b)
            if (is.finite(new) && new <= old - 1e-4 * size * descent +
                1e-14 * (1 + abs(old))) break
            size <- size / 2
            if (size < 2^-40) stop("Augmented loss line search failed")
        }
        b <- next.b
        v <- next.v
        old <- new
    }
    stop("Augmented loss regression did not converge within maxit iterations")
}

check_solver_controls <- function(lambda, thresh, maxit) {
    if (!is.numeric(lambda) || !is.null(dim(lambda)) || !length(lambda) ||
        any(!is.finite(lambda) | lambda <= 0)) stop("lambda must be finite and positive")
    if (!is.numeric(thresh) || length(thresh) != 1L || !is.finite(thresh) || thresh <= 0)
        stop("thresh must be finite and positive")
    if (!is.numeric(maxit) || length(maxit) != 1L || !is.finite(maxit) ||
        maxit < 1 || maxit > .Machine$integer.max || maxit != floor(maxit))
        stop("maxit must be a positive integer")
}

fit_corrected_ridge <- function(z, y, response, w, family, trt, arms, reference,
                                match.id, training, legacy, ..., lambda = NULL,
                                nfolds = 5L, foldid = NULL, nlambda = 12L,
                                type.measure = c("deviance", "mse", "mae"),
                                thresh = 1e-8, maxit = 100L) {
    if (length(list(...))) stop("Unsupported argument for the corrected ridge fit")
    type.measure <- match.arg(type.measure)
    if (is.null(lambda) && legacy) lambda <- 1
    if (is.null(lambda)) {
        if (!is.numeric(nlambda) || length(nlambda) != 1L || !is.finite(nlambda) ||
            nlambda < 2L || nlambda != floor(nlambda)) stop("nlambda must be an integer of at least 2")
        lambda <- exp(seq(log(nrow(z)), log(.1), length.out = nlambda))
    }
    check_solver_controls(lambda, thresh, maxit)
    if (legacy && length(lambda) != 1L) stop("Specify a single positive ridge penalty")
    k <- length(arms)
    z <- as.matrix(z)
    terms <- c("(Intercept)", colnames(z)[-1L])
    if (k > 2L) {
        vertices <- simplex_vertices(k)
        rownames(vertices) <- as.character(arms)
        z <- angle_blocks(z, vertices[match(trt, arms), , drop = FALSE])
    }
    grid <- sort(unique(lambda), decreasing = TRUE)
    path <- function(i, r) {
        zt <- z[i, , drop = FALSE]
        beta <- vapply(grid, function(l)
            augmented_ridge(zt, r, w[i], l, thresh, maxit, family)$beta, numeric(ncol(z)))
        list(beta = beta, lambda = grid)
    }
    tuning <- corrected_cv(z, y, w, family, trt, arms, match.id, training, grid,
                           path, nfolds, foldid, type.measure)
    model <- augmented_ridge(z, response, w, grid[tuning$index], thresh, maxit, family)
    if (length(grid) > 1L) model <- c(model, tuning, list(grid = grid, lambda.min = model$lambda))
    if (k == 2L) {
        names(model$beta) <- terms
        return(list(model = model, coefficients = model$beta, predict = linear_predictor(model$beta)))
    }
    names(model$beta) <- as.vector(outer(terms, seq_len(k - 1L), paste, sep = "."))
    beta <- matrix(model$beta, ncol = k - 1L) %*% t(vertices)
    rownames(beta) <- terms
    list(model = model, coefficients = model$beta,
         arm.coefficients = beta, vertices = vertices, predict = angle_predictor(beta, reference))
}

linear_predictor <- function(beta) {
    force(beta)
    function(x, type = "link") as.numeric(cbind(1, x) %*% beta)
}
