# The corrected logistic and Poisson responses can fall outside the
# likelihood support. Use a proximal update for the lasso and retain a
# positive quadratic penalty even on the treatment main effects.
canonical_loss <- function(eta, y, family) {
    if (family == "binomial")
        pmax.int(eta, 0) + log1p(exp(-abs(eta))) - y * eta
    else exp(eta) - y * eta
}

corrected_step <- function(x, y, w, family, beta, l1, l2, L, thresh, maxit,
                           blocks = NULL, offset = NULL) {
    inverse <- if (family == "binomial") stats::plogis else exp
    value <- function(v, b) sum(w * canonical_loss(v, y, family)) + sum(l2 * b^2) / 2
    grad <- function(v, b) drop(crossprod(x, w * (inverse(v) - y))) + l2 * b
    u <- beta
    momentum <- 1
    reuse <- FALSE
    for (i in seq_len(maxit)) {
        if (reuse) {
            # A restart leaves the iterate at the last accepted point.
            old <- new
            g <- error
        } else {
            v <- drop(x %*% u)
            if (!is.null(offset)) v <- v + offset
            old <- value(v, u)
            if (!is.finite(old)) {
                u <- beta
                momentum <- 1
                next
            }
            g <- grad(v, u)
        }
        if (any(!is.finite(g))) stop("Non-finite gradient in the corrected lasso")
        repeat {
            tmp <- u - g / L
            b <- if (is.null(blocks)) sign(tmp) * pmax.int(abs(tmp) - l1 / L, 0)
                 else block_shrink(tmp, blocks, l1 / L)
            step <- b - u
            new.v <- drop(x %*% b)
            if (!is.null(offset)) new.v <- new.v + offset
            new <- value(new.v, b)
            upper <- old + sum(step * g) + L * sum(step^2) / 2
            if (is.finite(new) && new <= upper + 1e-14 * (1 + abs(old))) break
            L <- L * 2
            if (!is.finite(L)) stop("Corrected lasso line search failed")
        }
        error <- grad(new.v, b)
        # At zero the residual is the excess absolute gradient over l1.
        kkt <- if (is.null(blocks)) max(0, abs(error + sign(b) * l1) - (b == 0) * l1)
               else block_kkt(b, error, blocks, l1)
        if (is.finite(kkt) && kkt <= thresh) {
            norms <- if (is.null(blocks)) abs(b) else block_norms(b, blocks)
            return(list(beta = b, kkt = kkt, iterations = i, L = L,
                        objective = new + sum(l1 * norms)))
        }
        if (sum((u - b) * (b - beta)) > 0) momentum <- 1
        t <- (1 + sqrt(1 + 4 * momentum^2)) / 2
        reuse <- momentum == 1
        u <- if (reuse) b else b + ((momentum - 1) / t) * (b - beta)
        beta <- b
        momentum <- t
        L <- max(0.8 * L, .Machine$double.eps)
    }
    if (!is.null(blocks)) stop("Group lasso did not converge within maxit iterations")
    stop("Corrected lasso did not converge within maxit iterations")
}

corrected_path <- function(x, y, w, family, grid, relative, alpha, ridge, factor,
                           standardize, thresh, maxit) {
    total <- sum(w)
    if (total <= 0) stop("Training weights must have a positive sum")
    wt <- w / total
    scale <- rep(1, ncol(x))
    penalized <- factor > 0
    if (standardize) {
        sd <- sqrt(pmax(0, drop(crossprod(x^2, wt)) - drop(crossprod(x, wt))^2))
        keep <- penalized & sd > sqrt(.Machine$double.eps)
        scale[keep] <- sd[keep]
        x <- sweep(x, 2L, scale, "/")
    }
    # A single zero slope penalty leaves an ordinary corrected ridge fit.
    # The Newton solver assesses the gradient per row, not per unit weight.
    if (!relative && length(grid) == 1L && grid == 0) {
        tol <- min(1e-8, thresh * total / nrow(x))
        fit <- augmented_ridge(x, y, w, ridge, tol, maxit, family)
        return(list(beta = matrix(fit$beta / scale, ncol = 1L), lambda = grid,
                    kkt = fit$gradient * nrow(x) / total, iterations = fit$iterations,
                    objective = fit$objective / total, scale = scale))
    }
    beta <- numeric(ncol(x))
    if (relative) {
        # Find the largest penalty needed to exclude all penalized slopes.
        z <- x[, !penalized, drop = FALSE]
        init <- augmented_ridge(z, y, w, ridge, thresh / 10, maxit, family)
        beta[!penalized] <- init$beta
        v <- drop(z %*% init$beta)
        mu <- if (family == "binomial") stats::plogis(v) else exp(v)
        g <- drop(crossprod(x, wt * (mu - y)))
        grid <- grid * max(abs(g[penalized]) / (factor[penalized] * alpha))
    }
    path <- matrix(0, ncol(x), length(grid))
    kkt <- iterations <- objective <- numeric(length(grid))
    L <- 1
    for (i in seq_along(grid)) {
        l1 <- grid[i] * alpha * factor
        l2 <- ridge / total + grid[i] * (1 - alpha) * factor
        fit <- corrected_step(x, y, wt, family, beta, l1, l2, L, thresh, maxit)
        beta <- fit$beta
        path[, i] <- beta / scale
        kkt[i] <- fit$kkt
        iterations[i] <- fit$iterations
        objective[i] <- fit$objective
        L <- fit$L
    }
    list(beta = path, lambda = grid, kkt = kkt, iterations = iterations, objective = objective,
         scale = scale)
}

fit_corrected_lasso <- function(z, y, response, w, family, trt, arms, reference, match.id,
                                training, ..., lambda = NULL, alpha = 1, ridge = 1,
                                nlambda = 30L, lambda.min.ratio = .01, nfolds = 5L,
                                foldid = NULL, standardize = TRUE, penalty.factor = NULL,
                                type.measure = c("deviance", "mse", "mae"),
                                thresh = 1e-7, maxit = 5000L) {
    if (length(list(...))) stop("Unsupported argument for the linearly corrected lasso")
    type.measure <- match.arg(type.measure)
    check_solver_controls(ridge, thresh, maxit)
    if (length(ridge) != 1L) stop("Supply one positive ridge parameter")
    if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha < 0 || alpha > 1)
        stop("alpha must be between zero and one")
    if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize))
        stop("standardize must be TRUE or FALSE")
    if (is.null(lambda) && alpha == 0) lambda <- 0
    relative <- is.null(lambda)
    if (relative) {
        if (!is.numeric(nlambda) || length(nlambda) != 1L || !is.finite(nlambda) ||
            nlambda < 2L || nlambda != floor(nlambda)) stop("nlambda must be an integer of at least 2")
        if (!is.numeric(lambda.min.ratio) || length(lambda.min.ratio) != 1L ||
            !is.finite(lambda.min.ratio) || lambda.min.ratio <= 0 || lambda.min.ratio >= 1)
            stop("lambda.min.ratio must be between zero and one")
        lambda <- exp(seq(0, log(lambda.min.ratio), length.out = nlambda))
    }
    if (!is.numeric(lambda) || !length(lambda) || !is.null(dim(lambda)) ||
        any(!is.finite(lambda) | lambda < 0)) stop("lambda must be finite and nonnegative")
    grid <- sort(unique(lambda), decreasing = TRUE)
    z <- as.matrix(z)
    blocks <- length(arms) - 1L
    main <- seq(1L, ncol(z), by = ncol(z) / blocks)
    if (is.null(penalty.factor)) penalty.factor <- rep(1, ncol(z))
    if (!is.numeric(penalty.factor) || length(penalty.factor) != ncol(z) ||
        any(!is.finite(penalty.factor) | penalty.factor < 0))
        stop("Supply a finite nonnegative penalty factor for each design column")
    penalty.factor[main] <- 0
    if (relative && !any(penalty.factor > 0)) stop("No penalized slopes to tune")
    path <- function(i, r) corrected_path(z[i, , drop = FALSE], r, w[i], family, grid, relative,
                                          alpha, ridge, penalty.factor, standardize, thresh, maxit)
    model <- list(alpha = alpha, ridge = ridge, penalty.factor = penalty.factor)
    cv <- corrected_cv(z, y, w, family, trt, arms, match.id, training, grid, path,
                       nfolds, foldid, type.measure)
    index <- cv$index
    model <- c(model, cv)
    fit <- path(seq_len(nrow(z)), response)
    rownames(fit$beta) <- colnames(z)
    model <- structure(c(model, fit), class = "corrected_lasso")
    model$lambda.min <- fit$lambda[index]
    if (relative) model$fractions <- grid
    beta <- fit$beta[, index]
    if (blocks == 1L) {
        names(beta)[1L] <- "(Intercept)"
        return(list(model = model, coefficients = beta, predict = linear_predictor(beta)))
    }
    free <- matrix(beta, ncol = blocks)
    contrasts <- free + rowSums(free)
    colnames(contrasts) <- paste0(arms[-reference], "-vs-", arms[reference])
    rownames(contrasts) <- c("(Intercept)", sub("[.][0-9]+$", "", colnames(z)[2:nrow(contrasts)]))
    list(model = model, coefficients = beta, contrast.coefficients = contrasts,
         predict = contrast_predictor(contrasts))
}

contrast_predictor <- function(beta) {
    force(beta)
    function(x, type = "link") as.matrix(cbind(1, x) %*% beta)
}
