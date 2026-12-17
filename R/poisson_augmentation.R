# A fixed linear correction to exp(v) - y*v. Columns of u are in treatment
# order. The correction is unchanged if the reporting reference is reversed.
poisson_correction <- function(u, p, method, correction) {
    if (correction == "zero") return((1 - p) * u[, 2L] + p * u[, 1L] - 1)
    # At the unrestricted pilot both residual means equal c. Let l be the
    # smaller fitted mean, d the absolute difference. The weighted geometric
    # mean of l and l+d is 1, so 0 < l <= 1. Solve on this bounded interval
    # to avoid exponentiating large scores under poor overlap.
    d <- u[, 2L] - u[, 1L]
    a <- if (method == "weighting") 0.5 else ifelse(d >= 0, 1 - p, p)
    lo <- numeric(nrow(u))
    hi <- rep(1, nrow(u))
    for (i in seq_len(55L)) {
        mid <- (lo + hi) / 2
        below <- a * log(mid) + (1 - a) * log(mid + abs(d)) < 0
        lo[below] <- mid[below]
        hi[!below] <- mid[!below]
    }
    pmin(u[, 1L], u[, 2L]) - (lo + hi) / 2
}

# Y - c may be negative. A positive ridge penalty on every coefficient
# makes the objective coercive even when an empirical contrast separates.
poisson_ridge <- function(z, response, w, lambda, thresh, maxit) {
    b <- numeric(ncol(z))
    value <- function(v, beta) sum(w * (exp(v) - response * v)) + lambda * sum(beta^2) / 2
    v <- numeric(nrow(z))
    old <- value(v, b)
    for (i in 0:maxit) {
        mu <- exp(v)
        gradient <- drop(crossprod(z, w * (mu - response))) + lambda * b
        error <- max(abs(gradient)) / nrow(z)
        if (!is.finite(error) || !is.finite(old)) stop("Non-finite augmented Poisson objective or gradient")
        if (error <= thresh)
            return(list(beta = b, lambda = lambda, iterations = i, gradient = error, objective = old))
        if (i == maxit) break
        h <- z * sqrt(w * mu)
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
        if (!is.finite(descent) || descent <= 0) stop("Invalid augmented Poisson Newton step")
        size <- 1
        repeat {
            next.b <- b - size * step
            next.v <- drop(z %*% next.b)
            new <- value(next.v, next.b)
            if (is.finite(new) && new <= old - 1e-4 * size * descent +
                1e-14 * (1 + abs(old))) break
            size <- size / 2
            if (size < 2^-40) stop("Augmented Poisson line search failed")
        }
        b <- next.b
        v <- next.v
        old <- new
    }
    stop("Augmented Poisson regression did not converge within maxit iterations")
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

fit_poisson_augmented <- function(z, y, w, u, p, method, ..., correction = c("pilot", "zero"),
                                  lambda = 1, thresh = 1e-8, maxit = 100L) {
    if (length(list(...))) stop("Use correction, lambda, thresh or maxit for poisson_loss_augmented")
    correction <- match.arg(correction)
    check_solver_controls(lambda, thresh, maxit)
    if (length(lambda) != 1L) stop("Specify a single positive ridge penalty for poisson_loss_augmented")
    adjustment <- poisson_correction(u, p, method, correction)
    model <- poisson_ridge(as.matrix(z), y - adjustment, w, lambda, thresh, maxit)
    model$correction <- correction
    beta <- stats::setNames(model$beta, c("(Intercept)", colnames(z)[-1L]))
    model$beta <- beta
    list(model = model, coefficients = beta, linear.correction = adjustment,
         predict = linear_predictor(beta))
}

linear_predictor <- function(beta) {
    force(beta)
    function(x, type = "link") as.numeric(cbind(1, x) %*% beta)
}
