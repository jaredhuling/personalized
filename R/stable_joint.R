# Standardize on the full sample before excluding patients with zero target mass.
stable_columns <- function(x, formula, tol, b) {
    if (is.null(formula))
        return(list(z = matrix(numeric(), nrow(x), 0L), tol = numeric()))
    z <- score_design(x, formula, NULL)$x
    limits <- balance_limits(tol, z)
    spread <- apply(z, 2L, stats::sd)
    if (any(!is.finite(spread))) stop("Nonfinite covariate scale")
    keep <- spread > 0
    z <- z[, keep, drop = FALSE]
    z <- scale(z, center = as.vector(crossprod(b / sum(b), z)), scale = spread[keep])
    list(z = z, tol = limits[keep])
}

# A single survey calibration fixes the group totals and couples the means.
# The share p_a proportional to 1/n_a gives each squared ratio deviation
# a coefficient proportional to q_i/n_a, where q_i sums to one in arm a.
stable_joint <- function(x, a, b, spec) {
    target <- stable_columns(x, spec$target, spec$target.tol, b)
    between <- stable_columns(x, spec$balance, spec$balance.tol, b)
    keep <- b > 0
    a <- a[keep]
    size <- tabulate(a)
    k <- length(size)
    b <- b / mean(b)
    q <- b[keep] / as.numeric(rowsum(b[keep], a))[a]
    p <- (1 / size) / sum(1 / size)
    sw <- sum(size) * p[a] * q

    # Two target bounds of size d imply a between-group bound of 2d.
    j <- match(colnames(between$z), colnames(target$z))
    use <- is.na(j) | between$tol < 2 * target$tol[j]
    z <- target$z[keep, , drop = FALSE]
    v <- between$z[keep, , drop = FALSE]
    # K - 1 indicators and the survey total fix the K treatment totals.
    # Equalities relative to one group suffice for exact balance. For
    # positive bounds every pair of groups can determine the range.
    groups <- seq_len(k)
    indicator <- outer(a, groups, "==") * 1
    columns <- list(indicator[, -1L, drop = FALSE])
    limits <- numeric(k - 1L)
    if (ncol(z)) {
        columns <- c(columns, lapply(groups, function(i) z * (indicator[, i] / p[i])))
        limits <- c(limits, rep(target$tol, k))
    }
    add_pairs <- function(select, pairs) {
        values <- v[, select, drop = FALSE] / p[a]
        lapply(pairs, function(pair) values * (indicator[, pair[2L]] - indicator[, pair[1L]]))
    }
    exact <- use & between$tol == 0
    if (any(exact)) {
        columns <- c(columns, add_pairs(exact, lapply(groups[-1L], function(i) c(1L, i))))
        limits <- c(limits, numeric((k - 1L) * sum(exact)))
    }
    approx <- use & !exact
    if (any(approx)) {
        pairs <- utils::combn(groups, 2L, simplify = FALSE)
        columns <- c(columns, add_pairs(approx, pairs))
        limits <- c(limits, rep(between$tol[approx], length(pairs)))
    }
    design <- do.call(cbind, columns)
    goal <- c(p[-1L], numeric(ncol(design) - k + 1L))
    if (all(abs(drop(crossprod(sw / sum(sw), design)) - goal) <= limits + 1e-13))
        return(unname(b))

    ratio <- stable_joint_fit(design, goal, limits, sw)
    mass <- q * ratio
    totals <- as.numeric(rowsum(mass, a))
    if (any(abs(totals - 1) > 1e-5)) stop("Invalid total weight in a treatment group")
    mass <- mass / totals[a]
    # Check all original bounds after normalization, including redundant ones.
    if (ncol(z) && any(abs(t(rowsum(z * mass, a))) > target$tol + 1e-5))
        stop("Treatment mean outside target.tol")
    if (ncol(v)) {
        means <- rowsum(v * mass, a)
        gap <- apply(means, 2L, max) - apply(means, 2L, min)
        if (any(gap > between$tol + 1e-5)) stop("Treatment difference outside balance.tol")
    }
    b[keep] <- b[keep] * ratio / totals[a]
    unname(b)
}

stable_joint_fit <- function(design, goal, limits, sw) {
    if (!requireNamespace("optweight", quietly = TRUE) || !requireNamespace("osqp", quietly = TRUE))
        stop("Install optweight and osqp for stable balancing")
    lo <- apply(design, 2L, min)
    span <- apply(design, 2L, max) - lo
    if (any(lo - goal > limits + 1e-10 | goal - lo - span > limits + 1e-10))
        stop("Infeasible balance constraints for patients with positive target weight")
    use <- span > 0
    z <- scale(design[, use, drop = FALSE], center = lo[use], scale = span[use])
    colnames(z) <- paste0("X", seq_len(ncol(z)))
    fit <- balance_moment_fit(z, sw, unname((goal - lo)[use] / span[use]),
                              unname(limits[use] / span[use]), TRUE,
                              eps_prim_inf = 1e-8, eps_dual_inf = 1e-8,
                              adaptive_rho_tolerance = 2, max_iter = 1000000L)
    if (!isTRUE(tolower(fit$info$status) == "solved"))
        stop("Joint stable weighting failed (OSQP status: ", fit$info$status, ").")
    check_balance_weights(fit$w, length(sw), "Estimated weight ratios")
}
