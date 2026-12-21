# The factors multiply both parts of the elastic net. The optional size
# adjustment applies only to the norm used for group selection.
group_penalties <- function(design, alpha, penalty.factor, scale.groups) {
    if (is.null(penalty.factor) && !scale.groups && alpha == 1) return(NULL)
    groups <- design$groups
    if (is.null(groups)) groups <- make.unique(design$vars)
    labels <- unique(groups)
    m <- length(labels)
    f <- penalty.factor
    if (is.null(f)) f <- rep(1, m)
    if (!is.numeric(f) || !is.null(dim(f)) || length(f) != m ||
        any(!is.finite(f) | f < 0) || !any(f > 0))
        stop("Supply one finite nonnegative penalty.factor per group and at least one positive factor")
    if (!is.null(names(f))) {
        if (anyDuplicated(names(f)) || !setequal(names(f), labels))
            stop("Names of penalty.factor must match the group labels")
        f <- f[labels]
    }
    size <- if (scale.groups) sqrt(tabulate(match(groups, labels))) else 1
    l1 <- alpha * unname(f) * size
    if (any(!is.finite(l1) | (l1 == 0 & f > 0))) stop("Invalid group penalty scale")
    list(l1 = l1, l2 = (1 - alpha) * unname(f), factor = stats::setNames(f, labels))
}

# Conditional on the treatment main effects and any unpenalized groups,
# the first lambda excludes all remaining groups.
group_lambda_max <- function(norms, penalties) {
    if (is.null(penalties)) return(max(norms))
    keep <- penalties$l1 > 0
    upper <- max(norms[keep] / penalties$l1[keep])
    if (!is.finite(upper)) stop("Non-finite maximum group penalty")
    upper
}

# A centered basis with sample covariance I gives a penalty on the fitted
# contribution of a term. Keep one small transformation per term so the
# returned coefficients multiply the original columns, also in validation.
standardize_groups <- function(x, groups) {
    p <- ncol(x)
    center <- colMeans(x)
    z <- sweep(x, 2L, center)
    id <- if (is.null(groups)) seq_len(p) else match(groups, unique(groups))
    index <- split(seq_len(p), id)
    single <- lengths(index) == 1L
    cols <- unlist(index[single], use.names = FALSE)
    scale <- rep(1, p)
    if (length(cols)) {
        scale[cols] <- sqrt(colSums(z[, cols, drop = FALSE]^2) / (nrow(x) - 1L))
        if (any(scale == 0)) stop("A constant column has zero rank after centering")
        z[, cols] <- sweep(z[, cols, drop = FALSE], 2L, scale[cols], "/")
    }
    index <- index[!single]
    transform <- vector("list", length(index))
    for (j in seq_along(index)) {
        cols <- index[[j]]
        if (length(cols) >= nrow(x)) stop("Too few observations for full column rank after centering")
        basis <- svd(z[, cols, drop = FALSE], nu = 0L)
        if (min(basis$d) <= sqrt(.Machine$double.eps) * max(basis$d))
            stop("Group ", names(index)[j], " does not have full column rank after centering. ",
                 "Reduce the basis or use standardize = TRUE.")
        transform[[j]] <- sweep(basis$v, 2L, basis$d / sqrt(nrow(x) - 1L), "/")
        z[, cols] <- z[, cols, drop = FALSE] %*% transform[[j]]
    }
    list(x = z, center = center, scale = scale, index = index, transform = transform)
}

restore_groups <- function(beta, basis) {
    b <- matrix(beta, nrow = 1L + length(basis$center))
    b[-1L, ] <- b[-1L, , drop = FALSE] / basis$scale
    for (j in seq_along(basis$index)) {
        rows <- basis$index[[j]] + 1L
        b[rows, ] <- basis$transform[[j]] %*% b[rows, , drop = FALSE]
    }
    b[1L, ] <- b[1L, ] - colSums(basis$center * b[-1L, , drop = FALSE])
    matrix(b, nrow(beta), ncol(beta))
}
