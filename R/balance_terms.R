# Evaluate the original columns, including the training knots and centers.
# No coefficients or observed treatment multipliers enter this design.
balance_score_basis <- function(fit, x) {
    model <- score_catalogue$model[match(fit$loss, score_catalogue$id)]
    if (identical(model, "gam")) {
        if (!"basis" %in% names(formals(fit$predict)))
            stop("Refit the additive model to recover its basis")
        blocks <- fit$predict(x, basis = TRUE)
        if (!length(blocks)) stop("The additive score has no covariate terms")
        vars <- fit$var.names[as.integer(names(blocks))]
        sizes <- vapply(blocks, ncol, integer(1))
        z <- do.call(cbind, unname(blocks))
        groups <- rep(vars, sizes)
        colnames(z) <- make.unique(paste0(groups, ".", sequence(sizes)))
        return(list(x = z, groups = groups))
    }
    if (!model %in% c("linear", "angle", "multivariate"))
        stop("Use score = TRUE with a linear, angle-based or additive model")
    group <- NULL
    if (endsWith(fit$loss, "_group_angle")) {
        if (!is.null(fit$model$terms))
            return(score_matrix(as.matrix(x), fit$model$terms, fit$var.names))
        group <- fit$model$groups
    }
    if (is.null(group)) group <- fit$var.names
    list(x = x, groups = group)
}

# If U spans the centered term, the largest absolute mean difference
# over combinations with unit sample variance is sqrt(n-1) ||U' delta||.
balance_terms <- function(x, spread, group, trt, arms, w, b) {
    pair <- utils::combn(seq_along(arms), 2L)
    k <- length(arms)
    delta <- cbind(balance_mass(trt, arms, rep(1, nrow(x)), b),
                   balance_mass(trt, arms, w, b))
    sizes <- function(z) {
        between <- z[, pair[1L, ], drop = FALSE] - z[, pair[2L, ], drop = FALSE]
        sqrt((nrow(x) - 1) * colSums(cbind(z, between)^2))
    }
    terms <- unique(group)
    indices <- split(seq_along(group), factor(group, levels = terms))
    results <- lapply(indices, function(j) {
        j <- j[is.finite(spread[j]) & spread[j] > 0]
        if (!length(j)) return(list(rank = 0L, before = NA_real_, after = NA_real_))
        z <- scale(as.matrix(x[, j, drop = FALSE]), scale = spread[j])
        if (length(j) == 1L) {
            u <- z / sqrt(nrow(x) - 1)
        } else {
            decomp <- svd(z, nv = 0L)
            keep <- decomp$d > max(dim(z)) * .Machine$double.eps * decomp$d[1L]
            u <- decomp$u[, keep, drop = FALSE]
        }
        projection <- crossprod(u, delta)
        list(rank = ncol(u), before = sizes(projection[, seq_len(k), drop = FALSE]),
             after = sizes(projection[, -seq_len(k), drop = FALSE]))
    })
    comparisons <- function(index) {
        do.call(rbind, lapply(seq_along(terms), function(i) {
            s <- results[[i]]
            data.frame(term = terms[i], rank = s$rank, distance = s$before[index],
                       weighted.distance = s$after[index], stringsAsFactors = FALSE)
        }))
    }
    list(by.treatment = data.frame(treatment = rep(arms, length(terms)),
                                   comparisons(seq_len(k))),
         pairwise = data.frame(first = rep(arms[pair[1L, ]], length(terms)),
                               second = rep(arms[pair[2L, ]], length(terms)),
                               comparisons(k + seq_len(ncol(pair)))))
}
