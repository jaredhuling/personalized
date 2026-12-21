# Linear screening is specific to the two-treatment fits. Column 1 in the
# modified design is the treatment main effect.
fit_gam <- function(x, y, trt, n.trts, wts, family, match.id, trt.multiplier,
                    intercept = FALSE, ..., select.first = FALSE) {
    args <- list(...)
    names(args)[names(args) == "method.gam"] <- "method"
    if (is.factor(y)) y <- as.integer(y) - 1L
    selected <- seq_len(ncol(x))
    if (select.first) {
        cv <- args[intersect(names(args), union(names(formals(cv.glmnet)), names(formals(glmnet))))]
        cv <- cv_args(cv, nrow(x), match.id)
        cv$intercept <- intercept
        if (is.null(cv$penalty.factor)) cv$penalty.factor <- rep(1, ncol(x))
        cv$penalty.factor[1L] <- 0
        fit <- do.call(cv.glmnet, c(list(x = trt.multiplier * x, y = y, weights = wts,
                                         family = family), cv))
        selected <- union(1L, as.integer(predict(fit, type = "nonzero", s = "lambda.min")[[1L]]))
        args <- args[intersect(names(args), c(names(formals(gam)), "k"))]
    }
    fit_additive(x[, -1L, drop = FALSE], y, wts, family, as.matrix(trt.multiplier),
                 args, selected = selected[-1L] - 1L, screened = select.first)
}

fit_sq_loss_gam <- fit_logistic_loss_gam <- fit_poisson_loss_gam <- fit_gam
fit_sq_loss_lasso_gam <- fit_logistic_loss_lasso_gam <- fit_poisson_loss_lasso_gam <-
    function(...) fit_gam(..., select.first = TRUE)

# The multipliers are the signed or centered treatment indicators for two
# treatments and coordinates of the observed treatment vertex otherwise.
# Store the training column indices and centers for use with new observations.
additive_data <- function(x, multiplier, spec) {
    d <- as.data.frame(multiplier)
    names(d) <- spec$by
    for (j in seq_along(spec$columns)) {
        z <- as.numeric(x[, spec$columns[j]])
        if (spec$binary[j]) {
            z <- (z - spec$center[j]) * multiplier
            if (ncol(multiplier) == 1L) z <- drop(z)
        }
        d[[spec$variables[j]]] <- z
    }
    d
}

# Each coordinate has the same marginal basis. Project the coefficients
# onto reference contrasts once and evaluate each smooth once per prediction.
additive_components <- function(model, spec, vertices, reference) {
    q <- length(spec$by)
    contrast <- if (is.null(vertices)) matrix(1) else
        sweep(vertices[-reference, , drop = FALSE], 2L, vertices[reference, ], "-")
    beta <- coef(model)
    param <- attr(model$pterms, "term.labels")
    smooth <- vapply(model$smooth, function(sm) sm$term, character(1))
    components <- lapply(seq_along(spec$columns), function(j) {
        name <- spec$variables[j]
        sm <- model$smooth[smooth == name]
        if (length(sm)) {
            indices <- unlist(lapply(sm, function(s) s$first.para:s$last.para))
        } else {
            indices <- which(model$assign == match(name, param))
        }
        b <- matrix(beta[indices], ncol = q) %*% t(contrast)
        list(column = spec$columns[j], center = spec$center[j], beta = b,
             basis = if (!spec$binary[j]) sm[[1L]])
    })
    list(main = drop(contrast %*% beta[seq_len(q)]), components = components)
}

additive_basis <- function(part, x) {
    z <- as.numeric(x[, part$column])
    sm <- part$basis
    if (is.null(sm)) return(matrix(z - part$center, ncol = 1L))
    # A unit multiplier recovers the centered marginal smooth.
    data <- stats::setNames(list(z, rep(1, length(z))), c(sm$term, sm$by))
    mgcv::PredictMat(sm, data, n = length(z))
}

additive_predictor <- function(parts) {
    force(parts)
    function(x, type = "link", terms = FALSE, basis = FALSE) {
        if (basis) {
            blocks <- lapply(parts$components, additive_basis, x = x)
            return(stats::setNames(blocks, vapply(parts$components, function(p) p$column, integer(1))))
        }
        n <- NROW(x)
        q <- length(parts$main)
        score <- matrix(parts$main, n, q, byrow = TRUE)
        if (terms) {
            out <- array(0, c(n, NCOL(x) + 1L, q))
            out[, 1L, ] <- score
        }
        for (part in parts$components) {
            value <- additive_basis(part, x) %*% part$beta
            if (terms) out[, part$column + 1L, ] <- value else score <- score + value
        }
        if (terms) return(out)
        if (q == 1L) as.numeric(score) else score
    }
}

fit_additive <- function(x, y, wts, family, multiplier, args, selected = seq_len(ncol(x)),
                         screened = FALSE, vertices = NULL, reference = NULL) {
    multi <- !is.null(vertices)
    q <- ncol(multiplier)
    k <- args[["k"]]
    args$k <- NULL
    if (is.null(k)) k <- 10L
    if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 3L || k != floor(k))
        stop("For additive scores, k must be an integer of at least 3")
    distinct <- vapply(selected, function(j) length(unique(x[, j])), integer(1))
    columns <- selected[distinct > 1L]
    distinct <- distinct[distinct > 1L]
    binary <- distinct == 2L
    variables <- if (length(columns)) paste0("z", columns + 1L) else character()
    by <- if (multi) paste0("v", seq_len(q)) else "z1"
    center <- numeric(length(columns))
    if (any(binary)) center[binary] <- colMeans(as.matrix(x[, columns[binary], drop = FALSE]))
    spec <- list(columns = columns, binary = binary, center = center, variables = variables, by = by)
    sizes <- pmin(k, distinct[!binary])
    if (q * (1L + sum(binary) + sum(sizes - 1L)) > nrow(x))
        stop("More additive score coefficients than observations. Reduce k or the number of covariates.")

    names(args)[names(args) == "method.gam"] <- "method"
    if (identical(args$optimizer, "bfgs")) args$optimizer <- c("outer", "bfgs")
    if (screened && is.null(args$gamma)) args$gamma <- sqrt((ncol(x) + 1) / (length(sizes) + 1))
    if (multi) {
        if (any(c("paraPen", "H", "min.sp") %in% names(args)))
            stop("Multicategory GAMs use shared penalties. Omit paraPen, H and min.sp.")
        nsp <- length(sizes) * (1L + (isTRUE(args$select) || identical(args$select, "all")))
        if (identical(args$select, "all")) nsp <- nsp + sum(binary)
        if (!is.null(args$sp) && (length(args$sp) != nsp || !is.numeric(args$sp) ||
                                 any(!is.finite(args$sp))))
            stop("Expected ", nsp, " shared smoothing parameters in sp. See ?method_gam.")
        if (is.null(args$method)) args$method <- "REML"
        # The copies use the same training column. Pooling the copies before
        # basis construction would change the centering of repeated values.
        # Coordinate-specific rescaling would change a shared penalty.
        if (is.null(args$control))
            args$control <- mgcv::gam.control(newton = list(conv.tol = 1e-8))
        args$control$idLinksBases <- FALSE
        args$control$scalePenalty <- FALSE
    }

    linear <- variables[binary]
    if (identical(args[["select"]], "all")) {
        args$select <- TRUE
        if (multi && length(linear)) {
            # One identity penalty on all q slopes of a binary predictor.
            # Keep it in the same smoothing parameter map as the linked smooths.
            linear <- sprintf("s(%s, bs = 're', xt = list(sumConv = FALSE))", linear)
        } else if (length(linear)) {
            args$paraPen <- stats::setNames(lapply(linear, function(v) list(matrix(1))), linear)
        }
    }
    # ti() centers the marginal basis before multiplication by the numeric
    # by variable. Each covariate shares its penalties across all coordinates.
    smooth <- variables[!binary]
    terms <- lapply(seq_along(smooth), function(j) {
        id <- if (multi) paste0(", id = ", j) else ""
        sprintf("ti(%s, bs = 'tp', np = FALSE, k = %d, by = %s%s)", smooth[j], sizes[j], by, id)
    })
    formula <- stats::reformulate(c(by, linear, unlist(terms)), response = "y",
                                  intercept = FALSE, env = environment(fit_additive))
    data <- additive_data(x, multiplier, spec)
    data$y <- y
    fam <- switch(family, gaussian = gaussian(), binomial = binomial(), poisson = poisson())
    model <- do.call(gam, c(list(formula = formula, data = data, weights = wts,
                                 family = fam, drop.intercept = TRUE), args))
    parts <- additive_components(model, spec, vertices, reference)
    result <- list(predict = additive_predictor(parts),
                   model = model, coefficients = if (!screened) coef(model))
    if (multi) result$vertices <- vertices
    result
}
