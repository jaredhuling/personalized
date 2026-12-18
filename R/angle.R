# Orthonormal Helmert basis scaled to unit-length vertices. Off-diagonal
# inner products equal -1/(K-1), independent of the reference chosen to report.
simplex_vertices <- function(k) {
    h <- stats::contr.helmert(k)
    sweep(h, 2L, sqrt(colSums(h^2)), "/") * sqrt(k / (k - 1))
}

multivariate_angle_predictor <- function(beta, vertices, reference) {
    force(beta)
    force(reference)
    k <- nrow(vertices)
    function(x, type = "link") {
        if (NCOL(x) == 1L) x <- cbind(x, 1)
        # Multiply the selected coefficient columns together. Retain the
        # original order of multiplication and simplex projection.
        f <- matrix(as.numeric(cbind(1, x) %*% beta), nrow = NROW(x), ncol = k - 1L)
        scores <- (k - 1) / k * f %*% t(vertices)
        scores[, -reference, drop = FALSE] - scores[, reference]
    }
}

fit_angle <- function(x, y, trt, arms, reference, wts, match.id, ...) {
    k <- length(arms)
    vertices <- simplex_vertices(k)
    rownames(vertices) <- as.character(arms)
    response <- k * y * vertices[match(trt, arms), , drop = FALSE]
    args <- cv_args(list(...), nrow(x), match.id)
    if (isTRUE(args$standardize.response))
        stop("Response standardization changes the simplex geometry")
    # glmnet needs at least two columns. A constant is excluded by glmnet.
    design <- function(x) if (NCOL(x) == 1L) cbind(x, 1) else x
    model <- do.call(cv.glmnet, c(list(x = design(x), y = response, weights = wts,
                                       family = "mgaussian"), args))
    coefs <- coef(model, s = "lambda.min")
    if (identical(class(model), "cv.glmnet") && inherits(model$glmnet.fit, "mrelnet")) {
        pred <- multivariate_angle_predictor(do.call(cbind, unname(coefs)), vertices, reference)
    } else pred <- function(x, type = "link") {
        f <- predict(model, newx = design(x), s = "lambda.min")
        f <- matrix(f, nrow = NROW(x), ncol = k - 1L)
        # Project to mean contrasts. w_j' f = K/(K-1) * (mu_j - mean(mu)).
        scores <- (k - 1) / k * f %*% t(vertices)
        scores[, -reference, drop = FALSE] - scores[, reference]
    }
    list(predict = pred, model = model, coefficients = coefs, vertices = vertices)
}

angle_design <- function(x, v) {
    angle_blocks(x, v, intercept = TRUE)
}

angle_blocks <- function(z, v, intercept = FALSE) {
    # Retain matrix class methods for sparse and other classed inputs.
    if (!is.matrix(z) || is.object(z) || !is.double(v)) {
        if (intercept) z <- cbind(1, z)
        return(do.call(cbind, lapply(seq_len(ncol(v)), function(j) z * v[, j])))
    }
    if (!is.double(z)) storage.mode(z) <- "double"
    design <- .Call(C_angle_design, z, v, intercept)
    rows <- rownames(z)
    cols <- colnames(z)
    if (intercept && !is.null(cols)) cols <- c("", cols)
    if (!is.null(rows) || !is.null(cols)) dimnames(design) <- list(rows, rep(cols, ncol(v)))
    design
}

# Scalar canonical loss, distinct from the multivariate least-squares fit
# above. With squared error this is the observed-arm loss in equation 6
# of Meng and Qiao. Each direction has an unpenalized treatment main effect.
fit_angle_glm <- function(x, y, trt, arms, reference, wts, family, match.id, offset = NULL, ...) {
    k <- length(arms)
    vertices <- simplex_vertices(k)
    rownames(vertices) <- as.character(arms)
    design <- angle_design(x, vertices[match(trt, arms), , drop = FALSE])
    variables <- if (is.null(colnames(x))) paste0("V", seq_len(ncol(x))) else colnames(x)
    colnames(design) <- as.vector(outer(c("main", variables), seq_len(k - 1L), paste, sep = "."))
    args <- cv_args(list(...), nrow(x), match.id)
    # Ridge is invariant to orthogonal changes of simplex basis at fixed lambda.
    # Standardizing the modified columns separately would break that property.
    if (any(c("alpha", "standardize", "penalty.factor", "intercept") %in% names(args)))
        stop("Canonical angle losses use ridge, fixed penalty factors and unscaled interactions")
    penalty <- rep(c(0, rep(1, ncol(x))), k - 1L)
    model <- do.call(cv.glmnet, c(list(x = design, y = y, weights = wts, family = family,
                                       intercept = FALSE, standardize = FALSE, alpha = 0,
                                       penalty.factor = penalty, offset = offset), args))
    cf <- coef(model, s = "lambda.min")
    beta <- matrix(as.numeric(cf)[-1L], ncol = k - 1L) %*% t(vertices)
    rownames(beta) <- c("(Intercept)", variables)
    pred <- angle_predictor(beta, reference)
    list(predict = pred, model = model, coefficients = cf, vertices = vertices,
         arm.coefficients = beta)
}
