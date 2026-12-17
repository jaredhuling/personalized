# Columns are ordered by simplex coordinate, then covariate. Project out
# the unpenalized treatment main effects in the weighted inner product.
angle_problem <- function(x, y, v, w) {
    sw <- sqrt(w / sum(w))
    main <- v * sw
    qr.main <- qr(main)
    if (qr.main$rank < ncol(v)) stop("Treatment main effects are not identifiable")
    z <- do.call(cbind, lapply(seq_len(ncol(v)), function(j) x * main[, j]))
    design <- qr.resid(qr.main, z)
    response <- qr.resid(qr.main, y * sw)
    intercept <- qr.coef(qr.main, y * sw)
    adjust <- qr.coef(qr.main, z)
    p <- ncol(x)
    # Small problems benefit from reusing the Gram matrix along the path.
    if (ncol(z) <= min(nrow(z), 512L)) {
        gram <- crossprod(design)
        times <- function(b) drop(gram %*% b)
    } else {
        times <- function(b) drop(crossprod(design, design %*% b))
    }
    score <- drop(crossprod(design, response))
    norms <- function(b) sqrt(rowSums(matrix(b, p)^2))
    list(times = times, score = score, norms = norms, max = max(norms(score)),
         curvature = max(colSums(design^2)), intercept = intercept, adjust = adjust)
}

# Accelerated proximal gradient with backtracking. Check the subgradient
# conditions separately for active and inactive groups.
angle_solve <- function(problem, b, lambda, thresh, maxit) {
    L <- problem$curvature
    if (problem$max - lambda <= thresh)
        return(list(beta = numeric(length(b)), iterations = 0L, kkt = max(0, problem$max - lambda)))
    momentum <- 1
    u <- b
    for (i in seq_len(maxit)) {
        gradient <- problem$times(u) - problem$score
        repeat {
            a <- u - gradient / L
            norms <- problem$norms(a)
            next.b <- a * pmax(0, 1 - lambda / (L * pmax(norms, .Machine$double.xmin)))
            step <- next.b - u
            change <- problem$times(step)
            if (sum(step * change) <= L * sum(step^2) * (1 + 1e-12)) break
            L <- L * 2
            if (!is.finite(L)) stop("Invalid group lasso curvature")
        }
        g <- gradient + change
        norms <- problem$norms(next.b)
        active <- norms > 0
        # The gradient norm must be at most lambda for excluded covariates.
        residual <- pmax(0, problem$norms(g) - lambda)
        if (any(active)) {
            subgrad <- next.b / ifelse(active, norms, 1)
            residual[active] <- problem$norms(g + lambda * subgrad)[active]
        }
        error <- max(residual)
        if (!is.finite(error)) stop("Non-finite group lasso optimality residual")
        if (error <= thresh)
            return(list(beta = next.b, iterations = i, kkt = error))
        if (sum((u - next.b) * (next.b - b)) > 0) momentum <- 1
        next.momentum <- (1 + sqrt(1 + 4 * momentum^2)) / 2
        u <- next.b + (momentum - 1) / next.momentum * (next.b - b)
        b <- next.b
        momentum <- next.momentum
    }
    stop("Group lasso did not converge within maxit iterations at lambda = ", signif(lambda, 5))
}

angle_path <- function(x, y, v, w, grid, relative, thresh, maxit, standardize = FALSE) {
    # Use one scale per original predictor, shared across simplex directions.
    if (standardize) {
        center <- colMeans(x)
        x <- sweep(x, 2L, center)
        scale <- sqrt(colSums(x^2) / (nrow(x) - 1L))
        scale[scale == 0] <- 1
        x <- sweep(x, 2L, scale, "/")
    }
    problem <- angle_problem(x, y, v, w)
    lambda <- if (relative) grid * problem$max else grid
    b <- numeric(length(problem$score))
    path <- matrix(0, (ncol(x) + 1L) * ncol(v), length(grid))
    iterations <- integer(length(grid))
    kkt <- numeric(length(grid))
    for (i in seq_along(grid)) {
        fit <- angle_solve(problem, b, lambda[i], thresh, maxit)
        b <- fit$beta
        main <- problem$intercept - drop(problem$adjust %*% b)
        slopes <- matrix(b, nrow = ncol(x))
        if (standardize) {
            slopes <- slopes / scale
            main <- main - colSums(center * slopes)
        }
        path[, i] <- as.vector(rbind(main, slopes))
        iterations[i] <- fit$iterations
        kkt[i] <- fit$kkt
    }
    list(beta = path, lambda = lambda, iterations = iterations, kkt = kkt)
}

angle_predictor <- function(beta, reference) {
    force(beta)
    force(reference)
    function(x, type = "link") {
        score <- as.matrix(cbind(1, x) %*% beta)
        score[, -reference, drop = FALSE] - score[, reference]
    }
}

# The fold-specific maximum depends on training responses only. Predictions
# for the validation fold include a common mean estimated on the training set.
angle_cv <- function(x, y, trt, v, w, match.id, augment.func, foldid, grid, relative,
                     thresh, maxit, standardize) {
    predictions <- matrix(NA_real_, length(y), length(grid))
    fold.lambda <- matrix(NA_real_, max(foldid), length(grid))
    for (i in seq_len(max(foldid))) {
        test <- which(foldid == i)
        train <- which(foldid != i)
        if (length(unique(trt[train])) != ncol(v) + 1L)
            stop("An angle training fold is missing a treatment")
        z <- x[train, , drop = FALSE]
        newx <- x[test, , drop = FALSE]
        outcome <- y[train]
        mean.test <- 0
        if (!is.null(augment.func)) {
            if (!"newx" %in% names(formals(augment.func)))
                stop("For group lasso tuning, augment.func must accept newx. ",
                     "Use create.augmentation.function() or supply a single lambda.")
            fun <- subset_nuisance(augment.func, train)
            if (!is.null(attr(fun, "nuisance"))) {
                g <- fit.nuisance(fun, z, trt[train], y[train], match.id[train])
                outcome <- outcome - rowMeans(predict(g))
                mean.test <- rowMeans(predict(g, newx))
            } else {
                outcome <- outcome - augmentation_values(fun, z, y[train], trt[train], NULL, match.id[train])
                mean.test <- augmentation_values(fun, z, y[train], trt[train], NULL,
                                                 match.id[train], newx = newx)
            }
        }
        fit <- angle_path(z, outcome, v[train, , drop = FALSE], w[train], grid,
                          relative, thresh, maxit, standardize)
        design <- angle_design(newx, v[test, , drop = FALSE])
        predictions[test, ] <- mean.test + design %*% fit$beta
        fold.lambda[i, ] <- fit$lambda
    }
    error <- colSums(w * (y - predictions)^2) / sum(w)
    if (any(!is.finite(error))) stop("Non-finite error in group lasso cross-validation")
    list(foldid = foldid, fold.lambda = fold.lambda, fit.preval = predictions, cvm = error)
}

fit_group_angle <- function(x, y, trt, arms, reference, wts, match.id, common, augment.func, ...,
                            lambda = NULL, nlambda = 30L, lambda.min.ratio = 0.01,
                            nfolds = min(10L, nrow(x)), foldid = NULL, standardize = FALSE,
                            thresh = 1e-7, maxit = 5000L) {
    if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize))
        stop("standardize must be TRUE or FALSE")
    if (length(list(...))) stop("Unsupported argument for sq_loss_group_angle")
    relative <- is.null(lambda)
    if (relative) {
        if (!is.numeric(nlambda) || length(nlambda) != 1L || !is.finite(nlambda) ||
            nlambda < 2 || nlambda != floor(nlambda)) stop("nlambda must be an integer of at least 2")
        if (!is.numeric(lambda.min.ratio) || length(lambda.min.ratio) != 1L ||
            !is.finite(lambda.min.ratio) || lambda.min.ratio <= 0 || lambda.min.ratio >= 1)
            stop("lambda.min.ratio must be between zero and one")
        lambda <- exp(seq(0, log(lambda.min.ratio), length.out = nlambda))
    }
    check_solver_controls(lambda, thresh, maxit)
    grid <- sort(unique(lambda), decreasing = TRUE)
    x <- as.matrix(x)
    vertices <- simplex_vertices(length(arms))
    rownames(vertices) <- as.character(arms)
    v <- vertices[match(trt, arms), , drop = FALSE]
    model <- list()
    index <- 1L
    if (length(grid) > 1L) {
        folds <- cv_folds(nrow(x), match.id, nfolds, foldid)
        model <- angle_cv(x, y, trt, v, wts, match.id, augment.func, folds, grid,
                          relative, thresh, maxit, standardize)
        index <- which.min(model$cvm)
    }
    if (!is.null(common)) y <- y - common
    model$standardize <- standardize
    path <- angle_path(x, y, v, wts, grid, relative, thresh, maxit, standardize)
    model <- c(model, path)
    model$lambda.min <- path$lambda[index]
    if (relative) model$fractions <- grid
    vars <- colnames(x)
    if (is.null(vars)) vars <- paste0("V", seq_len(ncol(x)))
    coefs <- matrix(path$beta[, index], ncol = ncol(v),
                    dimnames = list(c("(Intercept)", vars), NULL))
    beta <- coefs %*% t(vertices)
    rownames(model$beta) <- as.vector(outer(rownames(coefs), seq_len(ncol(v)), paste, sep = "."))
    list(model = model, coefficients = model$beta[, index], arm.coefficients = beta,
         vertices = vertices, predict = angle_predictor(beta, reference))
}
