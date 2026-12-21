#' @useDynLib personalized, .registration = TRUE
NULL

# Each column of the coefficient matrix is one simplex coordinate.
# Read its rows directly from the coefficient vector during iteration.
group_norms <- function(b, p, q) sqrt(.rowSums(b^2, p, q))

# Keep only the matrix needed for subsequent products along the path.
angle_product <- function(z, gram) {
    force(z)
    if (gram) function(b) drop(z %*% b)
    else function(b) drop(crossprod(z, z %*% b))
}

# Project out the unpenalized treatment main effects in batches of columns.
angle_problem <- function(x, y, v, w, center = NULL, free = NULL) {
    sw <- sqrt(w / sum(w))
    main <- v * sw
    p <- ncol(x)
    q <- ncol(v)
    outcome <- stats::.lm.fit(main, y * sw)
    if (outcome$rank < q) stop("Treatment main effects are not identifiable")
    if (!is.double(x)) storage.mode(x) <- "double"
    projected <- .Call(C_angle_project, x, main, center, outcome$tol)
    names(projected) <- c("design", "adjust", "curvature", "scale")
    design <- projected$design
    score <- drop(crossprod(design, outcome$residuals))
    initial <- NULL
    if (length(free)) {
        fit <- stats::.lm.fit(design[, free, drop = FALSE], outcome$residuals)
        if (fit$rank < length(free))
            stop("Unpenalized groups are not identifiable in the training sample")
        initial <- numeric(p * q)
        initial[free] <- fit$coefficients
    }
    # Small problems benefit from reusing the Gram matrix along the path.
    gram <- ncol(design) <= min(nrow(design), 512L)
    z <- if (gram) crossprod(design) else design
    list(z = z, gram = gram, times = angle_product(z, gram), score = score,
         p = p, q = q, max = max(group_norms(score, p, q)),
         initial = initial, curvature = projected$curvature, intercept = outcome$coefficients,
         adjust = projected$adjust, scale = projected$scale)
}

# Accelerated proximal gradient with backtracking. Check the subgradient
# conditions separately for active and inactive groups.
angle_solve <- function(problem, b, lambda, thresh, maxit) {
    if (!is.null(problem$penalties) && problem$max == 0 && is.null(problem$initial))
        return(list(beta = numeric(length(b)), iterations = 0L, kkt = 0))
    if (is.null(problem$penalties) && problem$max - lambda <= thresh)
        return(list(beta = numeric(length(b)), iterations = 0L, kkt = max(0, problem$max - lambda)))
    # Use the same matrix product as R. In particular, an explicit
    # request for internal multiplication must bypass BLAS.
    if (is.null(problem$blocks) && getOption("matprod", "internal") %in% c("default", "blas")) {
        fit <- .Call(C_angle_solve, problem$z, problem$gram, problem$p,
                     problem$score, b, problem$curvature, lambda, thresh, maxit)
    } else {
        fit <- angle_solve_r(problem, b, lambda, thresh, maxit)
    }
    if (is.null(fit))
        stop("Group lasso did not converge within maxit iterations at lambda = ", signif(lambda, 5))
    names(fit) <- c("beta", "iterations", "kkt")
    fit
}

angle_solve_r <- function(problem, b, lambda, thresh, maxit) {
    L <- problem$curvature
    momentum <- 1
    u <- b
    p <- problem$p
    q <- problem$q
    times <- problem$times
    score <- problem$score
    if (!is.null(problem$penalties)) {
        ridge <- lambda * problem$penalties$l2[problem$blocks$id]
        lambda <- lambda * problem$penalties$l1
        L <- L + max(ridge)
        if (any(ridge > 0)) times <- function(b) problem$times(b) + ridge * b
    }
    for (i in seq_len(maxit)) {
        gradient <- times(u) - score
        repeat {
            a <- u - gradient / L
            if (is.null(problem$blocks)) {
                norms <- group_norms(a, p, q)
                next.b <- a * pmax.int(0, 1 - lambda / (L * pmax.int(norms, .Machine$double.xmin)))
            } else next.b <- block_shrink(a, problem$blocks, lambda / L)
            step <- next.b - u
            change <- times(step)
            if (sum(step * change) <= L * sum(step^2) * (1 + 1e-12)) break
            L <- L * 2
            if (!is.finite(L)) stop("Invalid group lasso curvature")
        }
        g <- gradient + change
        if (is.null(problem$blocks)) {
            norms <- group_norms(next.b, p, q)
            inactive <- norms == 0
            # For zero groups the subgradient contribution below vanishes.
            # Their violation is the excess gradient norm over lambda.
            norms[inactive] <- Inf
            residual <- group_norms(g + lambda * (next.b / norms), p, q)
            residual[inactive] <- residual[inactive] - lambda
            error <- max(0, residual)
        } else error <- block_kkt(next.b, g, problem$blocks, lambda)
        if (!is.finite(error)) stop("Non-finite group lasso optimality residual")
        if (error <= thresh)
            return(list(beta = next.b, iterations = i, kkt = error))
        if (sum((u - next.b) * (next.b - b)) > 0) momentum <- 1
        next.momentum <- (1 + sqrt(1 + 4 * momentum^2)) / 2
        u <- next.b + (momentum - 1) / next.momentum * (next.b - b)
        b <- next.b
        momentum <- next.momentum
    }
    NULL
}

angle_path <- function(x, y, v, w, grid, relative, thresh, maxit, standardize = FALSE,
                       groups = NULL, penalties = NULL) {
    # Use one scale per original predictor, shared across simplex directions.
    center <- if (standardize) colMeans(x)
    blocks <- if (anyDuplicated(groups) || !is.null(penalties))
        angle_groups(groups, ncol(x), ncol(v))
    free <- if (relative && !is.null(penalties))
        which(rep(penalties$l1[blocks$id] == 0, ncol(v)))
    problem <- angle_problem(x, y, v, w, center, free)
    problem$blocks <- blocks
    problem$penalties <- penalties
    b <- numeric(length(problem$score))
    if (!is.null(blocks) && (relative || is.null(penalties))) {
        gradient <- -problem$score
        if (length(free)) {
            b <- problem$initial
            gradient <- gradient + problem$times(b)
        }
        problem$max <- group_lambda_max(block_norms(gradient, blocks), penalties)
    }
    lambda <- if (relative) grid * problem$max else grid
    path <- matrix(0, (ncol(x) + 1L) * ncol(v), length(grid))
    iterations <- integer(length(grid))
    kkt <- numeric(length(grid))
    for (i in seq_along(grid)) {
        if (relative && i == 1L && !is.null(penalties)) {
            error <- block_kkt(b, gradient, blocks, lambda[i] * penalties$l1)
            if (error > thresh) stop("Initial group fit failed the optimality check")
            fit <- list(beta = b, iterations = 0L, kkt = error)
        } else fit <- angle_solve(problem, b, lambda[i], thresh, maxit)
        b <- fit$beta
        main <- problem$intercept - drop(problem$adjust %*% b)
        slopes <- matrix(b, nrow = ncol(x))
        if (standardize) {
            slopes <- slopes / problem$scale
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

# Refit the basis and the outcome model on each training split. Linear
# corrections enter only the training loss. Offsets enter both predictors.
angle_cv <- function(x, y, trt, v, w, match.id, augment.func, foldid, grid,
                     family, training, score.formula, group, path) {
    predictions <- matrix(NA_real_, length(y), length(grid))
    fold.lambda <- matrix(NA_real_, max(foldid), length(grid))
    for (i in seq_len(max(foldid))) {
        test <- which(foldid == i)
        train <- which(foldid != i)
        if (length(unique(trt[train][w[train] > 0])) != ncol(v) + 1L)
            stop("An angle training fold is missing a treatment with positive weight")
        z <- x[train, , drop = FALSE]
        newx <- x[test, , drop = FALSE]
        outcome <- y[train]
        offset <- NULL
        mean.test <- 0
        if (!is.null(training)) {
            outcome <- training(train)
        } else if (!is.null(augment.func)) {
            if (!"newx" %in% names(formals(augment.func)))
                stop("For group lasso tuning, augment.func must accept newx. ",
                     "Use create.augmentation.function() or supply a single lambda.")
            fun <- subset_nuisance(augment.func, train)
            if (!is.null(attr(fun, "nuisance"))) {
                g <- fit.nuisance(fun, z, trt[train], y[train], match.id[train])
                type <- if (family == "gaussian") "response" else "link"
                offset <- rowMeans(predict(g, type = type))
                mean.test <- rowMeans(predict(g, newx, type = type))
            } else {
                offset <- augmentation_values(fun, z, y[train], trt[train], NULL, match.id[train])
                mean.test <- augmentation_values(fun, z, y[train], trt[train], NULL,
                                                 match.id[train], newx = newx)
            }
        }
        design <- score_design(z, score.formula, group)
        if (!is.null(design$terms))
            newx <- score_matrix(newx, design$terms, design$vars)$x
        fit <- path(design, outcome, v[train, , drop = FALSE], w[train], offset)
        predictions[test, ] <- mean.test + angle_design(newx, v[test, , drop = FALSE]) %*% fit$beta
        fold.lambda[i, ] <- fit$lambda
    }
    loss <- if (family == "gaussian") (y - predictions)^2 else canonical_loss(predictions, y, family)
    error <- colSums(w * loss) / sum(w)
    if (any(!is.finite(error))) stop("Non-finite error in group lasso cross-validation")
    list(foldid = foldid, fold.lambda = fold.lambda, fit.preval = predictions, cvm = error)
}

fit_group_angle <- function(x, y, trt, arms, reference, wts, match.id, common, augment.func,
                            family, response, training, ..., lambda = NULL, nlambda = 30L,
                            lambda.min.ratio = 0.01, nfolds = min(10L, nrow(x)), foldid = NULL,
                            standardize = FALSE, thresh = 1e-7, maxit = 5000L, ridge = 1,
                            score.formula = NULL, group = NULL, alpha = 1,
                            penalty.factor = NULL, scale.groups = FALSE) {
    grouped.scale <- identical(standardize, "group")
    if (!grouped.scale && (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize)))
        stop("standardize must be TRUE, FALSE or 'group'")
    if (!is.logical(scale.groups) || length(scale.groups) != 1L || is.na(scale.groups))
        stop("scale.groups must be TRUE or FALSE")
    if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha > 1)
        stop("For group angle fits, alpha must be positive and at most 1")
    if (length(list(...))) stop("Unsupported argument for the group angle fit")
    relative <- is.null(lambda)
    if (relative) {
        if (!is.numeric(nlambda) || length(nlambda) != 1L || !is.finite(nlambda) ||
            nlambda < 2 || nlambda != floor(nlambda)) stop("nlambda must be an integer of at least 2")
        if (!is.numeric(lambda.min.ratio) || length(lambda.min.ratio) != 1L ||
            !is.finite(lambda.min.ratio) || lambda.min.ratio <= 0 || lambda.min.ratio >= 1)
            stop("lambda.min.ratio must be between zero and one")
        lambda <- exp(seq(0, log(lambda.min.ratio), length.out = nlambda))
    }
    if (family != "gaussian") {
        if (length(ridge) != 1L || !is.numeric(ridge) || !is.finite(ridge) || ridge <= 0)
            stop("Supply one positive ridge parameter")
        if (!is.numeric(lambda) || !is.null(dim(lambda)) || !length(lambda) ||
            any(!is.finite(lambda) | lambda < 0)) stop("lambda must be finite and nonnegative")
        check_solver_controls(ridge, thresh, maxit)
    } else {
        if (!missing(ridge)) stop("ridge is available for logistic and Poisson group penalties")
        check_solver_controls(lambda, thresh, maxit)
    }
    grid <- sort(unique(lambda), decreasing = TRUE)
    x <- as.matrix(x)
    vertices <- simplex_vertices(length(arms))
    rownames(vertices) <- as.character(arms)
    v <- vertices[match(trt, arms), , drop = FALSE]
    path <- function(design, y, v, w, offset) {
        penalties <- group_penalties(design, alpha, penalty.factor, scale.groups)
        raw <- design$x
        if (grouped.scale) {
            basis <- standardize_groups(raw, design$groups)
            raw <- basis$x
        }
        fit <- if (family == "gaussian") {
            if (!is.null(offset)) y <- y - offset
            angle_path(raw, y, v, w, grid, relative, thresh, maxit, isTRUE(standardize),
                       design$groups, penalties)
        } else {
            canonical_angle_path(raw, y, v, w, grid, relative, thresh, maxit,
                                 isTRUE(standardize), design$groups, family, offset, ridge, penalties)
        }
        if (grouped.scale) fit$beta <- restore_groups(fit$beta, basis)
        if (!is.null(penalties)) {
            fit$alpha <- alpha
            fit$penalty.factor <- penalties$factor
            fit$scale.groups <- scale.groups
        }
        fit
    }
    model <- list()
    index <- 1L
    if (length(grid) > 1L) {
        folds <- cv_folds(nrow(x), match.id, nfolds, foldid)
        model <- angle_cv(x, y, trt, v, wts, match.id, augment.func, folds, grid,
                          family, training, score.formula, group, path)
        index <- which.min(model$cvm)
    }
    design <- score_design(x, score.formula, group)
    model$groups <- design$groups
    model$terms <- design$terms
    model$standardize <- standardize
    fit <- path(design, response, v, wts, common)
    model <- c(model, fit)
    model$lambda.min <- fit$lambda[index]
    if (relative) model$fractions <- grid
    vars <- colnames(design$x)
    if (is.null(vars)) vars <- paste0("V", seq_len(ncol(x)))
    coefs <- matrix(fit$beta[, index], ncol = ncol(v),
                    dimnames = list(c("(Intercept)", vars), NULL))
    beta <- coefs %*% t(vertices)
    rownames(model$beta) <- as.vector(outer(rownames(coefs), seq_len(ncol(v)), paste, sep = "."))
    predict <- angle_predictor(beta, reference)
    if (!is.null(design$terms)) predict <- score_predictor(predict, design$terms, design$vars)
    list(model = model, coefficients = model$beta[, index], arm.coefficients = beta,
         vertices = vertices, predict = predict)
}
