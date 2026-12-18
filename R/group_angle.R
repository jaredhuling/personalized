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
angle_problem <- function(x, y, v, w, center = NULL) {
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
    # Small problems benefit from reusing the Gram matrix along the path.
    gram <- ncol(design) <= min(nrow(design), 512L)
    z <- if (gram) crossprod(design) else design
    list(z = z, gram = gram, times = angle_product(z, gram), score = score,
         p = p, q = q, max = max(group_norms(score, p, q)),
         curvature = projected$curvature, intercept = outcome$coefficients,
         adjust = projected$adjust, scale = projected$scale)
}

# Accelerated proximal gradient with backtracking. Check the subgradient
# conditions separately for active and inactive groups.
angle_solve <- function(problem, b, lambda, thresh, maxit) {
    if (problem$max - lambda <= thresh)
        return(list(beta = numeric(length(b)), iterations = 0L, kkt = max(0, problem$max - lambda)))
    # Use the same matrix product as R. In particular, an explicit
    # request for internal multiplication must bypass BLAS.
    if (getOption("matprod", "internal") %in% c("default", "blas")) {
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
    for (i in seq_len(maxit)) {
        gradient <- times(u) - score
        repeat {
            a <- u - gradient / L
            norms <- group_norms(a, p, q)
            next.b <- a * pmax.int(0, 1 - lambda / (L * pmax.int(norms, .Machine$double.xmin)))
            step <- next.b - u
            change <- times(step)
            if (sum(step * change) <= L * sum(step^2) * (1 + 1e-12)) break
            L <- L * 2
            if (!is.finite(L)) stop("Invalid group lasso curvature")
        }
        g <- gradient + change
        norms <- group_norms(next.b, p, q)
        inactive <- norms == 0
        # For zero groups the subgradient contribution below vanishes.
        # Their violation is the excess gradient norm over lambda.
        norms[inactive] <- Inf
        residual <- group_norms(g + lambda * (next.b / norms), p, q)
        residual[inactive] <- residual[inactive] - lambda
        error <- max(0, residual)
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

angle_path <- function(x, y, v, w, grid, relative, thresh, maxit, standardize = FALSE) {
    # Use one scale per original predictor, shared across simplex directions.
    center <- if (standardize) colMeans(x)
    problem <- angle_problem(x, y, v, w, center)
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
        predictions[test, ] <- mean.test + angle_design(newx, v[test, , drop = FALSE]) %*% fit$beta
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
