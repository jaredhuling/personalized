# Keep the loss, the fitting procedure, and the type of outcome prediction
# separate. Existing link-scale helpers still supply a common offset.
resolve_augmentation <- function(fun, loss, family, correction) {
    legacy <- loss %in% legacy_augmented
    canonical <- grepl("^(logistic|poisson)_loss_", loss)
    supports <- canonical && !endsWith(loss, "_gam")
    if (identical(fun, FALSE)) {
        if (legacy || !is.null(correction)) stop("A correction requires outcome augmentation")
        fun <- NULL
    }
    if (!is.null(correction) && !supports)
        stop("A linear correction requires a logistic or Poisson lasso, angle or XGBoost fit")
    if (isTRUE(fun) || (is.null(fun) && (legacy || !is.null(correction)))) {
        if (loss == "custom") stop("Supply an augmentation function for a custom loss")
        response <- startsWith(loss, "sq_") || startsWith(loss, "owl_")
        scale <- if (supports) "arm.means" else if (response) "response" else "link"
        fun <- create.augmentation.function(if (response) "gaussian" else family, scale = scale)
    }
    if (!is.null(fun) && !is.function(fun)) stop("augment.func must be a function, TRUE or NULL")
    scale <- attr(fun, "scale")
    linear <- legacy || !is.null(correction) || identical(scale, "arm.means")
    if (linear && !supports)
        stop("This loss does not support a linear correction from arm.means")
    list(fun = fun, linear = linear, detect = supports && !linear && is.null(scale))
}

arm_correction <- function(u, p, method, family, correction) {
    if (any(!is.finite(u) | u < 0)) stop("Expected finite nonnegative arm means")
    if (family == "binomial" && any(u > 1))
        stop("Supply fitted probabilities between 0 and 1 for each treatment")
    if (correction == "pilot") {
        if (family == "binomial") return(logistic_pilot(u, p, method))
        return(poisson_pilot(u, p, method))
    }
    if (is.null(p)) stop("The zero correction requires assignment probabilities")
    h0 <- if (family == "binomial") 0.5 else 1
    if (ncol(u) == 2L) return((1 - p) * u[, 2L] + p * u[, 1L] - h0)
    if (!is.matrix(p)) stop("The zero correction requires all treatment probabilities")
    # Minimize the trace in the centered simplex coordinates at zero.
    # Scale reciprocal probabilities before summing to prevent overflow.
    smallest <- p[, 1L]
    for (j in 2:ncol(p)) smallest <- pmin(smallest, p[, j])
    w <- smallest / p
    rowSums(w * u) / rowSums(w) - h0
}

# During penalty selection, estimate the outcome regression using only
# each training fold. The validation loss uses the original responses.
correction_training <- function(x, y, trt, match.id, p, method, family, correction, fun) {
    function(train) {
        f <- subset_nuisance(fun, train)
        a <- trt[train]
        z <- x[train, , drop = FALSE]
        prob <- if (is.matrix(p)) p[train, , drop = FALSE] else p[train]
        spec <- attr(f, "nuisance")
        if (is.null(spec)) {
            u <- augmentation_values(f, z, y[train], a, if (method == "a_learning") prob,
                                     match.id[train], by.arm = TRUE)
        } else {
            model <- nuisance_training(spec, z, a, y[train], match.id[train])
            u <- nuisance_scale(model, model$training, "response")
        }
        y[train] - arm_correction(u, prob, method, family, correction)
    }
}

# Score validation observations with the original canonical loss. The
# conditional target agrees with that of a fixed linear correction under
# correct assignment probabilities.
corrected_cv <- function(z, y, w, family, trt, arms, match.id, training, grid, path,
                         nfolds, foldid, type.measure) {
    index <- 1L
    if (length(grid) > 1L) {
        id <- cv_folds(nrow(z), nfolds = min(nfolds, nrow(z)), match.id = match.id, foldid = foldid)
        pred <- matrix(NA_real_, nrow(z), length(grid))
        fold.lambda <- matrix(NA_real_, max(id), length(grid))
        for (i in seq_len(max(id))) {
            train <- which(id != i)
            if (!all(arms %in% trt[train])) stop("A tuning fold is missing a treatment")
            fit <- path(train, training(train))
            pred[id == i, ] <- z[id == i, , drop = FALSE] %*% fit$beta
            fold.lambda[i, ] <- fit$lambda
        }
        if (type.measure == "deviance") {
            err <- canonical_loss(pred, y, family)
        } else {
            mu <- if (family == "binomial") stats::plogis(pred) else exp(pred)
            err <- if (type.measure == "mse") (mu - y)^2 else abs(mu - y)
        }
        cvm <- colSums(w * err) / sum(w)
        if (!any(is.finite(cvm))) stop("No finite validation loss")
        index <- which.min(cvm)
        return(list(index = index, cvm = cvm, foldid = id, fold.lambda = fold.lambda,
                    fit.preval = pred, type.measure = type.measure))
    }
    list(index = index)
}
