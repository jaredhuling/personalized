# The two helpers remain ordinary functions. The specification allows
# fit.subgroup() to retain the full fit without changing their return values.
nuisance_function <- function(spec) {
    force(spec)
    fun <- if (spec$role == "propensity") {
        function(x, trt, match.id = NULL, newx = NULL) {
            p <- nuisance_values(spec, x, trt, NULL, match.id, newx)
            if (ncol(p) == 2L) p[, 2L] else p
        }
    } else {
        function(x, y, trt, pi.x = NULL, match.id = NULL, newx = NULL) {
            u <- nuisance_values(spec, x, trt, y, match.id, newx)
            combine_arms(u, spec$scale, pi.x)
        }
    }
    if (spec$role == "outcome") {
        attr(fun, "family") <- spec$family
        attr(fun, "scale") <- spec$scale
    }
    attr(fun, "nuisance") <- spec
    fun
}

nuisance_spec <- function(role, crossfit, nfolds, foldid, args, learner,
                          family = NULL, scale = "response", probabilities = NULL,
                          learner.args = list()) {
    if (!is.logical(crossfit) || length(crossfit) != 1L || is.na(crossfit))
        stop("crossfit must be TRUE or FALSE")
    if (!is.null(learner) && !is.function(learner) &&
        !(is.character(learner) && length(learner) == 1L && learner %in% c("glmnet", "gam", "xgboost")))
        stop("learner must be a function or one of 'glmnet', 'gam' and 'xgboost'")
    if (!is.null(probabilities)) {
        if (!is.null(learner) || length(args) || !is.null(foldid))
            stop("Known probabilities do not require a learner or folds")
        crossfit <- FALSE
    }
    if (is.character(learner) && learner == "glmnet") learner <- NULL
    if (!is.null(learner) && length(args)) stop("cv.glmnet.args requires the default learner")
    if (length(args)) validate_nuisance_args(args)
    if (is.character(learner)) {
        if (identical(family, "cox")) stop("Cox outcomes require glmnet or a custom learner")
        args <- nuisance_controls(learner, learner.args)
    } else if (length(learner.args)) stop("learner.args requires learner = 'gam' or 'xgboost'")
    if (!crossfit && !is.null(foldid)) stop("foldid.crossfit requires crossfit = TRUE")
    list(role = role, family = family, scale = scale, crossfit = crossfit,
         nfolds = nfolds, foldid = foldid, args = args, learner = learner,
         probabilities = probabilities)
}

# Keep the order of the treatment levels independent of the choice of reference.
combine_arms <- function(u, scale, pi.x = NULL) {
    if (scale == "arm.means") return(u)
    if (is.null(pi.x)) return(rowMeans(u))
    if (ncol(u) != 2L) stop("Propensity centering requires binary treatment")
    p <- check_probabilities(pi.x, seq_len(nrow(u)), colnames(u))
    if (is.matrix(p)) p <- p[, 2L]
    (1 - p) * u[, 1L] + p * u[, 2L]
}

nuisance_design <- function(x, a, arms) {
    d <- outer(as.character(a), as.character(arms[-1L]), "==") * 1
    do.call(cbind, c(list(x, d), lapply(seq_len(ncol(d)), function(j) x * d[, j])))
}

nuisance_x <- function(x, object = NULL) {
    if (is.data.frame(x)) x <- as.matrix(x)
    if (length(dim(x)) != 2L || !nrow(x) || !ncol(x) ||
        (!is.numeric(x) && !inherits(x, "dMatrix")) || any(!is.finite(x)))
        stop("Use a nonempty matrix of finite numeric predictors")
    if (!is.null(object) && (ncol(x) != object$nvars ||
        (!is.null(object$predictor.names) && !is.null(colnames(x)) &&
         !identical(colnames(x), object$predictor.names))))
        stop("Supply the training predictors in their original order")
    x
}

nuisance_partition <- function(id, n, match.id, minimum, label) {
    if (!is.atomic(id) || length(id) != n || !is.null(dim(id)) || anyNA(id) ||
        length(unique(id)) < minimum)
        stop(label, " must have one label per observation and at least ", minimum, " folds")
    if (!is.null(match.id) &&
        any(vapply(split(id, match.id, drop = TRUE), function(z) length(unique(z)) > 1L, logical(1))))
        stop(label, " must keep each match.id in a single fold")
    as.integer(factor(id))
}

nuisance_template <- function(spec, x, trt, y, match.id) {
    n <- nrow(x)
    arms <- treatment_levels(trt)
    if (length(trt) != n || length(arms) < 2L) stop("Supply one treatment per row and at least two treatments")
    if (!is.null(match.id) && (length(match.id) != n || anyNA(match.id) || !is.null(dim(match.id))))
        stop("Supply one nonmissing match.id per observation")
    family <- spec$family
    if (spec$role == "propensity") {
        family <- if (length(arms) == 2L) "binomial" else "multinomial"
    } else {
        if (is.null(y) || NROW(y) != n || anyNA(y) ||
            (family == "cox" && !inherits(y, "Surv")) ||
            (family != "cox" && (NCOL(y) != 1L || inherits(y, "Surv"))))
            stop("Supply one complete outcome per observation for the specified family")
        binary <- family == "binomial" && is.factor(y) && nlevels(y) == 2L
        if (!binary && ((!is.numeric(y) && !is.logical(y)) || any(!is.finite(y))))
            stop("Expected finite numeric outcomes")
        if (family == "binomial" && !binary && !all(y %in% 0:1))
            stop("Binomial regression requires a binary outcome")
        if (family == "poisson" && any(y < 0)) stop("Poisson regression requires nonnegative outcomes")
    }
    structure(list(role = spec$role, family = family, scale = spec$scale, trts = arms,
                   nvars = ncol(x), predictor.names = colnames(x), crossfit = spec$crossfit,
                   foldid = NULL, training = NULL, model = NULL),
              class = "nuisance_fitted")
}

known_probabilities <- function(p, arms) {
    if (!is.numeric(p) || !is.null(dim(p))) stop("Supply a probability vector")
    if (length(arms) == 2L && length(p) == 1L) {
        p <- c(1 - p, p)
    } else {
        if (length(p) != length(arms) || !setequal(names(p), as.character(arms)))
            stop("Name probabilities by treatment level")
        p <- p[as.character(arms)]
    }
    check_probabilities(matrix(p, 1L), 1L, arms)
}

# Only rows in 'train' are passed to the learner and its tuning procedure.
nuisance_model <- function(object, spec, x, trt, y, match.id, train) {
    if (!all(object$trts %in% trt[train])) stop("Training fold is missing a treatment level")
    if (!is.null(spec$probabilities))
        return(known_probabilities(spec$probabilities, object$trts))
    z <- x[train, , drop = FALSE]
    a <- trt[train]
    id <- if (is.null(match.id)) spec$groups[train] else match.id[train]
    outcome <- object$role == "outcome"
    if (outcome) {
        response <- if (inherits(y, "Surv")) y[train] else drop(y)[train]
        if (is.factor(response)) response <- as.integer(response) - 1L
    }
    if (is.character(spec$learner)) {
        group <- match(a, object$trts)
        if (!is.null(spec$args$foldid)) {
            if (length(spec$args$foldid) != nrow(x)) stop("XGBoost foldid must cover the input sample")
            spec$args$foldid <- spec$args$foldid[train]
        }
        return(fit_nuisance_models(spec, object$family, z, group, if (outcome) response,
                                   id, object$trts))
    }
    if (is.function(spec$learner)) {
        inputs <- list(x = z, trt = a)
        if (outcome) inputs$y <- response
        if ("match.id" %in% names(formals(spec$learner))) inputs$match.id <- id
        predictor <- do.call(spec$learner, inputs)
        if (!is.function(predictor)) stop("learner must return a prediction function of newx")
        return(predictor)
    }
    if (outcome) {
        z <- nuisance_design(z, a, object$trts)
    } else {
        if (ncol(z) == 1L) z <- cbind(z, 1)
        response <- factor(a, levels = object$trts)
    }
    # Weighting requires calibrated probabilities. The deviance is a proper
    # criterion for them, whereas the AUC depends only on their ranks.
    args <- nuisance_args(spec$args, "deviance")
    if (!is.null(args$foldid)) {
        if (length(args$foldid) != nrow(x)) stop("Nuisance foldid must cover the input sample")
        args$foldid <- nuisance_partition(args$foldid[train], length(train), id, 3L, "Nuisance foldid")
        args$nfolds <- max(args$foldid)
    } else if (!is.null(id)) args <- cv_args(args, length(train), id)
    args <- cox_args(args, object$family)
    fit <- do.call(cv.glmnet, c(list(x = z, y = response, family = object$family), args))
    # do.call() records literal training matrices in the call.
    fit$call <- NULL
    fit
}

# Each counterfactual design has the same covariates and at most one
# nonzero treatment indicator and interaction block. Keep their order in
# the glmnet linear predictor, including the intercept except for Cox fits.
outcome_predictions <- function(object, x, arms) {
    p <- ncol(x)
    k <- length(arms)
    cox <- object$family == "cox"
    q <- p + !cox
    beta <- as.numeric(coef(object$model, s = "lambda.min"))
    main <- beta[q + seq_len(k - 1L)]
    interactions <- matrix(beta[-seq_len(q + k - 1L)], nrow = p)
    # The first treatment has no treatment-specific terms. A sparse
    # coefficient matrix uses the same multiplication as predict.glmnet.
    B <- rbind(matrix(beta[seq_len(q)], q, k), c(0, main), cbind(0, interactions))
    design <- if (cox) cbind(x, 1, x) else cbind(1, x, 1, x)
    u <- as.matrix(design %*% methods::as(B, "dgCMatrix"))
    dimnames(u) <- list(NULL, arms)
    if (object$scale == "link") return(u)
    switch(object$family, gaussian = u, binomial = 1 / (1 + exp(-u)), poisson = exp(u))
}

nuisance_predict <- function(object, x) {
    arms <- as.character(object$trts)
    n <- nrow(x)
    model <- object$model
    prop <- object$role == "propensity"
    if (is.null(model)) stop("No fitted nuisance model available for new observations")
    if (inherits(model, "nuisance_models")) {
        u <- predict_nuisance_models(model, x, arms, prop, object$scale)
    } else if (is.function(model)) {
        u <- model(x)
    } else if (is.matrix(model)) {
        u <- model[rep(1L, n), , drop = FALSE]
    } else if (prop) {
        if (ncol(x) == 1L) x <- cbind(x, 1)
        p <- predict(model, newx = x, s = "lambda.min", type = "response")
        if (length(arms) == 2L) {
            u <- as.numeric(p)
        } else {
            u <- matrix(p[, arms, 1L, drop = FALSE], nrow = n, dimnames = list(NULL, arms))
        }
    } else if (is.matrix(x) && !is.object(x) && identical(class(model), "cv.glmnet") &&
               inherits(model$glmnet.fit, c("elnet", "lognet", "fishnet", "coxnet"))) {
        u <- outcome_predictions(object, x, arms)
    } else {
        u <- matrix(NA_real_, n, length(arms), dimnames = list(NULL, arms))
        for (j in seq_along(arms)) {
            z <- nuisance_design(x, rep(arms[j], n), arms)
            u[, j] <- as.numeric(predict(model, newx = z, s = "lambda.min",
                                         type = if (object$scale == "link") "link" else "response"))
        }
    }
    if (prop && length(arms) == 2L && is.numeric(u) && is.null(dim(u)) && length(u) == n) {
        u <- cbind(1 - u, u)
        colnames(u) <- arms
    }
    if (!is.matrix(u) || !is.numeric(u) || nrow(u) != n || ncol(u) != length(arms) ||
        !setequal(colnames(u), arms) || any(!is.finite(u)))
        stop("Expected a finite numeric prediction matrix with one row per patient and columns named by treatment")
    u <- u[, arms, drop = FALSE]
    rownames(u) <- NULL
    if (prop) return(check_probabilities(u, seq_len(n), arms))
    if (object$scale != "link") {
        if (object$family == "binomial" && any(u < 0 | u > 1)) stop("Invalid binary outcome probabilities")
        if (object$family == "poisson" && any(u < 0)) stop("Negative predicted counts")
    }
    u
}

# The final model is fitted separately, after all out-of-fold predictions.
# Validation can omit this fit when only training predictions are needed.
nuisance_training <- function(spec, x, trt, y, match.id) {
    object <- nuisance_template(spec, x, trt, y, match.id)
    n <- nrow(x)
    if (!spec$crossfit) {
        object$model <- nuisance_model(object, spec, x, trt, y, match.id, seq_len(n))
        object$training <- nuisance_predict(object, x)
        if (inherits(object$model, "nuisance_models") && !is.null(object$model$tuning))
            object$tuning <- list(full = object$model$tuning)
        return(object)
    }
    if (is.null(match.id)) match.id <- spec$groups
    folds <- nuisance_folds(n, TRUE, spec$nfolds, match.id, spec$foldid)
    object$foldid <- integer(n)
    object$training <- matrix(NA_real_, n, length(object$trts),
                              dimnames = list(NULL, as.character(object$trts)))
    for (j in seq_along(folds)) {
        test <- folds[[j]]
        object$foldid[test] <- j
        train <- setdiff(seq_len(n), test)
        object$model <- nuisance_model(object, spec, x, trt, y, match.id, train)
        object$training[test, ] <- nuisance_predict(object, x[test, , drop = FALSE])
        if (inherits(object$model, "nuisance_models") && !is.null(object$model$tuning))
            object$tuning$folds[[j]] <- object$model$tuning
    }
    object$model <- NULL
    object
}

complete_nuisance <- function(object, fun, x, trt, y, match.id) {
    if (!is.null(object) && is.null(object$model)) {
        object$model <- nuisance_model(object, attr(fun, "nuisance"), x, trt, y,
                                       match.id, seq_len(nrow(x)))
        if (inherits(object$model, "nuisance_models") && !is.null(object$model$tuning))
            object$tuning$full <- object$model$tuning
    }
    object
}

nuisance_values <- function(spec, x, trt, y, match.id, newx) {
    x <- nuisance_x(x)
    if (is.null(newx)) return(nuisance_training(spec, x, trt, y, match.id)$training)
    object <- nuisance_template(spec, x, trt, y, match.id)
    newx <- nuisance_x(newx, object)
    object$model <- nuisance_model(object, spec, x, trt, y, match.id, seq_len(nrow(x)))
    nuisance_predict(object, newx)
}

#' Fitted propensity scores and treatment-specific outcome models
#'
#' @description Estimates assignment probabilities or treatment-specific outcomes.
#' Training predictions and predictions for new observations use separate fits
#' when cross-fitting is enabled.
#'
#' @param learner A function created by \code{\link{create.propensity.function}}
#' or \code{\link{create.augmentation.function}}.
#' @param x Matrix of pretreatment covariates. For \code{print()}, a fitted
#' nuisance model.
#' @param trt Treatment received. The order of the observed factor levels
#' determines the column order. Other treatment values are sorted.
#' @param y Outcome vector or right-censored \code{Surv} response for an
#' outcome model. For binary factors we code the second level
#' as 1. Propensity score models use only \code{x} and \code{trt}.
#' @param match.id Optional identifier for each matched set. Members of each
#' set remain together during cross-fitting and during tuning of penalized
#' regression and XGBoost models.
#' @param object A fitted nuisance model.
#' @param newx Matrix of new covariates in training order. Omit to obtain
#' the predictions used for estimation on the training sample.
#' @param type By default return probabilities or conditional means on the
#' response scale. Use \code{"link"} for the outcome linear predictors.
#' Cox models return log relative hazards and support only \code{"link"}.
#' @param ... Unused.
#'
#' @details A nuisance model estimates a quantity used in fitting or evaluating
#' the treatment rule. For example, a logistic outcome regression estimates
#' the event probability under each treatment. We can average the corresponding
#' log odds to construct an offset, or use the probabilities separately when
#' evaluating a fixed rule in an independent randomized sample.
#'
#' With cross-fitting, we fit and tune the nuisance model excluding each
#' fold in turn. We retain the predictions for the omitted observations.
#' A separate fit to all training observations supplies predictions for
#' \code{newx}. Passing the original covariates as \code{newx} therefore
#' generally gives different predictions from omitting \code{newx}.
#' With \code{crossfit = FALSE}, both use the same fit.
#'
#' @section Built-in models:
#' By default, both functions use \code{\link[glmnet]{cv.glmnet}}.
#' The outcome regression includes treatment, the covariates and their
#' interactions with treatment. With \code{learner = "gam"} or
#' \code{learner = "xgboost"}, we fit a separate regression within each
#' treatment group. The outcome family determines the conditional mean
#' model, with identity, logit and log links for Gaussian, binomial and
#' Poisson outcomes, respectively. Cox outcomes require the default
#' learner or a user-specified model.
#'
#' Propensity models estimate the probability of the second treatment
#' for two treatments. For three or more treatments we fit a multinomial
#' model with one probability per treatment. The first treatment is the
#' reference for \code{\link[mgcv]{multinom}}.
#'
#' For \code{"gam"}, \code{\link[mgcv]{gam}} estimates smoothing parameters
#' by restricted maximum likelihood. The controls in \code{learner.args}
#' are the cubic regression spline basis dimension \code{k} (default 5,
#' minimum 3) and \code{select} (default \code{TRUE}) for an additional
#' penalty on the null space of each smooth. Within each training sample,
#' a covariate with fewer than \code{k} distinct values enters linearly.
#' To include specific covariates as linear terms, supply their names or
#' column indices in \code{learner.args$linear}. For example,
#' \code{list(linear = c("age", "dose"))} specifies linear associations
#' for age and dose. Constant covariates are omitted.
#'
#' For \code{"xgboost"}, \code{\link[xgboost]{xgb.train}} fits boosted trees.
#' The controls and defaults are
#' \code{nrounds = 100}, \code{max_depth = 3}, \code{eta = 0.05},
#' \code{min_child_weight = 1}, \code{subsample = 1},
#' \code{colsample_bytree = 1}, \code{lambda = 1}, \code{alpha = 0}
#' and \code{nthread = 1}. These settings apply to the nuisance model
#' alone. The outcome family or number of treatments determines the loss.
#'
#' A single \code{nrounds} fixes the number of boosting iterations.
#' A vector of distinct positive integers specifies the candidates for
#' cross-validation, e.g., \code{list(nrounds = c(25, 50, 100), nfolds = 3)}.
#' The default is five tuning folds, limited by the number of independent
#' units. Alternatively, supply \code{foldid} in \code{learner.args} with
#' one entry per observation. Within each training sample we use only the
#' corresponding entries. Each model requires at least two tuning folds.
#' Each inner training sample must contain all classes for classification
#' and at least one positive count for Poisson regression.
#'
#' We minimize the average validation loss over observations, using squared
#' error for Gaussian outcomes and negative log likelihood for the other
#' families, omitting terms independent of the prediction. Ties favor
#' fewer iterations. We select the number of iterations separately for
#' each treatment-specific outcome regression and refit each model to
#' its training sample. The omitted cross-fitting fold has no role in
#' this selection.
#'
#' Both learners use dense matrices. If all patients receiving a treatment
#' in a training sample have the same outcome, its observed value estimates
#' the mean for that treatment. An event probability of zero or one or a
#' mean count of zero precludes a finite prediction on the link scale.
#'
#' @section User-specified models:
#' The helper functions accept a custom \code{learner}. For each training
#' sample, the package calls it with named arguments \code{x}, \code{trt},
#' \code{y} for an outcome model, and \code{match.id} if declared.
#' It must return a function of a new covariate matrix. The function returns
#' a numeric matrix with one column named for each treatment on the scale
#' requested in the helper. For a binary propensity model it can also return
#' a vector of probabilities for the second level. Any additional tuning
#' and preprocessing must use the supplied training rows only.
#'
#' @return \code{fit.nuisance()} returns a \code{nuisance_fitted} object
#' with the treatment levels \code{trts}, \code{role}, \code{family},
#' \code{scale}, cross-fitting assignments \code{foldid} (or \code{NULL}),
#' training predictions \code{training} on the specified scale and the
#' full training fit \code{model}. With XGBoost tuning, \code{tuning$full}
#' gives the model label, candidate counts, validation losses and selected
#' counts for the full training fit. With cross-fitting,
#' \code{tuning$folds[[j]]} gives the corresponding results with fold
#' \code{j} excluded. Constant outcomes require no tuning.
#' \code{predict()} returns a matrix with
#' one row per patient and one named column per treatment.
#' @references Chernozhukov et al. (2018), Section 3, for cross-fitting.
#' \doi{10.1111/ectj.12097}.
#'
#' Wood SN (2011). Fast stable restricted maximum likelihood and marginal
#' likelihood estimation of semiparametric generalized linear models.
#' \doi{10.1111/j.1467-9868.2010.00749.x}.
#'
#' Wood SN, Pya N and Saefken B (2016). Smoothing parameter and model
#' selection for general smooth models. \doi{10.1080/01621459.2016.1180986}.
#'
#' Chen T and Guestrin C (2016). XGBoost: A scalable tree boosting system.
#' \doi{10.1145/2939672.2939785}.
#' @section Worked example:
#' Cross-fitting, tuning and prediction for new patients.
#' \code{vignette("efficiency_augmentation_personalized", package = "personalized")}.
#' @seealso \code{\link{fit.subgroup}}, \code{\link{crossfit.subgroup}},
#' \code{\link{treatment.effects}} and
#' \code{\link{policy.value}}.
#' @examples
#' set.seed(104)
#' x <- matrix(rnorm(360), 120, 3)
#' a <- rep(0:1, 60)
#' y <- rbinom(120, 1, plogis(x[, 1] * a))
#' outcome <- create.augmentation.function("binomial", nfolds.crossfit = 3,
#'                 cv.glmnet.args = list(nfolds = 3))
#' model <- fit.nuisance(outcome, x, a, y)
#' head(predict(model))
#' predict(model, matrix(c(0, 1, 0), nrow = 1))
#' @export
fit.nuisance <- function(learner, x, trt, y = NULL, match.id = NULL) {
    spec <- attr(learner, "nuisance")
    if (is.null(spec)) stop("Use create.propensity.function() or create.augmentation.function()")
    x <- nuisance_x(x)
    object <- nuisance_training(spec, x, trt, y, match.id)
    complete_nuisance(object, learner, x, trt, y, match.id)
}

#' @rdname fit.nuisance
#' @export
predict.nuisance_fitted <- function(object, newx = NULL, type = NULL, ...) {
    if (is.null(type)) type <- if (object$family == "cox") "link" else "response"
    type <- match.arg(type, c("response", "link"))
    if (object$role == "propensity" && type != "response") stop("Propensities use the response scale")
    if (object$family == "cox" && type != "link") stop("Cox predictions require the link scale")
    u <- if (is.null(newx)) object$training else nuisance_predict(object, nuisance_x(newx, object))
    nuisance_scale(object, u, type)
}

nuisance_scale <- function(object, u, type) {
    if (object$role == "propensity" || (object$scale == "link") == (type == "link")) return(u)
    if (type == "response") {
        u <- switch(object$family, binomial = stats::plogis(u), poisson = exp(u), gaussian = u)
    } else {
        u <- switch(object$family, binomial = stats::qlogis(u), poisson = log(u), gaussian = u)
    }
    if (any(!is.finite(u))) stop("Non-finite outcome predictions on the requested scale")
    u
}

#' @rdname fit.nuisance
#' @export
print.nuisance_fitted <- function(x, ...) {
    cat("Fitted", x$role, "model for", nrow(x$training), "observations\n")
    cat("Treatments", as.character(x$trts), "\n")
    if (x$crossfit) cat("Cross-fitting folds", max(x$foldid), "\n")
    invisible(x)
}
