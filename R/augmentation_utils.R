


#' Creation of augmentation functions
#'
#' @description Creates an augmentation function that optionally uses cross-fitting
#'
#' @param family One of gaussian, binomial, poisson or cox.
#' @param scale Average arm predictions on the link scale for a common canonical
#' offset. For residual learning with squared error, angle or OWL loss use
#' response-scale means. With Gaussian outcomes these coincide.
#' For \code{poisson_loss_augmented} specify \code{"arm.means"} to return
#' a matrix of fitted means with columns named for the treatments. The helper
#' uses deviance by default to tune the outcome model.
#' @param crossfit A logical value indicating whether to use cross-fitting (\code{TRUE}) or not (\code{FALSE}).
#' Cross-fitting is more computationally intensive, but helps to prevent overfitting, see Chernozhukov, et al. (2018)
#' @param nfolds.crossfit An integer specifying the number of folds to use for cross-fitting. Must be greater than 1
#' @param cv.glmnet.args A list of NAMED arguments to pass to the \code{\link[glmnet]{cv.glmnet}} function. For
#' example, \code{cv.glmnet.args = list(type.measure = "mse", nfolds = 10)}. See \code{\link[glmnet]{cv.glmnet}} and \code{\link[glmnet]{glmnet}}
#' for all possible options.
#'
#' @seealso \code{\link{fit.subgroup}}, \code{\link{create.propensity.function}},
#' \link{method_poisson_augmented} and \link{method_angle_scalar}.
#' @references Chen S, Tian L, Cai T and Yu M (2017), Section 2.3 and
#' Web Appendix B, for efficiency augmentation. \doi{10.1111/biom.12676}.
#' @details By default the returned function averages predictions equally across
#' treatments. For binary A-learning with squared, logistic or Poisson loss,
#' fit.subgroup passes the second-arm probability as \code{pi.x}, which weights
#' the second prediction by this probability and the first by its complement.
#' With \code{scale = "arm.means"} the predictions are kept separate
#' regardless of \code{pi.x}. When \code{match.id} is supplied both outer
#' and inner folds respect groups. For predictions on a separate sample,
#' call the returned function with \code{newx} as an additional argument.
#' The outcome model is then fitted to all the training observations and
#' evaluated at \code{newx}. If supplied, \code{pi.x} refers to those rows.
#' @return A function which can be passed to the \code{augment.func} argument of the \code{\link[personalized]{fit.subgroup}} function.
#' @references Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C., Newey, W., & Robins, J. (2018).
#' Double/debiased machine learning for treatment and structural parameters \doi{10.1111/ectj.12097}.
#'
#' @examples
#' library(personalized)
#'
#' set.seed(123)
#' n.obs  <- 500
#' n.vars <- 15
#' x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)
#'
#'
#' # simulate non-randomized treatment
#' xbetat   <- 0.5 + 0.5 * x[,7] - 0.5 * x[,9]
#' trt.prob <- exp(xbetat) / (1 + exp(xbetat))
#' trt01    <- rbinom(n.obs, 1, prob = trt.prob)
#'
#' trt      <- 2 * trt01 - 1
#'
#' # simulate response
#' # delta below drives treatment effect heterogeneity
#' delta <- 2 * (0.5 + x[,2] - x[,3] - x[,11] + x[,1] * x[,12] )
#' xbeta <- x[,1] + x[,11] - 2 * x[,12]^2 + x[,13] + 0.5 * x[,15] ^ 2
#' xbeta <- xbeta + delta * trt
#'
#' # continuous outcomes
#' y <- drop(xbeta) + rnorm(n.obs, sd = 2)
#'
#' aug.func <- create.augmentation.function(family = "gaussian",
#'                                          crossfit = TRUE,
#'                                          nfolds.crossfit = 10,
#'                                          cv.glmnet.args = list(type.measure = "mae",
#'                                                                nfolds = 5))
#'
#' prop.func <- create.propensity.function(crossfit = TRUE,
#'                                         nfolds.crossfit = 10,
#'                                         cv.glmnet.args = list(type.measure = "auc",
#'                                                               nfolds = 5))
#' \dontrun{
#' subgrp.model <- fit.subgroup(x = x, y = y,
#'                              trt = trt01,
#'                              propensity.func = prop.func,
#'                              augment.func = aug.func,
#'                              loss   = "sq_loss_lasso",
#'                              nfolds = 10)    # option for cv.glmnet (for ITR estimation)
#'
#' summary(subgrp.model)
#' }
#'
#' @importFrom stats model.matrix
#' @export
create.augmentation.function <- function(family, crossfit = TRUE, nfolds.crossfit = 10,
                                           cv.glmnet.args = NULL, scale = c("link", "response", "arm.means")) {
    family <- match.arg(family, c("gaussian", "binomial", "poisson", "cox"))
    scale <- match.arg(scale)
    if (family == "cox" && scale != "link") stop("Use link scale for Cox offsets")
    args <- nuisance_args(cv.glmnet.args, "deviance")
    force(crossfit)
    force(nfolds.crossfit)
    result <- function(x, y, trt, pi.x = NULL, match.id = NULL, newx = NULL) {
        arms <- treatment_levels(trt)
        # The same K-1 indicators and interaction columns are present in
        # every counterfactual design, including one-row prediction sets.
        design <- function(z, a) {
            d <- outer(a, arms[-1L], "==") * 1
            do.call(cbind, c(list(z, d), lapply(seq_len(ncol(d)), function(j) z * d[, j])))
        }
        n <- nrow(x)
        mm <- design(x, as.character(trt))
        if (!is.null(pi.x)) {
            if (length(arms) != 2L) stop("Propensity centering requires binary treatment")
            n.pred <- if (is.null(newx)) n else nrow(newx)
            prob <- check_probabilities(pi.x, seq_len(n.pred), arms)
            pi.x <- if (is.matrix(prob)) prob[, 2L] else prob
        }
        train.only <- is.null(newx)
        if (train.only) newx <- x
        if (NCOL(newx) != ncol(x)) stop("Use the same predictors in x and newx")
        by.arm <- scale == "arm.means"
        type <- if (by.arm) "response" else scale
        out <- matrix(0, nrow(newx), length(arms), dimnames = list(NULL, as.character(arms)))
        folds <- if (train.only) nuisance_folds(n, crossfit, nfolds.crossfit, match.id) else
            list(seq_len(nrow(newx)))
        for (test in folds) {
            train <- if (train.only && crossfit) setdiff(seq_len(n), test) else seq_len(n)
            if (!all(arms %in% trt[train])) stop("Training fold is missing a treatment level")
            fit <- fit_nuisance(mm, y, family, args, train, match.id)
            for (j in seq_along(arms)) {
                z <- design(newx[test, , drop = FALSE], rep(arms[j], length(test)))
                value <- predict(fit, newx = z, s = "lambda.min", type = type)
                out[test, j] <- as.numeric(value)
            }
        }
        if (by.arm) return(out)
        if (is.null(pi.x)) return(rowMeans(out))
        (1 - pi.x) * out[, 1L] + pi.x * out[, 2L]
    }
    attr(result, "family") <- family
    attr(result, "scale") <- scale
    if (!is.null(args$foldid)) attr(result, "subset.rows") <- function(index) {
        args$foldid <- args$foldid[index]
        create.augmentation.function(family, crossfit, nfolds.crossfit, args, scale)
    }
    result
}

subset_nuisance <- function(fun, index) {
    subsetter <- attr(fun, "subset.rows")
    if (is.null(subsetter)) fun else subsetter(index)
}

augmentation_values <- function(fun, x, y, trt, pi.x, match.id, newx = NULL, by.arm = FALSE) {
    args <- names(formals(fun))
    inputs <- list(x = x, y = y, trt = trt, pi.x = pi.x, match.id = match.id, newx = newx)
    if (!all(c("x", "y") %in% args) || !all(args %in% names(inputs)))
        stop("augment.func must accept x, y and optionally trt, pi.x, match.id and newx")
    value <- do.call(fun, inputs[args])
    n <- if (is.null(newx)) nrow(x) else nrow(newx)
    if (by.arm) {
        arms <- as.character(treatment_levels(trt))
        if (!is.matrix(value) || !is.numeric(value) || nrow(value) != n || ncol(value) != 2L ||
            !setequal(colnames(value), arms) || any(!is.finite(value) | value < 0))
            stop("Supply a finite nonnegative matrix of arm means with columns named by treatment")
        return(value[, arms, drop = FALSE])
    }
    value <- unname(drop(value))
    if (!is.numeric(value) || !is.null(dim(value)) || length(value) != n ||
        any(!is.finite(value))) stop("augment.func() must return one finite prediction per observation")
    value
}

#' Creation of propensity fitting function
#'
#' @description Creates a propensity function that optionally uses cross-fitting
#'
#' @param crossfit A logical value indicating whether to use cross-fitting (\code{TRUE}) or not (\code{FALSE}).
#' Cross-fitting is more computationally intensive, but helps to prevent overfitting, see Chernozhukov, et al. (2018)
#' @param nfolds.crossfit An integer specifying the number of folds to use for cross-fitting. Must be greater than 1
#' @param cv.glmnet.args A list of NAMED arguments to pass to the \code{\link[glmnet]{cv.glmnet}} function. For
#' example, \code{cv.glmnet.args = list(type.measure = "mse", nfolds = 10)}. See \code{\link[glmnet]{cv.glmnet}} and \code{\link[glmnet]{glmnet}}
#' for all possible options.
#'
#' @seealso \code{\link{fit.subgroup}}, \code{\link{treatment.weights}},
#' \link{method_weighting} and \link{method_a_learning}.
#' @return A function returning probabilities for the second binary level
#' or a named matrix for more arms. Invalid probabilities raise an error.
#' Pass the function to the \code{propensity.func} argument of \code{\link{fit.subgroup}}.
#' @references Chernozhukov, V., Chetverikov, D., Demirer, M., Duflo, E., Hansen, C., Newey, W., & Robins, J. (2018).
#' Double/debiased machine learning for treatment and structural parameters \doi{10.1111/ectj.12097}.
#'
#' @examples
#' library(personalized)
#'
#' set.seed(123)
#' n.obs  <- 500
#' n.vars <- 15
#' x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)
#'
#'
#' # simulate non-randomized treatment
#' xbetat   <- 0.5 + 0.5 * x[,7] - 0.5 * x[,9]
#' trt.prob <- exp(xbetat) / (1 + exp(xbetat))
#' trt01    <- rbinom(n.obs, 1, prob = trt.prob)
#'
#' trt      <- 2 * trt01 - 1
#'
#' # simulate response
#' # delta below drives treatment effect heterogeneity
#' delta <- 2 * (0.5 + x[,2] - x[,3] - x[,11] + x[,1] * x[,12] )
#' xbeta <- x[,1] + x[,11] - 2 * x[,12]^2 + x[,13] + 0.5 * x[,15] ^ 2
#' xbeta <- xbeta + delta * trt
#'
#' # continuous outcomes
#' y <- drop(xbeta) + rnorm(n.obs, sd = 2)
#'
#' aug.func <- create.augmentation.function(family = "gaussian",
#'                                          crossfit = TRUE,
#'                                          nfolds.crossfit = 10,
#'                                          cv.glmnet.args = list(type.measure = "mae",
#'                                                                nfolds = 5))
#'
#' prop.func <- create.propensity.function(crossfit = TRUE,
#'                                         nfolds.crossfit = 10,
#'                                         cv.glmnet.args = list(type.measure = "mae",
#'                                                               nfolds = 5))
#'
#' subgrp.model <- fit.subgroup(x = x, y = y,
#'                              trt = trt01,
#'                              propensity.func = prop.func,
#'                              augment.func = aug.func,
#'                              loss   = "sq_loss_lasso",
#'                              nfolds = 10)    # option for cv.glmnet (for ITR estimation)
#'
#' summary(subgrp.model)
#'
#' @export
create.propensity.function <- function(crossfit = TRUE, nfolds.crossfit = 10, cv.glmnet.args = NULL) {
    force(crossfit)
    force(nfolds.crossfit)
    force(cv.glmnet.args)
    result <- function(x, trt, match.id = NULL) {
        arms <- treatment_levels(trt)
        n <- nrow(x)
        k <- length(arms)
        family <- if (k == 2L) "binomial" else "multinomial"
        args <- nuisance_args(cv.glmnet.args, if (k == 2L) "auc" else "deviance")
        trt <- factor(trt, levels = arms)
        if (ncol(x) == 1L) x <- cbind(x, 1)
        out <- matrix(NA_real_, n, k, dimnames = list(NULL, as.character(arms)))
        for (test in nuisance_folds(n, crossfit, nfolds.crossfit, match.id)) {
            train <- if (crossfit) setdiff(seq_len(n), test) else test
            if (any(table(trt[train]) == 0L)) stop("Training fold is missing a treatment level")
            fit <- fit_nuisance(x, trt, family, args, train, match.id)
            p <- predict(fit, newx = x[test, , drop = FALSE], s = "lambda.1se", type = "response")
            if (k == 2L) {
                out[test, ] <- cbind(1 - p, p)
            } else out[test, ] <- p[, as.character(arms), 1L, drop = FALSE]
        }
        p <- if (k == 2L) out[, 2L] else out
        check_probabilities(p, trt, arms)
    }
    if (!is.null(cv.glmnet.args$foldid)) attr(result, "subset.rows") <- function(index) {
        cv.glmnet.args$foldid <- cv.glmnet.args$foldid[index]
        create.propensity.function(crossfit, nfolds.crossfit, cv.glmnet.args)
    }
    result
}

nuisance_args <- function(args, measure) {
    if (is.null(args)) args <- list()
    if (length(args) && (is.null(names(args)) || any(names(args) == "")))
        stop("cv.glmnet.args must be named")
    args[c("x", "y", "family", "weights", "parallel")] <- NULL
    if (!is.null(args$offset)) stop("Nuisance model offsets require an explicit prediction function")
    if (is.null(args$type.measure)) args$type.measure <- measure
    args$parallel <- FALSE
    args
}

nuisance_folds <- function(n, crossfit, k, match.id = NULL) {
    if (!crossfit) return(list(seq_len(n)))
    if (length(k) != 1L || !is.finite(k) || k != as.integer(k) || k < 2L || k > n)
        stop("nfolds.crossfit must be an integer between 2 and the sample size")
    split(seq_len(n), cv_folds(n, match.id, k, minimum = 2L))
}

fit_nuisance <- function(x, y, family, args, train, match.id) {
    if (!is.null(args$foldid)) {
        if (length(args$foldid) != nrow(x)) stop("Nuisance foldid must cover the input sample")
        args$foldid <- as.integer(factor(args$foldid[train]))
        if (is.null(match.id) && length(unique(args$foldid)) < 3L)
            stop("Nuisance foldid must leave at least three folds in each training sample")
    }
    if (!is.null(match.id)) args <- cv_args(args, length(train), match.id[train])
    do.call(cv.glmnet, c(list(x = x[train, , drop = FALSE], y = y[train], family = family), args))
}
