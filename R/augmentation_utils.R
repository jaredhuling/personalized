#' Outcome regression for augmentation
#'
#' @description Creates a function that estimates the outcome under each
#' treatment. With the default learner we fit a penalized regression including
#' treatment, covariates and their interactions and use \code{lambda.min}.
#' Additive models and boosted trees are fitted separately by treatment
#' for Gaussian, binomial and Poisson outcomes.
#'
#' @param family One of gaussian, binomial, poisson or cox.
#' @param scale Average arm predictions on the link scale for a common canonical
#' offset. For residual learning with squared error, angle or OWL loss use
#' response-scale means. With Gaussian outcomes these coincide.
#' For a linear correction to logistic or Poisson loss,
#' specify \code{"arm.means"} to return
#' a matrix of fitted means with columns named for the treatments. The helper
#' uses deviance by default to tune the penalized regression.
#' @param learner Penalized regression (\code{NULL} or \code{"glmnet"}),
#' a generalized additive model (\code{"gam"}), boosted trees
#' (\code{"xgboost"}) or a user-specified fitting function.
#' @param learner.args Named list of controls for \code{"gam"} or
#' \code{"xgboost"}, e.g., \code{list(k = 4, linear = 1)} or
#' \code{list(nrounds = c(25, 50, 100), nfolds = 3)}. See
#' \code{\link{fit.nuisance}} for the available controls and the
#' interface for user-specified models.
#' @param foldid.crossfit Optional fold label for each observation. These labels
#' determine the omitted sets for cross-fitting and supersede \code{nfolds.crossfit}.
#' For tuning within each training sample, use \code{cv.glmnet.args$foldid}
#' for penalized regression or \code{learner.args$foldid} for XGBoost.
#' @param crossfit If \code{TRUE}, fit the model without each fold in turn
#' and predict for the omitted observations.
#' @param nfolds.crossfit Number of folds for cross-fitting, at least two.
#' @param cv.glmnet.args Named arguments to \code{\link[glmnet]{cv.glmnet}}
#' for the default learner, e.g., \code{list(nfolds = 5)}. Each training
#' sample must contain at least three tuning folds.
#'
#' @seealso \code{\link{fit.subgroup}}, \code{\link{create.propensity.function}},
#' \link{linear_augmentation}
#' and \link{method_angle_scalar}.
#' @references Chen S, Tian L, Cai T and Yu M (2017), Section 2.3 and
#' Web Appendix B, for efficiency augmentation. \doi{10.1111/biom.12676}.
#' @details By default the returned function averages predictions equally across
#' treatments. For binary A-learning with squared, logistic or Poisson loss,
#' \code{fit.subgroup()} passes the second treatment probability as \code{pi.x}, which weights
#' the second prediction by this probability and the first by its complement.
#' With \code{scale = "arm.means"} the predictions are kept separate
#' regardless of \code{pi.x}. When \code{match.id} is supplied both outer
#' and inner folds respect groups. For predictions on a separate sample,
#' call the returned function with \code{newx} as an additional argument.
#' The outcome model is then fitted to all the training observations and
#' evaluated at \code{newx}. If supplied, \code{pi.x} refers to those rows.
#' To reuse the fit, call \code{\link{fit.nuisance}} or extract
#' \code{fit$nuisance$outcome} from a subgroup model.
#' @return A function for the \code{augment.func} argument of
#' \code{\link{fit.subgroup}}.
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
                                           cv.glmnet.args = NULL, scale = c("link", "response", "arm.means"),
                                           learner = NULL, foldid.crossfit = NULL,
                                           learner.args = list()) {
    family <- match.arg(family, c("gaussian", "binomial", "poisson", "cox"))
    scale <- match.arg(scale)
    if (family == "cox" && scale != "link") stop("Use link scale for Cox offsets")
    nuisance_function(nuisance_spec("outcome", crossfit, nfolds.crossfit, foldid.crossfit,
                                    cv.glmnet.args, learner, family, scale, learner.args = learner.args))
}

subset_nuisance <- function(fun, index) {
    spec <- attr(fun, "nuisance")
    if (is.null(spec)) {
        subsetter <- attr(fun, "subset.rows")
        return(if (is.null(subsetter)) fun else subsetter(index))
    }
    # All copies of an observation in a bootstrap sample share a fold.
    if (!is.null(spec$groups)) {
        spec$groups <- spec$groups[index]
    } else if (anyDuplicated(index)) spec$groups <- index
    if (!is.null(spec$foldid)) spec$foldid <- spec$foldid[index]
    if (!is.null(spec$args$foldid)) spec$args$foldid <- spec$args$foldid[index]
    nuisance_function(spec)
}

augmentation_values <- function(fun, x, y, trt, pi.x, match.id, newx = NULL, by.arm = FALSE) {
    args <- names(formals(fun))
    inputs <- list(x = x, y = y, trt = trt, pi.x = pi.x, match.id = match.id, newx = newx)
    if (!all(c("x", "y") %in% args) || !all(args %in% names(inputs)))
        stop("augment.func must accept x, y and optionally trt, pi.x, match.id and newx")
    value <- do.call(fun, inputs[args])
    n <- if (is.null(newx)) nrow(x) else nrow(newx)
    if (isTRUE(by.arm) || (is.na(by.arm) && is.matrix(value) && ncol(value) > 1L)) {
        arms <- as.character(treatment_levels(trt))
        if (!is.matrix(value) || !is.numeric(value) || nrow(value) != n || ncol(value) != length(arms) ||
            !setequal(colnames(value), arms) || any(!is.finite(value) | value < 0))
            stop("Supply a finite nonnegative matrix of arm means with columns named by treatment")
        return(value[, arms, drop = FALSE])
    }
    value <- unname(drop(value))
    if (!is.numeric(value) || !is.null(dim(value)) || length(value) != n ||
        any(!is.finite(value))) stop("augment.func() must return one finite prediction per observation")
    value
}

#' Propensity score estimation
#'
#' @description Creates a function for estimating or supplying assignment
#' probabilities. The optional \code{newx} argument of the returned function
#' gives predictions from a model fitted to the full training sample.
#' @param probabilities Known randomization probabilities. Supply a scalar for
#' the second of two treatment levels or a vector named by treatment. These
#' probabilities require no estimation or cross-fitting.
#' @details By default we fit logistic regression for two treatments and
#' multinomial regression otherwise. We select the penalty that minimizes
#' the cross-validated deviance (\code{lambda.min}). Weighting depends on the
#' values of the probabilities as well as their order. A larger penalty
#' shrinks them toward the marginal proportions and can leave residual
#' confounding. With poor overlap, the selected penalty can give large
#' weights and a small effective sample size. We recommend examining covariate balance and the effective
#' sample sizes with \code{\link{covariate.balance}}. To reuse
#' the fitted model, call \code{\link{fit.nuisance}} or extract
#' \code{fit$nuisance$propensity} from a subgroup model.
#'
#' @param learner Penalized regression (\code{NULL} or \code{"glmnet"}),
#' a generalized additive model (\code{"gam"}), boosted trees
#' (\code{"xgboost"}) or a user-specified fitting function.
#' @param learner.args Named list of controls for \code{"gam"} or
#' \code{"xgboost"}, e.g., \code{list(k = 4, linear = 1)} or
#' \code{list(nrounds = c(25, 50, 100), nfolds = 3)}. See
#' \code{\link{fit.nuisance}} for the available controls and the
#' interface for user-specified models.
#' @param foldid.crossfit Optional fold label for each observation. These labels
#' determine the omitted sets for cross-fitting and supersede \code{nfolds.crossfit}.
#' For tuning within each training sample, use \code{cv.glmnet.args$foldid}
#' for penalized regression or \code{learner.args$foldid} for XGBoost.
#' @param crossfit If \code{TRUE}, fit the model without each fold in turn
#' and predict for the omitted observations.
#' @param nfolds.crossfit Number of folds for cross-fitting, at least two.
#' @param cv.glmnet.args Named arguments to \code{\link[glmnet]{cv.glmnet}}
#' for the default learner, e.g., \code{list(nfolds = 5)}. Each training
#' sample must contain at least three tuning folds.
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
create.propensity.function <- function(crossfit = TRUE, nfolds.crossfit = 10, cv.glmnet.args = NULL,
                                       learner = NULL, foldid.crossfit = NULL, probabilities = NULL,
                                       learner.args = list()) {
    nuisance_function(nuisance_spec("propensity", crossfit, nfolds.crossfit, foldid.crossfit,
                                    cv.glmnet.args, learner, probabilities = probabilities,
                                    learner.args = learner.args))
}

validate_nuisance_args <- function(args) {
    if (!is.list(args) || is.null(names(args)) || anyNA(names(args)) ||
        any(names(args) == "") || anyDuplicated(names(args)))
        stop("cv.glmnet.args must be a list with distinct argument names")
    if (!is.null(args$offset)) stop("Nuisance model offsets require an explicit prediction function")
}

nuisance_args <- function(args, measure) {
    if (is.null(args)) args <- list()
    args[c("x", "y", "family", "weights", "parallel")] <- NULL
    if (is.null(args$type.measure)) args$type.measure <- measure
    args$parallel <- FALSE
    args
}

nuisance_folds <- function(n, crossfit, k, match.id = NULL, foldid = NULL,
                           label = "foldid.crossfit") {
    if (!crossfit) return(list(seq_len(n)))
    if (is.null(foldid)) {
        if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k != floor(k) || k < 2L || k > n)
            stop("Use an integer number of folds between 2 and the sample size")
        id <- cv_folds(n, match.id, k, minimum = 2L)
    } else id <- nuisance_partition(foldid, n, match.id, 2L, label)
    split(seq_len(n), id)
}
