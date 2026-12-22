
#' Prediction of benefit scores and treatment recommendations
#'
#' @description Computes benefit scores or treatment recommendations for
#' new observations.
#'
#' @param object A model fitted by \code{\link{fit.subgroup}} or, for
#' \code{predict.wksvm()}, by \code{\link{weighted.ksvm}}.
#' @param newx Design matrix with the predictors in their original order.
#' @param type Use \code{"benefit.score"} for the estimated scores and
#' \code{"trt.group"} for the recommended treatments. For additive models,
#' \code{"terms"} gives the contribution of each covariate to the score.
#' For \code{predict.wksvm()},
#' \code{"class"} returns the predicted class and \code{"linear.predictor"}
#' returns the fitted decision function.
#' @param cutpoint Cutoff for recommending a comparison treatment in place
#' of the reference treatment. The default uses the numeric cutoff stored
#' at fitting. If we specify \code{"median"} or a percentile such as
#' \code{"quant75"} in the prediction call, the cutoff is calculated from
#' the scores for \code{newx}. The recommendation for a patient can then
#' depend on the other patients in \code{newx}. See \code{\link{fit.subgroup}}
#' for the direction of the comparison.
#' @param ... Unused.
#' @return A vector of treatment recommendations, a vector or matrix of
#' scores, or the contributions to an additive score. With \code{type = "terms"}
#' the rows correspond to patients and the columns to the treatment main
#' effect (\code{"(Intercept)"}) and the original covariates in order.
#' For three or more treatments the third dimension indexes comparisons
#' with the reference treatment. Summing over columns recovers the fitted
#' scores. Each covariate contribution has mean zero in the training sample.
#' A constant or screened out covariate contributes zero.
#' @details With two treatments and weighting, the squared error score is
#' half the estimated mean difference. With three or more treatments the
#' squared error scores are differences from the reference. Logistic and
#' Poisson score contributions are on the linear predictor scale. Use
#' \code{\link{treatment.effects}} for risk differences and differences
#' in mean counts.
#' @seealso \link{personalized_methods} for the scale of the benefit scores,
#' \code{\link{fit.subgroup}} and \code{\link{treatment.effects}}.
#' @rdname predict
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
#' xbetat   <- 0.5 + 0.5 * x[,11] - 0.5 * x[,3]
#' trt.prob <- exp(xbetat) / (1 + exp(xbetat))
#' trt01    <- rbinom(n.obs, 1, prob = trt.prob)
#'
#' trt      <- 2 * trt01 - 1
#'
#' # simulate response
#' delta <- 2 * (0.5 + x[,2] - x[,3] - x[,11] + x[,1] * x[,12])
#' xbeta <- x[,1] + x[,11] - 2 * x[,12]^2 + x[,13]
#' xbeta <- xbeta + delta * trt
#'
#' # continuous outcomes
#' y <- drop(xbeta) + rnorm(n.obs, sd = 2)
#'
#' # create function for fitting propensity score model
#' prop.func <- function(x, trt)
#' {
#'     # fit propensity score model
#'     propens.model <- cv.glmnet(y = trt,
#'                                x = x, family = "binomial")
#'     pi.x <- predict(propens.model, s = "lambda.min",
#'                     newx = x, type = "response")[,1]
#'     pi.x
#' }
#'
#' subgrp.model <- fit.subgroup(x = x, y = y,
#'                             trt = trt01,
#'                             propensity.func = prop.func,
#'                             loss   = "sq_loss_lasso",
#'                             nfolds = 3)              # option for cv.glmnet
#'
#' subgrp.model$subgroup.trt.effects
#' benefit.scores <- predict(subgrp.model, newx = x, type = "benefit.score")
#'
#' rec.trt.grp <- predict(subgrp.model, newx = x, type = "trt.group")
#' @export
predict.subgroup_fitted <- function(object, newx, type = c("benefit.score", "trt.group", "terms"),
                                    cutpoint = object$threshold, ...) {
    type <- match.arg(type)
    if (is.null(dim(newx)) || NCOL(newx) != length(object$var.names))
        stop("newx must be a matrix with the training predictors in order")
    # Other packages construct objects of this class with their own losses.
    if (is.null(object$weights) && object$loss %in% c(score_catalogue$id, legacy_augmented))
        stop("Please refit with the current version of personalized")
    if (!is.null(object$predictor.names) && !is.null(colnames(newx)) &&
        !identical(object$predictor.names, colnames(newx)))
        stop("Supply the training predictors in their original order")
    if (is.data.frame(newx)) newx <- as.matrix(newx)
    if (type == "terms") {
        if (!endsWith(object$loss, "_gam") || !"terms" %in% names(formals(object$predict)))
            stop("Term contributions require an additive model fitted with the current version")
        out <- object$predict(newx, terms = TRUE)
        labels <- c("(Intercept)", object$var.names)
        if (object$n.trts == 2L)
            return(matrix(out, nrow(newx), length(labels), dimnames = list(rownames(newx), labels)))
        dimnames(out) <- list(rownames(newx), labels, colnames(object$benefit.scores))
        return(out)
    }
    scores <- object$predict(newx)
    subgroup_prediction(object, scores, type, cutpoint, NROW(newx))
}

subgroup_prediction <- function(object, scores, type, cutpoint, n) {
    if (is.null(cutpoint)) cutpoint <- 0
    if (object$n.trts > 2L) {
        if (!is.matrix(scores)) scores <- matrix(scores, nrow = n)
        colnames(scores) <- colnames(object$benefit.scores)
    } else scores <- drop(scores)
    if (type == "trt.group") {
        scores <- recommend_treatment(scores, object$trts, object$reference.trt,
                                      object$larger.outcome.better, cutpoint)
    }
    attr(scores, "comparison.trts") <- object$comparison.trts
    attr(scores, "reference.trt") <- object$reference.trt
    attr(scores, "trts") <- object$trts
    scores
}

recommend_treatment <- function(scores, arms, reference, larger, cutpoint) {
    if (!reference %in% arms) stop("Invalid reference treatment")
    if (any(!is.finite(scores))) stop("Non-finite benefit scores")
    others <- arms[arms != reference]
    direction <- if (larger) 1 else -1
    if (length(arms) > 2L && NCOL(scores) == length(arms))
        return(arms[max.col(direction * scores, ties.method = "first")])
    if (NCOL(scores) != length(others)) stop("Expected one score per comparison arm")
    threshold <- convert.cutpoint(cutpoint, scores)
    if (length(arms) == 2L && !is.object(scores)) {
        take <- if (larger) as.vector(scores) > threshold else as.vector(scores) < threshold
        return(ifelse(take, others[1L], reference))
    }
    scores <- as.matrix(scores)
    best <- max.col(direction * scores, ties.method = "first")
    take <- direction * scores[cbind(seq_len(nrow(scores)), best)] > direction * threshold
    ifelse(take, others[best], reference)
}
