#' Calculation of covariate-conditional treatment effects
#'
#' @description Calculates covariate conditional treatment effects using estimated benefit scores
#' @param ... Additional arguments for the fitted model method.
#' @return A list with the estimated conditional mean difference in \code{delta}
#' for squared error, logistic and Poisson losses. For outcome-weighted
#' logistic regression, \code{gamma} is the estimated ratio of mean shifted
#' rewards. This coincides with the ratio of mean outcomes only when the
#' rewards equal the outcomes. For binary Cox fits, \code{gamma} retains the
#' transformation exp(-score) for compatibility. An interpretation in terms of
#' survival requires additional assumptions. Unavailable effects are NA.
#' @details For two treatments, the mean difference under squared error
#' is twice the benefit score with \link{method_weighting} and the score
#' itself with \link{method_a_learning}. With three or more treatments
#' the squared error scores are already differences from the reference.
#' For logistic and Poisson losses, we reconstruct the two linear predictors,
#' add the common offset and apply the inverse link before taking differences.
#' See \link{method_lasso}, \link{method_angle_glm}, \link{method_owl_logistic}
#' and \link{method_cox} for the interpretation of each contrast.
#' @references Chen S, Tian L, Cai T and Yu M (2017), Section 2.
#' \doi{10.1111/biom.12676}.
#' @export
treatment.effects <- function(x, ...) UseMethod("treatment.effects")


all_losses <- c("sq_loss_lasso",
                "logistic_loss_lasso",
                "poisson_loss_lasso",
                "poisson_loss_augmented",
                "cox_loss_lasso",
                "owl_logistic_loss_lasso",
                "owl_logistic_flip_loss_lasso",
                "owl_hinge_loss",
                "owl_hinge_flip_loss",
                "sq_loss_lasso_gam",
                "poisson_loss_lasso_gam",
                "logistic_loss_lasso_gam",
                "sq_loss_gam",
                "poisson_loss_gam",
                "logistic_loss_gam",
                "owl_logistic_loss_gam",
                "owl_logistic_flip_loss_gam",
                "owl_logistic_loss_lasso_gam",
                "owl_logistic_flip_loss_lasso_gam",
                "sq_loss_xgboost",
                "logistic_loss_xgboost",
                "poisson_loss_xgboost",
                "sq_loss_angle",
                "sq_loss_rd_angle",
                "sq_loss_group_angle",
                "logistic_loss_angle",
                "poisson_loss_angle",
                "custom")

#' @rdname treatment.effects
#' @export
treatment.effects.default <- function(x, ...)
{
    treatment.effects.subgroup_fitted(x, ...)
}


#' @param benefit.scores A vector or matrix of benefit scores.
#' @param loss The loss used to obtain the scores. See \link{personalized_methods}.
#' @param method The method used to obtain the scores, either \code{"weighting"}
#' or \code{"a_learning"}.
#' @param pi.x For logistic and Poisson A-learning, supply the probability of
#' the second treatment level for new patients to \code{treatment.effects()}.
#' The lower level function \code{treat.effects()} takes the probability of
#' the comparison treatment, which depends on the choice of reference.
#' @rdname treatment.effects
#' @export
#' @param offset Common link-scale augmentation, one value per row. Supply it
#' for logistic and Poisson fits with an offset on new patients. For training
#' observations the fitted model already contains these offsets.
treat.effects <- function(benefit.scores, loss = all_losses, method = c("weighting", "a_learning"),
                          pi.x = NULL, ..., offset = 0) {
    loss <- match.arg(loss, all_losses)
    method <- match.arg(method)
    b <- benefit.scores
    multi <- NCOL(b) > 1L
    delta <- gamma <- NA_real_
    if (startsWith(loss, "sq_loss")) {
        delta <- if (multi || method == "a_learning") b else 2 * b
    } else if (grepl("^(logistic|poisson)_loss", loss)) {
        if (!is.numeric(offset) || !is.null(dim(offset)) || !length(offset) %in% c(1L, NROW(b)) ||
            any(!is.finite(offset)))
            stop("Expected one finite offset per observation")
        if (loss == "poisson_loss_augmented" && (multi || any(offset != 0)))
            stop("Linear Poisson augmentation requires two treatments and zero offset")
        if (multi) {
            # b_j = f_j - f_ref and sum(f) = 0
            ref <- -rowSums(b) / (NCOL(b) + 1L)
            comp <- b + ref
        } else if (method == "a_learning") {
            if (!is.numeric(pi.x) || !is.null(dim(pi.x)) || !length(pi.x) %in% c(1L, NROW(b)) ||
                any(!is.finite(pi.x) | pi.x <= 0 | pi.x >= 1))
                stop("Supply comparison arm probabilities for A-learning")
            comp <- (1 - pi.x) * b
            ref <- -pi.x * b
        } else {
            comp <- b
            ref <- -b
        }
        inverse <- if (startsWith(loss, "logistic")) stats::plogis else exp
        delta <- inverse(comp + offset) - inverse(ref + offset)
    } else if (startsWith(loss, "owl_logistic_loss")) {
        if (multi) b <- b[, -1L, drop = FALSE] - b[, 1L]
        gamma <- exp(b)
        attr(gamma, "scale") <- "Ratio of mean shifted outcome weights"
    } else if (startsWith(loss, "cox_loss") && !multi) {
        gamma <- exp(-b)
        attr(gamma, "scale") <- "Cox score transform exp(-score), not a survival time ratio"
    } else warning("Treatment effect transform unavailable for ", loss)
    for (nm in c("comparison.trts", "reference.trt", "trts")) {
        if (!is.na(delta[1])) attr(delta, nm) <- attr(benefit.scores, nm)
        if (!is.na(gamma[1])) attr(gamma, nm) <- attr(benefit.scores, nm)
    }
    structure(list(delta = delta, gamma = gamma), class = c("individual_treatment_effects", "list"))
}

#' @seealso \code{\link[personalized]{fit.subgroup}} for function which fits subgroup identification models.
#' @param x a fitted object from \code{fit.subgroup()}
#' @seealso \code{\link[personalized]{print.individual_treatment_effects}} for printing of objects returned by
#' \code{treat.effects} or \code{treatment.effects}
#' @param newx Matrix of predictors for new patients in training order.
#' By default, effects are computed for the training observations. For
#' logistic or Poisson fits with an offset, evaluate the same common offset
#' function on the new predictors and supply the resulting values. A
#' cross-fitted vector of training offsets cannot be reused for new patients.
#' With \code{poisson_loss_augmented} we use zero offset for all patients.
#' For A-learning supply \code{pi.x} when predicting on new patients.
#' @rdname treatment.effects
#' @export
#' @examples
#' library(personalized)
#'
#' set.seed(123)
#' n.obs  <- 500
#' n.vars <- 25
#' x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)
#'
#'
#' # simulate non-randomized treatment
#' xbetat   <- 0.5 + 0.5 * x[,21] - 0.5 * x[,11]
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
#' # time-to-event outcomes
#' surv.time <- exp(-20 - xbeta + rnorm(n.obs, sd = 1))
#' cens.time <- exp(rnorm(n.obs, sd = 3))
#' y.time.to.event  <- pmin(surv.time, cens.time)
#' status           <- 1 * (surv.time <= cens.time)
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
#'                              trt = trt01,
#'                              propensity.func = prop.func,
#'                              loss   = "sq_loss_lasso",
#'                              nfolds = 3)    # option for cv.glmnet
#'
#' trt_eff <- treatment.effects(subgrp.model)
#' str(trt_eff)
#' treatment.effects(subgrp.model, newx = x[1:3, , drop = FALSE])$delta
#'
#' trt_eff
#'
#'
#' library(survival)
#' subgrp.model.cox <- fit.subgroup(x = x, y = Surv(y.time.to.event, status),
#'                            trt = trt01,
#'                            propensity.func = prop.func,
#'                            loss   = "cox_loss_lasso",
#'                            nfolds = 3)              # option for cv.glmnet
#'
#' trt_eff_c <- treatment.effects(subgrp.model.cox)
#' str(trt_eff_c)
#'
#' trt_eff_c
#'
treatment.effects.subgroup_fitted <- function(x, newx = NULL, ..., offset = NULL, pi.x = NULL) {
    if (is.null(x$weights)) stop("Please refit with the current version of personalized")
    if (is.null(newx)) {
        if (!is.null(offset) || !is.null(pi.x))
            stop("Training observations use the stored offset and assignment probabilities")
        b <- x$benefit.scores
        offset <- x$augmentation
        pi.x <- x$pi.x
    } else {
        b <- predict(x, newx)
        canonical <- grepl("^(logistic|poisson)_loss", x$loss)
        if (canonical && !is.null(x$augmentation) && is.null(offset))
            stop("Supply the common link offset for the new patients")
        if (!is.null(offset) && (!canonical || is.null(x$augmentation)))
            stop("Supply a new offset only for a logistic or Poisson model fitted with an offset")
        if (canonical && x$method == "a_learning" && is.null(pi.x))
            stop("Supply pi.x for the new patients")
    }
    if (is.null(offset)) offset <- 0
    if (x$n.trts == 2L && x$reference.trt == x$trts[2L]) pi.x <- 1 - pi.x
    treat.effects(b, x$loss, x$method, pi.x, offset = offset)
}







#' Printing individualized treatment effects
#'
#' @description Prints results for estimated subgroup treatment effects
#'
#' @param x a fitted object from either \code{\link[personalized]{treat.effects}} or \code{\link[personalized]{treatment.effects}}
#' @param digits minimal number of significant digits to print.
#' @param ... further arguments passed to or from \code{\link[base]{print.default}}.
#' @export
print.individual_treatment_effects <- function(x, digits = max(getOption('digits')-3, 3), ...)
{

    if (!is.na(x$delta[1]))
    {
        comp <- attr(x$delta, "comparison.trts")
        ref  <- attr(x$delta, "reference.trt")
        trts <- attr(x$delta, "trts")
        if (NCOL(x$delta) == 1)
        {
            cat(paste0("Summary of individual treatment effects: \nE[Y|T=", comp, ", X] - E[Y|T=", ref, ", X]\n\n"))
            print(summary(x$delta), digits = digits, ...)
        } else if (NCOL(x$delta) == length(trts))  ##multinomial model case
        {
            cat(paste0("Summary of individual treatment effects: \nE[Y|T=", "trt", ", X]\nwhere 'trt' is ", paste(trts, collapse = " and "), "\n\n"))

            print(summary(x$delta), digits = digits, ...)
        } else
        {
            cat(paste0("Summary of individual treatment effects: \nE[Y|T=", "trt", ", X] - E[Y|T=", ref, ", X]\nwhere 'trt' is ", paste(comp, collapse = " and "), "\n\n"))

            print(summary(x$delta), digits = digits, ...)
        }
    }


    if (!is.na(x$gamma[1]))
    {
        cat(attr(x$gamma, "scale"), "\n")
        print(summary(x$gamma), digits = digits, ...)
    }
    invisible(x)
}
