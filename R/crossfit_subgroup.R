#' Cross-fitted predictions of benefit and treatment recommendations
#'
#' @description Estimates the benefit score and recommended treatment for each
#' patient using the observations outside the patient's fold.
#'
#' @param model A \code{\link{fit.subgroup}} fit with \code{retcall = TRUE}.
#' @param nfolds Number of folds. With matched data we assign entire sets to
#' folds and use at most one fold per set.
#' @param foldid Optional vector of fold labels, one per patient. These
#' supersede \code{nfolds}. Each matched set must remain in a single fold.
#'
#' @details Cross-fitting the outcome model alone leaves the patient's
#' outcome in the estimation of the benefit score. The function
#' \code{crossfit.subgroup()} repeats the
#' fitting procedure within each training sample, including
#' estimation of the propensity scores, outcome regression, selection of
#' tuning parameters and estimation of any quantile cutoff.
#'
#' We use the data and fitting arguments in \code{model$call}. We subset
#' any prespecified folds for tuning and nuisance estimation to the training
#' observations. Each training sample must contain all treatments and
#' enough groups for each inner partition. Functions supplied by the user
#' should estimate all parameters using only the data passed to them.
#' Choose the model specification before cross-fitting.
#'
#' For a rule fitted with balancing weights, supply a weight function to
#' \code{\link{fit.subgroup}}. We compute one set of weights per outer
#' training sample. The same weights apply across any inner folds used for
#' outcome augmentation. There are no predicted weights or assignment
#' probabilities for the omitted patients.
#'
#' The predictions correspond to different rules across folds. Supplying
#' the complete object to \code{\link{policy.value}} gives a point estimate
#' based on the predictions for the omitted observations.
#'
#' @return A \code{subgroup_crossfit} list in the original observation order
#' with the treatments received in \code{trt.received} and components
#' \code{foldid} (consecutive integer labels), \code{benefit.scores},
#' \code{recommended.trts}, \code{threshold} (the training cutoff),
#' and \code{delta} (estimated conditional mean differences when defined).
#' The matrices \code{propensity} and \code{outcome.mean} contain assignment
#' probabilities and conditional means, respectively, in treatment order.
#' A component is \code{NULL} if unavailable, e.g., for an outcome regression
#' supplied as a function returning only the common offset or for conditional
#' mean predictions from a Cox model.
#' @section Worked example:
#' Value of rules estimated on complementary folds.
#' \code{vignette("treatment_rule_evaluation", package = "personalized")}.
#' @seealso \code{\link{fit.nuisance}}, \code{\link{validate.subgroup}},
#' \code{\link{treatment.effects}}.
#' @references Chernozhukov et al. (2018), Section 3, for cross-fitting.
#' \doi{10.1111/ectj.12097}.
#' @examples
#' set.seed(16)
#' x <- matrix(rnorm(360), 120, 3)
#' trt <- rep(0:1, 60)
#' y <- x[, 1] * trt + rnorm(120)
#' design <- create.propensity.function(probabilities = 0.5)
#' fit <- fit.subgroup(x, y, trt, design, loss = "sq_loss_lasso", nfolds = 3)
#' cv <- crossfit.subgroup(fit, nfolds = 3)
#' head(cbind(cv$foldid, cv$delta, cv$recommended.trts))
#' @export
crossfit.subgroup <- function(model, nfolds = 5L, foldid = NULL) {
    if (!inherits(model, "subgroup_fitted") || is.null(model$call))
        stop("Supply a fit.subgroup() model fitted with retcall = TRUE")
    check_refit_weights(model)
    x <- model$call$x
    n <- nrow(x)
    folds <- nuisance_folds(n, TRUE, nfolds, model$call$match.id, foldid, "foldid")
    # Preserve treatment labels and comparison order, including matrix scores.
    scores <- model$benefit.scores
    scores[] <- NA_real_
    rule <- model$recommended.trts
    rule[] <- NA
    threshold <- numeric(n)
    id <- integer(n)
    arms <- matrix(NA_real_, n, model$n.trts, dimnames = list(NULL, as.character(model$trts)))
    p <- mean.y <- delta <- NULL
    for (j in seq_along(folds)) {
        test <- folds[[j]]
        id[test] <- j
        fit <- refit_subgroup(model, setdiff(seq_len(n), test), keep.nuisance = TRUE)
        z <- x[test, , drop = FALSE]
        b <- predict(fit, z)
        if (is.matrix(scores)) scores[test, ] <- b else scores[test] <- b
        threshold[test] <- fit$threshold
        rule[test] <- recommend_treatment(b, fit$trts, fit$reference.trt,
                                           fit$larger.outcome.better, fit$threshold)
        nuisance <- fit$nuisance
        if (!is.null(nuisance$propensity)) {
            if (is.null(p)) p <- arms
            p[test, ] <- predict(nuisance$propensity, z)
        }
        u <- NULL
        if (!is.null(nuisance$outcome) && nuisance$outcome$family != "cox") {
            if (is.null(mean.y)) mean.y <- arms
            u <- nuisance_predict(nuisance$outcome, z)
            mean.y[test, ] <- nuisance_scale(nuisance$outcome, u, "response")
        }
        canonical <- grepl("^(logistic|poisson)_loss", fit$loss)
        centered <- canonical && fit$method == "a_learning"
        need.offset <- canonical && !is.null(fit$augmentation)
        if ((!canonical && !startsWith(fit$loss, "sq_loss")) ||
            (centered && is.null(p)) || (need.offset && is.null(u))) next
        if (is.null(delta)) delta <- scores
        pi.x <- if (centered) p[test, 2L]
        offset <- if (need.offset) combine_arms(u, "link", pi.x) else 0
        d <- subgroup_contrasts(fit, b, offset, pi.x)$delta
        if (is.matrix(delta)) delta[test, ] <- d else delta[test] <- d
    }
    structure(list(foldid = id, benefit.scores = scores, recommended.trts = rule,
                   threshold = threshold, delta = delta, propensity = p, outcome.mean = mean.y,
                   trt.received = model$trt.received), class = "subgroup_crossfit")
}
