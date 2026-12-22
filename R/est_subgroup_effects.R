
#' Computes treatment effects within various subgroups
#'
#' @description Compares outcomes among patients for whom the fitted rule
#' recommends the same treatment.
#' @details Rows of \code{avg.outcomes} correspond to treatments received
#' and columns to treatments recommended. Within each column we subtract
#' the pooled weighted mean among patients receiving another treatment
#' from the weighted mean among those receiving the recommended treatment.
#' The overall contrast pools patients by agreement with the rule.
#' For right-censored outcomes we integrate the weighted Kaplan-Meier
#' curves to the common horizon \code{tau}. See \link{method_cox}.
#' Use \code{\link{policy.value}} to estimate the mean under a fixed rule
#' in an independent sample with fully observed outcomes.
#' @references Huling JD and Yu M (2021). \doi{10.18637/jss.v098.i05}.
#'
#' Chen PY and Tsiatis AA (2001), for background on differences in
#' restricted mean lifetimes. \doi{10.1111/j.0006-341X.2001.01030.x}.
#'
#' @param benefit.scores A vector for two treatments. For more treatments
#' supply one column per comparison with the reference, in treatment order,
#' or the full matrix of class scores for multinomial outcome weighted learning.
#' @param y Observed outcomes or a right-censored \code{\link[survival]{Surv}} response.
#' @param trt Treatment vector in the same order as the benefit scores.
#' @param pi.x Assignment probabilities as in \code{\link{treatment.weights}}.
#' May be omitted if \code{weights} is supplied.
#' @param cutpoint Cutoff as in \code{\link{fit.subgroup}}. For evaluation
#' on new data supply the numeric cutoff from the training sample.
#' @param larger.outcome.better Set to \code{FALSE} if smaller outcomes are preferable.
#' @param reference.trt Reference treatment for the scores. The default is
#' the first observed factor level or the smallest sorted value.
#' @seealso \code{\link{fit.subgroup}} for estimation of benefit scores and
#' \code{\link{subgroup.compare}} for differences in a fixed treatment
#' contrast across prespecified subgroups.
#' @importFrom stats median weighted.mean poisson
#' @param weights Optional analysis weights, overriding inverse probabilities.
#' @param tau Common restricted mean survival horizon. The default is the minimum
#' of the largest observed times among patients with positive weight in each
#' combination of treatment received and treatment recommended. We omit
#' combinations with zero total weight when determining the horizon.
#' For comparisons across studies or resamples supply a prespecified horizon.
#' @export
subgroup.effects <- function(benefit.scores, y, trt, pi.x, cutpoint = 0,
                             larger.outcome.better = TRUE, reference.trt = NULL,
                             weights = NULL, tau = NULL) {
    arms <- treatment_levels(trt)
    if (NROW(benefit.scores) != NROW(y) || NROW(y) != length(trt))
        stop("Scores, y and trt must have the same number of observations")
    if (is.null(reference.trt)) reference.trt <- arms[1L]
    rec <- recommend_treatment(benefit.scores, arms, reference.trt, larger.outcome.better, cutpoint)
    if (is.null(weights)) weights <- treatment.weights(trt, pi.x)$weights
    effects_by_recommendation(rec, y, trt, arms, weights, tau)
}

effects_by_recommendation <- function(rec, y, trt, arms, weights, tau) {
    k <- length(arms)
    if (length(weights) != length(trt) || any(!is.finite(weights) | weights < 0))
        stop("Expected one finite nonnegative weight per observation")
    survival <- inherits(y, "Surv")
    if (survival) {
        if (attr(y, "type") != "right") stop("Only right-censored outcomes are supported")
        if (is.null(tau)) {
            keep <- weights > 0
            if (!any(keep)) stop("Positive weight is required to determine the survival horizon")
            last <- tapply(y[keep, 1], list(trt[keep], rec[keep]), max)
            tau <- min(last, na.rm = TRUE)
        }
        if (length(tau) != 1L || !is.finite(tau) || tau <= 0) stop("Invalid survival horizon")
    } else y <- drop(y)
    positive <- weights > 0
    average <- function(idx) {
        if (is.logical(idx)) {
            idx <- idx & positive
            if (!any(idx)) return(NaN)
        } else {
            idx <- idx[positive[idx]]
            if (!length(idx)) return(NaN)
        }
        if (!survival) return(weighted.mean(y[idx], weights[idx]))
        sf <- survfit(y[idx] ~ 1, weights = weights[idx])
        if (max(sf$time) < tau && utils::tail(sf$surv, 1L) > 0) return(NaN)
        keep <- sf$time < tau
        sum(diff(c(0, sf$time[keep], tau)) * c(1, sf$surv[keep]))
    }
    sizes <- means <- matrix(0, k, k, dimnames = list(paste("Received", arms),
                                                      paste("Recommended", arms)))
    agree <- rec == trt
    effects <- numeric(k)
    if (k <= 2L || anyNA(rec)) {
        # Direct comparisons avoid partitioning a two-treatment sample
        # and preserve missing indicators when the cutoff is missing.
        for (j in seq_along(arms)) {
            group <- rec == arms[j]
            for (i in seq_along(arms)) {
                idx <- group & trt == arms[i]
                means[i, j] <- average(idx)
                sizes[i, j] <- sum(idx)
            }
            effects[j] <- means[j, j] - average(group & trt != arms[j])
        }
    } else {
        # Partition once instead of scanning all patients for each cell.
        # Keep input order within cells and in the pooled comparisons.
        received <- match(trt, arms)
        recommended <- match(rec, arms)
        cell <- received + k * (recommended - 1L)
        cells <- split(seq_along(trt), factor(cell, levels = seq_len(k * k)))
        other <- which(!agree)
        pooled <- split(other, factor(recommended[other], levels = seq_len(k)))
        sizes[] <- lengths(cells)
        for (j in seq_along(arms)) {
            for (i in seq_along(arms)) {
                means[i, j] <- average(cells[[i + k * (j - 1L)]])
            }
            effects[j] <- means[j, j] - average(pooled[[j]])
        }
    }
    names(effects) <- paste0("Est of E[Y|T=", arms, ",Recom=", arms, "]-",
                             "E[Y|T=/=", arms, ",Recom=", arms, "]")
    result <- list(subgroup.effects = effects, avg.outcomes = means, sample.sizes = sizes,
                   overall.subgroup.effect = average(agree) - average(!agree))
    if (survival) attr(result, "tau") <- tau
    result
}
